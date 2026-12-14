//! Cycle 8, batch C1: `ParallelReader::query`, `records` and `query_unmapped`.
//!
//! Expected values come from stock `noodles-bam`: its `Reader::query` over a BAI, or (where
//! `noodles-csi` loses reads) a linear scan of the whole file with the overlap rule of
//! `noodles_bam::io::reader::query::intersects`, which is checked against the stock query first.
//!
//! Fixtures: the CSI `loffset` file (`csi_loffset::fixture`, one 2 Mbp contig, long reads in high
//! bins, placed unmapped reads) and a small one built here (`small()`: records with a contig but
//! no position, an empty contig, long `CG` CIGARs, a record without CIGAR, unplaced unmapped
//! reads at the end).

use super::csi_loffset;
use super::*;
use crate::ParallelReaderBuilder;
use noodles_bam::Index as BamIndex;
use noodles_core::region::Interval;
use std::{
    collections::HashSet,
    sync::{Mutex, OnceLock, atomic::AtomicBool},
    thread::ThreadId,
};

// ---------------------------------------------------------------------------------------------
// Helpers
// ---------------------------------------------------------------------------------------------

pub(super) fn source_bytes(source: &Arc<dyn ReadAt>) -> Vec<u8> {
    let mut out = vec![0u8; source.len() as usize];
    let mut at = 0usize;
    while at < out.len() {
        let n = source.read_at(at as u64, &mut out[at..]).unwrap();
        assert!(n > 0, "short source");
        at += n;
    }
    out
}

/// Every record of the file in file order, read by stock `noodles-bam`.
pub(super) fn stock_records(bytes: &[u8]) -> (sam::Header, Vec<Record>) {
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(bytes));
    let header = reader.read_header().unwrap();
    let mut out = Vec::new();
    loop {
        let mut rec = Record::default();
        if reader.read_record(&mut rec).unwrap() == 0 {
            break;
        }
        out.push(rec);
    }
    (header, out)
}

/// The block size that stock `noodles-bam` returns from `read_record`, by record name (the names
/// of the small fixture are unique).
fn stock_block_sizes(bytes: &[u8]) -> std::collections::HashMap<String, usize> {
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(bytes));
    reader.read_header().unwrap();
    let mut out = std::collections::HashMap::new();
    let mut rec = Record::default();
    loop {
        let n = reader.read_record(&mut rec).unwrap();
        if n == 0 {
            return out;
        }
        out.insert(rec.name().map(|n| n.to_string()).unwrap_or_default(), n);
    }
}

/// The overlap rule of stock `noodles-bam` (`io::reader::query::intersects`).
fn intersects(rec: &Record, ref_id: usize, interval: Interval) -> bool {
    let Some(id) = rec.reference_sequence_id().transpose().unwrap() else {
        return false;
    };
    if id != ref_id {
        return false;
    }
    if interval.start().is_none() && interval.end().is_none() {
        return true;
    }
    match (
        rec.alignment_start().transpose().unwrap(),
        rec.alignment_end().transpose().unwrap(),
    ) {
        (Some(start), Some(end)) => interval.intersects((start..=end).into()),
        _ => false,
    }
}

/// What a query of `region` returns: a linear scan of the file, in file order.
pub(super) fn oracle(header: &sam::Header, all: &[Record], region: &Region) -> Vec<Record> {
    let ref_id = header
        .reference_sequences()
        .get_index_of(region.name())
        .unwrap();
    all.iter()
        .filter(|r| intersects(r, ref_id, region.interval()))
        .cloned()
        .collect()
}

fn names(records: &[Record]) -> Vec<String> {
    records
        .iter()
        .map(|r| r.name().map(|n| n.to_string()).unwrap_or_default())
        .collect()
}

#[track_caller]
pub(super) fn assert_same(label: &str, got: &[Record], want: &[Record]) {
    if got == want {
        return;
    }
    let (g, w) = (names(got), names(want));
    let at = g.iter().zip(&w).position(|(a, b)| a != b);
    panic!(
        "{label}: {} records, expected {}; first difference at {at:?}\n got: {:?}\nwant: {:?}",
        got.len(),
        want.len(),
        &g[at.unwrap_or(0)..(at.unwrap_or(0) + 5).min(g.len())],
        &w[at.unwrap_or(0)..(at.unwrap_or(0) + 5).min(w.len())],
    );
}

fn region(name: &str, start: usize, end: usize) -> Region {
    format!("{name}:{start}-{end}").parse().unwrap()
}

fn open_from(name: &str, start: usize) -> Region {
    Region::new(name, Position::try_from(start).unwrap()..)
}

fn open_to(name: &str, end: usize) -> Region {
    Region::new(name, ..=Position::try_from(end).unwrap())
}

fn plans() -> [(&'static str, PlanConfig); 2] {
    [
        ("default plan", PlanConfig::default()),
        (
            "16 KiB target",
            PlanConfig::default().with_target_chunk_bytes(16 * 1024),
        ),
    ]
}

fn build(
    source: &Arc<dyn ReadAt>,
    index: Option<&Arc<BamIndex>>,
    threads: usize,
    plan: PlanConfig,
) -> ParallelReader {
    let b = ParallelReaderBuilder::from_source(Arc::clone(source))
        .threads(threads)
        .plan_config(plan);
    match index {
        Some(index) => b.index(Arc::clone(index)),
        None => b.allow_unindexed(true),
    }
    .build()
    .unwrap()
}

fn query_records(fast: &ParallelReader, r: &Region) -> io::Result<Vec<Record>> {
    fast.query(r)?.records().collect()
}

// ---------------------------------------------------------------------------------------------
// The small fixture
// ---------------------------------------------------------------------------------------------

const CHR1_LEN: usize = 400_000;
const CHR2_LEN: usize = 50_000;
const CHR3_LEN: usize = 30_000;
const READ_LEN: usize = 100;

pub(super) struct Small {
    pub(super) source: Arc<dyn ReadAt>,
    pub(super) bytes: Vec<u8>,
    pub(super) header: sam::Header,
    pub(super) all: Vec<Record>,
    pub(super) bai: Arc<BamIndex>,
    pub(super) csi: Arc<BamIndex>,
    /// The BAI as a stock index, for the stock query.
    pub(super) stock_bai: bai::Index,
}

fn small_header() -> sam::Header {
    sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(CHR1_LEN).unwrap()),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(NonZero::new(CHR2_LEN).unwrap()),
        )
        .add_reference_sequence(
            "chr3",
            Map::<ReferenceSequence>::new(NonZero::new(CHR3_LEN).unwrap()),
        )
        .build()
}

fn mapped(rng: &mut TestRng, name: String, tid: usize, start: usize, ops: &[Op]) -> RecordBuf {
    const BASES: [u8; 4] = *b"ACGT";
    let read_len: usize = ops
        .iter()
        .filter(|op| {
            matches!(
                op.kind(),
                Kind::Match
                    | Kind::Insertion
                    | Kind::SoftClip
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch
            )
        })
        .map(|op| op.len())
        .sum();
    let seq: Vec<u8> = (0..read_len).map(|_| BASES[rng.gen_range(4)]).collect();
    let qual: Vec<u8> = (0..read_len).map(|_| 2 + rng.gen_range(40) as u8).collect();
    RecordBuf::builder()
        .set_name(name)
        .set_flags(Flags::empty())
        .set_reference_sequence_id(tid)
        .set_alignment_start(Position::try_from(start).unwrap())
        .set_mapping_quality(MappingQuality::try_from(60).unwrap())
        .set_cigar(ops.iter().copied().collect())
        .set_sequence(Sequence::from(seq))
        .set_quality_scores(QualityScores::from(qual))
        .build()
}

fn small_records() -> Vec<RecordBuf> {
    let mut rng = TestRng::new(0xC8C1_0001);
    // (tid, start, record), sorted by (tid, start) below; start 0 is "no position".
    let mut recs: Vec<(usize, usize, RecordBuf)> = Vec::new();

    for i in 0..3 {
        recs.push((
            0,
            0,
            RecordBuf::builder()
                .set_name(format!("nopos{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_reference_sequence_id(0)
                .build(),
        ));
    }
    for i in 0..250 {
        let start = 1 + rng.gen_range(CHR1_LEN - 2 * READ_LEN);
        let ops: Vec<Op> = match i % 5 {
            0 => vec![
                Op::new(Kind::SoftClip, 10),
                Op::new(Kind::Match, READ_LEN - 10),
            ],
            1 => vec![
                Op::new(Kind::Match, 40),
                Op::new(Kind::Insertion, 3),
                Op::new(Kind::Match, 57),
            ],
            2 => vec![
                Op::new(Kind::Match, 30),
                Op::new(Kind::Skip, 5_000),
                Op::new(Kind::Match, 70),
            ],
            _ => vec![Op::new(Kind::Match, READ_LEN)],
        };
        recs.push((0, start, mapped(&mut rng, format!("r{i}"), 0, start, &ops)));
    }
    // Reads that span many leaves of the index.
    for (name, start, len) in [
        ("long0", 50_000usize, 120_000usize),
        ("long1", 200_000, 80_000),
    ] {
        recs.push((
            0,
            start,
            mapped(
                &mut rng,
                name.into(),
                0,
                start,
                &[Op::new(Kind::Match, len)],
            ),
        ));
    }
    // Reads with more than 65,535 CIGAR operations: a placeholder CIGAR and a `CG` tag.
    for (name, start) in [("cg0", 10_000usize), ("cg1", 300_000)] {
        let ops: Vec<Op> = (0..33_000)
            .flat_map(|_| [Op::new(Kind::Match, 1), Op::new(Kind::Deletion, 1)])
            .collect();
        recs.push((0, start, mapped(&mut rng, name.into(), 0, start, &ops)));
    }
    // Placed unmapped reads, and a mapped read without a CIGAR.
    for (name, start) in [("pu0", 20_000usize), ("pu1", 150_000), ("pu2", 150_000)] {
        recs.push((
            0,
            start,
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::UNMAPPED)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start).unwrap())
                .build(),
        ));
    }
    recs.push((
        0,
        77_000,
        RecordBuf::builder()
            .set_name("nocigar")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(77_000).unwrap())
            .set_mapping_quality(MappingQuality::try_from(30).unwrap())
            .build(),
    ));
    for i in 0..40 {
        let start = 1 + rng.gen_range(CHR3_LEN - READ_LEN);
        recs.push((
            2,
            start,
            mapped(
                &mut rng,
                format!("c{i}"),
                2,
                start,
                &[Op::new(Kind::Match, READ_LEN)],
            ),
        ));
    }
    // Placed unmapped reads in the last window of the last contig: after the last position of
    // the index, so `query_unmapped` of stock returns them.
    for (name, start) in [("pt0", 29_000usize), ("pt1", 29_950)] {
        recs.push((
            2,
            start,
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::UNMAPPED)
                .set_reference_sequence_id(2)
                .set_alignment_start(Position::try_from(start).unwrap())
                .build(),
        ));
    }
    recs.sort_by_key(|&(tid, start, _)| (tid, start));
    let mut out: Vec<RecordBuf> = recs.into_iter().map(|(_, _, r)| r).collect();
    for i in 0..20 {
        out.push(
            RecordBuf::builder()
                .set_name(format!("u{i}"))
                .set_flags(Flags::UNMAPPED)
                .build(),
        );
    }
    out
}

/// A BAI and a CSI built by the indexers of this workspace. A record with a contig but no
/// position is indexed like `htslib` does it: as an unmapped read at the first base (the
/// indexers of `noodles` would count it as unplaced).
fn build_indexes(bytes: &[u8]) -> (bai::Index, csi::Index) {
    use noodles_csi::binning_index::index::Index as CsiIndex;
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(bytes));
    let header = reader.read_header().unwrap();
    let mut bai_indexer = Indexer::default();
    let mut csi_indexer = BamIndexer::builder()
        .set_format(IndexFormat::Csi)
        .build()
        .unwrap();
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut rec = Record::default();
    while reader.read_record(&mut rec).unwrap() != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let ctx = match (
            rec.reference_sequence_id().transpose().unwrap(),
            rec.alignment_start().transpose().unwrap(),
            rec.alignment_end().transpose().unwrap(),
        ) {
            (Some(id), Some(start), Some(end)) => {
                Some((id, start, end, !rec.flags().is_unmapped()))
            }
            (Some(id), None, None) => Some((id, Position::MIN, Position::MIN, false)),
            _ => None,
        };
        let chunk = Chunk::new(chunk_start, chunk_end);
        bai_indexer.add_record(ctx, chunk).unwrap();
        csi_indexer.add_record(ctx, chunk).unwrap();
        chunk_start = chunk_end;
    }
    let BamIndex::Csi(csi_index) = csi_indexer.build(header.reference_sequences().len()) else {
        panic!("expected a CSI");
    };
    let _: &CsiIndex<_> = &csi_index;
    (
        bai_indexer.build(header.reference_sequences().len()),
        csi_index,
    )
}

fn write_bam(header: &sam::Header, records: &[RecordBuf]) -> Vec<u8> {
    let mut writer = Writer::new(Vec::new());
    writer.write_header(header).unwrap();
    for rec in records {
        writer.write_alignment_record(header, rec).unwrap();
    }
    writer.into_inner().finish().unwrap()
}

pub(super) fn small() -> &'static Small {
    static SMALL: OnceLock<Small> = OnceLock::new();
    SMALL.get_or_init(|| {
        let header = small_header();
        let bytes = write_bam(&header, &small_records());
        let (_, all) = stock_records(&bytes);
        let (stock_bai, csi_index) = build_indexes(&bytes);
        Small {
            source: Arc::new(bytes.clone()),
            bytes,
            header,
            all,
            bai: Arc::new(BamIndex::Bai(stock_bai.clone())),
            csi: Arc::new(BamIndex::Csi(csi_index)),
            stock_bai,
        }
    })
}

// ---------------------------------------------------------------------------------------------
// The oracle itself
// ---------------------------------------------------------------------------------------------

#[test]
fn oracle_equals_the_stock_query_over_a_bai() {
    let s = small();
    let mut stock = noodles_bam::io::Reader::new(Cursor::new(&s.bytes));
    stock.read_header().unwrap();
    for r in [
        region("chr1", 1, 1_000),
        region("chr1", 49_000, 51_000),
        region("chr1", 299_999, 366_100),
        region("chr1", 150_000, 150_000),
        region("chr3", 1, 30_000),
        "chr1".parse().unwrap(),
        open_from("chr1", 100_000),
        "chr2".parse().unwrap(),
    ] {
        let got: Vec<Record> = stock
            .query(&s.header, &s.stock_bai, &r)
            .unwrap()
            .records()
            .collect::<io::Result<_>>()
            .unwrap();
        assert_same(&format!("{r}"), &got, &oracle(&s.header, &s.all, &r));
    }
}

#[test]
fn small_fixture_has_the_cases_it_is_for() {
    let s = small();
    let whole: Region = "chr1".parse().unwrap();
    let all_chr1 = oracle(&s.header, &s.all, &whole);
    assert!(names(&all_chr1).iter().any(|n| n == "nopos0"));
    assert!(names(&all_chr1).iter().any(|n| n == "cg1"));
    assert!(names(&all_chr1).iter().any(|n| n == "nocigar"));
    // The `CG` reads end where their real CIGAR says (66,000 reference bases).
    let cg1 = s
        .all
        .iter()
        .find(|r| r.name().map(|n| n.to_string()) == Some("cg1".into()))
        .unwrap();
    assert_eq!(
        usize::from(cg1.alignment_end().unwrap().unwrap()),
        300_000 + 66_000 - 1
    );
    assert!(oracle(&s.header, &s.all, &"chr2".parse().unwrap()).is_empty());
}

// ---------------------------------------------------------------------------------------------
// query() on the small fixture
// ---------------------------------------------------------------------------------------------

fn small_regions() -> Vec<Region> {
    let mut rng = TestRng::new(0xC8C1_0002);
    let mut out = vec![
        "chr1".parse().unwrap(),
        "chr2".parse().unwrap(),
        "chr3".parse().unwrap(),
        open_from("chr1", 1),
        open_from("chr1", 250_000),
        open_to("chr1", 30_000),
        region("chr1", 1, 1),
        region("chr1", 100, 100),
        region("chr1", CHR1_LEN, CHR1_LEN),
        region("chr1", 77_000, 77_000),
        region("chr1", 150_000, 150_000),
        region("chr1", 300_000, 300_000),
        region("chr1", 365_999, 365_999),
        region("chr1", 366_000, 366_000),
        region("chr1", 366_001, 370_000),
        region("chr1", 100_000, 190_000),
        region("chr3", 29_950, 30_000),
        region("chr2", 1, 50_000),
    ];
    for _ in 0..40 {
        let start = 1 + rng.gen_range(CHR1_LEN);
        let scale = [500, 5_000, 80_000, 400_000][rng.gen_range(4)];
        let len = 1 + rng.gen_range(scale);
        out.push(region("chr1", start, (start + len).min(CHR1_LEN)));
    }
    out
}

fn check_small(index: &Arc<BamIndex>, label: &str) {
    let s = small();
    for threads in [1, 2, 4, 12] {
        for (plan_name, plan) in plans() {
            let fast = build(&s.source, Some(index), threads, plan);
            for r in small_regions() {
                let got = query_records(&fast, &r).unwrap();
                assert_same(
                    &format!("{label}, {threads} threads, {plan_name}, {r}"),
                    &got,
                    &oracle(&s.header, &s.all, &r),
                );
            }
        }
    }
}

#[test]
fn query_equals_a_linear_scan_over_a_bai() {
    check_small(&small().bai, "BAI");
}

#[test]
fn query_equals_a_linear_scan_over_a_csi() {
    check_small(&small().csi, "CSI");
}

#[test]
fn query_of_a_whole_contig_returns_the_records_without_a_position() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    let got = names(&query_records(&fast, &"chr1".parse().unwrap()).unwrap());
    assert_eq!(&got[..3], ["nopos0", "nopos1", "nopos2"]);
}

#[test]
fn query_of_a_bounded_region_skips_the_records_without_a_position() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    for r in [
        region("chr1", 1, CHR1_LEN),
        open_from("chr1", 1),
        open_to("chr1", CHR1_LEN),
    ] {
        let got = names(&query_records(&fast, &r).unwrap());
        // A region with one bound or both is bounded.
        assert!(!got.iter().any(|n| n.starts_with("nopos")), "{r}: {got:?}");
    }
}

#[test]
fn par_query_still_skips_the_records_without_a_position() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    let parts = fast
        .par_query_fold(
            &"chr1".parse().unwrap(),
            Vec::new,
            |acc: &mut Vec<String>, rec| {
                acc.push(rec.name().map(|n| n.to_string()).unwrap_or_default());
                Ok(())
            },
        )
        .unwrap();
    let got: Vec<String> = parts.into_iter().flatten().collect();
    assert!(!got.iter().any(|n| n.starts_with("nopos")));
    assert!(got.iter().any(|n| n == "cg1"));
}

#[test]
fn query_of_an_empty_contig_selects_nothing() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    assert!(
        query_records(&fast, &"chr2".parse().unwrap())
            .unwrap()
            .is_empty()
    );
}

#[test]
fn query_past_the_end_of_the_contig_selects_nothing() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    for r in [
        region("chr3", CHR3_LEN + 1, CHR3_LEN + 100),
        region("chr2", CHR2_LEN + 1, CHR2_LEN + 5_000),
    ] {
        assert!(query_records(&fast, &r).unwrap().is_empty(), "{r}");
    }
}

#[test]
fn query_with_an_end_past_the_contig_is_clamped() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    let r = region("chr3", 10_000, CHR3_LEN + 5_000);
    let got = query_records(&fast, &r).unwrap();
    assert_same("clamped", &got, &oracle(&s.header, &s.all, &r));
    assert!(got.len() > 10);
}

#[test]
fn query_of_an_unknown_contig_is_invalid_input_like_stock() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    let r: Region = "chrX:1-100".parse().unwrap();
    let ours = fast.query(&r).unwrap_err();

    let mut stock = noodles_bam::io::Reader::new(Cursor::new(&s.bytes));
    stock.read_header().unwrap();
    let theirs = stock
        .query(&s.header, &s.stock_bai, &r)
        .map(|_| ())
        .unwrap_err();
    assert_eq!(theirs.kind(), io::ErrorKind::InvalidInput);
    assert_eq!(ours.kind(), theirs.kind());
}

#[test]
fn query_of_a_reversed_region_is_invalid_input() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    let err = fast.query(&region("chr1", 500, 100)).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}

#[test]
fn query_without_an_index_is_not_found() {
    let s = small();
    let fast = build(&s.source, None, 2, PlanConfig::default());
    let err = fast.query(&region("chr1", 1, 100)).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::NotFound);
}

#[test]
fn query_applies_the_filter_of_the_reader() {
    let s = small();
    let filter = RecordFilter::all().exclude_flags(Flags::UNMAPPED);
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .threads(4)
        .filter(filter)
        .build()
        .unwrap();
    for r in small_regions() {
        let want: Vec<Record> = oracle(&s.header, &s.all, &r)
            .into_iter()
            .filter(|rec| !rec.flags().is_unmapped())
            .collect();
        assert_same(&format!("{r}"), &query_records(&fast, &r).unwrap(), &want);
    }
}

#[test]
fn query_with_a_mapq_filter_keeps_the_order() {
    let s = small();
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .threads(4)
        .filter(RecordFilter::all().min_mapq(40))
        .build()
        .unwrap();
    let r: Region = "chr1".parse().unwrap();
    let want: Vec<Record> = oracle(&s.header, &s.all, &r)
        .into_iter()
        .filter(|rec| rec.mapping_quality().is_some_and(|q| u8::from(q) >= 40))
        .collect();
    assert_same("mapq", &query_records(&fast, &r).unwrap(), &want);
}

#[test]
fn read_record_returns_the_block_size_and_zero_at_the_end() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    let r = region("chr1", 140_000, 160_000);
    let want = oracle(&s.header, &s.all, &r);
    assert!(want.len() > 3);

    let sizes = stock_block_sizes(&s.bytes);
    let mut query = fast.query(&r).unwrap();
    let mut record = Record::default();
    let mut got = Vec::new();
    loop {
        let n = query.read_record(&mut record).unwrap();
        if n == 0 {
            break;
        }
        let name = record.name().unwrap().to_string();
        assert_eq!(n, sizes[&name], "block size of {name}");
        got.push(record.clone());
    }
    assert_same("read_record", &got, &want);
    assert_eq!(query.read_record(&mut record).unwrap(), 0);
    assert_eq!(query.read_record(&mut record).unwrap(), 0);
}

#[test]
fn records_continues_where_read_record_stopped() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    let r = region("chr1", 140_000, 160_000);
    let want = oracle(&s.header, &s.all, &r);

    let mut query = fast.query(&r).unwrap();
    let mut record = Record::default();
    for expected in &want[..2] {
        assert_ne!(query.read_record(&mut record).unwrap(), 0);
        assert_eq!(&record, expected);
    }
    let rest: Vec<Record> = query.records().collect::<io::Result<_>>().unwrap();
    assert_same("rest", &rest, &want[2..]);
}

#[test]
fn raw_records_equal_the_records() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    let r = region("chr1", 40_000, 260_000);
    let want = oracle(&s.header, &s.all, &r);
    let got: Vec<Record> = fast
        .query(&r)
        .unwrap()
        .raw_records()
        .map(|raw| raw.and_then(|raw| raw.to_bam_record()))
        .collect::<io::Result<_>>()
        .unwrap();
    assert_same("raw_records", &got, &want);
}

#[test]
fn par_records_of_a_query_equals_records() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    let r = region("chr1", 40_000, 260_000);
    let got: Vec<Record> = {
        use rayon::prelude::*;
        fast.query(&r)
            .unwrap()
            .par_records()
            .collect::<io::Result<_>>()
            .unwrap()
    };
    assert_same("par_records", &got, &oracle(&s.header, &s.all, &r));
}

#[test]
fn par_records_after_read_record_starts_at_the_first_record() {
    use rayon::prelude::*;
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    let r = region("chr1", 140_000, 160_000);
    let mut query = fast.query(&r).unwrap();
    let mut record = Record::default();
    assert_ne!(query.read_record(&mut record).unwrap(), 0);
    let got: Vec<Record> = query.par_records().collect::<io::Result<_>>().unwrap();
    assert_same("all", &got, &oracle(&s.header, &s.all, &r));
}

#[test]
fn query_debug_names_the_type() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 1, PlanConfig::default());
    let q = fast.query(&region("chr1", 1, 10)).unwrap();
    assert!(format!("{q:?}").starts_with("Query"));
}

// ---------------------------------------------------------------------------------------------
// Queries on the CSI `loffset` fixture: BAI, `noodles` CSI, spec-style CSI
// ---------------------------------------------------------------------------------------------

struct Loff {
    header: sam::Header,
    all: Vec<Record>,
}

fn loff() -> &'static Loff {
    static LOFF: OnceLock<Loff> = OnceLock::new();
    LOFF.get_or_init(|| {
        let (header, all) = stock_records(&source_bytes(&csi_loffset::fixture().source));
        Loff { header, all }
    })
}

fn loff_regions(seed: u64, n: usize) -> Vec<Region> {
    let mut rng = TestRng::new(seed);
    let mut out = vec![
        "chr1".parse().unwrap(),
        open_from("chr1", 1),
        // Long reads in high bins and the seams around them.
        region("chr1", 100_001, 250_000),
        region("chr1", 100_000, 100_000),
        region("chr1", 250_000, 250_000),
        region("chr1", 250_001, 260_000),
        region("chr1", 1_000_001, 1_100_000),
        region("chr1", 1_048_576, 1_048_577),
        // Placed unmapped reads.
        region("chr1", 32_769, 32_769),
        region("chr1", 32_776, 32_776),
    ];
    for _ in 0..n {
        let start = 1 + rng.gen_range(1_950_000);
        let scale = [1_000, 30_000, 300_000, 1_500_000][rng.gen_range(4)];
        let len = 1 + rng.gen_range(scale);
        out.push(region("chr1", start, (start + len).min(2_000_000)));
    }
    out
}

fn check_loff(index: &Arc<BamIndex>, label: &str, seed: u64) {
    let fixture = csi_loffset::fixture();
    let l = loff();
    for threads in [1, 2, 4, 12] {
        for (plan_name, plan) in plans() {
            let fast = build(&fixture.source, Some(index), threads, plan);
            for r in loff_regions(seed, 12) {
                assert_same(
                    &format!("{label}, {threads} threads, {plan_name}, {r}"),
                    &query_records(&fast, &r).unwrap(),
                    &oracle(&l.header, &l.all, &r),
                );
            }
        }
    }
}

#[test]
fn query_equals_a_linear_scan_over_a_bai_with_long_reads_in_high_bins() {
    check_loff(&csi_loffset::fixture().bai, "BAI", 0xC8C1_0010);
}

#[test]
fn query_equals_a_linear_scan_over_a_noodles_csi() {
    check_loff(
        &csi_loffset::fixture().noodles_csi,
        "noodles CSI",
        0xC8C1_0011,
    );
}

#[test]
fn query_equals_a_linear_scan_over_a_spec_style_csi() {
    check_loff(&csi_loffset::fixture().spec_csi, "spec CSI", 0xC8C1_0012);
}

/// The 6 MiB file of batch A (one 3 Mbp contig, 40,000 reads of 100 bases in the first 1.5 Mbp).
struct BigTruth {
    header: sam::Header,
    all: Vec<Record>,
}

fn big_truth() -> &'static BigTruth {
    static TRUTH: OnceLock<BigTruth> = OnceLock::new();
    TRUTH.get_or_init(|| {
        let (header, all) = stock_records(&source_bytes(&super::cycle8_batch_a::big().source));
        BigTruth { header, all }
    })
}

fn big_regions(seed: u64, n: usize) -> Vec<Region> {
    let mut rng = TestRng::new(seed);
    let mut out = vec![
        "chr1".parse().unwrap(),
        region("chr1", 1, 1_500_100),
        region("chr1", 400_000, 400_000),
        region("chr1", 1_499_950, 3_000_000),
    ];
    for _ in 0..n {
        let start = 1 + rng.gen_range(1_550_000);
        let scale = [2_000, 60_000, 400_000, 2_000_000][rng.gen_range(4)];
        let len = 1 + rng.gen_range(scale);
        out.push(region("chr1", start, (start + len).min(3_000_000)));
    }
    out
}

#[test]
fn query_over_many_tasks_equals_a_linear_scan_over_a_bai_and_a_csi() {
    let big = super::cycle8_batch_a::big();
    let t = big_truth();
    for (label, index) in [("BAI", &big.bai), ("noodles CSI", &big.csi)] {
        for threads in [1, 4, 12] {
            let fast = build(&big.source, Some(index), threads, PlanConfig::default());
            let (tasks, _) = fast.plan_query(&"chr1".parse().unwrap()).unwrap();
            assert!(tasks.len() >= 4, "{} tasks", tasks.len());
            for r in big_regions(0xC8C1_0300, 14) {
                assert_same(
                    &format!("{label}, {threads} threads, {r}"),
                    &query_records(&fast, &r).unwrap(),
                    &oracle(&t.header, &t.all, &r),
                );
            }
        }
    }
}

#[test]
fn query_never_repeats_or_drops_a_record_at_the_seams_of_many_tasks() {
    let big = super::cycle8_batch_a::big();
    let t = big_truth();
    let fast = build(&big.source, Some(&big.bai), 4, PlanConfig::default());
    // Whole file as 24 KiB pieces of tasks: many seams, every one inside the busy part.
    let r = region("chr1", 1, 1_500_100);
    let want = oracle(&t.header, &t.all, &r);
    let mut it = fast.query(&r).unwrap().raw_records();
    it.set_piece_bytes(24 * 1024);
    let mut got = Vec::new();
    for rec in it.by_ref() {
        got.push(rec.unwrap().to_bam_record().unwrap());
    }
    assert_same("pieces of tasks", &got, &want);
    assert_eq!(got.len(), want.len());
}

#[test]
fn query_pieces_of_a_big_task_keep_every_record_once_and_bound_the_buffers() {
    let big = super::cycle8_batch_a::big();
    let t = big_truth();
    let fast = build(&big.source, Some(&big.bai), 4, PlanConfig::default());
    let r = region("chr1", 1, 1_500_100);
    let want = oracle(&t.header, &t.all, &r);

    let mut whole = fast.query(&r).unwrap().raw_records();
    let n_whole = whole.by_ref().inspect(|rec| assert!(rec.is_ok())).count();
    let whole_slab = whole.max_slab_len();
    assert_eq!(n_whole, want.len());

    let mut cut = fast.query(&r).unwrap().raw_records();
    cut.set_piece_bytes(32 * 1024);
    let n_cut = cut.by_ref().inspect(|rec| assert!(rec.is_ok())).count();
    assert_eq!(n_cut, want.len());
    assert!(
        cut.max_slab_len() * 4 < whole_slab,
        "pieces must make the buffers smaller: {} vs {whole_slab}",
        cut.max_slab_len()
    );
}

// ---------------------------------------------------------------------------------------------
// Several queries, pools and threads
// ---------------------------------------------------------------------------------------------

#[test]
fn queries_interleaved_on_one_reader_do_not_disturb_each_other() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    let ra = region("chr1", 40_000, 260_000);
    let rb = region("chr1", 100_000, 380_000);
    let (wa, wb) = (
        oracle(&s.header, &s.all, &ra),
        oracle(&s.header, &s.all, &rb),
    );
    let (mut a, mut b) = (
        fast.query(&ra).unwrap().records(),
        fast.query(&rb).unwrap().records(),
    );
    let (mut ga, mut gb) = (Vec::new(), Vec::new());
    loop {
        let (x, y) = (a.next(), b.next());
        if x.is_none() && y.is_none() {
            break;
        }
        ga.extend(x.map(Result::unwrap));
        gb.extend(y.map(Result::unwrap));
    }
    assert_same("a", &ga, &wa);
    assert_same("b", &gb, &wb);
}

#[test]
fn queries_from_several_threads_share_one_reader() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    std::thread::scope(|scope| {
        for seed in 0..6u64 {
            let fast = &fast;
            scope.spawn(move || {
                let mut rng = TestRng::new(0xC8C1_0100 + seed);
                for _ in 0..20 {
                    let start = 1 + rng.gen_range(CHR1_LEN);
                    let r = region(
                        "chr1",
                        start,
                        (start + 1 + rng.gen_range(150_000)).min(CHR1_LEN),
                    );
                    assert_same(
                        &format!("{r}"),
                        &query_records(fast, &r).unwrap(),
                        &oracle(&s.header, &s.all, &r),
                    );
                }
            });
        }
    });
}

#[test]
fn query_works_on_the_global_pool_and_on_a_shared_pool() {
    let s = small();
    let r = region("chr1", 40_000, 260_000);
    let want = oracle(&s.header, &s.all, &r);

    let global = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .build()
        .unwrap();
    assert_same("global", &query_records(&global, &r).unwrap(), &want);

    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(3)
            .build()
            .unwrap(),
    );
    let readers: Vec<ParallelReader> = (0..2)
        .map(|_| {
            ParallelReaderBuilder::from_source(Arc::clone(&s.source))
                .index(Arc::clone(&s.bai))
                .thread_pool(Arc::clone(&pool))
                .build()
                .unwrap()
        })
        .collect();
    for fast in &readers {
        assert_same("shared", &query_records(fast, &r).unwrap(), &want);
    }
}

#[test]
fn query_inside_a_worker_of_its_own_pool_does_not_deadlock() {
    let s = small();
    let r = region("chr1", 40_000, 260_000);
    let want = oracle(&s.header, &s.all, &r);
    for threads in [1, 2, 4] {
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap(),
        );
        let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
            .index(Arc::clone(&s.bai))
            .thread_pool(Arc::clone(&pool))
            .build()
            .unwrap();
        let got = pool.install(|| query_records(&fast, &r).unwrap());
        assert_same(&format!("{threads} threads"), &got, &want);
    }
}

#[test]
fn query_inside_a_worker_of_another_pool_works() {
    let s = small();
    let r = region("chr1", 40_000, 260_000);
    let own = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .threads(3)
        .build()
        .unwrap();
    let other = rayon::ThreadPoolBuilder::new()
        .num_threads(2)
        .build()
        .unwrap();
    let got = other.install(|| query_records(&own, &r).unwrap());
    assert_same("other pool", &got, &oracle(&s.header, &s.all, &r));
}

// ---------------------------------------------------------------------------------------------
// Which thread reads
// ---------------------------------------------------------------------------------------------

/// A source that remembers the threads that read from it.
struct ThreadLog {
    bytes: Vec<u8>,
    armed: AtomicBool,
    threads: Mutex<HashSet<ThreadId>>,
}

impl ReadAt for ThreadLog {
    fn len(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        if self.armed.load(Ordering::SeqCst) {
            self.threads
                .lock()
                .unwrap()
                .insert(std::thread::current().id());
        }
        self.bytes.read_at(offset, buf)
    }
}

fn logged_reader(threads: usize) -> (ParallelReader, Arc<ThreadLog>) {
    let s = small();
    let log = Arc::new(ThreadLog {
        bytes: s.bytes.clone(),
        armed: AtomicBool::new(false),
        threads: Mutex::new(HashSet::new()),
    });
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&log) as Arc<dyn ReadAt>)
        .index(Arc::clone(&s.bai))
        .threads(threads)
        .build()
        .unwrap();
    log.armed.store(true, Ordering::SeqCst);
    (fast, log)
}

#[test]
fn a_query_of_one_small_task_reads_on_the_calling_thread() {
    let (fast, log) = logged_reader(4);
    let r = region("chr1", 100, 1_000);
    assert_eq!(
        fast.plan_regions(std::slice::from_ref(&r)).unwrap().len(),
        1
    );
    let got = query_records(&fast, &r).unwrap();
    assert!(!got.is_empty());
    assert_eq!(
        *log.threads.lock().unwrap(),
        HashSet::from([std::thread::current().id()])
    );
}

#[test]
fn a_query_of_one_small_task_decodes_on_the_calling_thread_for_par_records() {
    use rayon::prelude::*;
    let (fast, log) = logged_reader(4);
    let r = region("chr1", 100, 1_000);
    let here = std::thread::current().id();
    let ids: Vec<ThreadId> = fast
        .query(&r)
        .unwrap()
        .par_records()
        .map(|rec| rec.map(|_| std::thread::current().id()))
        .collect::<io::Result<_>>()
        .unwrap();
    assert!(!ids.is_empty());
    assert!(ids.iter().all(|id| *id == here));
    assert_eq!(*log.threads.lock().unwrap(), HashSet::from([here]));
}

#[test]
fn a_query_of_many_tasks_reads_on_the_pool() {
    let (fast, log) = logged_reader(4);
    let r: Region = "chr1".parse().unwrap();
    let _ = query_records(&fast, &r).unwrap();
    let threads = log.threads.lock().unwrap();
    assert!(
        !threads.contains(&std::thread::current().id()),
        "{threads:?}"
    );
    assert!(!threads.is_empty());
}

// ---------------------------------------------------------------------------------------------
// Early drop, cancel, damage
// ---------------------------------------------------------------------------------------------

#[test]
fn dropping_a_query_early_leaves_the_reader_usable() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    for take in [0usize, 1, 7] {
        let first: Vec<Record> = fast
            .query(&r)
            .unwrap()
            .records()
            .take(take)
            .collect::<io::Result<_>>()
            .unwrap();
        assert_same("prefix", &first, &want[..take]);
    }
    assert_same("after", &query_records(&fast, &r).unwrap(), &want);
}

fn cancellable(s: &Small, token: &CancelToken, threads: usize) -> ParallelReader {
    ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .threads(threads)
        .cancel_token(token.clone())
        .build()
        .unwrap()
}

#[test]
fn query_cancelled_before_reading_gives_interrupted_once() {
    let s = small();
    let token = CancelToken::new();
    let fast = cancellable(s, &token, 4);
    let mut it = fast.query(&"chr1".parse().unwrap()).unwrap().records();
    token.cancel();
    assert_eq!(
        it.next().unwrap().unwrap_err().kind(),
        io::ErrorKind::Interrupted
    );
    assert!(it.next().is_none());
    assert!(it.next().is_none());
}

#[test]
fn query_cancelled_while_reading_gives_a_prefix_then_interrupted() {
    let s = small();
    let token = CancelToken::new();
    let fast = cancellable(s, &token, 4);
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    let mut it = fast.query(&r).unwrap().records();
    let mut got = Vec::new();
    for _ in 0..5 {
        got.push(it.next().unwrap().unwrap());
    }
    token.cancel();
    let err = it.next().unwrap().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::Interrupted);
    assert!(it.next().is_none());
    assert_same("prefix", &got, &want[..5]);
}

#[test]
fn query_after_cancel_and_reset_reads_everything() {
    let s = small();
    let token = CancelToken::new();
    let fast = cancellable(s, &token, 4);
    let r: Region = "chr1".parse().unwrap();
    let mut it = fast.query(&r).unwrap().records();
    token.cancel();
    assert!(it.next().unwrap().is_err());
    token.reset();
    assert_same(
        "again",
        &query_records(&fast, &r).unwrap(),
        &oracle(&s.header, &s.all, &r),
    );
}

#[test]
fn query_cancelled_after_the_last_record_is_a_clean_end() {
    let s = small();
    let token = CancelToken::new();
    let fast = cancellable(s, &token, 2);
    let r = region("chr1", 100, 1_000);
    let want = oracle(&s.header, &s.all, &r);
    let mut it = fast.query(&r).unwrap().records();
    let got: Vec<Record> = it
        .by_ref()
        .take(want.len())
        .collect::<io::Result<_>>()
        .unwrap();
    token.cancel();
    assert!(it.next().is_none());
    assert_same("all", &got, &want);
}

/// The compressed `(start, length)` of every BGZF block of `bytes`.
pub(super) fn bgzf_blocks(bytes: &[u8]) -> Vec<(usize, usize)> {
    let mut out = Vec::new();
    let mut at = 0;
    while at + 18 <= bytes.len() {
        let bsize = usize::from(u16::from_le_bytes([bytes[at + 16], bytes[at + 17]])) + 1;
        out.push((at, bsize));
        at += bsize;
    }
    assert_eq!(at, bytes.len());
    out
}

/// The records of `all` (read from `bytes`, which is intact) that end before the block starting
/// at `block_start`.
pub(super) fn records_before_block(bytes: &[u8], block_start: usize) -> usize {
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(bytes));
    reader.read_header().unwrap();
    let mut rec = Record::default();
    let mut n = 0;
    while reader.read_record(&mut rec).unwrap() != 0 {
        if u64::from(reader.get_ref().virtual_position()) > (block_start as u64) << 16 {
            break;
        }
        n += 1;
    }
    n
}

/// A copy of the small file with the CRC32 of the middle block damaged, and the number of records
/// that end before that block.
fn small_with_bad_crc() -> (ParallelReader, usize) {
    let s = small();
    let blocks = bgzf_blocks(&s.bytes);
    assert!(blocks.len() > 6);
    let (start, len) = blocks[blocks.len() / 2];
    let mut bad = s.bytes.clone();
    bad[start + len - 8] ^= 0xFF;
    let n_before = records_before_block(&s.bytes, start);
    assert!(n_before > 0 && n_before < s.all.len());
    let source: Arc<dyn ReadAt> = Arc::new(bad);
    (
        build(&source, Some(&s.bai), 4, PlanConfig::default()),
        n_before,
    )
}

/// The items up to the first error, the error, and whether the iterator then ends for good.
fn until_error(mut it: impl Iterator<Item = io::Result<Record>>) -> (Vec<Record>, io::Error, bool) {
    let mut got = Vec::new();
    let err = loop {
        match it.next().expect("the error comes before the end") {
            Ok(rec) => got.push(rec),
            Err(e) => break e,
        }
    };
    let ended = it.next().is_none() && it.next().is_none();
    (got, err, ended)
}

#[test]
fn records_with_a_bad_crc_gives_the_exact_prefix_then_one_error_then_the_end() {
    let s = small();
    let (fast, n_before) = small_with_bad_crc();
    let (got, err, ended) = until_error(fast.records());
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert_same("prefix", &got, &s.all[..n_before]);
    assert!(ended);
}

#[test]
fn query_with_a_bad_crc_gives_the_exact_prefix_then_one_error_then_the_end() {
    let s = small();
    let (fast, _) = small_with_bad_crc();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    let (got, err, ended) = until_error(fast.query(&r).unwrap().records());
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert!(!got.is_empty() && got.len() < want.len());
    assert_same("prefix", &got, &want[..got.len()]);
    assert!(ended);
}

#[test]
fn a_truncated_file_gives_the_exact_prefix_then_one_error_then_the_end() {
    let s = small();
    let blocks = bgzf_blocks(&s.bytes);
    let (start, len) = blocks[blocks.len() / 2];
    let n_before = records_before_block(&s.bytes, start);
    // Cut in the middle of that block.
    let source: Arc<dyn ReadAt> = Arc::new(s.bytes[..start + len / 2].to_vec());
    let fast = build(&source, None, 4, PlanConfig::default());

    let (got, err, ended) = until_error(fast.records());
    assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
    assert_same("prefix", &got, &s.all[..n_before]);
    assert!(ended);
}

// ---------------------------------------------------------------------------------------------
// records() and query_unmapped() of the reader
// ---------------------------------------------------------------------------------------------

#[test]
fn records_equals_the_records_of_stock_in_file_order() {
    let s = small();
    for threads in [1, 2, 4, 12] {
        for index in [Some(&s.bai), None] {
            let fast = build(&s.source, index, threads, PlanConfig::default());
            let got: Vec<Record> = fast.records().collect::<io::Result<_>>().unwrap();
            assert_same(&format!("{threads} threads"), &got, &s.all);
        }
    }
}

#[test]
fn records_of_the_loffset_file_equals_stock() {
    let fixture = csi_loffset::fixture();
    let fast = build(
        &fixture.source,
        Some(&fixture.noodles_csi),
        4,
        PlanConfig::default(),
    );
    let got: Vec<Record> = fast.records().collect::<io::Result<_>>().unwrap();
    assert_same("records", &got, &loff().all);
}

#[test]
fn records_of_a_header_only_file_is_empty() {
    let bytes = write_bam(&small_header(), &[]);
    let source: Arc<dyn ReadAt> = Arc::new(bytes);
    let fast = build(&source, None, 2, PlanConfig::default());
    assert_eq!(fast.records().count(), 0);
}

#[test]
fn query_of_a_header_only_file_with_an_index_is_empty() {
    let bytes = write_bam(&small_header(), &[]);
    let index = build_bai_index(Cursor::new(&bytes)).unwrap();
    let source: Arc<dyn ReadAt> = Arc::new(bytes);
    let index = Arc::new(BamIndex::Bai(index));
    let fast = build(&source, Some(&index), 2, PlanConfig::default());
    for r in ["chr1", "chr1:1-100", "chr3:5-9"] {
        assert!(
            query_records(&fast, &r.parse().unwrap())
                .unwrap()
                .is_empty(),
            "{r}"
        );
    }
    assert_eq!(fast.query_unmapped().unwrap().count(), 0);
}

#[test]
fn records_reports_a_setup_error_as_the_first_item() {
    let s = small();
    // A source that fails after the header was read, over a file big enough to be planned by
    // reading it (an unindexed plan of more than one chunk).
    let fixture = csi_loffset::fixture();
    let log = Arc::new(FailAfterOpen {
        bytes: source_bytes(&fixture.source),
        fail: AtomicBool::new(false),
    });
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&log) as Arc<dyn ReadAt>)
        .allow_unindexed(true)
        .threads(2)
        .build()
        .unwrap();
    log.fail.store(true, Ordering::SeqCst);
    let mut it = fast.records();
    let err = it.next().expect("a first item").unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::PermissionDenied);
    assert!(it.next().is_none());
    let _ = s;
}

pub(super) struct FailAfterOpen {
    pub(super) bytes: Vec<u8>,
    pub(super) fail: AtomicBool,
}

impl ReadAt for FailAfterOpen {
    fn len(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        if self.fail.load(Ordering::SeqCst) {
            return Err(io::Error::new(
                io::ErrorKind::PermissionDenied,
                "source failed",
            ));
        }
        self.bytes.read_at(offset, buf)
    }
}

fn unmapped_by_stock<I: csi::BinningIndex>(
    bytes: &[u8],
    header: &sam::Header,
    index: &I,
) -> Vec<Record> {
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(bytes));
    let h = reader.read_header().unwrap();
    assert_eq!(&h, header);
    reader
        .query_unmapped(index)
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap()
}

#[test]
fn query_unmapped_equals_the_stock_query_unmapped() {
    let s = small();
    let stock = unmapped_by_stock(&s.bytes, &s.header, &s.stock_bai);
    // The 20 unplaced reads and the two placed ones in the last window.
    assert_eq!(stock.len(), 22);
    for index in [&s.bai, &s.csi] {
        for threads in [1, 4] {
            let fast = build(&s.source, Some(index), threads, PlanConfig::default());
            let got: Vec<Record> = fast
                .query_unmapped()
                .unwrap()
                .collect::<io::Result<_>>()
                .unwrap();
            assert_same(&format!("{threads} threads"), &got, &stock);
        }
    }
}

#[test]
fn query_unmapped_includes_placed_unmapped_reads_and_par_unmapped_does_not() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 2, PlanConfig::default());
    let got = names(
        &fast
            .query_unmapped()
            .unwrap()
            .collect::<io::Result<Vec<_>>>()
            .unwrap(),
    );
    assert!(
        got.iter().any(|n| n == "pt0") && got.iter().any(|n| n == "pt1"),
        "{got:?}"
    );
    assert_eq!(got.iter().filter(|n| n.starts_with('u')).count(), 20);

    let par = fast
        .par_unmapped(|_, stream| {
            let mut found = Vec::new();
            stream.for_each_record(|rec| {
                found.push(rec.name().map(|n| n.to_string()).unwrap_or_default());
                Ok(())
            })?;
            Ok(found)
        })
        .unwrap();
    let par: Vec<String> = par.into_iter().flatten().collect();
    assert_eq!(par.len(), 20);
    assert!(par.iter().all(|n| n.starts_with('u')));
}

#[test]
fn query_unmapped_is_limited_by_the_filter() {
    let s = small();
    let none = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .filter(RecordFilter::all().exclude_flags(Flags::UNMAPPED))
        .build()
        .unwrap();
    assert_eq!(none.query_unmapped().unwrap().count(), 0);

    // Only the unmapped reads placed on chr3 (reference sequence 2).
    let mut filter = RecordFilter::all();
    filter.ref_id = Some(2);
    let on_chr3 = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .filter(filter)
        .build()
        .unwrap();
    let want: Vec<Record> = unmapped_by_stock(&s.bytes, &s.header, &s.stock_bai)
        .into_iter()
        .filter(|r| r.reference_sequence_id().transpose().unwrap() == Some(2))
        .collect();
    assert_eq!(names(&want), ["pt0", "pt1"]);
    let got: Vec<Record> = on_chr3
        .query_unmapped()
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_same("ref_id filter", &got, &want);
}

#[test]
fn query_unmapped_without_an_index_is_not_found() {
    let s = small();
    let fast = build(&s.source, None, 2, PlanConfig::default());
    assert_eq!(
        fast.query_unmapped().map(|_| ()).unwrap_err().kind(),
        io::ErrorKind::NotFound
    );
}

// ---------------------------------------------------------------------------------------------
// Region jobs that hand their records over in parts
// ---------------------------------------------------------------------------------------------

use crate::reader::{ParallelBamRecords, ParallelRawRecords, PullJob};
use std::sync::{Condvar, atomic::AtomicUsize};

/// The raw records of a query whose jobs send a part after `first` record bytes.
fn parted<'a>(fast: &'a ParallelReader, r: &Region, first: usize) -> ParallelRawRecords<'a> {
    let mut it = fast.query(r).unwrap().raw_records();
    it.set_first_part_bytes(first);
    it
}

fn parted_records<'a>(
    fast: &'a ParallelReader,
    r: &Region,
    first: usize,
) -> ParallelBamRecords<'a> {
    ParallelBamRecords::new(parted(fast, r, first))
}

fn with_filter(
    source: &Arc<dyn ReadAt>,
    index: &Arc<BamIndex>,
    threads: usize,
    filter: RecordFilter,
) -> ParallelReader {
    ParallelReaderBuilder::from_source(Arc::clone(source))
        .index(Arc::clone(index))
        .threads(threads)
        .filter(filter)
        .build()
        .unwrap()
}

fn mapq_at_least_40(rec: &Record) -> bool {
    rec.mapping_quality().is_some_and(|q| u8::from(q) >= 40)
}

#[test]
fn a_multi_part_job_gives_exactly_the_records_of_a_linear_scan() {
    let s = small();
    let whole: Region = "chr1".parse().unwrap();
    for threads in [1, 2, 12] {
        for min_mapq in [None, Some(40)] {
            let filter =
                min_mapq.map_or_else(RecordFilter::all, |q| RecordFilter::all().min_mapq(q));
            let fast = with_filter(&s.source, &s.bai, threads, filter);
            for first in [1, 1_000, 16 * 1024] {
                for r in small_regions() {
                    let want: Vec<Record> = oracle(&s.header, &s.all, &r)
                        .into_iter()
                        .filter(|rec| min_mapq.is_none() || mapq_at_least_40(rec))
                        .collect();
                    let it = parted_records(&fast, &r, first);
                    let got: Vec<Record> = it.collect::<io::Result<_>>().unwrap();
                    assert_same(
                        &format!("{threads} threads, mapq {min_mapq:?}, first part {first}, {r}"),
                        &got,
                        &want,
                    );
                }
                // The whole contig is a job of 276 KiB or three of about 150 KiB: parts really
                // are sent.
                let mut it = parted_records(&fast, &whole, first);
                let n = it.by_ref().count();
                assert!(n > 0);
                if first <= 1_000 {
                    assert!(
                        it.parts_sent() > 0,
                        "{threads} threads, first part {first}: no part was sent"
                    );
                }
            }
        }
    }
}

#[test]
fn many_multi_part_jobs_give_exactly_the_records_of_a_linear_scan() {
    let big = super::cycle8_batch_a::big();
    let t = big_truth();
    for threads in [1, 2, 12] {
        let fast = build(&big.source, Some(&big.bai), threads, PlanConfig::default());
        for (n, r) in big_regions(0xC8C1_0700, 8).into_iter().enumerate() {
            let first = [512, 4 * 1024, 64 * 1024][n % 3];
            let want = oracle(&t.header, &t.all, &r);
            let mut it = parted(&fast, &r, first);
            let got: Vec<Record> = it
                .by_ref()
                .map(|rec| rec.unwrap().to_bam_record().unwrap())
                .collect();
            assert_same(
                &format!("{threads} threads, first part {first}, {r}"),
                &got,
                &want,
            );
            if n == 0 {
                // "chr1": a long job whose consumer is faster than the producer.
                assert!(it.parts_sent() > 4, "{} parts", it.parts_sent());
            }
        }
    }
}

/// The record bytes of the first job of the query of `r` (all its records, as one slab holds
/// them) and the length of its longest record.
fn job_record_bytes(fast: &ParallelReader, r: &Region) -> (usize, usize) {
    let (tasks, unbounded) = fast.plan_query(r).unwrap();
    let task = tasks
        .into_iter()
        .find(|t| !t.targets.is_empty() && !t.bgzf_chunks.is_empty())
        .unwrap();
    let factory = fast.pull_factory(unbounded, CancelToken::new());
    let mut stream = factory.stream().unwrap();
    let (mut total, mut longest) = (0, 0);
    crate::reader::scan_job(&mut stream, &PullJob::Region(task), unbounded, |raw| {
        total += raw.len();
        longest = longest.max(raw.len());
        Ok(true)
    })
    .unwrap();
    (total, longest)
}

use crate::reader::MAX_PART_BYTES;

/// The fewest parts a job of `bytes` record bytes (longest record `longest`) sends when its
/// first part limit is `first` and the limits double up to `MAX_PART_BYTES`: the least `k` with
/// `bytes` below the most that `k` parts and the rest after them can hold.
fn fewest_parts_covering(bytes: usize, longest: usize, first: usize) -> usize {
    let mut limit = first;
    let mut most_in_parts = 0;
    for k in 0.. {
        // The rest after `k` parts is below the next limit.
        if bytes < most_in_parts + limit {
            return k;
        }
        // Part `k + 1` is below its limit plus the longest record.
        most_in_parts += limit + longest - 1;
        limit = (limit * 2).min(MAX_PART_BYTES);
    }
    unreachable!()
}

#[test]
fn the_parts_of_a_job_together_are_no_larger_than_its_one_buffer() {
    let big = super::cycle8_batch_a::big();
    let fast = build(&big.source, Some(&big.bai), 4, PlanConfig::default());
    let r = region("chr1", 1, 1_500_100);
    let drain = |first: usize| {
        let mut it = parted(&fast, &r, first);
        let n = it.by_ref().inspect(|rec| assert!(rec.is_ok())).count();
        (n, it.max_slab_len(), it.parts_sent(), it.free_buffers())
    };
    let (n_one, slab_one, parts_one, _) = drain(usize::MAX);
    let (n_parts, slab_parts, parts_parts, (free, cap)) = drain(2 * 1024);
    assert_eq!(parts_one, 0);
    // Only the job the consumer is serving sends parts, and job 0 is that one from the start, so
    // its parts do not depend on timing (later jobs add parts when they happen to still run
    // when the consumer reaches them). Job 0 sends a part whenever its slab reaches the current
    // limit (2 KiB, then 4, 8, ... up to `MAX_PART_BYTES`), checked after each record. So part
    // `i` holds at least `limit_i` and less than `limit_i + longest record` bytes, and what
    // is left at the end is below the next limit. Job 0 sends at least the fewest parts `k`
    // for which these bounds can still cover its `job0_bytes`.
    let job0_bytes = job_record_bytes(&fast, &r);
    let job0_parts = fewest_parts_covering(job0_bytes.0, job0_bytes.1, 2 * 1024);
    assert!(job0_parts > 0);
    assert!(
        parts_parts >= job0_parts,
        "{parts_parts} parts, job 0 alone ({} record bytes, longest record {}) sends {job0_parts}",
        job0_bytes.0,
        job0_bytes.1
    );
    assert_eq!(n_parts, n_one);
    // A job's parts sum up to what the one buffer held.
    assert_eq!(slab_parts, slab_one);
    // The free list stays within its cap.
    assert!(free <= cap, "{free} buffers kept, at most {cap}");
}

#[test]
fn file_chunks_and_inline_queries_send_one_message() {
    let s = small();
    let fast = build(&s.source, Some(&s.bai), 4, PlanConfig::default());
    // A file chunk.
    let mut whole_file = fast.raw_records().unwrap();
    whole_file.set_first_part_bytes(1);
    assert_eq!(whole_file.by_ref().count(), s.all.len());
    assert_eq!(whole_file.parts_sent(), 0);
    // One small task, read on the calling thread.
    let r = region("chr1", 100, 1_000);
    let mut inline = parted(&fast, &r, 1);
    let n = inline.by_ref().count();
    assert_eq!(n, oracle(&s.header, &s.all, &r).len());
    assert!(n > 0);
    assert_eq!(inline.parts_sent(), 0);
}

fn small_with_bad_crc_on(threads: usize) -> (ParallelReader, usize) {
    let s = small();
    let blocks = bgzf_blocks(&s.bytes);
    let (start, len) = blocks[blocks.len() / 2];
    let mut bad = s.bytes.clone();
    bad[start + len - 8] ^= 0xFF;
    let n_before = records_before_block(&s.bytes, start);
    let source: Arc<dyn ReadAt> = Arc::new(bad);
    (
        build(&source, Some(&s.bai), threads, PlanConfig::default()),
        n_before,
    )
}

#[test]
fn a_bad_crc_late_in_a_multi_part_job_gives_the_exact_prefix_then_one_error_then_the_end() {
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    for threads in [1, 4] {
        let (fast, _) = small_with_bad_crc_on(threads);
        let mut it = parted_records(&fast, &r, 1_000);
        let (got, err, ended) = until_error(it.by_ref());
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{threads} threads");
        assert!(!got.is_empty() && got.len() < want.len());
        assert_same(&format!("{threads} threads"), &got, &want[..got.len()]);
        assert!(ended);
        assert!(it.parts_sent() > 0, "{threads} threads: no part was sent");
    }
}

#[test]
fn a_cancel_between_two_parts_gives_the_prefix_then_interrupted_once_then_the_end() {
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    for threads in [1, 4] {
        for take in [1, 7] {
            let token = CancelToken::new();
            let fast = cancellable(s, &token, threads);
            let mut it = parted_records(&fast, &r, 1_000);
            let mut got = Vec::new();
            for _ in 0..take {
                got.push(it.next().unwrap().unwrap());
            }
            assert!(it.parts_sent() > 0, "{threads} threads: no part was sent");
            token.cancel();
            let err = it.next().unwrap().unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::Interrupted);
            assert!(it.next().is_none());
            assert!(it.next().is_none());
            assert_same(
                &format!("{threads} threads, take {take}"),
                &got,
                &want[..take],
            );
        }
    }
}

/// A source with short reads that runs `hook(call_number)` before each read.
struct HookedSource<F> {
    bytes: Vec<u8>,
    calls: AtomicUsize,
    armed: AtomicBool,
    hook: F,
}

impl<F: Fn(usize) + Send + Sync> HookedSource<F> {
    const MAX_READ: usize = 256;

    fn new(bytes: Vec<u8>, hook: F) -> Arc<Self> {
        Arc::new(Self {
            bytes,
            calls: AtomicUsize::new(0),
            armed: AtomicBool::new(false),
            hook,
        })
    }

    fn calls(&self) -> usize {
        self.calls.load(Ordering::SeqCst)
    }
}

impl<F: Fn(usize) + Send + Sync> ReadAt for HookedSource<F> {
    fn len(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        if self.armed.load(Ordering::SeqCst) {
            (self.hook)(self.calls.fetch_add(1, Ordering::SeqCst));
        }
        let n = buf.len().min(Self::MAX_READ);
        self.bytes.read_at(offset, &mut buf[..n])
    }
}

/// The number of read calls of a full query of chr1 on one thread, and its record count.
fn full_run_calls() -> usize {
    let s = small();
    let source = HookedSource::new(s.bytes.clone(), |_| {});
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&source) as Arc<dyn ReadAt>)
        .index(Arc::clone(&s.bai))
        .threads(1)
        .build()
        .unwrap();
    source.armed.store(true, Ordering::SeqCst);
    let n = fast
        .query(&"chr1".parse().unwrap())
        .unwrap()
        .records()
        .count();
    assert!(n > 100);
    source.calls()
}

/// A hook for [`HookedSource`] that runs `action` once, at the first read after the jobs of the
/// query have sent a part (the counter is set when the iterator exists).
fn after_the_first_part(
    counter: &Arc<std::sync::OnceLock<Arc<AtomicUsize>>>,
    action: impl Fn() + Send + Sync + 'static,
) -> impl Fn(usize) + Send + Sync + 'static {
    let counter = Arc::clone(counter);
    let fired = AtomicBool::new(false);
    move |_| {
        let sent = counter.get().is_some_and(|c| c.load(Ordering::SeqCst) > 0);
        if sent && !fired.swap(true, Ordering::SeqCst) {
            action();
        }
    }
}

/// Holds a read of a job until the test lets it go.
struct Latch {
    reached: AtomicBool,
    open: Mutex<bool>,
    cv: Condvar,
}

impl Latch {
    fn new() -> Arc<Self> {
        Arc::new(Self {
            reached: AtomicBool::new(false),
            open: Mutex::new(false),
            cv: Condvar::new(),
        })
    }

    /// Called by the held read: waits until [`Self::let_go`] (at most 30 s).
    fn hold(&self) {
        self.reached.store(true, Ordering::SeqCst);
        let mut open = self.open.lock().unwrap();
        let deadline = std::time::Duration::from_secs(30);
        while !*open {
            let (guard, timeout) = self.cv.wait_timeout(open, deadline).unwrap();
            open = guard;
            if timeout.timed_out() {
                break;
            }
        }
    }

    /// Waits until a read is held (at most 20 s).
    fn wait_until_held(&self) {
        let t0 = std::time::Instant::now();
        while !self.reached.load(Ordering::SeqCst) {
            assert!(t0.elapsed().as_secs() < 20, "no read was held");
            std::thread::yield_now();
        }
    }

    fn let_go(&self) {
        *self.open.lock().unwrap() = true;
        self.cv.notify_all();
    }
}

#[test]
fn a_cancel_inside_a_job_after_its_first_part_gives_the_prefix_then_interrupted_once() {
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    for threads in [1, 3] {
        let token = CancelToken::new();
        let latch = Latch::new();
        let counter = Arc::new(std::sync::OnceLock::new());
        let l2 = Arc::clone(&latch);
        let source = HookedSource::new(
            s.bytes.clone(),
            after_the_first_part(&counter, move || l2.hold()),
        );
        let fast = ParallelReaderBuilder::from_source(Arc::clone(&source) as Arc<dyn ReadAt>)
            .index(Arc::clone(&s.bai))
            .threads(threads)
            .cancel_token(token.clone())
            // One job that reads on after its first part (a default plan would cut it in three).
            .plan_config(PlanConfig::default().with_target_chunk_bytes(1 << 20))
            .build()
            .unwrap();
        let mut it = parted_records(&fast, &r, 1_000);
        counter.set(it.parts_counter()).unwrap();
        source.armed.store(true, Ordering::SeqCst);
        // The job has sent its first part and is held in the source, with most of the file still
        // to read: it can neither finish nor see the cancellation before the test goes on.
        let mut got = vec![it.next().unwrap().unwrap()];
        latch.wait_until_held();
        token.cancel();
        latch.let_go();
        let (rest, err, ended) = until_error(it.by_ref());
        got.extend(rest);
        assert_eq!(err.kind(), io::ErrorKind::Interrupted, "{threads} threads");
        assert!(ended);
        assert!(it.parts_sent() > 0);
        assert!(got.len() < want.len());
        assert_same(&format!("{threads} threads"), &got, &want[..got.len()]);
    }
}

#[test]
fn a_panic_in_a_job_after_its_first_part_reaches_the_caller_and_the_reader_stays_usable() {
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    // (threads, consume inside a worker of the pool)
    for (threads, on_pool) in [(1, false), (1, true), (3, false), (3, true)] {
        // A pool without a panic handler: a panic that escaped a job would abort the process.
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(threads)
                .build()
                .unwrap(),
        );
        let counter = Arc::new(std::sync::OnceLock::new());
        let source = HookedSource::new(
            s.bytes.clone(),
            after_the_first_part(&counter, || panic!("injected ReadAt panic")),
        );
        let fast = ParallelReaderBuilder::from_source(Arc::clone(&source) as Arc<dyn ReadAt>)
            .index(Arc::clone(&s.bai))
            .thread_pool(Arc::clone(&pool))
            // One job that reads on after its first part (a default plan would cut it in three).
            .plan_config(PlanConfig::default().with_target_chunk_bytes(1 << 20))
            .build()
            .unwrap();
        let drive = || {
            let mut it = parted_records(&fast, &r, 1_000);
            counter.set(it.parts_counter()).unwrap();
            source.armed.store(true, Ordering::SeqCst);
            let mut got = Vec::new();
            let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                for rec in it.by_ref() {
                    got.push(rec.unwrap());
                }
            }));
            let payload = outcome.expect_err("the job's panic must reach the caller");
            assert_eq!(
                payload.downcast_ref::<&str>().copied(),
                Some("injected ReadAt panic")
            );
            assert!(it.parts_sent() > 0);
            // The records before the panic are an exact prefix, the iterator is finished.
            assert!(got.len() < want.len());
            assert_same("prefix", &got, &want[..got.len()]);
            assert!(it.next().is_none());
            assert!(it.next().is_none());
            drop(it);
            // The reader and its pool work again.
            source.armed.store(false, Ordering::SeqCst);
            assert_same("after", &query_records(&fast, &r).unwrap(), &want);
        };
        let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            if on_pool {
                pool.install(drive);
            } else {
                drive();
            }
        }));
        if let Err(e) = result {
            eprintln!("case: {threads} threads, on pool {on_pool}");
            std::panic::resume_unwind(e);
        }
    }
}

#[test]
fn dropping_between_two_parts_stops_the_job_and_leaves_the_reader_usable() {
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    let latch = Latch::new();
    let counter = Arc::new(std::sync::OnceLock::new());
    let l2 = Arc::clone(&latch);
    let source = HookedSource::new(
        s.bytes.clone(),
        after_the_first_part(&counter, move || l2.hold()),
    );
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&source) as Arc<dyn ReadAt>)
        .index(Arc::clone(&s.bai))
        .threads(1)
        .build()
        .unwrap();
    let mut it = parted_records(&fast, &r, 1_000);
    counter.set(it.parts_counter()).unwrap();
    source.armed.store(true, Ordering::SeqCst);
    let first = [it.next().unwrap().unwrap(), it.next().unwrap().unwrap()];
    assert_same("first", &first, &want[..2]);
    // The job has sent its first part and is held in the source: it sends nothing meanwhile.
    latch.wait_until_held();
    let sent_at_drop = it.parts_sent();
    assert!(sent_at_drop > 0);
    drop(it);
    latch.let_go();
    // Once released, the job notices that nobody wants its records. It may build the part it was
    // working on (and fail to send it), but not the further parts of the whole region.
    let settled = loop {
        let before = source.calls();
        std::thread::sleep(std::time::Duration::from_millis(100));
        if source.calls() == before {
            break before;
        }
    };
    let sent_after = counter.get().unwrap().load(Ordering::SeqCst);
    assert!(
        sent_after <= sent_at_drop + 1,
        "{sent_after} parts after {sent_at_drop} at the drop ({settled} reads)"
    );
    // The reader is usable.
    source.armed.store(false, Ordering::SeqCst);
    assert_same("after", &query_records(&fast, &r).unwrap(), &want);
}

#[test]
fn a_multi_part_query_inside_a_worker_of_its_own_one_thread_pool_does_not_deadlock() {
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap(),
    );
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .thread_pool(Arc::clone(&pool))
        .build()
        .unwrap();
    let (got, parts) = pool.install(|| {
        let mut it = parted_records(&fast, &r, 1_000);
        let got: Vec<Record> = it.by_ref().collect::<io::Result<_>>().unwrap();
        (got, it.parts_sent())
    });
    assert_same("one-thread pool", &got, &want);
    assert!(parts > 0, "no part was sent");
}

// ---------------------------------------------------------------------------------------------
// A failed read must not leave a stale compressed window behind
// ---------------------------------------------------------------------------------------------

/// A source with short reads whose read number `fail_at` fails once.
struct FlakySource {
    bytes: Vec<u8>,
    calls: AtomicUsize,
    fail_at: AtomicUsize,
}

impl ReadAt for FlakySource {
    fn len(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        if self.calls.fetch_add(1, Ordering::SeqCst) == self.fail_at.load(Ordering::SeqCst) {
            return Err(io::Error::new(io::ErrorKind::ConnectionReset, "flaky read"));
        }
        let n = buf.len().min(256);
        self.bytes.read_at(offset, &mut buf[..n])
    }
}

#[test]
fn a_failed_read_does_not_poison_the_next_query_on_the_same_thread() {
    // A read that fails while the compressed window is being refilled (the window slides forward
    // near the end of the file) used to leave the thread-local buffers claiming a position they
    // no longer held, so the next query on that thread read garbage.
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    let total = full_run_calls();
    // One pool thread: the jobs of both queries run on the same thread, so they share its
    // thread-local stream buffers.
    for twentieth in 1..20 {
        let source = Arc::new(FlakySource {
            bytes: s.bytes.clone(),
            calls: AtomicUsize::new(0),
            fail_at: AtomicUsize::new(usize::MAX),
        });
        let fast = ParallelReaderBuilder::from_source(Arc::clone(&source) as Arc<dyn ReadAt>)
            .index(Arc::clone(&s.bai))
            .threads(1)
            .build()
            .unwrap();
        source.calls.store(0, Ordering::SeqCst);
        source
            .fail_at
            .store(total * twentieth / 20, Ordering::SeqCst);
        let (got, err, ended) = until_error(fast.query(&r).unwrap().records());
        assert_eq!(
            err.kind(),
            io::ErrorKind::ConnectionReset,
            "twentieth {twentieth}"
        );
        assert!(ended);
        assert_same(
            &format!("twentieth {twentieth}, prefix"),
            &got,
            &want[..got.len()],
        );
        // The source works again.
        assert_same(
            &format!("twentieth {twentieth}, after"),
            &query_records(&fast, &r).unwrap(),
            &want,
        );
    }
}
