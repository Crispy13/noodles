//! CSI `loffset`s. The CSI spec (and htslib) store, per bin, the offset of the first record that
//! overlaps the bin's first window. `noodles-csi` stores the smallest chunk start of the records
//! placed in the bin's own subtree, so a read that starts in an earlier leaf and lives in an
//! ancestor bin lies before the `loffset` of the leaf it reaches into. The planner must not use
//! such an offset as a lower bound (`query_index_fast`), but must keep using an offset that follows
//! the spec.
//!
//! The fixture is one in-memory BAM (one contig) built once per test process. Its first 14 leaves
//! are dense enough that `noodles-csi` keeps their bins; the rest is sparse. Expected values come
//! from a stock `noodles-bam` linear scan of the file and a naive depth count.

use super::*;
use crate::{
    ParallelReaderBuilder, PileupConfig,
    planner::{csi_offsets_cover_overlaps, query_index_fast, tile_compressed_span},
};
use csi::binning_index::{
    ReferenceSequence as _,
    index::{
        ReferenceSequence as CsiReferenceSequence,
        reference_sequence::{Bin, index::BinnedIndex},
    },
};
use noodles_bam::Index as BamIndex;
use std::{collections::BTreeMap, sync::OnceLock};

const CONTIG_LEN: usize = 2_000_000;
const LEAF: usize = 16_384;
const DENSE_LEAVES: usize = 14;
const READS_PER_DENSE_LEAF: usize = 800;
const SPARSE_READS: usize = 1_500;
const READ_LEN: usize = 100;
const LONG_HIGH_START: usize = 100_001;
const LONG_HIGH_LEN: usize = 150_000;
const LONG_MID_START: usize = 1_000_001;
const LONG_MID_LEN: usize = 100_000;

fn region(start: usize, end: usize) -> Region {
    format!("chr1:{start}-{end}").parse().unwrap()
}

fn vp(compressed: u64) -> bgzf::VirtualPosition {
    bgzf::VirtualPosition::from(compressed << 16)
}

// ---------------------------------------------------------------------------------------------
// Fixture
// ---------------------------------------------------------------------------------------------

#[derive(Clone, Debug, Eq, PartialEq)]
pub(super) struct Scanned {
    pub(super) name: String,
    pub(super) start: usize,
    pub(super) end: usize,
}

pub(super) struct Fixture {
    pub(super) records: Vec<RecordBuf>,
    pub(super) source: Arc<dyn ReadAt>,
    /// Built by `noodles-csi` (the indexer of this workspace), read back from a file.
    pub(super) noodles_csi: Arc<BamIndex>,
    pub(super) bai: Arc<BamIndex>,
    /// The noodles bins, with every `loffset` taken from the BAI linear index (spec/htslib style).
    pub(super) spec_csi: Arc<BamIndex>,
    /// Stock `noodles-bam` linear scan of the whole file, in file order.
    pub(super) scan: Vec<Scanned>,
    /// Naive per-base depth (`M`, `=`, `X` only), index `pos - 1`.
    pub(super) depth: Vec<u32>,
}

fn read_record(rng: &mut TestRng, start: usize) -> (usize, RecordBuf) {
    const BASES: [u8; 4] = *b"ACGT";
    let seq: Vec<u8> = (0..READ_LEN).map(|_| BASES[rng.gen_range(4)]).collect();
    let qual: Vec<u8> = (0..READ_LEN).map(|_| 2 + rng.gen_range(40) as u8).collect();
    let rec = RecordBuf::builder()
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(start).unwrap())
        .set_mapping_quality(MappingQuality::try_from(60).unwrap())
        .set_cigar([Op::new(Kind::Match, READ_LEN)].into_iter().collect())
        .set_sequence(Sequence::from(seq))
        .set_quality_scores(QualityScores::from(qual))
        .build();
    (start, rec)
}

fn long_record(start: usize, len: usize) -> (usize, RecordBuf) {
    let rec = RecordBuf::builder()
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(start).unwrap())
        .set_mapping_quality(MappingQuality::try_from(60).unwrap())
        .set_cigar([Op::new(Kind::Match, len)].into_iter().collect())
        .set_sequence(Sequence::from(vec![b'A'; len]))
        .set_quality_scores(QualityScores::from(vec![30u8; len]))
        .build();
    (start, rec)
}

fn placed_unmapped(start: usize) -> (usize, RecordBuf) {
    let rec = RecordBuf::builder()
        .set_flags(Flags::UNMAPPED)
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(start).unwrap())
        .build();
    (start, rec)
}

/// First base (1-based) of leaf `j`.
fn leaf_start(j: usize) -> usize {
    j * LEAF + 1
}

fn make_records() -> Vec<RecordBuf> {
    let mut rng = TestRng::new(0xC51_0FF5E7);
    let mut recs: Vec<(usize, RecordBuf)> = Vec::new();
    for j in 0..DENSE_LEAVES {
        for _ in 0..READS_PER_DENSE_LEAF {
            let start = leaf_start(j) + rng.gen_range(LEAF - READ_LEN);
            recs.push(read_record(&mut rng, start));
        }
    }
    // One read that ends 50 bases into every dense leaf but the first.
    for j in 1..DENSE_LEAVES {
        recs.push(read_record(&mut rng, leaf_start(j) - 50));
    }
    for _ in 0..SPARSE_READS {
        let start = DENSE_LEAVES * LEAF + 1 + rng.gen_range(1_900_000 - DENSE_LEAVES * LEAF);
        recs.push(read_record(&mut rng, start));
    }
    // Reads that sit in high bins: 100,001..250,000 crosses 131,072 (a level 3 bin, many leaves)
    // and 1,000,001..1,100,000 crosses 1,048,576 (a level 2 bin).
    recs.push(long_record(LONG_HIGH_START, LONG_HIGH_LEN));
    recs.push(long_record(LONG_MID_START, LONG_MID_LEN));
    // Placed unmapped reads, on leaf starts and inside leaves, dense and sparse part.
    for pos in [
        leaf_start(2),
        leaf_start(2) + 7,
        leaf_start(5) + 3_000,
        leaf_start(9),
        leaf_start(13) + 1,
        leaf_start(40),
        leaf_start(70) + 123,
        leaf_start(90),
    ] {
        recs.push(placed_unmapped(pos));
    }
    recs.sort_by_key(|&(start, _)| start);
    recs.into_iter()
        .enumerate()
        .map(|(i, (_, mut rec))| {
            let prefix = if rec.flags().is_unmapped() { "u" } else { "r" };
            *rec.name_mut() = Some(format!("{prefix}{i}").into());
            rec
        })
        .collect()
}

fn build_fixture() -> io::Result<Fixture> {
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(CONTIG_LEN).unwrap()),
        )
        .build();
    let records = make_records();
    let (fix, csi_path) = TempBamFixture::create_with_csi(&header, &records)?;
    let bytes = fs::read(&fix.bam_path)?;
    let noodles_csi = csi::fs::read(&csi_path)?;
    drop(fix);
    let bai = build_bai_index(Cursor::new(&bytes))?;
    let spec_csi = spec_style_csi(&noodles_csi, &bai);

    let mut reader = noodles_bam::io::Reader::new(Cursor::new(&bytes));
    reader.read_header()?;
    let mut scan = Vec::with_capacity(records.len());
    let mut depth = vec![0u32; CONTIG_LEN];
    let mut rec = Record::default();
    while reader.read_record(&mut rec)? != 0 {
        let start = usize::from(rec.alignment_start().transpose()?.unwrap());
        let end = if rec.flags().is_unmapped() {
            start
        } else {
            usize::from(rec.alignment_end().transpose()?.unwrap())
        };
        let mut pos = start;
        for op in rec.cigar().iter() {
            let op = op?;
            if matches!(
                op.kind(),
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch
            ) {
                for d in &mut depth[pos - 1..pos - 1 + op.len()] {
                    *d += 1;
                }
            }
            if matches!(
                op.kind(),
                Kind::Match
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch
                    | Kind::Deletion
                    | Kind::Skip
            ) {
                pos += op.len();
            }
        }
        scan.push(Scanned {
            name: rec.name().unwrap().to_string(),
            start,
            end,
        });
    }

    Ok(Fixture {
        records,
        source: Arc::new(bytes),
        noodles_csi: Arc::new(BamIndex::Csi(noodles_csi)),
        bai: Arc::new(BamIndex::Bai(bai)),
        spec_csi: Arc::new(BamIndex::Csi(spec_csi)),
        scan,
        depth,
    })
}

/// The bins of `noodles` with the `loffset` of every bin set the way the CSI spec says: the offset
/// of the first record overlapping the bin's first window, which is the BAI linear index entry of
/// that window (the next non-zero entry if the window has none).
fn spec_style_csi(
    noodles: &csi::binning_index::index::Index<BinnedIndex>,
    bai: &bai::Index,
) -> csi::binning_index::index::Index<BinnedIndex> {
    const DEPTH: u32 = 5;
    let linear = bai::Index::reference_sequences(bai)[0].index();
    let offset_of_window = |w: usize| {
        linear[w.min(linear.len() - 1)..]
            .iter()
            .copied()
            .find(|v| *v > bgzf::VirtualPosition::MIN)
            .unwrap_or_default()
    };
    let rs = &noodles.reference_sequences()[0];
    let mut index = BinnedIndex::default();
    for &id in rs.bins().keys() {
        let level = (0..=DEPTH)
            .rev()
            .find(|&l| id >= ((1usize << (3 * l)) - 1) / 7)
            .unwrap();
        let first_in_level = ((1usize << (3 * level)) - 1) / 7;
        index.insert(
            id,
            offset_of_window((id - first_in_level) << (3 * (DEPTH - level))),
        );
    }
    let refs = vec![CsiReferenceSequence::new(
        rs.bins().clone(),
        index,
        rs.metadata().cloned(),
    )];
    csi::binning_index::index::Index::builder()
        .set_min_shift(14)
        .set_depth(5)
        .set_reference_sequences(refs)
        .set_unplaced_unmapped_record_count(0)
        .build()
}

pub(super) fn fixture() -> &'static Fixture {
    static FIXTURE: OnceLock<Fixture> = OnceLock::new();
    FIXTURE.get_or_init(|| build_fixture().expect("build the CSI loffset fixture"))
}

#[derive(Clone, Copy, Debug)]
enum Idx {
    Noodles,
    Spec,
    Bai,
}

fn index_of(idx: Idx) -> &'static Arc<BamIndex> {
    match idx {
        Idx::Noodles => &fixture().noodles_csi,
        Idx::Spec => &fixture().spec_csi,
        Idx::Bai => &fixture().bai,
    }
}

fn reader(idx: Idx, threads: usize, plan: PlanConfig) -> ParallelReader {
    ParallelReaderBuilder::from_source(Arc::clone(&fixture().source))
        .index(Arc::clone(index_of(idx)))
        .threads(threads)
        .plan_config(plan)
        .filter(RecordFilter::all())
        .build()
        .unwrap()
}

/// Plans a test runs under: the default (adaptive for several threads) and a small explicit target.
fn plans() -> [(&'static str, PlanConfig); 2] {
    [
        ("default plan", PlanConfig::default()),
        (
            "16 KiB target",
            PlanConfig::default().with_target_chunk_bytes(16 * 1024),
        ),
    ]
}

fn bounds(r: &Region) -> (usize, usize) {
    let iv = r.interval();
    (
        iv.start().map_or(1, usize::from),
        iv.end().map_or(CONTIG_LEN, usize::from).min(CONTIG_LEN),
    )
}

/// What a correct query of `r` returns: the linear scan filtered by overlap, in file order.
fn expected_query(r: &Region) -> Vec<Scanned> {
    let (s, e) = bounds(r);
    fixture()
        .scan
        .iter()
        .filter(|x| x.start <= e && x.end >= s)
        .cloned()
        .collect()
}

fn query_records(par: &ParallelReader, r: &Region) -> io::Result<Vec<Scanned>> {
    let parts = par.par_query_fold(r, Vec::new, |acc: &mut Vec<Scanned>, rec| {
        let start = usize::from(rec.alignment_start().transpose()?.unwrap());
        let end = rec.alignment_end().transpose()?.map_or(start, usize::from);
        acc.push(Scanned {
            name: rec.name().map(|n| n.to_string()).unwrap_or_default(),
            start,
            end,
        });
        Ok(())
    })?;
    Ok(parts.into_iter().flatten().collect())
}

/// Region starts exactly on leaf boundaries that a read crosses, found in the stock scan.
fn crossed_boundary_regions() -> Vec<Region> {
    let mut starts: Vec<usize> = Vec::new();
    for x in &fixture().scan {
        let (first, last) = ((x.start - 1) / LEAF, (x.end - 1) / LEAF);
        // Every boundary this read crosses, up to a few: long reads cross many.
        for j in first + 1..=last.min(first + 12) {
            starts.push(leaf_start(j));
        }
    }
    starts.sort_unstable();
    starts.dedup();
    let mut out = Vec::new();
    for s in starts {
        out.push(region(s, s + 199));
        out.push(region(s, s));
    }
    out
}

fn random_regions(seed: u64, n: usize) -> Vec<Region> {
    let mut rng = TestRng::new(seed);
    (0..n)
        .map(|_| {
            let start = rng.gen_range(1_950_000) + 1;
            let max_len = [300, 5_000, 60_000, 400_000][rng.gen_range(4)];
            region(start, (start + 1 + rng.gen_range(max_len)).min(CONTIG_LEN))
        })
        .collect()
}

// ---------------------------------------------------------------------------------------------
// Fixture preconditions
// ---------------------------------------------------------------------------------------------

#[test]
fn fixture_has_the_noodles_loffset_shape_that_cuts_a_crossing_read() {
    // The noodles bins keep the dense leaves, and the read that crosses into leaf j is in a
    // higher bin, so it is before that leaf's own `loffset`.
    let BamIndex::Csi(csi_idx) = &**index_of(Idx::Noodles) else {
        unreachable!()
    };
    let rs = &csi_idx.reference_sequences()[0];
    let first_leaf_bin = (1usize << 15) / 7; // (8^5 - 1) / 7 = 4681
    let present = (1..DENSE_LEAVES)
        .filter(|j| rs.bins().contains_key(&(first_leaf_bin + j)))
        .count();
    assert!(
        present >= 10,
        "only {present} dense leaf bins kept by noodles"
    );
    let cut = (1..DENSE_LEAVES)
        .filter(|j| {
            let id = first_leaf_bin + j;
            rs.bins().contains_key(&id)
                && rs.index().get(&id).copied()
                    == rs.bins()[&id].chunks().iter().map(|c| c.start()).min()
        })
        .count();
    assert!(
        cut >= 10,
        "noodles loffset equals the leaf's own first chunk in only {cut} leaves"
    );
}

// ---------------------------------------------------------------------------------------------
// Regression: records, depth, pileup over a noodles-built CSI
// ---------------------------------------------------------------------------------------------

fn assert_query_matches_the_scan(idx: Idx, regions: &[Region]) {
    for (label, plan) in plans() {
        for threads in [1, 4] {
            let par = reader(idx, threads, plan);
            for r in regions {
                let got = query_records(&par, r).unwrap();
                let want = expected_query(r);
                assert!(
                    got == want,
                    "{idx:?} {label} {threads} threads {r}: {} records, expected {}",
                    got.len(),
                    want.len()
                );
            }
        }
    }
}

#[test]
fn noodles_csi_query_from_a_leaf_boundary_crossed_by_a_read_returns_that_read() {
    let regions = crossed_boundary_regions();
    assert!(regions.len() > 30, "{} regions", regions.len());
    assert_query_matches_the_scan(Idx::Noodles, &regions);
}

#[test]
fn noodles_csi_query_inside_a_long_read_in_a_high_bin_returns_the_long_read() {
    let mut regions = Vec::new();
    for j in 7..=13 {
        regions.push(region(leaf_start(j), leaf_start(j) + 50));
    }
    regions.push(region(131_073, 131_073)); // 128 kb boundary of the level 3 bin
    regions.push(region(200_000, 200_000));
    regions.push(region(249_999, 250_000));
    regions.push(region(1_048_577, 1_048_600)); // 1 Mb boundary of the level 2 bin
    regions.push(region(1_099_990, 1_100_010));
    regions.push(region(1_064_961, 1_064_961)); // a leaf start inside the level 2 read
    assert_query_matches_the_scan(Idx::Noodles, &regions);
    // The long read is really there.
    let long = expected_query(&region(200_000, 200_000));
    assert!(
        long.iter()
            .any(|x| x.start == LONG_HIGH_START && x.end == LONG_HIGH_START + LONG_HIGH_LEN - 1)
    );
}

#[test]
fn noodles_csi_query_finds_placed_unmapped_reads_on_and_beside_leaf_starts() {
    let unmapped: Vec<&Scanned> = fixture()
        .scan
        .iter()
        .filter(|x| x.name.starts_with('u'))
        .collect();
    assert_eq!(unmapped.len(), 8);
    let mut regions = Vec::new();
    for u in unmapped {
        regions.push(region(u.start, u.start));
        regions.push(region(u.start.saturating_sub(40).max(1), u.start + 40));
        let leaf = (u.start - 1) / LEAF * LEAF + 1;
        regions.push(region(leaf, leaf + 20));
    }
    assert_query_matches_the_scan(Idx::Noodles, &regions);
    let r = region(leaf_start(2), leaf_start(2) + 20);
    assert!(
        expected_query(&r).iter().any(|x| x.name.starts_with('u')),
        "the oracle must see an unmapped read"
    );
}

#[test]
fn noodles_csi_query_equals_a_stock_scan_for_random_regions() {
    assert_query_matches_the_scan(Idx::Noodles, &random_regions(0xC51_0001, 24));
}

#[test]
fn bai_query_equals_a_stock_scan_for_the_boundary_regions() {
    // Control: the oracle itself and the BAI path agree on the same regions.
    assert_query_matches_the_scan(Idx::Bai, &crossed_boundary_regions());
}

fn assert_depth_matches_the_oracle(idx: Idx, regions: &[Region]) {
    for (label, plan) in plans() {
        for threads in [1, 4, 12] {
            let par = reader(idx, threads, plan);
            for r in regions {
                let (s, e) = bounds(r);
                let got = par.par_depth(r).unwrap();
                assert!(
                    got == fixture().depth[s - 1..e],
                    "{idx:?} {label} {threads} threads {r}: depth differs"
                );
            }
        }
    }
}

#[test]
fn noodles_csi_depth_from_a_leaf_boundary_equals_the_naive_oracle() {
    let regions: Vec<Region> = (1..DENSE_LEAVES)
        .flat_map(|j| {
            [
                region(leaf_start(j), leaf_start(j) + 3_000),
                region(leaf_start(j), leaf_start(j)),
            ]
        })
        .chain([region(131_073, 160_000), region(1_048_577, 1_060_000)])
        .collect();
    assert_depth_matches_the_oracle(Idx::Noodles, &regions);
}

#[test]
fn noodles_csi_depth_equals_the_naive_oracle_for_random_regions() {
    assert_depth_matches_the_oracle(Idx::Noodles, &random_regions(0xC51_0002, 12));
}

type PileCols = BTreeMap<usize, Vec<OracleSegment>>;

fn pileup_oracle(r: &Region, cfg: PileupConfig) -> PileCols {
    let (s, e) = bounds(r);
    oracle_pileup_window_impl(&fixture().records, s, e, cfg, None)
}

fn pileup_columns(par: &ParallelReader, r: &Region, cfg: PileupConfig) -> PileCols {
    par.pileup(r)
        .config(cfg)
        .map(|col| Ok((col.pos(), collect_col_segments(&col))))
        .unwrap()
        .into_iter()
        .collect()
}

fn pileup_regions() -> Vec<Region> {
    vec![
        region(leaf_start(3), leaf_start(3) + 20_000),
        region(leaf_start(6), leaf_start(6) + 40_000),
        region(131_073, 131_073 + 5_000),
        region(1_048_577, 1_048_577 + 3_000),
    ]
}

#[test]
fn noodles_csi_pileup_columns_equal_the_naive_oracle() {
    let cfg = PileupConfig::default().with_max_depth(usize::MAX);
    for r in pileup_regions() {
        let want = pileup_oracle(&r, cfg);
        assert!(!want.is_empty());
        for (label, plan) in plans() {
            for threads in [1, 4] {
                let got = pileup_columns(&reader(Idx::Noodles, threads, plan), &r, cfg);
                assert!(
                    got == want,
                    "{label} {threads} threads {r}: {} columns, expected {}",
                    got.len(),
                    want.len()
                );
            }
        }
    }
}

#[test]
fn noodles_csi_pileup_sites_equal_the_naive_oracle() {
    let cfg = PileupConfig::default().with_max_depth(usize::MAX);
    // Sites on leaf starts that a read crosses, and one deep inside the long read.
    let sites: Vec<Region> = [
        leaf_start(4),
        leaf_start(8),
        leaf_start(12),
        131_073,
        200_000,
    ]
    .into_iter()
    .map(|p| region(p, p))
    .collect();
    for (label, plan) in plans() {
        for threads in [1, 4] {
            let par = reader(Idx::Noodles, threads, plan);
            let parts = par
                .par_pileup_sites(&sites, cfg, Vec::new, |acc: &mut Vec<_>, col| {
                    acc.push((col.pos(), collect_col_segments(&col)));
                    Ok(())
                })
                .unwrap();
            let got: PileCols = parts.into_iter().flatten().collect();
            let mut want = PileCols::new();
            for s in &sites {
                want.extend(pileup_oracle(s, cfg));
            }
            assert!(
                got == want,
                "{label} {threads} threads: site columns differ"
            );
        }
    }
}

fn multi_of(idxs: [Idx; 2], threads: usize, plan: PlanConfig) -> MultiBamReader {
    MultiBamReader::new(idxs.map(|i| reader(i, threads, plan)).into()).unwrap()
}

#[test]
fn noodles_csi_multi_bam_pileup_windows_equal_the_naive_oracle_per_sample() {
    let cfg = PileupConfig::default().with_max_depth(usize::MAX);
    for r in pileup_regions().into_iter().take(3) {
        let want = pileup_oracle(&r, cfg);
        for (label, plan) in plans() {
            for threads in [1, 4] {
                let multi = multi_of([Idx::Noodles, Idx::Noodles], threads, plan);
                let parts = multi
                    .par_pileup_windows(
                        Some(std::slice::from_ref(&r)),
                        cfg,
                        Vec::new,
                        |acc: &mut Vec<_>, _, col| {
                            acc.push((
                                col.pos(),
                                (0..col.len())
                                    .map(|i| collect_col_segments(&col.sample(i)))
                                    .collect::<Vec<_>>(),
                            ));
                            Ok(())
                        },
                    )
                    .unwrap();
                let got: BTreeMap<usize, Vec<Vec<OracleSegment>>> =
                    parts.into_iter().flatten().collect();
                let want: BTreeMap<usize, Vec<Vec<OracleSegment>>> = want
                    .iter()
                    .map(|(&p, segs)| (p, vec![segs.clone(), segs.clone()]))
                    .collect();
                assert!(
                    got == want,
                    "{label} {threads} threads {r}: {} columns, expected {}",
                    got.len(),
                    want.len()
                );
            }
        }
    }
}

#[test]
fn noodles_csi_multi_bam_pileup_sites_equal_the_naive_oracle_per_sample() {
    let cfg = PileupConfig::default().with_max_depth(usize::MAX);
    let sites: Vec<Region> = [
        leaf_start(4),
        leaf_start(8),
        leaf_start(12),
        131_073,
        200_000,
    ]
    .into_iter()
    .map(|p| region(p, p))
    .collect();
    let mut want: BTreeMap<usize, Vec<Vec<OracleSegment>>> = BTreeMap::new();
    for s in &sites {
        for (p, segs) in pileup_oracle(s, cfg) {
            want.insert(p, vec![segs.clone(), segs]);
        }
    }
    for (label, plan) in plans() {
        for threads in [1, 4] {
            let multi = multi_of([Idx::Noodles, Idx::Noodles], threads, plan);
            let parts = multi
                .par_pileup_sites(&sites, cfg, Vec::new, |acc: &mut Vec<_>, col| {
                    acc.push((
                        col.pos(),
                        (0..col.len())
                            .map(|i| collect_col_segments(&col.sample(i)))
                            .collect::<Vec<_>>(),
                    ));
                    Ok(())
                })
                .unwrap();
            let got: BTreeMap<usize, Vec<Vec<OracleSegment>>> =
                parts.into_iter().flatten().collect();
            assert!(
                got == want,
                "{label} {threads} threads: site columns differ"
            );
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Spec-style (htslib) CSI: still correct, and its offsets are still used
// ---------------------------------------------------------------------------------------------

#[test]
fn spec_style_csi_queries_equal_a_stock_scan() {
    let mut regions = crossed_boundary_regions();
    regions.extend(random_regions(0xC51_0003, 12));
    assert_query_matches_the_scan(Idx::Spec, &regions);
}

#[test]
fn spec_style_csi_depth_equals_the_naive_oracle() {
    assert_depth_matches_the_oracle(Idx::Spec, &random_regions(0xC51_0004, 8));
}

fn query_chunks(idx: Idx, s: usize, e: usize, exclude_unmapped: bool) -> Vec<Chunk> {
    query_index_fast(
        index_of(idx),
        0,
        Position::try_from(s).unwrap(),
        Position::try_from(e).unwrap(),
        exclude_unmapped,
    )
    .unwrap()
}

#[test]
fn spec_style_csi_still_uses_its_loffset_as_the_lower_bound() {
    // The first chunk of a leaf-start query lies at or after the BAI linear offset of the
    // window (the spec lower bound), while the noodles CSI starts earlier: it reads the chunks
    // of the ancestor bins from their start.
    let BamIndex::Bai(bai_idx) = &**index_of(Idx::Bai) else {
        unreachable!()
    };
    let linear = bai::Index::reference_sequences(bai_idx)[0].index().to_vec();
    let mut earlier = 0;
    for (j, &lower) in linear.iter().enumerate().take(DENSE_LEAVES - 1).skip(2) {
        let s = leaf_start(j);
        let spec = query_chunks(Idx::Spec, s, s + 99, true);
        assert!(
            spec.first().unwrap().start() >= lower,
            "leaf {j}: spec CSI starts at {:?}, linear offset {lower:?}",
            spec.first().unwrap().start()
        );
        let noodles = query_chunks(Idx::Noodles, s, s + 99, true);
        if noodles.first().unwrap().start() < lower {
            earlier += 1;
        }
    }
    assert!(
        earlier > 5,
        "noodles chunks start early in {earlier} leaves"
    );
}

#[test]
fn spec_style_csi_chunks_equal_the_bai_chunks_where_the_bins_are_the_same() {
    // Dense leaves: the same bins hold the same records in both indexes.
    let mut equal = 0;
    for j in 2..DENSE_LEAVES - 1 {
        let s = leaf_start(j);
        let bai_chunks = query_chunks(Idx::Bai, s, s + 99, true);
        let spec = query_chunks(Idx::Spec, s, s + 99, true);
        if bai_chunks == spec {
            equal += 1;
        }
        assert_eq!(
            spec.first().unwrap().start(),
            bai_chunks.first().unwrap().start(),
            "leaf {j}: first chunk start"
        );
    }
    assert!(equal >= 8, "chunk lists equal in {equal} leaves");
}

#[test]
fn spec_style_csi_tile_span_is_the_raw_span_of_its_chunks() {
    // The span rule must not touch an index whose `loffset`s are used: BAI-like chunk lists.
    let end_of = |s: usize| Position::try_from(s).unwrap();
    for (s, e) in [
        (leaf_start(3), leaf_start(3) + 99),
        (1, DENSE_LEAVES * LEAF),
    ]
    .into_iter()
    .chain(random_regions(0xC51_0006, 20).iter().map(bounds))
    {
        let chunks = query_chunks(Idx::Spec, s, e, false);
        let Some(first) = chunks.first() else {
            continue;
        };
        let raw_end = chunks.iter().map(|c| c.end().compressed()).max().unwrap();
        assert_eq!(
            tile_compressed_span(index_of(Idx::Spec), 0, end_of(e), &chunks),
            Some((first.start().compressed(), raw_end)),
            "{s}-{e}"
        );
    }
}

// ---------------------------------------------------------------------------------------------
// Consequences for planning
// ---------------------------------------------------------------------------------------------

#[test]
fn csi_tile_span_does_not_start_far_before_the_bytes_of_its_chunks() {
    // An early chunk of a high bin (1 block) and the real work near the end of the file.
    let chunks = [
        Chunk::new(vp(100), vp(101)),
        Chunk::new(vp(500_000_000), vp(500_200_000)),
    ];
    let end = Position::try_from(1000).unwrap();
    let (min_c, eff_end) = tile_compressed_span(index_of(Idx::Noodles), 0, end, &chunks).unwrap();
    assert_eq!(eff_end, 500_200_000);
    assert_eq!(min_c, eff_end - (1 + 200_000) - (1 << 20));
}

#[test]
fn csi_tile_span_is_unchanged_when_it_agrees_with_the_chunk_bytes() {
    let chunks = [
        Chunk::new(vp(1_000), vp(1_500)),
        Chunk::new(vp(1_500), vp(9_000)),
    ];
    let end = Position::try_from(1000).unwrap();
    assert_eq!(
        tile_compressed_span(index_of(Idx::Noodles), 0, end, &chunks),
        Some((1_000, 9_000))
    );
}

#[test]
fn bai_tile_span_keeps_the_first_chunk_start() {
    let chunks = [
        Chunk::new(vp(100), vp(101)),
        Chunk::new(vp(500_000_000), vp(500_200_000)),
    ];
    let end = Position::try_from(1000).unwrap();
    let (min_c, _) = tile_compressed_span(index_of(Idx::Bai), 0, end, &chunks).unwrap();
    assert_eq!(min_c, 100);
}

#[test]
fn csi_tile_span_of_no_chunks_is_none() {
    let end = Position::try_from(1000).unwrap();
    assert_eq!(
        tile_compressed_span(index_of(Idx::Noodles), 0, end, &[]),
        None
    );
}

#[test]
fn noodles_csi_region_plan_estimates_stay_within_the_bytes_of_the_chunks() {
    let regions: Vec<Region> = random_regions(0xC51_0005, 40);
    for threads in [1, 4] {
        let par = reader(Idx::Noodles, threads, PlanConfig::default());
        for t in par.plan_regions(&regions).unwrap() {
            let bytes: u64 = t
                .bgzf_chunks
                .iter()
                .map(|c| (c.end().compressed() - c.start().compressed()).max(1))
                .sum();
            assert!(
                t.estimated_comp_bytes <= bytes.max(1),
                "{threads} threads task {}: estimate {} > chunk bytes {bytes}",
                t.task_index,
                t.estimated_comp_bytes
            );
        }
    }
}

#[test]
fn noodles_csi_many_small_regions_are_still_merged_into_few_tasks() {
    // 200 regions of 300 bp spread over the sparse part: neighbours must still be merged, even
    // though every query now also carries the chunks of the ancestor bins.
    let regions: Vec<Region> = (0..200)
        .map(|i| region(300_000 + i * 7_000, 300_000 + i * 7_000 + 299))
        .collect();
    let par = reader(Idx::Noodles, 4, PlanConfig::default());
    let tasks = par.plan_regions(&regions).unwrap();
    let covered: usize = tasks.iter().map(|t| t.targets.len()).sum();
    assert_eq!(covered, regions.len());
    let bai_tasks = reader(Idx::Bai, 4, PlanConfig::default())
        .plan_regions(&regions)
        .unwrap();
    assert!(
        tasks.len() <= bai_tasks.len() * 2 + 2,
        "{} noodles-CSI tasks, {} BAI tasks",
        tasks.len(),
        bai_tasks.len()
    );
}

// ---------------------------------------------------------------------------------------------
// The helper
// ---------------------------------------------------------------------------------------------

fn fixture_rs(idx: Idx) -> &'static CsiReferenceSequence<BinnedIndex> {
    let BamIndex::Csi(csi_idx) = &**index_of(idx) else {
        unreachable!()
    };
    &csi_idx.reference_sequences()[0]
}

#[test]
fn the_noodles_built_fixture_csi_shows_no_evidence_at_any_leaf_start() {
    for j in 0..DENSE_LEAVES + 100 {
        assert!(
            !csi_offsets_cover_overlaps(fixture_rs(Idx::Noodles), 5, j),
            "leaf {j}"
        );
    }
}

#[test]
fn the_spec_style_fixture_csi_shows_evidence_in_the_dense_leaves() {
    for j in 2..DENSE_LEAVES - 1 {
        assert!(
            csi_offsets_cover_overlaps(fixture_rs(Idx::Spec), 5, j),
            "leaf {j}"
        );
    }
}

const DEPTH: u8 = 5;
const LEAF_BASE: usize = 4_681;

/// A reference sequence with the given `(bin id, chunk starts, loffset)` bins (in compressed
/// bytes), built on top of an empty one so no map type has to be named.
fn rs_with(bins: &[(usize, &[u64], u64)]) -> CsiReferenceSequence<BinnedIndex> {
    let empty = Indexer::<BinnedIndex>::default().build(1);
    let base = &empty.reference_sequences()[0];
    let mut map = base.bins().clone();
    let mut index = BinnedIndex::default();
    for &(id, starts, loffset) in bins {
        let chunks = starts
            .iter()
            .map(|&s| Chunk::new(vp(s), vp(s + 10)))
            .collect();
        map.insert(id, Bin::new(chunks));
        index.insert(id, vp(loffset));
    }
    CsiReferenceSequence::new(map, index, None)
}

/// Leaves far from every start leaf used below whose `loffset` equals their first chunk: no
/// evidence, but they fill the whole-contig scan of the helper.
const PAD_LEAF: usize = 20_000;

/// [`rs_with`] preceded by `n` padding leaves, so the whole-contig scan sees only those.
fn rs_with_padding(n: usize, bins: &[(usize, &[u64], u64)]) -> CsiReferenceSequence<BinnedIndex> {
    let mut all: Vec<(usize, &[u64], u64)> = (0..n)
        .map(|i| (LEAF_BASE + PAD_LEAF + i, &[900u64][..], 900))
        .collect();
    all.extend_from_slice(bins);
    rs_with(&all)
}

#[test]
fn offsets_cover_overlaps_when_a_leaf_loffset_is_before_its_own_first_chunk() {
    let rs = rs_with(&[(LEAF_BASE + 1_000, &[500], 300)]);
    assert!(csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
}

#[test]
fn offsets_do_not_cover_overlaps_when_the_loffset_equals_the_first_chunk() {
    let rs = rs_with(&[(LEAF_BASE + 1_000, &[500, 900], 500)]);
    assert!(!csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
}

#[test]
fn offsets_do_not_cover_overlaps_when_the_loffset_is_after_the_first_chunk() {
    // htslib derives loffsets from mapped reads only, so a placed-unmapped read can precede it.
    let rs = rs_with(&[(LEAF_BASE + 1_000, &[500], 700)]);
    assert!(!csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
}

#[test]
fn a_zero_loffset_is_no_evidence() {
    let rs = rs_with(&[(LEAF_BASE + 1_000, &[500], 0)]);
    assert!(!csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
}

#[test]
fn the_smallest_chunk_start_of_the_leaf_is_compared_not_the_first_listed() {
    let rs = rs_with(&[(LEAF_BASE + 1_000, &[900, 400, 600], 450)]);
    assert!(!csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
    let rs = rs_with(&[(LEAF_BASE + 1_000, &[900, 400, 600], 350)]);
    assert!(csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
}

#[test]
fn a_bin_above_the_leaves_is_no_evidence() {
    let rs = rs_with(&[
        (LEAF_BASE - 1, &[500], 300),
        (1, &[500], 300),
        (585, &[500], 3),
    ]);
    assert!(!csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
}

#[test]
fn a_reference_without_bins_has_no_evidence() {
    let rs = rs_with(&[]);
    assert!(!csi_offsets_cover_overlaps(&rs, DEPTH, 0));
}

#[test]
fn a_leaf_loffset_without_a_bin_is_no_evidence() {
    // `noodles-csi` keeps the `loffset` of a leaf whose bin `optimize` merged into its parent
    // (before the index is written). Only a present bin counts.
    let mut rs = rs_with(&[(LEAF_BASE + 1_000, &[500], 300)]);
    let mut bins = rs.bins().clone();
    bins.clear();
    bins.insert(7, Bin::new(vec![Chunk::new(vp(1), vp(2))]));
    rs = CsiReferenceSequence::new(bins, rs.index().clone(), None);
    assert!(!csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
}

#[test]
fn the_probe_looks_at_the_start_leaf_and_its_neighbours_on_both_sides() {
    for offset in [0usize, 1, 5, 20] {
        for leaf in [1_000 - offset, 1_000 + offset] {
            let rs = rs_with(&[(LEAF_BASE + leaf, &[500], 300)]);
            assert!(
                csi_offsets_cover_overlaps(&rs, DEPTH, 1_000),
                "leaf {leaf} is {offset} away"
            );
        }
    }
}

#[test]
fn the_probe_stops_after_64_leaves() {
    // Order: the start leaf, then +1, -1, +2, -2, ...: leaf -31 is the 63rd, leaf +32 the 64th
    // and leaf -32 would be the 65th.
    for (leaf, found) in [
        (1_000 - 31, true),
        (1_000 + 32, true),
        (1_000 - 32, false),
        (1_000 + 33, false),
        (1_000 + 500, false),
    ] {
        let rs = rs_with_padding(64, &[(LEAF_BASE + leaf, &[500], 300)]);
        assert_eq!(
            csi_offsets_cover_overlaps(&rs, DEPTH, 1_000),
            found,
            "leaf {leaf}"
        );
    }
}

#[test]
fn the_probe_at_the_start_of_the_contig_uses_its_budget_on_the_leaves_that_exist() {
    let rs = rs_with_padding(64, &[(LEAF_BASE + 63, &[500], 300)]);
    assert!(csi_offsets_cover_overlaps(&rs, DEPTH, 0));
    let rs = rs_with_padding(64, &[(LEAF_BASE + 64, &[500], 300)]);
    assert!(!csi_offsets_cover_overlaps(&rs, DEPTH, 0));
}

#[test]
fn the_probe_at_the_end_of_the_contig_stays_inside_the_leaves() {
    let last = (1usize << 15) - 1;
    let rs = rs_with(&[(LEAF_BASE + last, &[500], 300)]);
    assert!(csi_offsets_cover_overlaps(&rs, DEPTH, last));
    assert!(csi_offsets_cover_overlaps(&rs, DEPTH, last + 1_000));
}

#[test]
fn the_probe_takes_a_depth_without_leaves_as_no_evidence() {
    let rs = rs_with(&[(LEAF_BASE + 5, &[500], 300)]);
    assert!(!csi_offsets_cover_overlaps(&rs, 64, 5));
}

#[test]
fn evidence_far_from_the_start_leaf_is_found_by_the_whole_contig_scan() {
    // A coverage gap: no bins within the nearby probe, but the contig has an htslib-style leaf.
    let rs = rs_with(&[(LEAF_BASE + 20_000, &[500], 300)]);
    assert!(csi_offsets_cover_overlaps(&rs, DEPTH, 1_000));
}

#[test]
fn the_whole_contig_scan_stops_after_64_leaves() {
    for (padding, found) in [(63, true), (64, false)] {
        let rs = rs_with_padding(padding, &[(LEAF_BASE + 25_000, &[500], 300)]);
        assert_eq!(
            csi_offsets_cover_overlaps(&rs, DEPTH, 1_000),
            found,
            "{padding} leaves before the evidence"
        );
    }
}

#[test]
fn the_whole_contig_scan_stops_after_256_bins() {
    // Bins above the leaves count towards the bound, only the leaves are examined.
    let ancestors: Vec<(usize, &[u64], u64)> =
        (1..=256).map(|id| (id, &[900u64][..], 900)).collect();
    for (n_ancestors, found) in [(255, true), (256, false)] {
        let mut bins = ancestors[..n_ancestors].to_vec();
        bins.push((LEAF_BASE + 25_000, &[500], 300));
        let rs = rs_with(&bins);
        assert_eq!(
            csi_offsets_cover_overlaps(&rs, DEPTH, 1_000),
            found,
            "{n_ancestors} ancestor bins before the evidence"
        );
    }
}

#[test]
fn the_whole_contig_scan_finds_no_evidence_in_a_noodles_style_contig() {
    // Same query as the spec-style gap test below, on the real noodles-built fixture: a start
    // leaf far from every present leaf.
    for j in [1_000usize, 5_000, 30_000] {
        assert!(
            !csi_offsets_cover_overlaps(fixture_rs(Idx::Noodles), 5, j),
            "leaf {j}"
        );
    }
}

/// A one-contig CSI (depth 5, min shift 14) with the given bins, as a `BamIndex`.
fn csi_index_with(bins: &[(usize, &[u64], u64)]) -> BamIndex {
    BamIndex::Csi(
        csi::binning_index::index::Index::builder()
            .set_min_shift(14)
            .set_depth(5)
            .set_reference_sequences(vec![rs_with(bins)])
            .set_unplaced_unmapped_record_count(0)
            .build(),
    )
}

/// Chunks of a query at the start of leaf 600, which is 500 leaves from the only leaf bin of the
/// index and has none of its own. Its level 4 ancestor holds an early (800) and a late (2000)
/// chunk and has the `loffset` 1500; `leaf_100_loffset` is the `loffset` of that one leaf bin
/// (first chunk at 500): 300 is what htslib writes for a leaf a read enters from the left, 500 is
/// what `noodles-csi` writes.
fn gap_query_chunks(leaf_100_loffset: u64) -> Vec<Chunk> {
    let ancestor = (LEAF_BASE + 600 - 1) / 8;
    let index = csi_index_with(&[
        (LEAF_BASE + 100, &[500], leaf_100_loffset),
        (ancestor, &[800, 2_000], 1_500),
    ]);
    let s = Position::try_from(600 * LEAF + 1).unwrap();
    query_index_fast(&index, 0, s, s, true).unwrap()
}

#[test]
fn spec_style_csi_in_a_coverage_gap_far_from_any_leaf_finds_evidence_and_keeps_its_loffset() {
    // The ancestor's `loffset` (1500) cuts the early chunk (800..810) off.
    assert_eq!(
        gap_query_chunks(300),
        vec![Chunk::new(vp(2_000), vp(2_010))]
    );
}

#[test]
fn noodles_style_csi_in_a_coverage_gap_far_from_any_leaf_reads_the_ancestor_chunks_from_their_start()
 {
    assert_eq!(
        gap_query_chunks(500),
        vec![
            Chunk::new(vp(800), vp(810)),
            Chunk::new(vp(2_000), vp(2_010))
        ]
    );
}
