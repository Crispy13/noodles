//! Records that are broken inside undamaged BGZF blocks (audit rounds 26 and 27).
//!
//! The fixture is a small sorted BAM. One record, in the middle of `chr1` if not said otherwise,
//! is changed in the uncompressed bytes, and the blocks are stored (deflate level 0) with fixed borders, so every
//! virtual position, and with it the index of the undamaged file, stays right.
//!
//! Expected values come from the records as written, from stock `noodles-bam` over the same
//! bytes, or from htslib's rule that a contig number outside the header is an error
//! (`sam_read1_bam` in `sam.c`, which its region iterator calls as well).

use super::cycle8_query::{assert_same, stock_records};
use super::*;
use crate::{ParallelReaderBuilder, writer::BGZF_EOF};
use noodles_bam::Index as BamIndex;
use noodles_sam::alignment::record_buf::data::field::value::Array;
use rayon::prelude::*;
use std::io::Write as _;

const CHR1_READS: usize = 60;
const CHR2_READS: usize = 20;
/// The changed record: read 30 of `chr1`.
const BAD: usize = 30;
const READ_LEN: usize = 50;
const STEP: usize = 100;
/// A contig number that the header, with two contigs, does not have.
const NO_SUCH_CONTIG: i32 = 7;

// Offsets in a record, counted from its `block_size` field.
const REF_ID: usize = 4;
const N_CIGAR_OP: usize = 4 + 12;
const L_SEQ: usize = 4 + 16;

fn header(contigs: usize) -> sam::Header {
    let mut builder = sam::Header::builder();
    for name in ["chr1", "chr2"].into_iter().take(contigs) {
        let len = NonZero::new(100_000).unwrap();
        builder = builder.add_reference_sequence(name, Map::<ReferenceSequence>::new(len));
    }
    builder.build()
}

fn start_of(i: usize) -> usize {
    1 + STEP * i
}

fn records() -> Vec<RecordBuf> {
    let read = |tid: usize, i: usize| {
        RecordBuf::builder()
            .set_name(format!("t{tid}r{i:03}"))
            .set_flags(Flags::empty())
            .set_reference_sequence_id(tid)
            .set_alignment_start(Position::try_from(start_of(i)).unwrap())
            .set_mapping_quality(MappingQuality::try_from(60).unwrap())
            .set_cigar([Op::new(Kind::Match, READ_LEN)].into_iter().collect())
            .set_sequence(Sequence::from(vec![b'A'; READ_LEN]))
            .set_quality_scores(QualityScores::from(vec![30; READ_LEN]))
            .build()
    };
    (0..CHR1_READS)
        .map(|i| read(0, i))
        .chain((0..CHR2_READS).map(|i| read(1, i)))
        .collect()
}

/// The uncompressed BAM stream of `header` and `records()`, and where each record starts in it.
fn raw_bam(header: &sam::Header) -> (Vec<u8>, Vec<usize>) {
    let mut writer = Writer::from(Vec::new());
    writer.write_header(header).unwrap();
    let mut starts = Vec::new();
    // The records name contigs 0 and 1, whatever `header` has.
    let full = self::header(2);
    for record in records() {
        starts.push(writer.get_ref().len());
        writer.write_alignment_record(&full, &record).unwrap();
    }
    (writer.into_inner(), starts)
}

/// `raw` in stored blocks of 1,500 bytes, so their sizes do not depend on the contents.
fn stored(raw: &[u8]) -> Vec<u8> {
    let mut writer = bgzf::io::writer::Builder::default()
        .set_compression_level(bgzf::io::writer::CompressionLevel::NONE)
        .build_from_writer(Vec::new());
    for part in raw.chunks(1_500) {
        writer.write_all(part).unwrap();
        writer.flush().unwrap();
    }
    writer.finish().unwrap()
}

struct Fix {
    bytes: Vec<u8>,
    index: bai::Index,
    /// The records of the undamaged file.
    written: Vec<Record>,
}

/// The fixture with `change` applied to the bytes of record `BAD`.
fn fixture(change: impl FnOnce(&mut [u8])) -> Fix {
    fixture_at(BAD, change)
}

/// The fixture with `change` applied to the bytes of record `at` (not the last one).
fn fixture_at(at: usize, change: impl FnOnce(&mut [u8])) -> Fix {
    let (mut raw, starts) = raw_bam(&header(2));
    let undamaged = stored(&raw);
    change(&mut raw[starts[at]..starts[at + 1]]);
    let bytes = stored(&raw);
    assert_eq!(bytes.len(), undamaged.len(), "the blocks moved");
    Fix {
        bytes,
        index: build_bai_index(Cursor::new(&undamaged)).unwrap(),
        written: stock_records(&undamaged).1,
    }
}

fn no_such_contig() -> Fix {
    fixture(|rec| rec[REF_ID..REF_ID + 4].copy_from_slice(&NO_SUCH_CONTIG.to_le_bytes()))
}

/// The `block_size` of `BAD` is so large that the record swallows the rest of `chr1` and the
/// first bytes of `chr2`, up to a field that is no possible `block_size`. All reads have the
/// same size, so the size field is the only change.
fn oversized() -> Fix {
    fixture(|rec| {
        let swallowed = (CHR1_READS - BAD - 1) * rec.len() + N_CIGAR_OP;
        let size = u32::try_from(rec.len() - 4 + swallowed).unwrap();
        rec[..4].copy_from_slice(&size.to_le_bytes());
    })
}

/// A chunk target of one block, so that the file is read in many chunks.
fn small_chunks() -> PlanConfig {
    PlanConfig::default().with_target_chunk_bytes(1_500)
}

impl Fix {
    fn builder(&self, threads: usize) -> ParallelReaderBuilder {
        let source: Arc<dyn ReadAt> = Arc::new(self.bytes.clone());
        ParallelReaderBuilder::from_source(source)
            .index(Arc::new(BamIndex::Bai(self.index.clone())))
            .threads(threads)
    }

    fn reader(&self, threads: usize) -> ParallelReader {
        self.builder(threads).build().unwrap()
    }

    /// A reader that reads the whole file in many chunks.
    fn chunked_reader(&self, threads: usize) -> ParallelReader {
        self.builder(threads)
            .plan_config(small_chunks())
            .build()
            .unwrap()
    }

    /// Every record as stock `noodles-bam` reads them, and the kind of the error that ended it.
    fn stock_all(&self) -> (Vec<Record>, Option<io::ErrorKind>) {
        let mut stock = noodles_bam::io::Reader::new(Cursor::new(&self.bytes));
        stock.read_header().unwrap();
        until_error(stock.records())
    }

    /// The records of a query and the kind of the error that ended it, if any.
    fn query(&self, threads: usize, region: &Region) -> (Vec<Record>, Option<io::ErrorKind>) {
        until_error(self.reader(threads).query(region).unwrap().records())
    }

    /// [`Self::query`] with stock `noodles-bam`.
    fn stock_query(&self, region: &Region) -> (Vec<Record>, Option<io::ErrorKind>) {
        let mut stock = noodles_bam::io::Reader::new(Cursor::new(&self.bytes));
        let header = stock.read_header().unwrap();
        until_error(stock.query(&header, &self.index, region).unwrap().records())
    }
}

fn until_error(
    records: impl Iterator<Item = io::Result<Record>>,
) -> (Vec<Record>, Option<io::ErrorKind>) {
    let mut out = Vec::new();
    for record in records {
        match record {
            Ok(record) => out.push(record),
            Err(e) => return (out, Some(e.kind())),
        }
    }
    (out, None)
}

fn chr1() -> Region {
    "chr1".parse().unwrap()
}

/// `result` must be the error for `NO_SUCH_CONTIG`.
#[track_caller]
fn assert_no_such_contig<T>(label: &str, result: io::Result<T>) {
    let Err(e) = result else {
        panic!("{label}: ended without an error, so the reads after the bad record are lost");
    };
    assert_eq!(e.kind(), io::ErrorKind::InvalidData, "{label}: {e}");
    assert!(
        e.to_string().contains(&NO_SUCH_CONTIG.to_string()),
        "{label}: the message does not name the contig number: {e}"
    );
}

// ---------------------------------------------------------------------------------------------
// A contig number that is not in the header
// ---------------------------------------------------------------------------------------------

#[test]
fn query_gives_the_records_before_a_contig_number_not_in_the_header_then_fails() {
    let fix = no_such_contig();
    for threads in [1, 4] {
        let (got, end) = fix.query(threads, &chr1());
        assert_same(&format!("{threads} threads"), &got, &fix.written[..BAD]);
        assert_eq!(end, Some(io::ErrorKind::InvalidData), "{threads} threads");
    }
}

#[test]
fn par_depth_fails_at_a_contig_number_not_in_the_header() {
    let fix = no_such_contig();
    for threads in [1, 4] {
        assert_no_such_contig(
            &format!("{threads} threads"),
            fix.reader(threads).par_depth(&chr1()),
        );
    }
}

#[test]
fn par_pileup_windows_fails_at_a_contig_number_not_in_the_header() {
    let fix = no_such_contig();
    for threads in [1, 4] {
        let result = fix.reader(threads).par_pileup_windows(
            Some(&[chr1()]),
            PileupConfig::default(),
            || 0usize,
            |columns, _, _| {
                *columns += 1;
                Ok(())
            },
        );
        assert_no_such_contig(&format!("{threads} threads"), result);
    }
}

#[test]
fn par_fetch_regions_fails_at_a_contig_number_not_in_the_header() {
    let fix = no_such_contig();
    for threads in [1, 4] {
        let result = fix
            .reader(threads)
            .par_fetch_regions(&[chr1()], |_, stream| {
                let mut n = 0usize;
                stream.for_each_record(|_, _| {
                    n += 1;
                    Ok(())
                })?;
                Ok(n)
            });
        assert_no_such_contig(&format!("{threads} threads"), result);
    }
}

#[test]
fn par_query_to_writer_fails_at_a_contig_number_not_in_the_header() {
    let fix = no_such_contig();
    for threads in [1, 4] {
        let reader = fix.reader(threads);
        let mut writer = ParallelWriter::builder()
            .threads(2)
            .build(Vec::new())
            .unwrap();
        writer.write_header(reader.header()).unwrap();
        let result = reader.par_query_to_writer(&[chr1()], &mut writer, |_| Ok(true));
        assert_no_such_contig(&format!("{threads} threads"), result);
    }
}

#[test]
fn multi_bam_pileup_fails_at_a_contig_number_not_in_the_header() {
    let (bad, good) = (no_such_contig(), fixture(|_| {}));
    let multi = MultiBamReader::new(vec![good.reader(2), bad.reader(2)]).unwrap();
    let result = multi.par_pileup_windows(
        Some(&[chr1()]),
        PileupConfig::default(),
        || 0usize,
        |columns, _, _| {
            *columns += 1;
            Ok(())
        },
    );
    assert_no_such_contig("the second BAM is bad", result);
}

/// A header without `chr2` whose reads are still in the file (as after a careless reheader): the
/// reads of `chr1` come first, so a query of `chr1` ends before it sees a contig number that is
/// not in the header, in stock and here.
#[test]
fn a_kept_contig_reads_as_in_stock_when_the_header_lacks_the_last_contig() {
    let bytes = stored(&raw_bam(&header(1)).0);
    // The stock indexer needs only the records: it takes a contig number beyond the header.
    let fix = Fix {
        index: build_bai_index(Cursor::new(&bytes)).unwrap(),
        written: stock_records(&bytes).1,
        bytes,
    };
    let (want, end) = fix.stock_query(&chr1());
    assert_eq!((want.len(), end), (CHR1_READS, None), "stock");
    for threads in [1, 4] {
        let (got, end) = fix.query(threads, &chr1());
        assert_same(&format!("{threads} threads"), &got, &want);
        assert_eq!(end, None, "{threads} threads");

        let depth = fix.reader(threads).par_depth(&chr1()).unwrap();
        let covered = depth.iter().filter(|&&d| d == 1).count();
        assert_eq!(covered, CHR1_READS * READ_LEN, "{threads} threads");
    }
}

// ---------------------------------------------------------------------------------------------
// The documented differences of `ParallelReader::query` from stock
// ---------------------------------------------------------------------------------------------

/// Stock reports a record that is too short for its own fields as `UnexpectedEof`, this crate as
/// `InvalidData`: the file is not cut, its contents are wrong.
#[test]
fn query_reports_a_record_too_short_for_its_fields_as_invalid_data_where_stock_says_eof() {
    let fix = fixture(|rec| rec[L_SEQ..L_SEQ + 4].copy_from_slice(&1_000_000u32.to_le_bytes()));
    let (want, end) = fix.stock_query(&chr1());
    assert_same("stock", &want, &fix.written[..BAD]);
    assert_eq!(end, Some(io::ErrorKind::UnexpectedEof), "stock");
    for threads in [1, 4] {
        let (got, end) = fix.query(threads, &chr1());
        assert_same(&format!("{threads} threads"), &got, &want);
        assert_eq!(end, Some(io::ErrorKind::InvalidData), "{threads} threads");
    }
}

/// A record that starts inside the region intersects it whatever its CIGAR says, so its CIGAR is
/// not read. Stock computes the end of every record of the contig, and fails here (but not for a
/// region that is a whole contig, where it compares no positions).
#[test]
fn query_returns_a_record_with_an_invalid_cigar_operation_that_starts_in_the_region() {
    // The kind of the only operation becomes 15 (9 and up are not defined). It follows the name.
    let cigar = 4 + 32 + "t0r030\0".len();
    let fix = fixture(|rec| rec[cigar] |= 0x0f);
    let region = "chr1:1-99999".parse().unwrap();
    let (want, end) = fix.stock_query(&region);
    assert_same("stock", &want, &fix.written[..BAD]);
    assert_eq!(end, Some(io::ErrorKind::InvalidData), "stock");
    for threads in [1, 4] {
        let (got, end) = fix.query(threads, &region);
        assert_eq!((got.len(), end), (CHR1_READS, None), "{threads} threads");
        assert_same("before", &got[..BAD], &fix.written[..BAD]);
        assert_same("after", &got[BAD + 1..], &fix.written[BAD + 1..CHR1_READS]);
        assert_eq!(got[BAD].name(), fix.written[BAD].name());
    }
}

// ---------------------------------------------------------------------------------------------
// A record size that reaches past the end of a chunk of a whole-file read
// ---------------------------------------------------------------------------------------------

/// `result` must be the error for a record that ends past the start of the next chunk.
#[track_caller]
fn assert_past_its_chunk<T>(label: &str, result: io::Result<T>) {
    let Err(e) = result else {
        panic!("{label}: ended without an error, so the reads in the oversized record are lost");
    };
    assert_eq!(e.kind(), io::ErrorKind::InvalidData, "{label}: {e}");
    assert!(e.to_string().contains("next chunk"), "{label}: {e}");
}

#[test]
fn records_gives_the_records_of_stock_up_to_an_oversized_one_then_fails() {
    let fix = oversized();
    let (want, end) = fix.stock_all();
    assert_same("stock", &want[..BAD], &fix.written[..BAD]);
    assert_eq!(want.len(), BAD + 1, "stock");
    assert_eq!(end, Some(io::ErrorKind::UnexpectedEof), "stock");
    for threads in [1, 4] {
        let (got, end) = until_error(fix.chunked_reader(threads).records());
        assert_same(&format!("{threads} threads"), &got, &want);
        assert_eq!(end, Some(io::ErrorKind::InvalidData), "{threads} threads");
    }
}

#[test]
fn par_records_fails_at_an_oversized_record() {
    let fix = oversized();
    for threads in [1, 4] {
        let reader = fix.chunked_reader(threads);
        let result: io::Result<Vec<Record>> = reader.par_records().collect();
        assert_past_its_chunk(&format!("{threads} threads"), result);
    }
}

#[test]
fn par_for_each_record_fails_at_an_oversized_record() {
    let fix = oversized();
    for threads in [1, 4] {
        let result = fix.chunked_reader(threads).par_for_each_record(|_| Ok(()));
        assert_past_its_chunk(&format!("{threads} threads"), result);
    }
}

#[test]
fn par_filter_to_writer_leaves_no_complete_file_after_an_oversized_record() {
    let fix = oversized();
    for recompress in [false, true] {
        for threads in [1, 4] {
            let label = format!("{threads} threads, recompress {recompress}");
            let reader = fix.chunked_reader(threads);
            let mut writer = ParallelWriter::builder()
                .threads(2)
                .recompress(recompress)
                .build(Vec::new())
                .unwrap();
            writer.write_header(reader.header()).unwrap();
            let result = reader.par_filter_to_writer(&mut writer, |_| Ok(true));
            assert_past_its_chunk(&label, result);
            assert_eq!(
                writer.try_finish().unwrap_err().kind(),
                io::ErrorKind::Other,
                "{label}"
            );
            assert!(!writer.get_ref().ends_with(&BGZF_EOF), "{label}");
        }
    }
}

/// Without an index, and in a part of the file that the index does not divide, a chunk starts
/// where four plausible records follow each other. The framed reads in the array of one read look
/// like that, so a chunk can start inside the array.
#[test]
fn records_never_gives_the_reads_inside_an_array_as_reads_of_the_file() {
    let header = header(2);
    let (raw, starts) = raw_bam(&header);
    let framed_reads = raw[starts[0]..].to_vec();
    let mut carrier = records()[0].clone();
    carrier.data_mut().insert(
        Tag::new(b'X', b'B'),
        Value::Array(Array::UInt8(framed_reads)),
    );
    let mut writer = Writer::from(Vec::new());
    writer.write_header(&header).unwrap();
    for record in std::iter::once(carrier).chain(records()) {
        writer.write_alignment_record(&header, &record).unwrap();
    }
    let bytes = stored(&writer.into_inner());
    let index = build_bai_index(Cursor::new(&bytes)).unwrap();
    let want = stock_records(&bytes).1;
    assert_eq!(want.len(), 1 + CHR1_READS + CHR2_READS, "stock");

    for index in [None, Some(Arc::new(BamIndex::Bai(index)))] {
        for threads in [1, 4] {
            let label = format!("index {}, {threads} threads", index.is_some());
            let source: Arc<dyn ReadAt> = Arc::new(bytes.clone());
            let mut builder = ParallelReaderBuilder::from_source(source)
                .threads(threads)
                .plan_config(small_chunks());
            if let Some(index) = &index {
                builder = builder.index(Arc::clone(index));
            }
            let (got, end) = until_error(builder.build().unwrap().records());
            assert_same(&label, &got, &want[..1]);
            assert_eq!(end, Some(io::ErrorKind::InvalidData), "{label}");
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Records that a filter drops are not checked
// ---------------------------------------------------------------------------------------------

fn too_short(rec: &mut [u8]) {
    rec[L_SEQ..L_SEQ + 4].copy_from_slice(&1_000_000u32.to_le_bytes());
}

#[test]
fn records_passes_over_a_record_too_short_for_its_fields_that_the_filter_drops() {
    // A mapping quality of 0 (it is 60 in the other reads).
    let fix = fixture(|rec| {
        too_short(rec);
        rec[4 + 9] = 0;
    });
    let (want, end) = fix.stock_all();
    assert_same("stock", &want, &fix.written[..BAD]);
    assert_eq!(end, Some(io::ErrorKind::UnexpectedEof), "stock");
    let reader = fix
        .builder(2)
        .filter(RecordFilter::all().min_mapq(1))
        .build()
        .unwrap();
    let (got, end) = until_error(reader.records());
    assert_eq!((got.len(), end), (fix.written.len() - 1, None));
}

/// `query_unmapped` reads from the last position of the index, here the start of `chr2`, and
/// passes over the mapped reads by their flag.
#[test]
fn query_unmapped_passes_over_a_mapped_record_too_short_for_its_fields_where_stock_fails() {
    let fix = fixture_at(CHR1_READS + 5, too_short);
    let mut stock = noodles_bam::io::Reader::new(Cursor::new(&fix.bytes));
    stock.read_header().unwrap();
    let (want, end) = until_error(stock.query_unmapped(&fix.index).unwrap());
    assert_eq!((want.len(), end), (0, Some(io::ErrorKind::UnexpectedEof)));
    let (got, end) = until_error(fix.reader(2).query_unmapped().unwrap());
    assert_eq!((got.len(), end), (0, None));
}
