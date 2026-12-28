//! Round 29: whole-file reading without an index searches for the start of a chunk in the job
//! that reads the chunk, not for all chunks before the first record.
//!
//! The expected records come from stock `noodles-bam`'s linear scan of the same bytes.

use std::{
    io::Read,
    sync::{
        Arc, OnceLock,
        atomic::{AtomicBool, AtomicU64, Ordering},
    },
};

use rayon::iter::ParallelIterator;

use super::cycle8_query::{assert_same, bgzf_blocks, records_before_block, small, stock_records};
use super::record_sync::{fixture, fixture_level0};
use super::*;
use crate::{
    CancelToken, ParallelReaderBuilder,
    block_stream::BlockSource,
    raw_record::raw_bytes_to_bam_record_owned,
    reader::ScanEnd,
    sync::{CutSyncer, SyncScratch},
    unindexed_jobs::{UnindexedJob, UnindexedJobs},
    writer::BGZF_EOF,
};
use noodles_bam::Index as BamIndex;
use noodles_bgzf::VirtualPosition;

// ---------------------------------------------------------------------------------------------
// Files
// ---------------------------------------------------------------------------------------------

/// A source that counts the bytes read from it and fails every read that reaches `bad_from`.
struct Source {
    bytes: Vec<u8>,
    read: AtomicU64,
    broken: AtomicBool,
    bad_from: u64,
}

impl Source {
    fn new(bytes: &[u8], bad_from: u64) -> Arc<Self> {
        Arc::new(Self {
            bytes: bytes.to_vec(),
            read: AtomicU64::new(0),
            broken: AtomicBool::new(false),
            bad_from,
        })
    }

    fn reader(self: &Arc<Self>, threads: usize) -> ParallelReader {
        ParallelReaderBuilder::from_source(Arc::clone(self) as Arc<dyn ReadAt>)
            .allow_unindexed(true)
            .threads(threads)
            .build()
            .unwrap()
    }

    /// The bytes read since the last call.
    fn take_read(&self) -> u64 {
        self.read.swap(0, Ordering::SeqCst)
    }
}

impl ReadAt for Source {
    fn len(&self) -> u64 {
        self.bytes.len() as u64
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        if self.broken.load(Ordering::SeqCst) && offset + buf.len() as u64 > self.bad_from {
            return Err(io::Error::new(
                io::ErrorKind::PermissionDenied,
                "bad sector",
            ));
        }
        let n = self.bytes.read_at(offset, buf)?;
        self.read.fetch_add(n as u64, Ordering::SeqCst);
        Ok(n)
    }
}

/// Reads of 280 to 300 kb: every record spans several BGZF blocks and most of a chunk.
fn long_reads() -> &'static [u8] {
    static BYTES: OnceLock<Vec<u8>> = OnceLock::new();
    BYTES.get_or_init(|| {
        let mut rng = TestRng::new(0x0029_0001);
        let records: Vec<RecordBuf> = (0..24)
            .map(|i| {
                let len = 280_000 + rng.gen_range(20_000);
                let bases = (0..len)
                    .map(|_| b"ACGT"[rng.gen_range(4)])
                    .collect::<Vec<_>>();
                let qual = (0..len)
                    .map(|_| rng.gen_range(40) as u8)
                    .collect::<Vec<_>>();
                RecordBuf::builder()
                    .set_name(format!("long_{i}"))
                    .set_flags(Flags::UNMAPPED)
                    .set_sequence(Sequence::from(bases))
                    .set_quality_scores(QualityScores::from(qual))
                    .build()
            })
            .collect();
        write(&records)
    })
}

/// `n` reads whose mate has a position but no contig. The spec allows it, but the search for a
/// record start takes none of them for a record, so it finds no start among them.
fn odd_mates(n: usize) -> Vec<RecordBuf> {
    (0..n)
        .map(|i| {
            RecordBuf::builder()
                .set_name(format!("odd_{i}"))
                .set_flags(Flags::SEGMENTED | Flags::UNMAPPED)
                .set_mate_alignment_start(Position::try_from(100 + i).unwrap())
                .set_sequence(Sequence::from(vec![b"ACGT"[i % 4]; 40 + i % 30]))
                .set_quality_scores(QualityScores::from(vec![(i % 40) as u8; 40 + i % 30]))
                .build()
        })
        .collect()
}

/// `n` plain unmapped reads.
fn plain(n: usize) -> Vec<RecordBuf> {
    (0..n)
        .map(|i| {
            RecordBuf::builder()
                .set_name(format!("plain_{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(Sequence::from(vec![b"ACGT"[i % 4]; 40 + i % 30]))
                .set_quality_scores(QualityScores::from(vec![(i % 40) as u8; 40 + i % 30]))
                .build()
        })
        .collect()
}

/// `records` as a BAM file of BGZF blocks of 700 bytes of data.
fn small_blocks(records: &[RecordBuf]) -> Vec<u8> {
    cycle7_batch_b::reblock(&write(records), 700)
}

fn write(records: &[RecordBuf]) -> Vec<u8> {
    let header = &small().header;
    let mut writer = Writer::new(Vec::new());
    writer.write_header(header).unwrap();
    for record in records {
        writer.write_alignment_record(header, record).unwrap();
    }
    writer.into_inner().finish().unwrap()
}

/// `bytes` with an empty BGZF block after every second block.
fn with_empty_blocks(bytes: &[u8]) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, (at, len)) in bgzf_blocks(bytes).into_iter().enumerate() {
        out.extend_from_slice(&bytes[at..at + len]);
        if i % 2 == 1 {
            out.extend_from_slice(&BGZF_EOF);
        }
    }
    out
}

// ---------------------------------------------------------------------------------------------
// What is read, and when
// ---------------------------------------------------------------------------------------------

#[test]
fn creating_an_iterator_without_an_index_reads_nothing() {
    for threads in [1, 4] {
        let source = Source::new(long_reads(), u64::MAX);
        let reader = source.reader(threads);
        source.take_read();
        let records = reader.raw_records().unwrap();
        assert_eq!(source.take_read(), 0, "{threads} threads");
        drop(records);
    }
}

/// The search for the start of a chunk inflates the records after it, and the read must not read
/// them from the file again.
#[test]
fn a_long_read_file_without_an_index_is_read_about_once() {
    let len = long_reads().len() as u64;
    for threads in [1, 4] {
        let source = Source::new(long_reads(), u64::MAX);
        let reader = source.reader(threads);
        source.take_read();
        assert_eq!(reader.raw_records().unwrap().count(), 24);
        let read = source.take_read();
        assert!(
            read * 10 < len * 16,
            "{threads} threads: read {read} bytes of a file of {len} bytes"
        );
    }
}

#[test]
fn records_before_an_unreadable_place_are_returned_before_the_error() {
    let bytes = &fixture().bytes;
    let want = stock_records(bytes).1;
    let bad = bytes.len() / 4 * 3;
    // A read of the file covers more than one block, so it can fail before the bad place.
    let read_ahead = 640 * 1024;
    let at_least = records_before_block(bytes, bad - read_ahead);
    assert!(at_least > 40);
    for threads in [1, 4] {
        let source = Source::new(bytes, bad as u64);
        let reader = source.reader(threads);
        source.broken.store(true, Ordering::SeqCst);
        let mut records = reader.records();
        let mut got = Vec::new();
        let err = loop {
            match records.next().expect("the file cannot be read to its end") {
                Ok(record) => got.push(record),
                Err(e) => break e,
            }
        };
        assert_eq!(err.kind(), io::ErrorKind::PermissionDenied);
        assert!(records.next().is_none());
        assert!(
            got.len() >= at_least,
            "{threads} threads: {} records before the error, expected at least {at_least}",
            got.len()
        );
        assert_same("before the error", &got, &want[..got.len()]);
    }
}

// ---------------------------------------------------------------------------------------------
// The records are those of stock
// ---------------------------------------------------------------------------------------------

/// `records()` and `par_records()` of `bytes` without an index, with chunks of about `target`
/// compressed bytes, must give the records of stock.
#[track_caller]
fn assert_reads_as_stock(label: &str, bytes: &[u8], targets: &[u64]) {
    let want = stock_records(bytes).1;
    let source: Arc<dyn ReadAt> = Arc::new(bytes.to_vec());
    for &target in targets {
        for threads in [1, 4] {
            let label = format!("{label}, chunks of {target} bytes, {threads} threads");
            let reader = ParallelReaderBuilder::from_source(Arc::clone(&source))
                .allow_unindexed(true)
                .threads(threads)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(target))
                .build()
                .unwrap();
            let got: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
            assert_same(&format!("records(), {label}"), &got, &want);
            let got: Vec<Record> = reader.par_records().collect::<io::Result<_>>().unwrap();
            assert_same(&format!("par_records(), {label}"), &got, &want);
        }
    }
}

#[test]
fn short_reads_without_an_index_are_those_of_stock() {
    assert_reads_as_stock("short reads", &small().bytes, &[1, 5_000, 512 * 1024]);
}

#[test]
fn long_reads_without_an_index_are_those_of_stock() {
    assert_reads_as_stock("long reads", long_reads(), &[60_000, 512 * 1024]);
}

#[test]
fn mixed_reads_without_an_index_are_those_of_stock() {
    for (label, fix) in [("mixed", fixture()), ("uncompressed", fixture_level0())] {
        assert_reads_as_stock(label, &fix.bytes, &[60_000, 512 * 1024]);
    }
}

#[test]
fn a_file_with_empty_blocks_reads_as_in_stock_without_an_index() {
    let bytes = with_empty_blocks(&small_blocks(&plain(600)));
    assert_reads_as_stock("empty blocks", &bytes, &[1, 300, 2_000]);
}

#[test]
fn a_file_without_an_end_marker_reads_as_in_stock_without_an_index() {
    let bytes = small_blocks(&plain(600));
    let bytes = bytes.strip_suffix(&BGZF_EOF[..]).unwrap_or(&bytes);
    assert_reads_as_stock("no end marker", bytes, &[1, 300, 2_000]);
}

#[test]
fn reads_the_search_does_not_take_for_records_are_those_of_stock() {
    let mut records = plain(200);
    records.extend(odd_mates(200));
    records.extend(plain(200));
    records.extend(odd_mates(200));
    assert_reads_as_stock("odd mates", &small_blocks(&records), &[1, 300, 2_000]);
    assert_reads_as_stock("only odd mates", &small_blocks(&odd_mates(300)), &[300]);
}

#[test]
fn a_file_with_a_header_only_has_no_records_without_an_index() {
    assert_reads_as_stock("no records", &write(&[]), &[1, 512 * 1024]);
}

#[test]
fn many_unmapped_reads_at_the_end_are_those_of_the_stock_query_unmapped() {
    let bytes = small_blocks(&plain(600));
    let index = build_bai_index(Cursor::new(&bytes)).unwrap();
    let mut stock = noodles_bam::io::Reader::new(Cursor::new(&bytes));
    stock.read_header().unwrap();
    let want: Vec<Record> = stock
        .query_unmapped(&index)
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_eq!(want.len(), 600);
    for target in [1, 300, 2_000] {
        for threads in [1, 4] {
            let source: Arc<dyn ReadAt> = Arc::new(bytes.clone());
            let reader = ParallelReaderBuilder::from_source(source)
                .index(Arc::new(BamIndex::Bai(index.clone())))
                .threads(threads)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(target))
                .build()
                .unwrap();
            let got: Vec<Record> = reader
                .query_unmapped()
                .unwrap()
                .collect::<io::Result<_>>()
                .unwrap();
            assert_same(
                &format!("chunks of {target} bytes, {threads} threads"),
                &got,
                &want,
            );
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Where two ranges meet, in every order of the jobs
// ---------------------------------------------------------------------------------------------

/// The jobs of a read of a file in ranges of `size` compressed bytes, to run one by one.
struct Jobs {
    reader: ParallelReader,
    file_len: u64,
    size: u64,
}

impl Jobs {
    fn new(bytes: &[u8], size: u64) -> Self {
        Self {
            reader: Source::new(bytes, u64::MAX).reader(1),
            file_len: bytes.len() as u64,
            size,
        }
    }

    /// Runs the jobs on this thread in the order that `order` gives for their number. Returns
    /// their records in file order up to the first error, and its kind.
    fn run(&self, order: fn(usize) -> Vec<usize>) -> (Vec<Record>, Option<io::ErrorKind>) {
        let reader = &self.reader;
        let end = VirtualPosition::new(self.file_len, 0).unwrap();
        let jobs = Arc::new(UnindexedJobs::new(
            reader.header(),
            reader.header_end(),
            end,
            self.file_len,
            self.size,
            self.size,
        ));
        let mut stream = reader
            .pull_factory(false, CancelToken::new())
            .stream()
            .unwrap();
        let mut parts = vec![(Vec::new(), None); jobs.len()];
        assert!(parts.len() > 3);
        for k in order(parts.len()) {
            let (records, error) = &mut parts[k];
            let end = UnindexedJob::new(&jobs, k).run(&mut stream, |raw| {
                records.push(raw_bytes_to_bam_record_owned(raw)?);
                Ok(true)
            });
            match end {
                Ok(end) => assert_eq!(end, ScanEnd::Done),
                Err(e) => *error = Some(e.kind()),
            }
        }
        let mut all = Vec::new();
        for (records, error) in parts {
            all.extend(records);
            if error.is_some() {
                return (all, error);
            }
        }
        (all, None)
    }

    /// For every range but the first: the start that the search finds, and the first record start
    /// of stock from there on.
    fn starts(&self, bytes: &[u8]) -> Vec<(Option<VirtualPosition>, Option<VirtualPosition>)> {
        let mut stock = noodles_bam::io::Reader::new(Cursor::new(bytes));
        stock.read_header().unwrap();
        let mut starts = Vec::new();
        let mut record = Record::default();
        loop {
            let start = stock.get_ref().virtual_position();
            if stock.read_record(&mut record).unwrap() == 0 {
                break;
            }
            starts.push(start);
        }
        let source = BlockSource::from_custom(Arc::new(bytes.to_vec()));
        let syncer = CutSyncer::new(self.reader.header(), &source, None);
        let len = self.file_len;
        let end = VirtualPosition::new(len, 0).unwrap();
        (starts[0].compressed()..len)
            .step_by(self.size as usize)
            .skip(1)
            .map(|c| {
                let found = syncer.sync(&mut SyncScratch::new(), c, len, end).unwrap();
                (found, starts.iter().copied().find(|s| s.compressed() >= c))
            })
            .collect()
    }
}

fn shuffled(n: usize) -> Vec<usize> {
    let mut rng = TestRng::new(0x0029_0002);
    let mut order: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        order.swap(i, rng.gen_range(i + 1));
    }
    order
}

type Order = (&'static str, fn(usize) -> Vec<usize>);

const ORDERS: [Order; 5] = [
    ("first to last", |n| (0..n).collect()),
    ("last to first", |n| (0..n).rev().collect()),
    ("even ones first", |n| {
        (0..n).step_by(2).chain((1..n).step_by(2)).collect()
    }),
    ("odd ones first", |n| {
        (1..n).step_by(2).chain((0..n).step_by(2)).collect()
    }),
    ("shuffled", shuffled),
];

#[test]
fn the_records_are_those_of_stock_in_every_order_of_the_jobs() {
    for (label, bytes, size) in [
        ("short reads", &small().bytes[..], 5_000),
        ("long reads", long_reads(), 100_000),
        ("mixed reads", &fixture().bytes, 100_000),
        ("uncompressed", &fixture_level0().bytes, 70_000),
    ] {
        let want = stock_records(bytes).1;
        let jobs = Jobs::new(bytes, size);
        for (order, f) in ORDERS {
            let (got, error) = jobs.run(f);
            assert_eq!(error, None, "{label}, {order}");
            assert_same(&format!("{label}, {order}"), &got, &want);
        }
    }
}

#[test]
fn records_before_a_start_that_the_search_finds_late_are_read_in_every_order_of_the_jobs() {
    let mut records = Vec::new();
    for _ in 0..6 {
        records.extend(plain(60));
        records.extend(odd_mates(60));
    }
    let bytes = small_blocks(&records);
    let jobs = Jobs::new(&bytes, 400);
    let late = |(found, stock): &(Option<_>, Option<_>)| found.is_some() && found > stock;
    let late = jobs.starts(&bytes).iter().filter(|s| late(s)).count();
    assert!(late > 5, "only {late} starts are found late");

    let want = stock_records(&bytes).1;
    for (order, f) in ORDERS {
        let (got, error) = jobs.run(f);
        assert_eq!(error, None, "{order}");
        assert_same(order, &got, &want);
    }
}

#[test]
fn ranges_without_a_start_are_read_in_every_order_of_the_jobs() {
    let bytes = small_blocks(&odd_mates(300));
    let jobs = Jobs::new(&bytes, 400);
    assert!(jobs.starts(&bytes).iter().all(|(found, _)| found.is_none()));

    let want = stock_records(&bytes).1;
    for (order, f) in ORDERS {
        let (got, error) = jobs.run(f);
        assert_eq!(error, None, "{order}");
        assert_same(order, &got, &want);
    }
}

/// The array of the one read holds reads as a BAM file does, so the search takes them for reads of
/// the file.
#[test]
fn a_start_inside_a_record_is_an_error_after_that_record_in_every_order_of_the_jobs() {
    let plain = write(&plain(200));
    let mut framed = Vec::new();
    bgzf::io::Reader::new(&plain[..])
        .read_to_end(&mut framed)
        .unwrap();
    let mut carrier = odd_mates(1).remove(0);
    carrier
        .data_mut()
        .insert(Tag::new(b'X', b'B'), Value::from(framed));
    let mut records = odd_mates(20);
    records.push(carrier);
    records.extend(odd_mates(20));
    let bytes = small_blocks(&records);
    let jobs = Jobs::new(&bytes, 400);
    let early = |(found, stock): &(Option<_>, Option<_>)| found.is_some() && found < stock;
    assert!(jobs.starts(&bytes).iter().any(early));

    let want = stock_records(&bytes).1;
    assert_eq!(want.len(), 41);
    for (order, f) in ORDERS {
        let (got, error) = jobs.run(f);
        assert_eq!(error, Some(io::ErrorKind::InvalidData), "{order}");
        assert_same(order, &got, &want[..21]);
    }
}
