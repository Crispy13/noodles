//! Round 29: whole-file reading without an index searches for the start of a chunk in the job
//! that reads the chunk, not for all chunks before the first record.
//!
//! Round 35: the size of the jobs follows the size of the records, not that of the file.
//!
//! The expected records come from stock `noodles-bam`'s linear scan of the same bytes.

use std::{
    io::{Read, Write as _},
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
    unindexed_jobs::{JobSizer, UnindexedJob, UnindexedJobs},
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

/// 20,000 mapped reads of 150 bases, about 2 MB as a BAM file.
pub(super) fn short_reads() -> &'static [u8] {
    static BYTES: OnceLock<Vec<u8>> = OnceLock::new();
    BYTES.get_or_init(|| {
        let mut rng = TestRng::new(0x0035_0001);
        let records: Vec<RecordBuf> = (0..20_000)
            .map(|i| {
                let bases = (0..150)
                    .map(|_| b"ACGT"[rng.gen_range(4)])
                    .collect::<Vec<_>>();
                let qual = (0..150)
                    .map(|_| [2, 12, 23, 37][rng.gen_range(4)])
                    .collect::<Vec<_>>();
                RecordBuf::builder()
                    .set_name(format!("short_{i}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(1 + i).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar([Op::new(Kind::Match, 150)].into_iter().collect())
                    .set_sequence(Sequence::from(bases))
                    .set_quality_scores(QualityScores::from(qual))
                    .build()
            })
            .collect();
        write(&records)
    })
}

/// A file with the records of another one, repeated, that takes no memory for the copies. It
/// counts the bytes read from it.
pub(super) struct Repeated {
    /// The header, in blocks of its own.
    pub(super) header: Vec<u8>,
    /// The records, in blocks of their own.
    pub(super) records: Vec<u8>,
    copies: u64,
    read: AtomicU64,
}

impl Repeated {
    /// The records of `bytes` as often as it takes for `len` bytes.
    pub(super) fn new(bytes: &[u8], len: u64) -> Arc<Self> {
        let inflate = |bytes: &[u8]| {
            let mut data = Vec::new();
            bgzf::io::Reader::new(bytes).read_to_end(&mut data).unwrap();
            data
        };
        let header = write(&[]);
        let mut writer = bgzf::io::Writer::new(Vec::new());
        writer
            .write_all(&inflate(bytes)[inflate(&header).len()..])
            .unwrap();
        let without_marker = |bytes: Vec<u8>| bytes.strip_suffix(&BGZF_EOF[..]).unwrap().to_vec();
        let records = without_marker(writer.finish().unwrap());
        Arc::new(Self {
            header: without_marker(header),
            copies: len.div_ceil(records.len() as u64),
            records,
            read: AtomicU64::new(0),
        })
    }

    pub(super) fn builder(self: &Arc<Self>, threads: usize) -> ParallelReaderBuilder {
        ParallelReaderBuilder::from_source(Arc::clone(self) as Arc<dyn ReadAt>).threads(threads)
    }

    pub(super) fn reader(self: &Arc<Self>, threads: usize) -> ParallelReader {
        self.builder(threads).build().unwrap()
    }

    /// The compressed bytes from the first record to the end of the file.
    pub(super) fn span(&self) -> u64 {
        self.len() - self.header.len() as u64
    }

    /// The most data that the blocks starting in `window` bytes of the records hold.
    fn most_data(&self, window: usize) -> usize {
        let twice = self.records.repeat(2);
        let blocks: Vec<(usize, usize)> = bgzf_blocks(&twice)
            .into_iter()
            .map(|(at, len)| {
                let size = &twice[at + len - 4..at + len];
                (at, u32::from_le_bytes(size.try_into().unwrap()) as usize)
            })
            .collect();
        blocks
            .iter()
            .map(|&(from, _)| {
                blocks
                    .iter()
                    .filter(|(at, _)| (from..from + window).contains(at))
                    .map(|(_, size)| size)
                    .sum()
            })
            .max()
            .unwrap()
    }
}

impl ReadAt for Repeated {
    fn len(&self) -> u64 {
        let records = self.records.len() as u64 * self.copies;
        self.header.len() as u64 + records + BGZF_EOF.len() as u64
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        let header = self.header.len() as u64;
        let records = self.records.len() as u64;
        let n = if offset < header {
            self.header.read_at(offset, buf)?
        } else if (offset - header) / records < self.copies {
            self.records.read_at((offset - header) % records, buf)?
        } else {
            BGZF_EOF
                .to_vec()
                .read_at(offset - header - records * self.copies, buf)?
        };
        self.read.fetch_add(n as u64, Ordering::SeqCst);
        Ok(n)
    }
}

pub(super) const LARGE: u64 = 5_000_000_000;
pub(super) const KIB: u64 = 1024;
pub(super) const MIB: u64 = 1024 * 1024;

// ---------------------------------------------------------------------------------------------
// The size of the jobs
// ---------------------------------------------------------------------------------------------

#[test]
fn a_job_of_a_large_file_of_short_reads_is_small() {
    let file = Repeated::new(short_reads(), LARGE);
    let want = stock_records(short_reads()).1;
    let mut longest = 0;
    let reader = file.reader(4);
    let mut records = reader.raw_records().unwrap();
    for (i, want) in want.iter().cycle().take(4 * want.len()).enumerate() {
        let got = records.next().unwrap().unwrap();
        assert_eq!(&got.to_bam_record().unwrap(), want, "record {i}");
        longest = longest.max(got.as_bytes().len());
    }
    let limit = file.most_data(512 * 1024) + 64 * 1024 + longest;
    assert!(
        records.max_slab_len() <= limit,
        "a job holds {} bytes of records, expected at most {limit}",
        records.max_slab_len()
    );
}

#[test]
fn the_first_record_of_a_large_file_comes_after_a_small_part_of_it() {
    let file = Repeated::new(short_reads(), LARGE);
    let reader = file.reader(1);
    file.read.store(0, Ordering::SeqCst);
    let mut records = reader.raw_records().unwrap();
    records.next().unwrap().unwrap();
    // Three jobs at most: one that runs, one in the queue and one more after the first is taken.
    let read = file.read.load(Ordering::SeqCst);
    assert!(read <= 3 * MIB, "read {read} bytes");
}

/// 64 reads of 280 to 300 kb take more than 4 MiB. The three jobs that one thread starts
/// before the first of them has returned its records are of one range.
#[test]
fn jobs_of_long_reads_cover_eight_ranges_once_their_size_is_known() {
    let file = Repeated::new(long_reads(), 30_000_000);
    let reader = file.reader(1);
    let mut records = reader.raw_records().unwrap();
    assert_eq!(records.by_ref().count() as u64, 24 * file.copies);
    let ranges = file.span().div_ceil(512 * KIB);
    assert_eq!(
        records.jobs_dispatched() as u64,
        3 + (ranges - 3).div_ceil(8)
    );
}

#[test]
fn the_next_job_covers_the_ranges_that_64_records_take() {
    for (jobs, want) in [
        (&[][..], 1),
        (&[(1, 5_000)], 1),
        (&[(1, 64)], 1),
        (&[(1, 63)], 2),
        (&[(1, 27)], 3),
        (&[(1, 27), (3, 81)], 3),
        (&[(1, 8)], 8),
        (&[(1, 2), (1, 0), (1, 1)], 8),
        (&[(1, 0)], 8),
    ] {
        let mut sizer = JobSizer::default();
        for &(ranges, records) in jobs {
            sizer.add(ranges, records);
        }
        assert_eq!(sizer.next(8), want, "after {jobs:?}");
        assert_eq!(sizer.next(1), 1, "after {jobs:?}, one range at most");
    }
}

#[test]
fn jobs_of_short_reads_cover_one_range_also_if_a_filter_drops_every_read() {
    let file = Repeated::new(short_reads(), 10_000_000);
    let ranges = file.span().div_ceil(512 * KIB);
    let all = 20_000 * file.copies;
    let none = RecordFilter::default().require_flags(Flags::UNMAPPED);
    for (filter, want) in [(RecordFilter::default(), all), (none, 0)] {
        let reader = file.builder(1).filter(filter).build().unwrap();
        let mut records = reader.raw_records().unwrap();
        assert_eq!(records.by_ref().count() as u64, want);
        assert_eq!(records.jobs_dispatched() as u64, ranges, "{want} records");
    }
}

#[test]
fn target_chunk_bytes_limits_the_jobs_of_long_reads() {
    let file = Repeated::new(long_reads(), 30_000_000);
    for (target, want) in [
        (200_000, file.span().div_ceil(200_000)),
        (512 * KIB, file.span().div_ceil(512 * KIB)),
        (MIB, 3 + (file.span().div_ceil(512 * KIB) - 3).div_ceil(2)),
    ] {
        let config = PlanConfig::default().with_target_chunk_bytes(target);
        let reader = file.builder(1).plan_config(config).build().unwrap();
        let mut records = reader.raw_records().unwrap();
        assert_eq!(records.by_ref().count() as u64, 24 * file.copies);
        assert_eq!(records.jobs_dispatched() as u64, want, "target {target}");
    }
}

/// Eight jobs per thread, of 512 KiB to 4 MiB. From 2 GiB on they are a 512th of the file, up to
/// 8 MiB, as before round 35.
#[test]
fn par_records_reads_a_file_without_an_index_in_jobs_that_suit_its_size() {
    for (len, threads, size) in [
        (10_000_000, 4, |_| 512 * KIB),
        (64_000_000, 4, |span: u64| span.div_ceil(32)),
        (64_000_000, 1, |_| 4 * MIB),
        (3_000_000_000, 4, |span: u64| span.div_ceil(512)),
        (LARGE, 4, |_| 8 * MIB),
    ] as [(u64, usize, fn(u64) -> u64); 5]
    {
        let file = Repeated::new(short_reads(), len);
        let reader = file.reader(threads);
        assert_eq!(
            reader.par_records().file_jobs() as u64,
            file.span().div_ceil(size(file.span())),
            "{len} bytes, {threads} threads"
        );
    }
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
    let targets = [60_000, 512 * KIB, 4 * MIB];
    assert_reads_as_stock("long reads", long_reads(), &targets);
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

    /// Runs jobs of `sizes` ranges (repeated) on this thread in the order that `order` gives for
    /// their number. Returns their records in file order up to the first error, and its kind.
    fn run(
        &self,
        sizes: &[usize],
        order: impl FnOnce(usize) -> Vec<usize>,
    ) -> (Vec<Record>, Option<io::ErrorKind>) {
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
        let mut to_run = Vec::new();
        let mut k = 0;
        for &n in sizes.iter().cycle() {
            if k >= jobs.len() {
                break;
            }
            to_run.push(UnindexedJob::new(&jobs, k, n));
            k += n;
        }
        let mut results = vec![(Vec::new(), None); to_run.len()];
        for i in order(results.len()) {
            let (records, error) = &mut results[i];
            let end = to_run[i].run(&mut stream, |raw| {
                records.push(raw_bytes_to_bam_record_owned(raw)?);
                Ok(true)
            });
            match end {
                Ok(end) => assert_eq!(end, ScanEnd::Done),
                Err(e) => *error = Some(e.kind()),
            }
        }
        let mut all = Vec::new();
        for (records, error) in results {
            all.extend(records);
            if error.is_some() {
                return (all, error);
            }
        }
        (all, None)
    }

    /// Runs the jobs in all [`SIZES`] and [`ORDERS`]: they must give the records `want`, and then
    /// the error `error`.
    #[track_caller]
    fn assert_in_every_order(&self, label: &str, want: &[Record], error: Option<io::ErrorKind>) {
        for sizes in SIZES {
            for (order, f) in ORDERS {
                let label = format!("{label}, jobs of {sizes:?} ranges, {order}");
                let (got, got_error) = self.run(sizes, |n| {
                    assert!(n > 3, "{label}: only {n} jobs");
                    f(n)
                });
                assert_eq!(got_error, error, "{label}");
                assert_same(&label, &got, want);
            }
        }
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
    shuffle(&mut TestRng::new(0x0029_0002), n)
}

fn shuffle(rng: &mut TestRng, n: usize) -> Vec<usize> {
    let mut order: Vec<usize> = (0..n).collect();
    for i in (1..n).rev() {
        order.swap(i, rng.gen_range(i + 1));
    }
    order
}

/// The numbers of ranges of the jobs, repeated.
const SIZES: [&[usize]; 2] = [&[1], &[1, 4, 2, 1, 1, 7, 3]];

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
        jobs.assert_in_every_order(label, &want, None);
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
    jobs.assert_in_every_order("late starts", &want, None);
}

#[test]
fn ranges_without_a_start_are_read_in_every_order_of_the_jobs() {
    let bytes = small_blocks(&odd_mates(300));
    let jobs = Jobs::new(&bytes, 400);
    assert!(jobs.starts(&bytes).iter().all(|(found, _)| found.is_none()));

    let want = stock_records(&bytes).1;
    jobs.assert_in_every_order("no starts", &want, None);
}

/// Files where the search finds the first record of a range, a later one or none, read in jobs of
/// random sizes in a random order.
#[test]
fn random_jobs_in_a_random_order_give_the_records_of_stock() {
    for seed in 0x0035_1000..0x0035_1080 {
        let mut rng = TestRng::new(seed);
        let mut records = Vec::new();
        for _ in 0..1 + rng.gen_range(8) {
            let n = 1 + rng.gen_range(80);
            records.extend(if rng.gen_range(2) == 0 {
                plain(n)
            } else {
                odd_mates(n)
            });
        }
        let bytes = small_blocks(&records);
        let range = 100 + rng.gen_range(1_500) as u64;
        let sizes: Vec<usize> = (0..1 + rng.gen_range(6))
            .map(|_| 1 + rng.gen_range(8))
            .collect();
        let label = format!("seed {seed:#x}, jobs of {sizes:?} ranges of {range} bytes");
        let (got, error) = Jobs::new(&bytes, range).run(&sizes, |n| shuffle(&mut rng, n));
        assert_eq!(error, None, "{label}");
        assert_same(&label, &got, &stock_records(&bytes).1);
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
    jobs.assert_in_every_order("early start", &want[..21], Some(io::ErrorKind::InvalidData));
}
