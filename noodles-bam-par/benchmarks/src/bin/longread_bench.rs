//! Unindexed whole-file read of a BAM (long reads, and short reads as the program `short` of
//! `bench_cycle.sh`): chunk count and 12T scan time of `ParallelReader` + `par_fold_records`
//! counting, the pull iterator (all records, and the time to its first one) and `par_records`, vs
//! stock `noodles_bgzf::MultithreadedReader` (same worker count) + `read_record`. An index next to
//! the input is not used.
//!
//! The second section reads the first part of a file of at least 5 GB: the records of the input,
//! repeated ([`Repeated`]), so it takes no more disk space or memory than the input. Only the time
//! to the last record of that part is measured, not the end of the jobs that read ahead. The two
//! ordered calls at the end of the section read the whole of that file: they search it for all their
//! chunks first.
//!
//! Usage: longread_bench <input.bam> [threads=12] [iters=5]
//!
//! `iters` is the least number of samples per row (3 at most for the whole large file), except the
//! first-record row, which takes exactly `4 * iters` (its timed region ends before the iterator is dropped and its jobs have stopped,
//! which a closure-based sampler can't express). The time budget and the row output are described
//! in the package's `src/lib.rs`.
//! Rows are the printed labels.

// Measures the deprecated `next_into()` of `raw_records()`.
#![allow(deprecated)]

use std::{
    env,
    fs::File,
    io::{self, Read},
    num::NonZero,
    os::unix::fs::FileExt,
    sync::Arc,
    time::Instant,
};

use noodles_bam::{self as bam, Record};
use noodles_bam_par::{ParallelReader, ParallelReaderBuilder, ParallelWriter, RawRecord, ReadAt};
use noodles_bam_par_benchmarks as bench;
use noodles_bgzf::{self as bgzf, VirtualPosition};
use rayon::prelude::*;

/// The size that a repeated file has at least.
const LARGE_FILE_BYTES: u64 = 5_000_000_000;
/// How many copies of the records of such a file are read.
const COPIES_READ: u64 = 4;
/// The length of the BGZF end marker.
const EOF_MARKER_BYTES: u64 = 28;

/// A BAM file whose records are repeated, without the copies being anywhere.
struct Repeated {
    file: File,
    /// Where the records start (at the start of a BGZF block) and end in `file`.
    records: std::ops::Range<u64>,
    copies: u64,
}

impl Repeated {
    /// Repeats the records of the file at `path`, which start at `start`.
    fn new(path: &str, start: VirtualPosition) -> io::Result<Self> {
        let file = File::open(path)?;
        assert_eq!(start.uncompressed(), 0, "the first record must start a block");
        let records = start.compressed()..file.metadata()?.len() - EOF_MARKER_BYTES;
        let copies = LARGE_FILE_BYTES.div_ceil(records.end - records.start);
        Ok(Self { file, records, copies })
    }

    /// Where `offset` is in `file`, and up to which offset the bytes after it follow there.
    fn locate(&self, offset: u64) -> (u64, u64) {
        let size = self.records.end - self.records.start;
        let copies_end = self.records.start + size * self.copies;
        if offset < self.records.start {
            (offset, self.records.start)
        } else if offset < copies_end {
            let (copy, at) = ((offset - self.records.start) / size, (offset - self.records.start) % size);
            (self.records.start + at, self.records.start + (copy + 1) * size)
        } else {
            (self.records.end + (offset - copies_end), copies_end + EOF_MARKER_BYTES)
        }
    }
}

impl ReadAt for Repeated {
    fn len(&self) -> u64 {
        self.records.start + (self.records.end - self.records.start) * self.copies + EOF_MARKER_BYTES
    }

    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        let (at, end) = self.locate(offset);
        let n = (buf.len() as u64).min(end.saturating_sub(offset)) as usize;
        self.file.read_at(&mut buf[..n], at)
    }
}

/// Reads a [`Repeated`] file from its start, for stock.
struct Sequential {
    source: Arc<Repeated>,
    pos: u64,
}

impl Read for Sequential {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.source.read_at(self.pos, buf)?;
        self.pos += n as u64;
        Ok(n)
    }
}

/// Runs `f`, which returns a sample that it timed itself, `n` times.
fn self_timed(n: usize, mut f: impl FnMut() -> io::Result<(f64, Option<u64>)>) -> io::Result<bench::Samples> {
    let mut samples = bench::Samples::default();
    for _ in 0..n {
        let (ms, count) = f()?;
        samples.push(ms, count);
    }
    samples.sort();
    Ok(samples)
}

/// The second section. `small` reads the input, whose records it repeats.
fn large_file(path: &str, small: &ParallelReader, pool: &Arc<rayon::ThreadPool>, iters: usize) -> io::Result<()> {
    let threads = pool.current_num_threads();
    bench::section(format!("Start of a file of at least 5 GB {threads}T"));
    let stock_label = "stock MultithreadedReader + read_record";
    let first_label = "raw_records() to the first record";
    let next_label = "bam-par raw_records().next_into";
    let ordered_label = "bam-par par_chunks_ordered, the whole file";
    let filter_label = "bam-par par_filter_to_writer, the whole file";
    if !bench::want_any([stock_label, first_label, next_label, ordered_label, filter_label]) {
        return Ok(());
    }
    let source = Arc::new(Repeated::new(path, small.header_end())?);
    let per_copy = small.par_fold_records(|| 0u64, |acc, _| { *acc += 1; Ok(()) })?.iter().sum::<u64>();
    let n = per_copy * COPIES_READ;
    let n_all = per_copy * source.copies;
    println!(
        "=== The first {COPIES_READ} of {} copies of these records in a file of {:.1} GB {threads}T ===",
        source.copies,
        source.len() as f64 / 1e9
    );

    if bench::want(stock_label) {
        let ts = self_timed(iters, || {
            let (count, t0) = (bench::Count::start(), Instant::now());
            let input = Sequential { source: Arc::clone(&source), pos: 0 };
            let workers = NonZero::new(threads).unwrap();
            let mut r = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(workers, input));
            r.read_header()?;
            let mut rec = Record::default();
            for _ in 0..n {
                assert_ne!(r.read_record(&mut rec)?, 0);
            }
            Ok((t0.elapsed().as_secs_f64() * 1e3, count.stop()))
        })?;
        bench::record(stock_label, &ts, n);
        println!("{stock_label}: {:8.1} ms  ({n} records)", ts[ts.len() / 2]);
    }

    let reader = ParallelReaderBuilder::from_source(source).thread_pool(Arc::clone(pool)).build()?;
    for (label, n, iters) in [(first_label, 1, 4 * iters), (next_label, n, iters)] {
        if !bench::want(label) {
            continue;
        }
        let ts = self_timed(iters, || {
            let (count, t0) = (bench::Count::start(), Instant::now());
            let mut it = reader.raw_records()?;
            let mut rec = RawRecord::default();
            for _ in 0..n {
                assert!(it.next_into(&mut rec)?);
            }
            let sample = (t0.elapsed().as_secs_f64() * 1e3, count.stop());
            drop(it);
            // The dropped iterator's jobs stop early; wait until every thread is free again.
            pool.broadcast(|_| ());
            Ok(sample)
        })?;
        bench::record(label, &ts, n);
        println!("{label}: {:8.1} ms  ({n} records)", ts[ts.len() / 2]);
    }

    if bench::want(ordered_label) {
        let (ts, count) = bench::try_sample(iters.min(3), || {
            let mut total = 0u64;
            reader.par_chunks_ordered(
                2 * threads,
                || (),
                |_, stream| {
                    let mut n = 0u64;
                    stream.for_each_record(|_| { n += 1; Ok(()) })?;
                    Ok(n)
                },
                |_, n| { total += n; Ok(()) },
            )?;
            Ok::<_, io::Error>(total)
        })?;
        assert_eq!(count, n_all);
        bench::record(ordered_label, &ts, count);
        println!("{ordered_label}: {:8.1} ms  ({count} records)", ts[ts.len() / 2]);
    }
    if bench::want(filter_label) {
        let (ts, count) = bench::try_sample(iters.min(3), || {
            let mut writer = ParallelWriter::builder().thread_pool(Arc::clone(pool)).build(io::sink())?;
            writer.write_header(reader.header())?;
            let kept = reader.par_filter_to_writer(&mut writer, |_| Ok(true))?;
            writer.finish()?;
            Ok::<_, io::Error>(kept)
        })?;
        assert_eq!(count, n_all);
        bench::record(filter_label, &ts, count);
        println!("{filter_label}: {:8.1} ms  ({count} records)", ts[ts.len() / 2]);
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let args: Vec<String> = env::args().collect();
    let path = args.get(1).expect("usage: longread_bench <input.bam> [threads] [iters]").clone();
    let threads: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(5);
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let nz = NonZero::new(threads).unwrap();
    println!("=== Long-read unindexed scan {threads}T vs {threads}T (iters={iters}) ===\nInput: {path} ({:.1} MiB)", std::fs::metadata(&path)?.len() as f64 / 1048576.0);

    bench::section(format!("Long-read unindexed scan {threads}T vs {threads}T"));
    let stock_label = "stock MultithreadedReader + read_record";
    let mut stock = None;
    if bench::want(stock_label) {
        let (ts, n) = bench::try_sample(iters, || {
            let f = File::open(&path)?;
            let mut r = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(nz, f));
            r.read_header()?;
            let mut rec = Record::default();
            let mut n = 0u64;
            while r.read_record(&mut rec)? != 0 {
                n += 1;
            }
            Ok::<u64, std::io::Error>(n)
        })?;
        bench::record(stock_label, &ts, n);
        let stock_ms = ts[ts.len() / 2];
        println!("stock MultithreadedReader + read_record: {stock_ms:8.1} ms  ({n} records)");
        stock = Some((stock_ms, n));
    }

    let reader = ParallelReader::builder(&path).ignore_index(true).thread_pool(Arc::clone(&pool)).build()?;
    let fold_label = "bam-par unindexed par_fold_records";
    if bench::want(fold_label) {
        let (ts, (chunks, n_rec)) = bench::try_sample(iters, || {
            let parts = reader.par_fold_records(|| 0u64, |acc, _| { *acc += 1; Ok(()) })?;
            Ok::<_, std::io::Error>((parts.len(), parts.iter().sum::<u64>()))
        })?;
        // `chunks` is not in the check: the plan may change between builds on purpose.
        bench::record(fold_label, &ts, n_rec);
        let ms = ts[ts.len() / 2];
        if let Some((stock_ms, stock_n)) = stock {
            assert_eq!(n_rec, stock_n, "record count parity");
            println!("bam-par unindexed par_fold_records:      {ms:8.1} ms  ({:.2}x)  chunks={chunks}", stock_ms / ms);
        } else {
            println!("bam-par unindexed par_fold_records:      {ms:8.1} ms  chunks={chunks}");
        }
    }

    // The pull iterator: the time from the call to the first record, then the whole file.
    let first_label = "raw_records() to the first record";
    if bench::want(first_label) {
        let mut first_ts = bench::Samples::default();
        for _ in 0..4 * iters {
            let count = bench::Count::start();
            let t0 = Instant::now();
            let mut it = reader.raw_records()?;
            let first = it.next().transpose()?;
            first_ts.push(t0.elapsed().as_secs_f64() * 1e3, count.stop());
            assert!(first.is_some());
            drop(it);
            // The dropped iterator's jobs stop early; wait until every thread is free again.
            pool.broadcast(|_| ());
        }
        first_ts.sort();
        bench::record(first_label, &first_ts, "");
        println!("  raw_records() to the first record:     {:8.1} ms", first_ts[first_ts.len() / 2]);
    }
    let next_label = "bam-par raw_records().next_into";
    if bench::want(next_label) {
        let (ts, n) = bench::try_sample(iters, || {
            let mut n = 0u64;
            let mut it = reader.raw_records()?;
            let mut rec = noodles_bam_par::RawRecord::default();
            while it.next_into(&mut rec)? {
                n += 1;
            }
            if let Some((_, stock_n)) = stock {
                assert_eq!(n, stock_n);
            }
            Ok::<u64, std::io::Error>(n)
        })?;
        bench::record(next_label, &ts, n);
        let ms = ts[ts.len() / 2];
        match stock {
            Some((stock_ms, _)) => println!("bam-par raw_records().next_into:         {ms:8.1} ms  ({:.2}x)", stock_ms / ms),
            None => println!("bam-par raw_records().next_into:         {ms:8.1} ms"),
        }
    }
    let par_label = "bam-par par_records()";
    if bench::want(par_label) {
        let (ts, n) = bench::try_sample(iters, || {
            reader.par_records().map(|r| r.map(|_| 1u64)).try_reduce(|| 0, |a, b| Ok(a + b))
        })?;
        bench::record(par_label, &ts, n);
        let ms = ts[ts.len() / 2];
        match stock {
            Some((stock_ms, stock_n)) => {
                assert_eq!(n, stock_n);
                println!("bam-par par_records():                   {ms:8.1} ms  ({:.2}x)", stock_ms / ms);
            }
            None => println!("bam-par par_records():                   {ms:8.1} ms"),
        }
    }
    large_file(&path, &reader, &pool, iters)?;
    Ok(())
}
