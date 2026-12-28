//! Unindexed whole-file read of a long-read BAM: chunk count and 12T scan time of
//! `ParallelReader` (`allow_unindexed`) + `par_fold_records` counting, the pull iterator (all
//! records, and the time to its first one) and `par_records`, vs stock
//! `noodles_bgzf::MultithreadedReader` (same worker count) + `read_record`.
//!
//! Usage: longread_bench <input.bam> [threads=12] [iters=5]
//!
//! `iters` is the least number of samples per row, except the first-record row, which takes exactly
//! `4 * iters` (its timed region ends before the iterator is dropped and its jobs have stopped,
//! which a closure-based sampler can't express). The time budget and the row output are described
//! in the package's `src/lib.rs`.
//! One section, rows are the printed labels.

// Measures the deprecated `next_into()` of `raw_records()`.
#![allow(deprecated)]

use std::{env, fs::File, num::NonZero, sync::Arc, time::Instant};

use noodles_bam::{self as bam, Record};
use noodles_bam_par::ParallelReader;
use noodles_bam_par_benchmarks as bench;
use noodles_bgzf as bgzf;
use rayon::prelude::*;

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

    let reader = ParallelReader::builder(&path).allow_unindexed(true).thread_pool(Arc::clone(&pool)).build()?;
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
    Ok(())
}
