//! 12T-vs-12T pull-iteration benchmark: stock `noodles_bgzf::MultithreadedReader` +
//! `noodles_bam::io::Reader::read_record` + filter vs `ParallelReader::raw_records()` /
//! `bam_records()` (iterator and `next_into` forms), all with the same filter.
//!
//! Usage: pull_bench <input.bam> [threads=12] [iters=5]
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. One section, rows are the printed labels.

// Measures the deprecated `bam_records()` / `next_into()` against their replacements.
#![allow(deprecated)]

use std::{env, fs::File, num::NonZero, sync::Arc};

use noodles_bam::{self as bam, Record};
use noodles_bam_par::{ParallelReader, RawRecord, RecordFilter, RecordRefExt};
use noodles_bam_par_benchmarks as bench;
use noodles_bgzf as bgzf;

fn raw_flags(raw: &[u8]) -> u64 {
    u64::from(u16::from_le_bytes([raw[14], raw[15]]))
}

/// Median in ms and result of the row `label`, or `None` when `BENCH_FILTER` skips it.
fn time<F: FnMut() -> std::io::Result<(u64, u64)>>(label: &str, iters: usize, f: F) -> std::io::Result<Option<(f64, (u64, u64))>> {
    if !bench::want(label) {
        return Ok(None);
    }
    let (ts, out) = bench::try_sample(iters, f)?;
    bench::record(label, &ts, format!("{} {}", out.0, out.1));
    Ok(Some((ts[ts.len() / 2], out)))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let args: Vec<String> = env::args().collect();
    let path = args.get(1).expect("usage: pull_bench <input.bam> [threads] [iters]").clone();
    let threads: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(5);
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let filter = RecordFilter::mapped_primary().min_mapq(20);
    let nz = NonZero::new(threads).unwrap();
    println!("=== Pull iteration {threads}T vs {threads}T (CRC32 ON, iters={iters}) ===\nInput: {path}");
    bench::section(format!("Pull iteration {threads}T vs {threads}T"));

    let stock_row = time("stock MultithreadedReader + read_record", iters, || {
        let f = File::open(&path)?;
        let mut reader = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(nz, f));
        reader.read_header()?;
        let mut rec = Record::default();
        let (mut cnt, mut sum) = (0u64, 0u64);
        while reader.read_record(&mut rec)? != 0 {
            if rec.matches_filter(filter) {
                cnt += 1;
                sum = sum.wrapping_add(u64::from(rec.flags().bits()));
            }
        }
        Ok((cnt, sum))
    })?;
    if let Some((stock_ms, stock)) = stock_row {
        println!("stock MultithreadedReader + read_record:   {stock_ms:8.1} ms  ({} matched)", stock.0);
    }

    let reader = ParallelReader::builder(&path)
        .allow_unindexed(true)
        .thread_pool(Arc::clone(&pool))
        .filter(filter)
        .build()?;

    let row = time("raw_records() iterator (owned RawRecord)", iters, || {
        let (mut cnt, mut sum) = (0u64, 0u64);
        for rec in reader.raw_records()? {
            let rec = rec?;
            cnt += 1;
            sum = sum.wrapping_add(raw_flags(rec.as_bytes()));
        }
        Ok((cnt, sum))
    })?;
    if let (Some((ms, out)), Some((stock_ms, stock))) = (row, stock_row) {
        assert_eq!(out, stock, "raw_records parity");
        println!("raw_records() iterator (owned RawRecord):  {ms:8.1} ms  ({:.2}x)", stock_ms / ms);
    }

    let row = time("raw_records().next_into (reused buffer)", iters, || {
        let (mut cnt, mut sum) = (0u64, 0u64);
        let mut it = reader.raw_records()?;
        let mut rec = RawRecord::default();
        while it.next_into(&mut rec)? {
            cnt += 1;
            sum = sum.wrapping_add(raw_flags(rec.as_bytes()));
        }
        Ok((cnt, sum))
    })?;
    if let (Some((ms, out)), Some((stock_ms, stock))) = (row, stock_row) {
        assert_eq!(out, stock, "raw_records next_into parity");
        println!("raw_records().next_into (reused buffer):   {ms:8.1} ms  ({:.2}x)", stock_ms / ms);
    }

    let row = time("bam_records() iterator (owned bam::Record)", iters, || {
        let (mut cnt, mut sum) = (0u64, 0u64);
        for rec in reader.bam_records()? {
            let rec = rec?;
            cnt += 1;
            sum = sum.wrapping_add(u64::from(rec.flags().bits()));
        }
        Ok((cnt, sum))
    })?;
    if let (Some((ms, out)), Some((stock_ms, stock))) = (row, stock_row) {
        assert_eq!(out, stock, "bam_records parity");
        println!("bam_records() iterator (owned bam::Record): {ms:8.1} ms  ({:.2}x)", stock_ms / ms);
    }

    let row = time("bam_records().next_into (reused Record)", iters, || {
        let (mut cnt, mut sum) = (0u64, 0u64);
        let mut it = reader.bam_records()?;
        let mut rec = Record::default();
        while it.next_into(&mut rec)? {
            cnt += 1;
            sum = sum.wrapping_add(u64::from(rec.flags().bits()));
        }
        Ok((cnt, sum))
    })?;
    if let (Some((ms, out)), Some((stock_ms, stock))) = (row, stock_row) {
        assert_eq!(out, stock, "bam_records next_into parity");
        println!("bam_records().next_into (reused Record):   {ms:8.1} ms  ({:.2}x)", stock_ms / ms);
    }
    Ok(())
}
