//! Focused 12T-vs-12T streaming benchmark: stock `noodles_bgzf::MultithreadedReader` +
//! `noodles_bam::io::Reader::read_record` + filter vs `noodles_bam_par::StreamReader` + filter,
//! over both a `File` and a real pipe (`cat input.bam |` -> `ChildStdout`).
//!
//! Usage: stream_bench <input.bam> [threads=12] [iters=5] [batch_blocks] [read_ahead]
//!
//! Exactly `iters` samples per row (no time budget: the timed region ends before the child is
//! waited for and the reader is dropped, which a closure-based sampler can't express). Sections
//! are `Streaming <t>T vs <t>T, <File|Pipe>`, rows `stock MultithreadedReader` and `StreamReader`.

use std::{
    env,
    fs::File,
    io::Read,
    num::NonZero,
    process::{Child, Command, Stdio},
    sync::Arc,
    time::Instant,
};

use noodles_bam::{self as bam, Record};
use noodles_bam_par::{RecordFilter, RecordRefExt, StreamReader};
use noodles_bam_par_benchmarks as bench;
use noodles_bgzf as bgzf;

enum Src {
    File,
    Pipe,
}

fn open(src: &Src, path: &str) -> std::io::Result<(Box<dyn Read + Send>, Option<Child>)> {
    match src {
        Src::File => Ok((Box::new(File::open(path)?), None)),
        Src::Pipe => {
            let mut child = Command::new("cat").arg(path).stdout(Stdio::piped()).spawn()?;
            let out = child.stdout.take().expect("piped stdout");
            Ok((Box::new(out), Some(child)))
        }
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let args: Vec<String> = env::args().collect();
    let path = args.get(1).expect("usage: stream_bench <input.bam> [threads] [iters] [batch_blocks] [read_ahead]");
    let threads: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(5);
    let batch_blocks: Option<usize> = args.get(4).and_then(|s| s.parse().ok()).filter(|&n| n > 0);
    let read_ahead: Option<usize> = args.get(5).and_then(|s| s.parse().ok()).filter(|&n| n > 0);

    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let filter = RecordFilter::mapped_primary().min_mapq(20);
    let nz = NonZero::new(threads).unwrap();
    println!(
        "=== Streaming {threads}T vs {threads}T (CRC32 ON, iters={iters}, batch_blocks={batch_blocks:?}, read_ahead={read_ahead:?}) ===\nInput: {path}"
    );

    for (name, src) in [("File", Src::File), ("Pipe", Src::Pipe)] {
        bench::section(format!("Streaming {threads}T vs {threads}T, {name}"));
        let run_stock = bench::want("stock MultithreadedReader");
        let run_par = bench::want("StreamReader");
        let mut stock_t = bench::Samples::default();
        let mut stock_cnt = 0u64;
        let mut stock_sum = 0u64;
        for _ in 0..if run_stock { iters } else { 0 } {
            let count = bench::Count::start();
            let t0 = Instant::now();
            let (r, child) = open(&src, path)?;
            let mut reader = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(nz, r));
            reader.read_header()?;
            let mut rec = Record::default();
            let (mut cnt, mut sum) = (0u64, 0u64);
            while reader.read_record(&mut rec)? != 0 {
                if rec.matches_filter(filter) {
                    cnt += 1;
                    sum = sum.wrapping_add(rec.flags().bits() as u64);
                }
            }
            stock_t.push(t0.elapsed().as_secs_f64() * 1e3, count.stop());
            if let Some(mut c) = child {
                c.wait()?;
            }
            stock_cnt = cnt;
            stock_sum = sum;
        }

        let mut par_t = bench::Samples::default();
        let mut par_cnt = 0u64;
        let mut par_sum = 0u64;
        for _ in 0..if run_par { iters } else { 0 } {
            let count = bench::Count::start();
            let t0 = Instant::now();
            let (r, child) = open(&src, path)?;
            let mut b = StreamReader::builder().thread_pool(Arc::clone(&pool)).filter(filter);
            if let Some(n) = batch_blocks {
                b = b.batch_blocks(n);
            }
            if let Some(n) = read_ahead {
                b = b.read_ahead_batches(n);
            }
            let mut sr = b.build(r)?;
            let (mut cnt, mut sum) = (0u64, 0u64);
            sr.for_each_record(|rec| {
                cnt += 1;
                sum = sum.wrapping_add(rec.flags().bits() as u64);
                Ok(())
            })?;
            par_t.push(t0.elapsed().as_secs_f64() * 1e3, count.stop());
            drop(sr);
            if let Some(mut c) = child {
                c.wait()?;
            }
            par_cnt = cnt;
            par_sum = sum;
        }
        if run_stock {
            bench::record("stock MultithreadedReader", &stock_t, format!("{stock_cnt} {stock_sum}"));
        }
        if run_par {
            bench::record("StreamReader", &par_t, format!("{par_cnt} {par_sum}"));
        }
        if run_stock && run_par {
            assert_eq!((par_cnt, par_sum), (stock_cnt, stock_sum), "{name}: parity mismatch");
            let (s, p) = (bench::median(&stock_t), bench::median(&par_t));
            println!(
                "[{name}] {stock_cnt} matched | stock MultithreadedReader: {s:8.1} ms | StreamReader: {p:8.1} ms | {:.2}x",
                s / p
            );
        }
    }
    Ok(())
}
