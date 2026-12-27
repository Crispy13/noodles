//! 1 Mbp single-region queries at a chosen thread count: the default config (adaptive chunk
//! target) against an explicit 4 MiB + 1 byte target, which reproduces the old fixed 4 MiB plan.
//! Also checks that both configs return identical results.
//!
//! Usage: one_mbp_bench <input.bam> <out_dir> [threads=12] [iters=7]
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. Sections are `30 x 1 Mbp, <config>`, rows the
//! measured operation.
use std::{env, hint::black_box, io, sync::{Arc, atomic::{AtomicU64, Ordering}}};
use noodles_bam_par::{ParallelReader, ParallelWriter, PlanConfig, RecordFilter};
use noodles_bam_par_benchmarks as bench;
use noodles_core::{Position, Region};

/// Samples `f` after a warm-up call; returns the sorted times in ms and the last result.
fn med<T>(iters: usize, mut f: impl FnMut() -> io::Result<T>) -> io::Result<(bench::Samples, T)> {
    f()?;
    bench::try_sample(iters, f)
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let a: Vec<String> = env::args().collect();
    if a.len() < 3 {
        eprintln!("usage: one_mbp_bench <input.bam> <out_dir> [threads=12] [iters=7]");
        std::process::exit(2);
    }
    let path = a[1].clone();
    let out_dir = a[2].clone();
    let threads: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = a.get(4).and_then(|s| s.parse().ok()).unwrap_or(7);
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let idx = Arc::new(noodles_bam_par::discover_associated_index(&path)?.unwrap());
    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = move || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x as usize };
    let l = 1_000_000usize;
    let rs: Vec<Region> = (0..30).map(|_| { let s = 60_001 + rnd() % (64_274_006 - l); Region::new("chr20", Position::new(s).unwrap()..=Position::new(s + l).unwrap()) }).collect();
    println!("30 x 1 Mbp, {threads} threads, median of {iters} (ms, total for 30 regions)");
    let mut results = Vec::new();
    let all_ran = std::cell::Cell::new(true);
    for (label, plan) in [("old (explicit 4 MiB+1)", PlanConfig::default().with_target_chunk_bytes(4 * 1024 * 1024 + 1)), ("default (adaptive)", PlanConfig::default())] {
        bench::section(format!("30 x 1 Mbp, {label}"));
        let rows = ["par_depth", "pileup", "par_query_fold", "par_query_to_writer 10 regions"];
        if !bench::want_any(rows) { all_ran.set(false); continue; }
        let r = ParallelReader::builder(&path).index(Arc::clone(&idx)).thread_pool(Arc::clone(&pool)).filter(RecordFilter::mapped_primary()).plan_config(plan).build()?;
        let (mut d, mut p, mut q) = (None, None, None);
        if bench::want(rows[0]) {
            let (ts, dsum) = med(iters, || { let mut s = 0u64; for g in &rs { s += r.par_depth(g)?.iter().map(|&v| u64::from(v)).sum::<u64>(); } Ok(s) })?;
            bench::record(rows[0], &ts, dsum);
            d = Some((ts[ts.len() / 2], dsum));
        }
        if bench::want(rows[1]) {
            let (ts, psum) = med(iters, || { let c = AtomicU64::new(0); for g in &rs { r.pileup(g).skip_empty(true).for_each(|col| { c.fetch_add(col.depth() as u64, Ordering::Relaxed); Ok(()) })?; } Ok(c.into_inner()) })?;
            bench::record(rows[1], &ts, psum);
            p = Some((ts[ts.len() / 2], psum));
        }
        if bench::want(rows[2]) {
            let (ts, qsum) = med(iters, || { let mut c = 0u64; for g in &rs { c += r.par_query_fold(g, || 0u64, |a, _| { *a += 1; Ok(()) })?.into_iter().sum::<u64>(); } Ok(c) })?;
            bench::record(rows[2], &ts, qsum);
            q = Some((ts[ts.len() / 2], qsum));
        }
        if d.is_some() || p.is_some() || q.is_some() {
            let parts = r.par_query_fold(&rs[0], || 0u64, |a, _| { *a += 1; Ok(()) })?.len();
            let cell = |c: Option<(f64, u64)>| c.map_or_else(|| format!("{:>8}", "-"), |c| format!("{:8.1}", c.0));
            println!("{label:24} par_depth {} | pileup {} | par_query_fold {} | parts/region {parts}", cell(d), cell(p), cell(q));
        }
        match (d, p, q) {
            (Some(d), Some(p), Some(q)) => results.push((d.1, p.1, q.1)),
            _ => all_ran.set(false),
        }
        // par_query_to_writer: time, output size and copied (pass-through) blocks, 10 x 1 Mbp.
        let wr: Vec<Region> = rs.iter().take(10).cloned().collect();
        let out = format!("{out_dir}/one_mbp_out.bam");
        let mut size = 0u64; let mut copied = 0u64; let mut blocks_n = 0u64;
        if !bench::want(rows[3]) { black_box(&r); continue; }
        let (w_ts, _) = med(iters, || {
            let mut n = 0u64;
            let mut tot = 0u64;
            let mut cp = 0u64;
            for g in &wr {
                let mut w = ParallelWriter::builder().thread_pool(Arc::clone(&pool)).compression_level(1).build_from_path(&out)?;
                w.write_header(r.header())?;
                n += r.par_query_to_writer(std::slice::from_ref(g), &mut w, |_| Ok(true))? as u64;
                { cp += w.copied_blocks(); }
                w.finish()?;
                tot += std::fs::metadata(&out)?.len();
            }
            size = tot; copied = cp; blocks_n = n;
            Ok(n)
        })?;
        // `copied_blocks` is left out of the check: it is not known to be independent of scheduling.
        bench::record(rows[3], &w_ts, format!("{blocks_n} {size}"));
        let w_ms = w_ts[w_ts.len() / 2];
        println!("{label:24} par_query_to_writer 10 regions {w_ms:8.1} ms | output {size} B | copied_blocks {copied} | records {blocks_n}");
        black_box(&r);
    }
    if all_ran.get() {
        assert_eq!(results[0], results[1], "results differ between the old and the adaptive plan");
        println!("results identical (depth sum, pileup depth sum, record count)");
    }
    Ok(())
}
