//! Chunk-size sweep for single-region depth, pileup, ordered queries and whole-file folds.
//!
//! Usage: chunk_sweep <input.bam> [threads=12] (needs `<input.bam>.bai`; 5 samples per cell at least, the time
//! budget and the row output are described in the package's `src/lib.rs`). Sections are the
//! printed table headings, rows `<KiB> KiB <column>`.
use std::{env, hint::black_box, io, sync::{Arc, atomic::{AtomicU64, Ordering}}};
use noodles_bam_par::{ParallelReader, PlanConfig, RecordFilter};
use noodles_bam_par_benchmarks as bench;
use noodles_core::{Position, Region};
/// Times one cell of the table; `None` when `BENCH_FILTER` skips the row. `check` formats the
/// closure's last result for the row output.
fn med<T>(label: &str, iters: usize, check: impl Fn(&T) -> String, mut f: impl FnMut() -> io::Result<T>) -> io::Result<Option<String>> {
    if !bench::want(label) { return Ok(None); }
    black_box(f()?);
    let (ts, last) = bench::try_sample(iters, || f().map(black_box))?;
    bench::record(label, &ts, check(&last));
    Ok(Some(format!("{:8.1} [{:.1}-{:.1}]", ts[ts.len()/2], ts[0], ts[ts.len()-1])))
}
fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let path = env::args().nth(1).unwrap();
    let threads: usize = env::args().nth(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let idx = Arc::new(noodles_bam_par::discover_associated_index(&path)?.unwrap());
    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = move || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x as usize };
    for (n, l) in [(30usize, 1_000_000usize), (10, 5_000_000), (1, 64_000_000)] {
        let rs: Vec<Region> = (0..n).map(|_| { let s = 60_001 + rnd() % (64_274_006 - l); Region::new("chr20", Position::new(s).unwrap()..=Position::new(s + l).unwrap()) }).collect();
        let heading = format!("{n} x {l} bp: target KiB | par_depth | pileup().for_each | par_query_fold");
        println!("{heading}");
        bench::section(&heading);
        for kib in [4096u64, 1024, 512, 256, 128] {
            let (ld, lp, lq) = (format!("{kib} KiB par_depth"), format!("{kib} KiB pileup().for_each"), format!("{kib} KiB par_query_fold"));
            if !bench::want_any([&ld, &lp, &lq]) { continue; }
            let r = ParallelReader::builder(&path).index(Arc::clone(&idx)).thread_pool(Arc::clone(&pool)).filter(RecordFilter::mapped_primary())
                .plan_config(PlanConfig::default().with_target_chunk_bytes(kib * 1024)).build()?;
            let d = med(&ld, 5, |()| String::new(), || { for g in &rs { black_box(r.par_depth(g)?); } Ok(()) })?;
            let p = med(&lp, 5, u64::to_string, || { let c = AtomicU64::new(0); for g in &rs { r.pileup(g).skip_empty(true).for_each(|col| { c.fetch_add(col.depth() as u64, Ordering::Relaxed); Ok(()) })?; } Ok(c.into_inner()) })?;
            let q = med(&lq, 5, u64::to_string, || { let mut c = 0u64; for g in &rs { c += r.par_query_fold(g, || 0u64, |a, _| { *a += 1; Ok(()) })?.into_iter().sum::<u64>(); } Ok(c) })?;
            let cell = |c: Option<String>| c.unwrap_or_else(|| format!("{:>8}", "-"));
            println!("  {kib:>5} | {} | {} | {}", cell(d), cell(p), cell(q));
        }
    }
    Ok(())
}
