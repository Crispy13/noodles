//! Medium regions over many BAMs: is the adaptive split too fine per BAM?
//! Usage: multi_mid_bench <bam> [threads=12] [iters=7]
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. Sections are `<n> BAMs`, rows `<len> bp regions`.
use std::{env, io, sync::{Arc, atomic::{AtomicU64, Ordering}}};

use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig};
use noodles_bam_par_benchmarks as bench;
use noodles_core::{Position, Region};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let a: Vec<String> = env::args().collect();
    let threads: usize = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(7);
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    println!("BAMs | region bp | windows | median ms [min-max] for 10 regions | total depth");
    for n_bams in [2usize, 8, 28] {
        bench::section(format!("{n_bams} BAMs"));
        let lens = [50_000usize, 100_000, 300_000, 1_000_000];
        if !bench::want_any(lens.map(|len| format!("{len} bp regions"))) {
            continue;
        }
        let readers = (0..n_bams)
            .map(|_| ParallelReader::builder(&a[1]).thread_pool(Arc::clone(&pool)).build())
            .collect::<io::Result<Vec<_>>>()?;
        let multi = MultiBamReader::new(readers)?;
        for len in lens {
            let label = format!("{len} bp regions");
            if !bench::want(&label) {
                continue;
            }
            let mut x = 0x9e37_79b9_7f4a_7c15u64;
            let regions: Vec<Region> = (0..10).map(|_| {
                x ^= x << 13; x ^= x >> 7; x ^= x << 17;
                let s = 60_001 + x as usize % 60_000_000;
                Region::new("chr20", Position::new(s).unwrap()..=Position::new(s + len).unwrap())
            }).collect();
            let windows: usize = regions.iter()
                .map(|r| multi.plan_windows_in_order(Some(std::slice::from_ref(r))).map(|w| w.len()))
                .sum::<io::Result<usize>>()?;
            let run = || -> io::Result<u64> {
                let total = AtomicU64::new(0);
                for r in &regions {
                    multi.par_pileup(r, PileupConfig::default(), |col| {
                        total.fetch_add(col.total_depth() as u64, Ordering::Relaxed);
                        Ok(())
                    })?;
                }
                Ok(total.into_inner())
            };
            let depth = run()?;
            let (ts, ()) = bench::sample(iters, || assert_eq!(run().unwrap(), depth));
            bench::record(&label, &ts, format!("{windows} {depth}"));
            println!("{n_bams:>4} | {len:>9} | {windows:>7} | {:>8.1} [{:.1}-{:.1}] | {depth}", ts[ts.len() / 2], ts[0], ts[ts.len() - 1]);
        }
    }
    Ok(())
}
