//! Region-fetch benchmark (exercises the thread-local stream pool): many regions in one
//! `par_fetch_regions` call, plus many sequential single-region `par_query_fold` calls.
//! Builds `<bam>.bai` next to the input if it is missing.
//!
//! Usage: region_bench <input.bam> [threads=12] [iters=7]
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. One section, rows are the printed labels.

use std::{env, fs::File, path::Path, sync::Arc};

use noodles_bam::{self as bam, Record, bai};
use noodles_bam_par::ParallelReader;
use noodles_bam_par_benchmarks as bench;
use noodles_core::{Position, Region};
use noodles_sam::alignment::Record as _;
use noodles_csi::binning_index::{Indexer, index::reference_sequence::bin::Chunk};

fn build_index(path: &str) -> std::io::Result<(usize, usize)> {
    let mut reader = File::open(path).map(bam::io::Reader::new)?;
    let header = reader.read_header()?;
    let mut indexer = Indexer::default();
    let mut start = reader.get_ref().virtual_position();
    let mut rec = Record::default();
    let (mut lo, mut hi) = (usize::MAX, 0usize);
    while reader.read_record(&mut rec)? != 0 {
        let end = reader.get_ref().virtual_position();
        let ctx = match (rec.reference_sequence_id().transpose()?, rec.alignment_start().transpose()?, rec.alignment_end().transpose()?) {
            (Some(id), Some(s), Some(e)) => {
                lo = lo.min(s.get());
                hi = hi.max(e.get());
                Some((id, s, e, !rec.flags().is_unmapped()))
            }
            _ => None,
        };
        indexer.add_record(ctx, Chunk::new(start, end)).map_err(std::io::Error::other)?;
        start = end;
    }
    let index = indexer.build(header.reference_sequences().len());
    bai::fs::write(format!("{path}.bai"), &index)?;
    Ok((lo, hi))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let args: Vec<String> = env::args().collect();
    let path = args.get(1).expect("usage: region_bench <input.bam> [threads] [iters]").clone();
    let threads: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(7);
    if !Path::new(&format!("{path}.bai")).exists() {
        build_index(&path)?;
    }
    let r = ParallelReader::from_path(&path)?;
    let parts = r.par_fold_records(|| (usize::MAX, usize::MAX, 0usize), |a, rec| {
        if let (Some(Ok(id)), Some(Ok(s))) = (rec.reference_sequence_id(), rec.alignment_start()) {
            if a.0 == usize::MAX { a.0 = id; }
            if a.0 == id { a.1 = a.1.min(s.get()); a.2 = a.2.max(s.get()); }
        }
        Ok(())
    })?;
    let (ref_id, mut lo, mut hi) = (parts.iter().find(|p| p.0 != usize::MAX).unwrap().0, usize::MAX, 0usize);
    for p in parts.iter().filter(|p| p.0 == ref_id) { lo = lo.min(p.1); hi = hi.max(p.2); }
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let reader = ParallelReader::builder(&path).thread_pool(Arc::clone(&pool)).build()?;
    let name = reader.header().reference_sequences().get_index(ref_id).unwrap().0.to_string();
    println!("=== Region fetch {threads}T: {name}:{lo}-{hi} ===");
    bench::section(format!("Region fetch {threads}T: {name}:{lo}-{hi}"));

    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = move || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x };
    let span = hi - lo;
    let mk = |s: usize, l: usize| -> Region {
        Region::new(name.clone(), Position::try_from(s).unwrap()..=Position::try_from(s + l).unwrap())
    };
    let regions: Vec<Region> = (0..3000).map(|_| mk(lo + (rnd() as usize % span.saturating_sub(6000).max(1)), 5000)).collect();
    let singles: Vec<Region> = (0..300).map(|_| mk(lo + (rnd() as usize % span.saturating_sub(6000).max(1)), 5000)).collect();

    if bench::want("par_fetch_regions (3000 x 5kb)") {
        let (ts, n_a) = bench::try_sample(iters, || {
            let v = reader.par_fetch_regions(&regions, |_task, stream| {
                let mut c = 0u64;
                stream.for_each_record(|_i, _rec| { c += 1; Ok(()) })?;
                Ok(c)
            })?;
            Ok::<u64, std::io::Error>(v.iter().sum())
        })?;
        bench::record("par_fetch_regions (3000 x 5kb)", &ts, n_a);
        println!("par_fetch_regions (3000 x 5kb):        {:8.1} ms  ({n_a} hits)", ts[ts.len() / 2]);
    }

    if bench::want("300 sequential par_query_fold (5kb)") {
        let (ts, n_b) = bench::try_sample(iters, || {
            let mut n = 0u64;
            for r in &singles {
                n += reader.par_query_fold(r, || 0u64, |c, _| { *c += 1; Ok(()) })?.into_iter().sum::<u64>();
            }
            Ok::<u64, std::io::Error>(n)
        })?;
        bench::record("300 sequential par_query_fold (5kb)", &ts, n_b);
        println!("300 sequential par_query_fold (5kb):   {:8.1} ms  ({n_b} hits)", ts[ts.len() / 2]);
    }

    if bench::want("whole-file par_fold_records (indexed)") {
        let (ts, n) = bench::try_sample(iters, || {
            let parts = reader.par_fold_records(|| 0u64, |a, _| { *a += 1; Ok(()) })?;
            Ok::<u64, std::io::Error>(parts.iter().sum())
        })?;
        bench::record("whole-file par_fold_records (indexed)", &ts, n);
        println!("whole-file par_fold_records (indexed): {:8.1} ms", ts[ts.len() / 2]);
    }
    Ok(())
}
