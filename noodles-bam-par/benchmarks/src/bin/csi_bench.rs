//! Region queries over a BAI, a htslib CSI and a noodles-built CSI of one BAM: time and lost reads.
//! Usage: csi_bench <bam> <workdir> [threads=12] [iters=7]
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. Section `<n> x <len>`, row the index kind.
use std::{env, fs, path::Path, sync::Arc};

use noodles_bam_par::ParallelReader;
use noodles_bam_par_benchmarks as bench;
use noodles_core::{Position, Region};
use noodles_csi as csi;
use rust_htslib::bam::index as hts;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let a: Vec<String> = env::args().collect();
    let dir = Path::new(&a[2]);
    let threads: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = a.get(4).and_then(|s| s.parse().ok()).unwrap_or(7);
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let mut readers = Vec::new();
    for kind in ["bai", "hts-csi", "noodles-csi"] {
        let d = dir.join(kind);
        fs::create_dir_all(&d)?;
        let bam = d.join("a.bam");
        if !bam.exists() { std::os::unix::fs::symlink(fs::canonicalize(&a[1])?, &bam)?; }
        let (bai, csi_p) = (d.join("a.bam.bai"), d.join("a.bam.csi"));
        match kind {
            "bai" if !bai.exists() => hts::build(&bam, Some(&bai), hts::Type::Bai, 4)?,
            "hts-csi" if !csi_p.exists() => hts::build(&bam, Some(&csi_p), hts::Type::Csi(14), 4)?,
            "noodles-csi" if !csi_p.exists() => {
                let mut r = noodles_bam::io::reader::Builder.build_from_path(&bam)?;
                let h = r.read_header()?;
                let mut ix = csi::binning_index::Indexer::<csi::binning_index::index::reference_sequence::index::BinnedIndex>::new(14, 5).unwrap();
                let mut rec = noodles_bam::Record::default();
                let mut start = r.get_ref().virtual_position();
                while r.read_record(&mut rec)? != 0 {
                    let end = r.get_ref().virtual_position();
                    let ctx = match (rec.reference_sequence_id().transpose()?, rec.alignment_start().transpose()?, noodles_sam::alignment::Record::alignment_end(&rec).transpose()?) {
                        (Some(id), Some(s), Some(e)) => Some((id, s, e, !rec.flags().is_unmapped())),
                        _ => None,
                    };
                    ix.add_record(ctx, csi::binning_index::index::reference_sequence::bin::Chunk::new(start, end))?;
                    start = end;
                }
                csi::fs::write(&csi_p, &ix.build(h.reference_sequences().len()))?;
            }
            _ => {}
        }
        readers.push((kind, ParallelReader::builder(&bam).thread_pool(Arc::clone(&pool)).build()?));
    }
    println!("index | regions | median ms [min-max] | records");
    for (n, len) in [(300usize, 1usize), (300, 1_000), (100, 100_000), (30, 1_000_000), (1, 60_000_000)] {
        let mut x = 0x9e37_79b9_7f4a_7c15u64;
        let rs: Vec<Region> = (0..n).map(|_| { x ^= x << 13; x ^= x >> 7; x ^= x << 17; let s = if n == 1 { 60_001 } else { 60_001 + x as usize % 60_000_000 }; Region::new("chr20", Position::new(s).unwrap()..=Position::new(s + len - 1).unwrap()) }).collect();
        bench::section(format!("{n} x {len}"));
        for (kind, r) in &readers {
            if !bench::want(kind) {
                continue;
            }
            let run = || -> u64 { rs.iter().map(|g| r.par_query_fold(g, || 0u64, |c, _| { *c += 1; Ok(()) }).unwrap().into_iter().sum::<u64>()).sum() };
            let recs = run();
            let (ts, _) = bench::sample(iters, run);
            bench::record(kind, &ts, recs);
            println!("{kind:>11} | {n:>3} x {len:>8} | {:>7.1} [{:.1}-{:.1}] | {recs}", ts[ts.len() / 2], ts[0], ts[ts.len() - 1]);
        }
    }
    Ok(())
}
