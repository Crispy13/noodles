//! Baselines for the ergonomics report: region iteration and whole-file loops with light and heavy
//! per-record work. Usage: ergo_bench <input.bam> [threads=12] [iters=7]
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. Sections are the printed table headings.

// Measures the deprecated `bam_records()` / `next_into()` against their replacements.
#![allow(deprecated)]

use std::{env, fs::File, hint::black_box, io, num::NonZero, sync::Arc};

use noodles_bam::{self as bam, Record, bai};
use noodles_bam_par::{ParallelReader, PlanConfig, RawRecord};
use noodles_bam_par_benchmarks as bench;
use noodles_bgzf as bgzf;
use noodles_core::{Position, Region};
use rayon::prelude::*;
use rust_htslib::bam::{self as hts, Read as _};

type Out = (u64, u64);

fn run(name: &str, iters: usize, want: &mut Option<Out>, mut f: impl FnMut() -> io::Result<Out>) -> io::Result<()> {
    if !bench::want(name) {
        return Ok(());
    }
    black_box(f()?);
    let (ts, out) = bench::try_sample(iters, &mut f)?;
    bench::record(name, &ts, format!("{} {}", out.0, out.1));
    let ok = *want.get_or_insert(out) == out;
    println!("  {name:<58} {:9.2} ms  [{:.2}-{:.2}]  n={} {}", ts[ts.len() / 2], ts[0], ts[ts.len() - 1], out.0, if ok { "" } else { "MISMATCH" });
    Ok(())
}

fn heavy(r: &Record) -> u64 {
    let gc = r.sequence().iter().filter(|b| matches!(b, b'G' | b'C')).count() as u64;
    let q: u64 = r.quality_scores().as_bytes().iter().map(|&q| u64::from(q)).sum();
    let mut h = gc.wrapping_mul(31).wrapping_add(q);
    for op in r.cigar().iter().flatten() {
        h = h.wrapping_mul(131).wrapping_add(op.len() as u64);
    }
    h
}
fn light(r: &Record) -> u64 { u64::from(r.flags().bits()) }

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let a: Vec<String> = env::args().collect();
    let path = a[1].clone();
    let threads: usize = a.get(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = a.get(3).and_then(|s| s.parse().ok()).unwrap_or(7);
    let nz = NonZero::new(threads).unwrap();
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let reader = ParallelReader::builder(&path).thread_pool(Arc::clone(&pool)).build()?;
    let fine = ParallelReader::builder(&path).thread_pool(Arc::clone(&pool))
        .plan_config(PlanConfig::default().with_target_chunk_bytes(512 * 1024)).build()?;
    let header = reader.header().clone();
    let index = bai::fs::read(format!("{path}.bai"))?;

    let parts = reader.par_fold_records(|| (usize::MAX, 0usize, 0usize), |a, r| {
        if let (Some(id), Some(s)) = (r.reference_sequence_id().transpose()?, r.alignment_start().transpose()?) {
            a.0 = a.0.min(s.get()); a.1 = a.1.max(s.get()); a.2 = id;
        }
        Ok(())
    })?;
    let (lo, hi, id) = parts.into_iter().reduce(|a, b| (a.0.min(b.0), a.1.max(b.1), a.2.max(b.2))).unwrap();
    let name = header.reference_sequences().get_index(id).unwrap().0.to_string();
    println!("{name}:{lo}-{hi}, {threads} threads, median [min-max] of {iters}");
    let mut x = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = move || { x ^= x << 13; x ^= x >> 7; x ^= x << 17; x as usize };

    for (n, len) in [(300usize, 1_000usize), (100, 100_000), (10, 5_000_000), (1, hi - lo)] {
        let regions: Vec<Region> = (0..n).map(|_| {
            let s = lo + rnd() % (hi - lo - len).max(1);
            Region::new(name.clone(), Position::new(s).unwrap()..=Position::new(s + len).unwrap())
        }).collect();
        println!("\n{n} region(s) x {len} bp, one query per region, light work");
        bench::section(format!("{n} region(s) x {len} bp, one query per region, light work"));
        let mut want = None;
        let mut st = File::open(&path).map(bam::io::Reader::new)?;
        st.read_header()?;
        run("noodles query().records(), 1 thread", iters, &mut want, || {
            let mut o = (0, 0);
            for r in &regions { for rec in st.query(&header, &index, r)?.records() { let rec = rec?; o.0 += 1; o.1 += light(&rec); } }
            Ok(o)
        })?;
        let mut mt = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(nz, File::open(&path)?));
        mt.read_header()?;
        run("noodles MultithreadedReader query().records()", iters, &mut want, || {
            let mut o = (0, 0);
            for r in &regions { for rec in mt.query(&header, &index, r)?.records() { let rec = rec?; o.0 += 1; o.1 += light(&rec); } }
            Ok(o)
        })?;
        let mut h = hts::IndexedReader::from_path(&path)?;
        h.set_threads(threads)?;
        let mut hr = hts::Record::new();
        run("rust-htslib fetch + read", iters, &mut want, || {
            let mut o = (0, 0);
            for r in &regions {
                let iv = r.interval();
                h.fetch((name.as_str(), iv.start().unwrap().get() as i64 - 1, iv.end().unwrap().get() as i64)).map_err(io::Error::other)?;
                while let Some(res) = h.read(&mut hr) { res.map_err(io::Error::other)?; o.0 += 1; o.1 += u64::from(hr.flags()); }
            }
            Ok(o)
        })?;
        run("bam-par par_query_fold (closure)", iters, &mut want, || {
            let mut o = (0, 0);
            for r in &regions {
                for p in reader.par_query_fold(r, || (0u64, 0u64), |a, rec| { a.0 += 1; a.1 += u64::from(rec.flags().bits()); Ok(()) })? { o.0 += p.0; o.1 += p.1; }
            }
            Ok(o)
        })?;
        // Stand-in for the proposed Query: workers fill a byte slab per task, the caller decodes in order.
        for owned in [true, false] {
            run(if owned { "prototype query().records() -> owned bam::Record" } else { "prototype query().read_record(&mut bam::Record)" }, iters, &mut want, || {
                let mut o = (0, 0);
                let (mut raw, mut rec) = (RawRecord::default(), Record::default());
                for r in &regions {
                    fine.par_query_ordered(r, threads, || (), |(), _t, s| {
                        let (mut slab, mut ends) = (Vec::<u8>::new(), Vec::<usize>::new());
                        s.for_each_raw_record(|_, b, _| { slab.extend_from_slice(b); ends.push(slab.len()); Ok(()) })?;
                        Ok((slab, ends))
                    }, |_, (slab, ends)| {
                        let mut s = 0;
                        for e in ends {
                            raw.copy_from_slice(&slab[s..e])?; s = e;
                            if owned { let rec = raw.to_bam_record()?; o.0 += 1; o.1 += light(&rec); }
                            else { raw.read_into_bam_record(&mut rec)?; o.0 += 1; o.1 += light(&rec); }
                        }
                        Ok(())
                    })?;
                }
                Ok(o)
            })?;
        }
    }

    for (label, w) in [("light (flags)", light as fn(&Record) -> u64), ("heavy (GC + quality + CIGAR)", heavy)] {
        println!("\nwhole file, {label}");
        bench::section(format!("whole file, {label}"));
        let mut want = None;
        run("noodles MultithreadedReader records()", iters, &mut want, || {
            let mut r = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(nz, File::open(&path)?));
            r.read_header()?;
            let mut o = (0, 0u64);
            for rec in r.records() { let rec = rec?; o.0 += 1; o.1 = o.1.wrapping_add(w(&rec)); }
            Ok(o)
        })?;
        run("bam-par bam_records() for loop", iters, &mut want, || {
            let mut o = (0, 0u64);
            for rec in reader.bam_records()? { let rec = rec?; o.0 += 1; o.1 = o.1.wrapping_add(w(&rec)); }
            Ok(o)
        })?;
        run("bam-par bam_records().next_into()", iters, &mut want, || {
            let mut o = (0, 0u64);
            let (mut it, mut rec) = (reader.bam_records()?, Record::default());
            while it.next_into(&mut rec)? { o.0 += 1; o.1 = o.1.wrapping_add(w(&rec)); }
            Ok(o)
        })?;
        run("bam-par bam_records().par_bridge() (rayon)", iters.min(3), &mut want, || {
            let it = reader.bam_records()?;
            pool.install(|| it.par_bridge().map(|r| r.map(|r| (1, w(&r)))).try_reduce(|| (0, 0), |a, b| Ok((a.0 + b.0, a.1.wrapping_add(b.1)))))
        })?;
        run("prototype par_records() (owned bam::Record on workers)", iters, &mut want, || {
            Ok(reader.par_map_chunks(|_, s| {
                let (mut o, mut raw) = ((0u64, 0u64), RawRecord::default());
                s.for_each_raw_record(|b, _| { raw.copy_from_slice(b)?; let rec = raw.to_bam_record()?; o.0 += 1; o.1 = o.1.wrapping_add(w(&rec)); Ok(()) })?;
                Ok(o)
            })?.into_iter().fold((0, 0), |a, b| (a.0 + b.0, a.1.wrapping_add(b.1))))
        })?;
        run("prototype reused bam::Record on workers", iters, &mut want, || {
            Ok(reader.par_map_chunks(|_, s| {
                let (mut o, mut raw, mut rec) = ((0u64, 0u64), RawRecord::default(), Record::default());
                s.for_each_raw_record(|b, _| { raw.copy_from_slice(b)?; raw.read_into_bam_record(&mut rec)?; o.0 += 1; o.1 = o.1.wrapping_add(w(&rec)); Ok(()) })?;
                Ok(o)
            })?.into_iter().fold((0, 0), |a, b| (a.0 + b.0, a.1.wrapping_add(b.1))))
        })?;
    }
    Ok(())
}
