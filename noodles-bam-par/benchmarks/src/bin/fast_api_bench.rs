//! The fast API of `ParallelReader` (`records()`, `query().records()`, `read_record()`, `par_records()`)
//! against the `io` readers of the same crate, the zero-copy closures (`par_fold_records`,
//! `par_query_fold`) and stock `noodles-bam` with 12 threads. Results are asserted equal.
//!
//! * whole file, and regions 300 x 1 kbp, 100 x 100 kbp, 10 x 5 Mbp, 1 x 64 Mbp (random, fixed seed);
//! * light work per record (a count and a flag sum) and heavy work (GC count, quality sum and a CIGAR
//!   hash, the same function on every row).
//!
//! Usage: fast_api_bench <input.bam> [iters=7] [threads=12]
//!
//! `FAST_BENCH_ONLY=whole,300x1000,...` runs only these sections, `FAST_BENCH_WORK=light|heavy` one
//! kind of work, `FAST_BENCH_NO_STOCK=1` skips the stock rows. The global Rayon pool is set to
//! `threads`, which is what `ParallelReader::open` and the default `io` readers use.
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`.

// Measures the deprecated `bam_records()` / `next_into()` against their replacements.
#![allow(deprecated)]

use std::{env, fs::File, hint::black_box, num::NonZero};

use noodles_bam::{self as bam, bai};
use noodles_bam_par::{self as par, ParallelReader};
use noodles_bgzf as bgzf;
use noodles_bam_par_benchmarks as bench;
use noodles_core::{Position, Region};
use noodles_sam as sam;
use rayon::prelude::*;

type Res<T> = Result<T, Box<dyn std::error::Error>>;
type Out = (u64, u64);

#[derive(Clone, Copy, PartialEq)]
enum Work {
    Light,
    Heavy,
}

/// The same work on every row: `light` is the flags, `heavy` also looks at the bases, the
/// qualities and the CIGAR. The record types differ, the function does not.
fn value<R: sam::alignment::Record>(work: Work, r: &R) -> u64 {
    match work {
        Work::Light => u64::from(r.flags().map_or(0, |f| f.bits())),
        Work::Heavy => {
            let gc = r
                .sequence()
                .iter()
                .filter(|b| matches!(b, b'G' | b'C'))
                .count() as u64;
            let q: u64 = r
                .quality_scores()
                .iter()
                .map(|q| u64::from(q.unwrap_or(0)))
                .sum();
            let mut h = gc.wrapping_mul(31).wrapping_add(q);
            for op in r.cigar().iter().flatten() {
                h = h.wrapping_mul(131).wrapping_add(op.len() as u64);
            }
            h
        }
    }
}

fn add(o: &mut Out, v: u64) {
    o.0 += 1;
    o.1 = o.1.wrapping_add(v);
}

fn merge(a: Out, b: Out) -> Out {
    (a.0 + b.0, a.1.wrapping_add(b.1))
}

fn timed(iters: usize, f: &mut dyn FnMut() -> Res<Out>) -> Res<(bench::Samples, Out)> {
    f()?; // warm-up (also fills the page cache)
    bench::try_sample(iters, || f().map(black_box))
}

struct Table {
    title: String,
    rows: Vec<(String, f64)>,
    want: Option<Out>,
    mismatch: bool,
}

impl Table {
    fn new(title: &str) -> Self {
        println!("{title}");
        bench::section(title);
        Self {
            title: title.to_string(),
            rows: Vec::new(),
            want: None,
            mismatch: false,
        }
    }

    fn run(&mut self, name: &str, iters: usize, mut f: impl FnMut() -> Res<Out>) -> Res<()> {
        if !bench::want(name) {
            return Ok(());
        }
        let (ts, out) = timed(iters, &mut f)?;
        bench::record(name, &ts, format!("{} {}", out.0, out.1));
        let bad = *self.want.get_or_insert(out) != out;
        self.mismatch |= bad;
        let med = ts[ts.len() / 2];
        println!(
            "  {name:<46} {med:9.1} ms [{:.1}-{:.1}] {}",
            ts[0],
            ts[ts.len() - 1],
            if bad { "MISMATCH" } else { "" }
        );
        self.rows.push((name.to_string(), med));
        Ok(())
    }

    /// Prints how many times faster `row` is than `base`.
    fn ratio(&self, row: &str, base: &str) {
        let get = |n: &str| self.rows.iter().find(|r| r.0 == n).map(|r| r.1);
        if let (Some(r), Some(b)) = (get(row), get(base)) {
            println!("    -> {row}: {:.2}x {base}   [{}]", b / r, self.title);
        }
    }
}

fn main() -> Res<()> {
    bench::init();
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: fast_api_bench <input.bam> [iters] [threads]");
        std::process::exit(2);
    }
    let path = args[1].as_str();
    let iters: usize = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(7);
    let threads: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(12);
    let nz = NonZero::new(threads).unwrap();
    // The stock rows' labels name the thread count.
    let stock_records = format!("noodles {threads}T records()");
    let stock_query = format!("noodles {threads}T query().records()");
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()?;
    println!(
        "=== fast_api_bench: {threads} threads, {iters} iters, input {path} ({:.1} MiB) ===",
        std::fs::metadata(path)?.len() as f64 / 1048576.0
    );
    let only = env::var("FAST_BENCH_ONLY").ok();
    let works: Vec<Work> = match env::var("FAST_BENCH_WORK").as_deref() {
        Ok("light") => vec![Work::Light],
        Ok("heavy") => vec![Work::Heavy],
        _ => vec![Work::Light, Work::Heavy],
    };
    let stock = env::var_os("FAST_BENCH_NO_STOCK").is_none();
    let wanted = |key: &str| only.as_ref().is_none_or(|o| o.split(',').any(|k| k == key));
    let mut mismatch = false;

    let fast = ParallelReader::open(path)?;
    let header = fast.header().clone();
    let index = bai::fs::read(format!("{path}.bai"))?;

    // ---- whole file ---------------------------------------------------------------------
    if wanted("whole") {
        for &work in &works {
            let label = if work == Work::Light { "light" } else { "heavy" };
            let mut t = Table::new(&format!("whole file, {label} work"));
            if stock {
                t.run(&stock_records, iters, || {
                    let mut r = bam::io::Reader::from(
                        bgzf::io::MultithreadedReader::with_worker_count(nz, File::open(path)?),
                    );
                    r.read_header()?;
                    let mut o = (0, 0);
                    for x in r.records() {
                        add(&mut o, value(work, &x?));
                    }
                    Ok(o)
                })?;
            }
            t.run("ours io::Reader records()", iters, || {
                let mut r = File::open(path).map(par::io::Reader::new)?;
                r.read_header()?;
                let mut o = (0, 0);
                for x in r.records() {
                    add(&mut o, value(work, &x?));
                }
                Ok(o)
            })?;
            t.run("ours fast.records()", iters, || {
                let mut o = (0, 0);
                for x in fast.records() {
                    add(&mut o, value(work, &x?));
                }
                Ok(o)
            })?;
            t.run("ours fast.bam_records()", iters, || {
                let mut o = (0, 0);
                for x in fast.bam_records()? {
                    add(&mut o, value(work, &x?));
                }
                Ok(o)
            })?;
            t.run("ours fast.bam_records().next_into()", iters, || {
                let (mut o, mut x) = ((0, 0), bam::Record::default());
                let mut it = fast.bam_records()?;
                while it.next_into(&mut x)? {
                    add(&mut o, value(work, &x));
                }
                Ok(o)
            })?;
            t.run("ours fast.par_records()", iters, || {
                Ok(fast
                    .par_records()
                    .map(|x| x.map(|x| (1u64, value(work, &x))))
                    .try_reduce(|| (0, 0), |a, b| Ok(merge(a, b)))?)
            })?;
            t.run("ours par_fold_records (zero-copy)", iters, || {
                Ok(fast
                    .par_fold_records(
                        || (0u64, 0u64),
                        |acc, rec| {
                            add(acc, value(work, &rec));
                            Ok(())
                        },
                    )?
                    .into_iter()
                    .fold((0, 0), merge))
            })?;
            for row in [
                "ours io::Reader records()",
                "ours fast.records()",
                "ours fast.par_records()",
                "ours par_fold_records (zero-copy)",
            ] {
                if stock {
                    t.ratio(row, &stock_records);
                }
            }
            mismatch |= t.mismatch;
        }
    }

    // ---- regions ------------------------------------------------------------------------
    let contig_name = env::var("FAST_BENCH_CONTIG").unwrap_or_else(|_| "chr20".into());
    let (name, contig_len) = header
        .reference_sequences()
        .iter()
        .find(|(n, _)| n.to_string() == contig_name)
        .map(|(n, m)| (n.to_string(), m.length().get()))
        .ok_or("contig not in the header (set FAST_BENCH_CONTIG)")?;
    // The slice only has reads in the middle of the contig (trait_route.rs: 60_001..64_274_006).
    let (lo, hi) = (60_001usize, 64_274_006usize.min(contig_len));
    let mut s = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        s as usize
    };
    for (n, l) in [
        (300usize, 1_000usize),
        (100, 100_000),
        (10, 5_000_000),
        (1, 64_000_000),
    ] {
        if !wanted(&format!("{n}x{l}")) {
            continue;
        }
        let l = l.min(hi - lo - 100);
        let rs: Vec<Region> = (0..n)
            .map(|_| {
                let a = lo + rnd() % (hi - lo - l);
                Region::new(
                    name.clone(),
                    Position::new(a).unwrap()..=Position::new(a + l).unwrap(),
                )
            })
            .collect();
        for &work in &works {
            let label = if work == Work::Light { "light" } else { "heavy" };
            let mut t = Table::new(&format!("{n} x {l} bp regions, {label} work"));
            if stock {
                let mut mt = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(
                    nz,
                    File::open(path)?,
                ));
                mt.read_header()?;
                t.run(&stock_query, iters, || {
                    let mut o = (0, 0);
                    for g in &rs {
                        for x in mt.query(&header, &index, g)?.records() {
                            add(&mut o, value(work, &x?));
                        }
                    }
                    Ok(o)
                })?;
            }
            let mut ix = par::io::indexed_reader::Builder::default().build_from_path(path)?;
            ix.read_header()?;
            t.run("ours io::IndexedReader query().records()", iters, || {
                let mut o = (0, 0);
                for g in &rs {
                    for x in ix.query(&header, g)?.records() {
                        add(&mut o, value(work, &x?));
                    }
                }
                Ok(o)
            })?;
            t.run("ours fast.query().records()", iters, || {
                let mut o = (0, 0);
                for g in &rs {
                    for x in fast.query(g)?.records() {
                        add(&mut o, value(work, &x?));
                    }
                }
                Ok(o)
            })?;
            t.run("ours fast.query().read_record()", iters, || {
                let (mut o, mut x) = ((0, 0), bam::Record::default());
                for g in &rs {
                    let mut q = fast.query(g)?;
                    while q.read_record(&mut x)? != 0 {
                        add(&mut o, value(work, &x));
                    }
                }
                Ok(o)
            })?;
            t.run("ours fast.query().par_records()", iters, || {
                let mut o = (0, 0);
                for g in &rs {
                    o = merge(
                        o,
                        fast.query(g)?
                            .par_records()
                            .map(|x| x.map(|x| (1u64, value(work, &x))))
                            .try_reduce(|| (0, 0), |a, b| Ok(merge(a, b)))?,
                    );
                }
                Ok(o)
            })?;
            t.run("ours par_query_fold (zero-copy)", iters, || {
                let mut o = (0, 0);
                for g in &rs {
                    let parts = fast.par_query_fold(
                        g,
                        || (0u64, 0u64),
                        |acc, rec| {
                            add(acc, value(work, &rec));
                            Ok(())
                        },
                    )?;
                    o = parts.into_iter().fold(o, merge);
                }
                Ok(o)
            })?;
            for row in [
                "ours io::IndexedReader query().records()",
                "ours fast.query().records()",
                "ours fast.query().read_record()",
                "ours fast.query().par_records()",
                "ours par_query_fold (zero-copy)",
            ] {
                if stock {
                    t.ratio(row, &stock_query);
                }
                t.ratio(row, "ours io::IndexedReader query().records()");
            }
            mismatch |= t.mismatch;
        }
    }

    if mismatch {
        eprintln!("RESULTS DIFFER");
        std::process::exit(1);
    }
    println!("all results equal");
    Ok(())
}
