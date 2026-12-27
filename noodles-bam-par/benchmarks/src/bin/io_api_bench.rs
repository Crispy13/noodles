//! The noodles API of `noodles-bam-par` (`io::{Reader, IndexedReader, Writer}`) against stock
//! `noodles-bam`, with light work per record (a count and a flag sum), results asserted equal.
//!
//! * whole file: noodles 1 thread, noodles `MultithreadedReader` (12 threads), our `io::Reader`
//!   (`records()` and `read_record()`), our `io::IndexedReader`;
//! * regions 300 x 1 kbp, 100 x 100 kbp, 10 x 5 Mbp, 1 x 64 Mbp (random, fixed seed): noodles 1
//!   thread, noodles `MultithreadedReader`, our `io::Reader::query`, our `io::IndexedReader::query`;
//! * regions 300 x 200 bp, one every 2 kbp (sorted and close together, like the targets of a
//!   panel): the same rows. Such a query often starts in the block that the last one ended in;
//! * writing the first `limit` records to `/dev/shm`: noodles `MultithreadedWriter` vs our
//!   `io::Writer`, with the output inflated and compared.
//!
//! Usage: io_api_bench <input.bam> [out_dir=/dev/shm] [iters=7] [threads=12] [limit_rec=500000]
//!
//! The global Rayon pool is set to `threads`, which is what the default `io` readers use.
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. Sections are the table titles, rows the printed labels.

use std::{
    env,
    fs::{self, File},
    hint::black_box,
    io::Read,
    num::NonZero,
    path::Path,
};

use libdeflater::Crc;
use noodles_bam_par::{self as par, bai};
use noodles_bam_par_benchmarks as bench;
use noodles_bgzf as bgzf;
use noodles_core::{Position, Region};

type Res<T> = Result<T, Box<dyn std::error::Error>>;
type Out = (u64, u64);

/// Time of every run in ms, sorted.
fn timed(iters: usize, f: &mut dyn FnMut() -> Res<Out>) -> Res<(bench::Samples, Out)> {
    f()?; // warm-up (also fills the page cache)
    bench::try_sample(iters, || f().map(black_box))
}

struct Table {
    title: String,
    rows: Vec<(String, f64, f64, f64)>,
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
            "  {name:<52} {med:9.1} ms [{:.1}-{:.1}] {}",
            ts[0],
            ts[ts.len() - 1],
            if bad { "MISMATCH" } else { "" }
        );
        self.rows
            .push((name.to_string(), med, ts[0], ts[ts.len() - 1]));
        Ok(())
    }

    /// Prints `row` against the stock rows `one` (1 thread) and `many` (`threads` threads).
    fn ratio(&self, row: &str, one: &str, many: &str, threads: usize) {
        let get = |n: &str| self.rows.iter().find(|r| r.0 == n).map(|r| r.1);
        if let (Some(r), Some(a), Some(b)) = (get(row), get(one), get(many)) {
            println!(
                "    -> {row}: {:.2}x noodles 1T, {:.2}x noodles {threads}T   [{}]",
                a / r,
                b / r,
                self.title
            );
        }
    }
}

fn add(o: &mut Out, flags: u16) {
    o.0 += 1;
    o.1 += u64::from(flags);
}

fn main() -> Res<()> {
    bench::init();
    let args: Vec<String> = env::args().collect();
    if args.len() < 2 {
        eprintln!("usage: io_api_bench <input.bam> [out_dir] [iters] [threads] [limit_rec]");
        std::process::exit(2);
    }
    let path = args[1].as_str();
    let out_dir = args.get(2).map_or("/dev/shm", String::as_str);
    let iters: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(7);
    let threads: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(12);
    let limit_rec: usize = args.get(5).and_then(|s| s.parse().ok()).unwrap_or(500_000);
    let nz = NonZero::new(threads).unwrap();
    // The stock multithreaded rows' labels name the thread count.
    let stock_mt = format!("noodles {threads}T");
    let stock_query = format!("{stock_mt} query().records()");
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build_global()?;
    println!(
        "=== io_api_bench: {threads} threads, {iters} iters, input {path} ({:.1} MiB) ===",
        fs::metadata(path)?.len() as f64 / 1048576.0
    );
    let mut mismatch = false;
    // `IO_BENCH_ONLY=whole,300x1000,write` runs only these sections (default: all).
    let only = env::var("IO_BENCH_ONLY").ok();
    let stock = env::var_os("IO_BENCH_NO_STOCK").is_none();
    let wanted = |key: &str| only.as_ref().is_none_or(|o| o.split(',').any(|k| k == key));

    // ---- whole file ---------------------------------------------------------------------
    if wanted("whole") {
        let mut t = Table::new("whole file, light work");
        macro_rules! whole {
            ($name:expr, $mk:expr) => {{
                t.run(&format!("{} records()", $name), iters, || {
                    let mut r = $mk;
                    r.read_header()?;
                    let mut o = (0, 0);
                    for x in r.records() {
                        add(&mut o, x?.flags().bits());
                    }
                    Ok(o)
                })?;
                t.run(&format!("{} read_record()", $name), iters, || {
                    let mut r = $mk;
                    r.read_header()?;
                    let (mut o, mut x) = ((0, 0), noodles_bam::Record::default());
                    while r.read_record(&mut x)? != 0 {
                        add(&mut o, x.flags().bits());
                    }
                    Ok(o)
                })?;
            }};
        }
        whole!(
            "noodles 1T",
            File::open(path).map(noodles_bam::io::Reader::new)?
        );
        whole!(
            stock_mt,
            noodles_bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(
                nz,
                File::open(path)?
            ))
        );
        whole!(
            "ours io::Reader",
            File::open(path).map(par::io::Reader::new)?
        );
        t.run("ours io::IndexedReader records()", iters, || {
            let mut r = par::io::indexed_reader::Builder::default().build_from_path(path)?;
            r.read_header()?;
            let mut o = (0, 0);
            for x in r.records() {
                add(&mut o, x?.flags().bits());
            }
            Ok(o)
        })?;
        for ours in ["ours io::Reader records()", "ours io::Reader read_record()"] {
            t.ratio(
                ours,
                "noodles 1T records()",
                &format!("{stock_mt} records()"),
                threads,
            );
        }
        mismatch |= t.mismatch;
    }

    // ---- regions ------------------------------------------------------------------------
    let bai_path = format!("{path}.bai");
    let index = bai::fs::read(&bai_path)?;
    let header = File::open(path)
        .map(noodles_bam::io::Reader::new)
        .and_then(|mut r| r.read_header())?;
    let contig_name = env::var("IO_BENCH_CONTIG").unwrap_or_else(|_| "chr20".into());
    let (name, contig_len) = header
        .reference_sequences()
        .iter()
        .find(|(n, _)| n.to_string() == contig_name)
        .map(|(n, m)| (n.to_string(), m.length().get()))
        .ok_or("contig not in the header (set IO_BENCH_CONTIG)")?;
    // The slice only has reads in the middle of the contig (trait_route.rs: 60_001..64_274_006).
    let (lo, hi) = (60_001usize, 64_274_006usize.min(contig_len));
    let mut s = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = move || {
        s ^= s << 13;
        s ^= s >> 7;
        s ^= s << 17;
        s as usize
    };
    // The number of regions, their length and, for sorted regions, the distance of their starts.
    for (n, l, every) in [
        (300usize, 1_000usize, None),
        (100, 100_000, None),
        (10, 5_000_000, None),
        (1, 64_000_000, None),
        (300, 200, Some(2_000)),
    ] {
        if !wanted(&format!("{n}x{l}")) {
            continue;
        }
        let l = l.min(hi - lo - 100);
        let rs: Vec<Region> = (0..n)
            .map(|i| {
                let a = match every {
                    Some(step) => 20_000_000 + i * step,
                    None => lo + rnd() % (hi - lo - l),
                };
                Region::new(
                    name.clone(),
                    Position::new(a).unwrap()..=Position::new(a + l).unwrap(),
                )
            })
            .collect();
        let mut t = Table::new(&match every {
            Some(step) => format!("{n} x {l} bp regions every {step} bp, light work"),
            None => format!("{n} x {l} bp regions, light work"),
        });
        if stock {
            let mut one = File::open(path).map(noodles_bam::io::Reader::new)?;
            one.read_header()?;
            t.run("noodles 1T query().records()", iters, || {
                let mut o = (0, 0);
                for g in &rs {
                    for x in one.query(&header, &index, g)?.records() {
                        add(&mut o, x?.flags().bits());
                    }
                }
                Ok(o)
            })?;
            let mut mt = noodles_bam::io::Reader::from(
                bgzf::io::MultithreadedReader::with_worker_count(nz, File::open(path)?),
            );
            mt.read_header()?;
            t.run(&stock_query, iters, || {
                let mut o = (0, 0);
                for g in &rs {
                    for x in mt.query(&header, &index, g)?.records() {
                        add(&mut o, x?.flags().bits());
                    }
                }
                Ok(o)
            })?;
        }
        let mut rd = File::open(path).map(par::io::Reader::new)?;
        rd.read_header()?;
        t.run("ours io::Reader query().records()", iters, || {
            let mut o = (0, 0);
            for g in &rs {
                for x in rd.query(&header, &index, g)?.records() {
                    add(&mut o, x?.flags().bits());
                }
            }
            Ok(o)
        })?;
        let mut ix = par::io::indexed_reader::Builder::default().build_from_path(path)?;
        ix.read_header()?;
        t.run("ours io::IndexedReader query().records()", iters, || {
            let mut o = (0, 0);
            for g in &rs {
                for x in ix.query(&header, g)?.records() {
                    add(&mut o, x?.flags().bits());
                }
            }
            Ok(o)
        })?;
        t.run(
            "ours io::IndexedReader query().read_record()",
            iters,
            || {
                let (mut o, mut x) = ((0, 0), noodles_bam::Record::default());
                for g in &rs {
                    let mut q = ix.query(&header, g)?;
                    while q.read_record(&mut x)? != 0 {
                        add(&mut o, x.flags().bits());
                    }
                }
                Ok(o)
            },
        )?;
        for ours in [
            "ours io::Reader query().records()",
            "ours io::IndexedReader query().records()",
            "ours io::IndexedReader query().read_record()",
        ] {
            t.ratio(ours, "noodles 1T query().records()", &stock_query, threads);
        }
        mismatch |= t.mismatch;
    }

    // ---- writing ------------------------------------------------------------------------
    if wanted("write") {
        let stock_writer = format!("noodles MultithreadedWriter {threads}T");
        let writers: [&str; 2] = [&stock_writer, "ours io::Writer"];
        bench::section("writing records (level 6)");
        if bench::want_any(writers) {
            let mut records = Vec::with_capacity(limit_rec);
            {
                let mut r = File::open(path).map(noodles_bam::io::Reader::new)?;
                r.read_header()?;
                for x in r.records().take(limit_rec) {
                    records.push(x?);
                }
            }
            let raw_bytes: u64 = records.len() as u64;
            println!(
                "writing {raw_bytes} records to {out_dir} (level 6)\n  (each run writes, finishes, then the file is inflated and checksummed)"
            );
            fs::create_dir_all(out_dir)?;
            let out_path = Path::new(out_dir).join("io_api_bench.bam");
            let check = |p: &Path| -> Res<Out> {
                let mut inflated = Vec::new();
                bgzf::io::Reader::new(File::open(p)?).read_to_end(&mut inflated)?;
                let mut crc = Crc::new();
                crc.update(&inflated);
                Ok((inflated.len() as u64, u64::from(crc.sum())))
            };
            let mut want: Option<Out> = None;
            let mut rows: [Option<f64>; 2] = [None; 2];
            for (k, name) in writers.into_iter().enumerate() {
                if !bench::want(name) {
                    continue;
                }
                let mut write_once = || -> Res<()> {
                    match name {
                        "ours io::Writer" => {
                            let mut w = par::io::Writer::new(File::create(&out_path)?);
                            w.write_header(&header)?;
                            for rec in &records {
                                w.write_record(&header, rec)?;
                            }
                            w.into_inner().finish()?;
                        }
                        _ => {
                            let mut w = noodles_bam::io::Writer::from(
                                bgzf::io::MultithreadedWriter::with_worker_count(
                                    nz,
                                    File::create(&out_path)?,
                                ),
                            );
                            w.write_header(&header)?;
                            for rec in &records {
                                w.write_record(&header, rec)?;
                            }
                            w.into_inner().finish()?;
                        }
                    }
                    Ok(())
                };
                write_once()?; // warm-up
                let (ts, ()) = bench::try_sample(iters, &mut write_once)?;
                let got = check(&out_path)?;
                let bad = *want.get_or_insert(got) != got;
                mismatch |= bad;
                let size = fs::metadata(&out_path)?.len();
                bench::record(name, &ts, format!("{size} {} {}", got.0, got.1));
                println!(
                    "  {name:<52} {:9.1} ms [{:.1}-{:.1}] out {:.1} MiB {}",
                    ts[ts.len() / 2],
                    ts[0],
                    ts[ts.len() - 1],
                    size as f64 / 1048576.0,
                    if bad { "MISMATCH" } else { "" }
                );
                rows[k] = Some(ts[ts.len() / 2]);
            }
            if let [Some(a), Some(b)] = rows {
                println!("    -> ours io::Writer: {:.2}x {stock_writer}", a / b);
            }
            fs::remove_file(&out_path)?;
        }
    }

    if mismatch {
        eprintln!("RESULTS DIFFER");
        std::process::exit(1);
    }
    println!("all results equal");
    Ok(())
}
