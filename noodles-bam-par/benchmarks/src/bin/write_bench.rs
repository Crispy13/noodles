//! BAM *writing* benchmark, the same thread count on both sides (default 12; Cycle 7 batch C).
//!
//! * `raw`: pre-loaded raw records -> `ParallelWriter::write_raw_record`
//!   vs stock `bgzf::MultithreadedWriter` + `bam::io::Writer` vs rust-htslib `set_threads`.
//! * `record`: pre-loaded `bam::Record` / `RecordBuf` -> `write_record` / `write_alignment_record`.
//! * `pipe`: read (raw_records / MultithreadedReader / htslib) -> write.
//! * `subset`: `par_query_to_writer` (whole contig, ~1000 regions) and `par_filter_to_writer`
//!   keep-all vs rust-htslib fetch + write.
//!
//! Usage: write_bench <input.bam> <out_dir> [threads=12] [iters=5] [modes=raw,record,pipe,subset] [levels=1,6] [limit_rec=300000]
//!
//! `recompress(true)` and the copied-block counter are always measured.
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. Sections are `[<mode>] level <l>` (subset:
//! `[subset] level <l>: <what>`), rows the printed labels; the check is the output size in bytes
//! (with the record count where the row has one).

use std::{
    env,
    fs::{self, File},
    io::{BufWriter, Read, Write},
    num::NonZero,
    sync::Arc,
    time::Instant,
};

use noodles_bam::{self as bam, Record};
use noodles_bam_par::{ParallelReader, ParallelWriter};
use noodles_bam_par_benchmarks as bench;
use noodles_bgzf::{self as bgzf, io::writer::CompressionLevel};
use noodles_core::{Position, Region};
use noodles_sam::{self as sam, alignment::RecordBuf, alignment::io::Write as _};
use rust_htslib::bam::{self as hts, Read as HtsRead};

type Res<T> = Result<T, Box<dyn std::error::Error>>;

/// The part of a row's check that comes from the closure's result.
trait Chk {
    fn chk(&self) -> String;
}

impl Chk for () {
    fn chk(&self) -> String {
        String::new()
    }
}

impl Chk for u64 {
    fn chk(&self) -> String {
        self.to_string()
    }
}

/// Runs the row `label` of the current section (nothing when `BENCH_FILTER` skips it) and records
/// it with the record count the closure returns and the size of `out`. Returns the median wall
/// time (ms) and the last result.
fn time<T: Chk>(label: &str, iters: usize, out: &str, f: impl FnMut() -> Res<T>) -> Res<Option<(f64, T)>> {
    if !bench::want(label) {
        return Ok(None);
    }
    let (ts, last) = bench::try_sample(iters, f)?;
    let check = [last.chk(), file_size(out).to_string()];
    bench::record(label, &ts, if check[0].is_empty() { check[1].clone() } else { check.join(" ") });
    Ok(Some((ts[ts.len() / 2], last)))
}

/// The median of a row that ran.
fn ms<T>(r: &Option<(f64, T)>) -> Option<f64> {
    r.as_ref().map(|r| r.0)
}

/// The printed row for a row that ran.
fn row<T>(label: &str, r: &Option<(f64, T)>, out: &str) -> Option<Row> {
    r.as_ref().map(|r| Row { label: label.into(), ms: r.0, size: file_size(out) })
}

/// How many times faster `par` is than the htslib row, when both ran.
fn speedup(hts: Option<f64>, par: Option<f64>) -> Option<f64> {
    par.zip(hts).map(|(p, h)| h / p)
}

/// Prints `par vs stock` / `par vs htslib` when the three rows ran.
fn versus(stock: Option<f64>, par: Option<f64>, hts: Option<f64>) {
    if let (Some(s), Some(p), Some(h)) = (stock, par, hts) {
        println!("      par vs stock: {:.2}x   par vs htslib: {:.2}x", s / p, h / p);
    }
}

fn file_size(p: &str) -> u64 {
    fs::metadata(p).map(|m| m.len()).unwrap_or(0)
}

/// Counts BGZF blocks (and empty blocks) in a file.
fn count_blocks(p: &str) -> Res<(u64, u64)> {
    let mut buf = Vec::new();
    File::open(p)?.read_to_end(&mut buf)?;
    let (mut off, mut n, mut empty) = (0usize, 0u64, 0u64);
    while off + 18 <= buf.len() {
        let bsize = u16::from_le_bytes([buf[off + 16], buf[off + 17]]) as usize + 1;
        let isize = u32::from_le_bytes(buf[off + bsize - 4..off + bsize].try_into()?);
        n += 1;
        if isize == 0 {
            empty += 1;
        }
        off += bsize;
    }
    Ok((n, empty))
}

/// Reads `path` with rust-htslib and returns the record count.
fn hts_count(path: &str) -> Res<u64> {
    let mut r = hts::Reader::from_path(path)?;
    let mut rec = hts::Record::new();
    let mut n = 0u64;
    while let Some(x) = r.read(&mut rec) {
        x?;
        n += 1;
    }
    Ok(n)
}

struct Row {
    label: String,
    ms: f64,
    size: u64,
}

/// Prints the rows that ran (the title only if one did); the ratio is against the first row.
fn report(title: &str, rows: &[Option<Row>]) {
    if rows.iter().all(Option::is_none) {
        return;
    }
    println!("  {title}");
    let base = rows.first().and_then(Option::as_ref).map(|r| r.ms);
    for r in rows.iter().flatten() {
        match base {
            Some(base) => println!(
                "    {:<44} {:9.1} ms  ({:5.2}x vs first)  out {:8.2} MiB",
                r.label,
                r.ms,
                base / r.ms,
                r.size as f64 / 1048576.0
            ),
            None => println!(
                "    {:<44} {:9.1} ms  out {:8.2} MiB",
                r.label,
                r.ms,
                r.size as f64 / 1048576.0
            ),
        }
    }
}

fn main() -> Res<()> {
    bench::init();
    let args: Vec<String> = env::args().collect();
    if args.len() < 3 {
        eprintln!("usage: write_bench <input.bam> <out_dir> [threads] [iters] [modes] [levels] [limit_rec]");
        std::process::exit(2);
    }
    let input = args[1].clone();
    let out_dir = args[2].clone();
    let threads: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(5);
    let modes: Vec<String> = args
        .get(5)
        .map(|s| s.split(',').map(str::to_string).collect())
        .unwrap_or_else(|| ["raw", "record", "pipe", "subset"].map(str::to_string).to_vec());
    let levels: Vec<u32> = args
        .get(6)
        .map(|s| s.split(',').filter_map(|x| x.parse().ok()).collect())
        .unwrap_or_else(|| vec![1, 6]);
    let limit_rec: usize = args.get(7).and_then(|s| s.parse().ok()).unwrap_or(300_000);
    fs::create_dir_all(&out_dir)?;
    let nz = NonZero::new(threads).unwrap();
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let want = |m: &str| modes.iter().any(|x| x == m);
    println!(
        "=== write_bench: {threads}T vs {threads}T, iters={iters}, modes={modes:?}, levels={levels:?} ===\nInput: {input} ({:.1} MiB)",
        file_size(&input) as f64 / 1048576.0
    );

    // ---- pre-load -------------------------------------------------------------------------
    let t0 = Instant::now();
    let loader = ParallelReader::builder(&input)
        .allow_unindexed(true)
        .thread_pool(Arc::clone(&pool))
        .build()?;
    let header: sam::Header = loader.header().clone();
    let mut slab: Vec<u8> = Vec::new();
    let mut ranges: Vec<(usize, usize)> = Vec::new();
    let (mut pos_lo, mut pos_hi, mut ref_id) = (i32::MAX, 0i32, 0i32);
    if want("raw") || want("pipe") || want("subset") {
        for rec in loader.raw_records()? {
            let rec = rec?;
            let b = rec.as_bytes();
            let s = slab.len();
            slab.extend_from_slice(b);
            ranges.push((s, slab.len()));
            let rid = i32::from_le_bytes(b[0..4].try_into()?);
            let pos = i32::from_le_bytes(b[4..8].try_into()?);
            if rid >= 0 && pos >= 0 {
                ref_id = rid;
                pos_lo = pos_lo.min(pos);
                pos_hi = pos_hi.max(pos);
            }
        }
    }
    println!(
        "preloaded {} raw records ({:.1} MiB uncompressed) in {:.1} s; ref_id={ref_id} pos {pos_lo}..{pos_hi}",
        ranges.len(),
        slab.len() as f64 / 1048576.0,
        t0.elapsed().as_secs_f64()
    );

    // hts header template
    let hts_header = {
        let r = hts::Reader::from_path(&input)?;
        hts::Header::from_template(r.header())
    };
    let hts_level = |l: u32| match l {
        0 => hts::CompressionLevel::Uncompressed,
        n => hts::CompressionLevel::Level(n),
    };
    let stock_level = |l: u32| CompressionLevel::new(l as u8).unwrap();
    let par_writer = |l: u32, path: &str, recompress: bool| -> Res<ParallelWriter<BufWriter<File>>> {
        let b = ParallelWriter::builder().thread_pool(Arc::clone(&pool)).compression_level(l);
        let b = b.recompress(recompress);
        Ok(b.build_from_path(path)?)
    };
    let stock_mt = |l: u32, path: &str| -> Res<bam::io::Writer<bgzf::io::MultithreadedWriter<BufWriter<File>>>> {
        let out = BufWriter::with_capacity(256 * 1024, File::create(path)?);
        let w = bgzf::io::multithreaded_writer::Builder::default()
            .set_worker_count(nz)
            .set_compression_level(stock_level(l))
            .build_from_writer(out);
        Ok(bam::io::Writer::from(w))
    };

    // ---- raw ------------------------------------------------------------------------------
    if want("raw") {
        // htslib records (same data) pre-loaded
        let mut hts_recs: Vec<hts::Record> = Vec::with_capacity(ranges.len());
        let hts_label = "rust-htslib Writer (hts Record)";
        let hts_wanted = levels.iter().any(|l| {
            bench::section(format!("[raw] level {l}"));
            bench::want(hts_label)
        });
        if hts_wanted {
            let mut r = hts::Reader::from_path(&input)?;
            r.set_threads(threads)?;
            let mut rec = hts::Record::new();
            while let Some(x) = r.read(&mut rec) {
                x?;
                hts_recs.push(rec.clone());
            }
        }
        println!("\n[raw] pre-loaded records -> file ({} records)", ranges.len());
        for &l in &levels {
            bench::section(format!("[raw] level {l}"));
            let p_stock = format!("{out_dir}/raw_stock_l{l}.bam");
            let p_par = format!("{out_dir}/raw_par_l{l}.bam");
            let p_hts = format!("{out_dir}/raw_hts_l{l}.bam");
            let (n_s, n_p, n_h) = ("stock MT writer (write_all raw)", "noodles-bam-par write_raw_record", "rust-htslib Writer (hts Record)");
            let ms_s = time(n_s, iters, &p_stock, || {
                let mut w = stock_mt(l, &p_stock)?;
                w.write_header(&header)?;
                for &(s, e) in &ranges {
                    let len = ((e - s) as u32).to_le_bytes();
                    w.get_mut().write_all(&len)?;
                    w.get_mut().write_all(&slab[s..e])?;
                }
                w.into_inner().finish()?;
                Ok(())
            })?;
            let ms_p = time(n_p, iters, &p_par, || {
                let mut w = par_writer(l, &p_par, false)?;
                w.write_header(&header)?;
                for &(s, e) in &ranges {
                    w.write_raw_record(&slab[s..e])?;
                }
                w.finish()?;
                Ok(())
            })?;
            let ms_h = time(n_h, iters, &p_hts, || {
                let mut w = hts::Writer::from_path(&p_hts, &hts_header, hts::Format::Bam)?;
                w.set_threads(threads)?;
                w.set_compression_level(hts_level(l))?;
                for r in &hts_recs {
                    w.write(r)?;
                }
                Ok(())
            })?;
            report(
                &format!("level {l}"),
                &[row(n_s, &ms_s, &p_stock), row(n_p, &ms_p, &p_par), row(n_h, &ms_h, &p_hts)],
            );
            versus(ms(&ms_s), ms(&ms_p), ms(&ms_h));
            for p in [&p_stock, &p_par, &p_hts] {
                let _ = fs::remove_file(p);
            }
        }
        drop(hts_recs);
    }

    // ---- record / recordbuf ---------------------------------------------------------------
    if want("record") {
        let mut recs: Vec<Record> = Vec::new();
        {
            let f = File::open(&input)?;
            let mut r = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(nz, f));
            r.read_header()?;
            let mut rec = Record::default();
            while recs.len() < limit_rec && r.read_record(&mut rec)? != 0 {
                let mut c = Record::default();
                std::mem::swap(&mut c, &mut rec);
                recs.push(c);
            }
        }
        let bufs: Vec<RecordBuf> = recs
            .iter()
            .map(|r| RecordBuf::try_from_alignment_record(&header, r))
            .collect::<Result<_, _>>()?;
        println!("\n[record] {} bam::Record / RecordBuf -> file", recs.len());
        for &l in &levels {
            bench::section(format!("[record] level {l}"));
            let p_stock = format!("{out_dir}/rec_stock_l{l}.bam");
            let p_par = format!("{out_dir}/rec_par_l{l}.bam");
            let p_stock_b = format!("{out_dir}/recbuf_stock_l{l}.bam");
            let p_par_b = format!("{out_dir}/recbuf_par_l{l}.bam");
            let (n_s, n_p, n_sb, n_pb) = (
                "stock MT + write_record(bam::Record)",
                "par write_record(bam::Record)",
                "stock MT + write_alignment_record(RecordBuf)",
                "par write_alignment_record(RecordBuf)",
            );
            let ms_s = time(n_s, iters, &p_stock, || {
                let mut w = stock_mt(l, &p_stock)?;
                w.write_header(&header)?;
                for r in &recs {
                    w.write_record(&header, r)?;
                }
                w.into_inner().finish()?;
                Ok(())
            })?;
            let ms_p = time(n_p, iters, &p_par, || {
                let mut w = par_writer(l, &p_par, false)?;
                w.write_header(&header)?;
                for r in &recs {
                    w.write_record(&header, r)?;
                }
                w.finish()?;
                Ok(())
            })?;
            let ms_sb = time(n_sb, iters, &p_stock_b, || {
                let mut w = stock_mt(l, &p_stock_b)?;
                w.write_alignment_header(&header)?;
                for r in &bufs {
                    w.write_alignment_record(&header, r)?;
                }
                w.into_inner().finish()?;
                Ok(())
            })?;
            let ms_pb = time(n_pb, iters, &p_par_b, || {
                let mut w = par_writer(l, &p_par_b, false)?;
                w.write_header(&header)?;
                for r in &bufs {
                    w.write_alignment_record(&header, r)?;
                }
                w.finish()?;
                Ok(())
            })?;
            report(
                &format!("level {l}"),
                &[row(n_s, &ms_s, &p_stock), row(n_p, &ms_p, &p_par), row(n_sb, &ms_sb, &p_stock_b), row(n_pb, &ms_pb, &p_par_b)],
            );
            for p in [&p_stock, &p_par, &p_stock_b, &p_par_b] {
                let _ = fs::remove_file(p);
            }
        }
    }

    // ---- pipe -----------------------------------------------------------------------------
    if want("pipe") {
        println!("\n[pipe] read -> write (all records)");
        let reader = ParallelReader::builder(&input)
            .allow_unindexed(true)
            .thread_pool(Arc::clone(&pool))
            .build()?;
        for &l in &levels {
            bench::section(format!("[pipe] level {l}"));
            let p_stock = format!("{out_dir}/pipe_stock_l{l}.bam");
            let p_par = format!("{out_dir}/pipe_par_l{l}.bam");
            let p_hts = format!("{out_dir}/pipe_hts_l{l}.bam");
            let hts_label = format!("rust-htslib read({threads}T) + write({threads}T)");
            let (n_s, n_p, n_h) = ("stock MT reader + MT writer", "par raw_records -> write_raw_record", hts_label.as_str());
            let ms_s = time(n_s, iters, &p_stock, || {
                let f = File::open(&input)?;
                let mut r = bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(nz, f));
                let h = r.read_header()?;
                let mut w = stock_mt(l, &p_stock)?;
                w.write_header(&h)?;
                let mut rec = Record::default();
                while r.read_record(&mut rec)? != 0 {
                    w.write_record(&h, &rec)?;
                }
                w.into_inner().finish()?;
                Ok(())
            })?;
            let ms_p = time(n_p, iters, &p_par, || {
                let mut w = par_writer(l, &p_par, false)?;
                w.write_header(reader.header())?;
                for rec in reader.raw_records()? {
                    w.write_raw_record(rec?.as_bytes())?;
                }
                w.finish()?;
                Ok(())
            })?;
            let ms_h = time(n_h, iters, &p_hts, || {
                let mut r = hts::Reader::from_path(&input)?;
                r.set_threads(threads)?;
                let h = hts::Header::from_template(r.header());
                let mut w = hts::Writer::from_path(&p_hts, &h, hts::Format::Bam)?;
                w.set_threads(threads)?;
                w.set_compression_level(hts_level(l))?;
                let mut rec = hts::Record::new();
                while let Some(x) = r.read(&mut rec) {
                    x?;
                    w.write(&rec)?;
                }
                Ok(())
            })?;
            report(
                &format!("level {l}"),
                &[row(n_s, &ms_s, &p_stock), row(n_p, &ms_p, &p_par), row(n_h, &ms_h, &p_hts)],
            );
            versus(ms(&ms_s), ms(&ms_p), ms(&ms_h));
            for p in [&p_stock, &p_par, &p_hts] {
                let _ = fs::remove_file(p);
            }
        }
    }

    // ---- subset ---------------------------------------------------------------------------
    if want("subset") {
        println!("\n[subset] par_query_to_writer / par_filter_to_writer vs rust-htslib fetch+write");
        let reader = ParallelReader::builder(&input)
            .thread_pool(Arc::clone(&pool))
            .build()?;
        let name = header
            .reference_sequences()
            .get_index(ref_id as usize)
            .map(|(n, _)| n.to_string())
            .ok_or("no contig")?;
        let whole: Region = name.parse()?;
        // ~1000 deterministic regions (50% duty) over the covered span.
        let span = (pos_hi - pos_lo) as usize;
        let step = (span / 1000).max(2);
        let mut regions: Vec<Region> = Vec::new();
        let mut seed = 0x9e3779b97f4a7c15u64;
        let mut cur = pos_lo as usize + 1;
        while cur + step < pos_hi as usize {
            seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
            let len = step / 4 + (seed >> 33) as usize % (step / 2).max(1);
            let s = Position::try_from(cur)?;
            let e = Position::try_from(cur + len)?;
            regions.push(Region::new(name.clone(), s..=e));
            cur += step;
        }
        println!("  contig {name}, {} regions", regions.len());
        let tid = ref_id as u32;
        let mut hts_ref = hts::IndexedReader::from_path(&input)?;
        hts_ref.set_threads(threads)?;
        drop(hts_ref);

        for &l in &levels {
            let p_par = format!("{out_dir}/sub_par_l{l}.bam");
            let p_par_r = format!("{out_dir}/sub_parr_l{l}.bam");
            let p_hts = format!("{out_dir}/sub_hts_l{l}.bam");
            let p_flt = format!("{out_dir}/flt_par_l{l}.bam");
            let p_flt_r = format!("{out_dir}/flt_parr_l{l}.bam");
            let p_fhts = format!("{out_dir}/flt_hts_l{l}.bam");
            let p_reg = format!("{out_dir}/reg_par_l{l}.bam");
            let p_reg_r = format!("{out_dir}/reg_parr_l{l}.bam");
            let p_rhts = format!("{out_dir}/reg_hts_l{l}.bam");
            let mut copied = (0u64, 0u64);

            // whole contig
            bench::section(format!("[subset] level {l}: whole contig"));
            let hts_label = format!("rust-htslib fetch + write ({threads}T+{threads}T)");
            let (n_p, n_pr, n_h) = ("par_query_to_writer (pass-through)", "par_query_to_writer (recompress(true))", hts_label.as_str());
            let ms_p = time(n_p, iters, &p_par, || {
                let mut w = par_writer(l, &p_par, false)?;
                w.write_header(reader.header())?;
                let n = reader.par_query_to_writer(std::slice::from_ref(&whole), &mut w, |_| Ok(true))?;
                {
                    copied.0 = w.copied_blocks();
                }
                w.finish()?;
                Ok(n)
            })?;
            let _ = &mut copied;
            let c_whole = copied.0;
            let ms_pr = time(n_pr, iters, &p_par_r, || {
                let mut w = par_writer(l, &p_par_r, true)?;
                w.write_header(reader.header())?;
                let n = reader.par_query_to_writer(std::slice::from_ref(&whole), &mut w, |_| Ok(true))?;
                w.finish()?;
                Ok(n)
            })?;
            let ms_h = time(n_h, iters, &p_hts, || {
                let mut r = hts::IndexedReader::from_path(&input)?;
                r.set_threads(threads)?;
                let h = hts::Header::from_template(r.header());
                let mut w = hts::Writer::from_path(&p_hts, &h, hts::Format::Bam)?;
                w.set_threads(threads)?;
                w.set_compression_level(hts_level(l))?;
                r.fetch(tid)?;
                let mut rec = hts::Record::new();
                let mut n = 0u64;
                while let Some(x) = r.read(&mut rec) {
                    x?;
                    w.write(&rec)?;
                    n += 1;
                }
                Ok(n)
            })?;
            if let (Some((_, n_p)), Some((_, n_h))) = (&ms_p, &ms_h) {
                assert_eq!(n_p, n_h, "whole-contig count par vs htslib");
            }
            if let (Some((_, n_p)), Some((_, n_pr))) = (&ms_p, &ms_pr) {
                assert_eq!(n_p, n_pr);
            }
            let mut blocks = None;
            if let Some((_, n_p)) = &ms_p {
                let (blk, empty) = count_blocks(&p_par)?;
                assert_eq!(empty, 1, "exactly one (EOF) empty block");
                assert_eq!(hts_count(&p_par)?, *n_p, "rust-htslib reads the pass-through output");
                blocks = Some(blk);
            }
            let n_title = ms_p.as_ref().or(ms_pr.as_ref()).or(ms_h.as_ref()).map(|r| r.1);
            if let Some(n) = n_title {
                report(
                    &format!("level {l}: whole contig ({n} records)"),
                    &[row(n_p, &ms_p, &p_par), row(n_pr, &ms_pr, &p_par_r), row(n_h, &ms_h, &p_hts)],
                );
            }
            if let Some(blk) = blocks {
                match speedup(ms(&ms_h), ms(&ms_p)) {
                    Some(x) => println!("      output blocks {blk}, copied {c_whole}; par vs htslib {x:.2}x"),
                    None => println!("      output blocks {blk}, copied {c_whole}"),
                }
            }

            // par_filter_to_writer keep-all
            bench::section(format!("[subset] level {l}: par_filter_to_writer keep-all"));
            let hts_label = format!("rust-htslib read + write ({threads}T+{threads}T)");
            let (n_f, n_fr, n_fh) = ("par_filter_to_writer (pass-through)", "par_filter_to_writer (recompress(true))", hts_label.as_str());
            let ms_f = time(n_f, iters, &p_flt, || {
                let mut w = par_writer(l, &p_flt, false)?;
                w.write_header(reader.header())?;
                let n = reader.par_filter_to_writer(&mut w, |_| Ok(true))?;
                {
                    copied.1 = w.copied_blocks();
                }
                w.finish()?;
                Ok(n)
            })?;
            let c_flt = copied.1;
            let ms_fr = time(n_fr, iters, &p_flt_r, || {
                let mut w = par_writer(l, &p_flt_r, true)?;
                w.write_header(reader.header())?;
                let n = reader.par_filter_to_writer(&mut w, |_| Ok(true))?;
                w.finish()?;
                Ok(n)
            })?;
            let ms_fh = time(n_fh, iters, &p_fhts, || {
                let mut r = hts::Reader::from_path(&input)?;
                r.set_threads(threads)?;
                let h = hts::Header::from_template(r.header());
                let mut w = hts::Writer::from_path(&p_fhts, &h, hts::Format::Bam)?;
                w.set_threads(threads)?;
                w.set_compression_level(hts_level(l))?;
                let mut rec = hts::Record::new();
                let mut n = 0u64;
                while let Some(x) = r.read(&mut rec) {
                    x?;
                    w.write(&rec)?;
                    n += 1;
                }
                Ok(n)
            })?;
            if let (Some((_, n_f)), Some((_, n_fh))) = (&ms_f, &ms_fh) {
                assert_eq!(n_f, n_fh);
            }
            let mut blocks = None;
            if let Some((_, n_f)) = &ms_f {
                let (blk, empty) = count_blocks(&p_flt)?;
                assert_eq!(empty, 1, "exactly one (EOF) empty block");
                assert_eq!(hts_count(&p_flt)?, *n_f, "rust-htslib reads the pass-through output");
                blocks = Some(blk);
            }
            let n_title = ms_f.as_ref().or(ms_fr.as_ref()).or(ms_fh.as_ref()).map(|r| r.1);
            if let Some(n) = n_title {
                report(
                    &format!("level {l}: par_filter_to_writer keep-all ({n} records)"),
                    &[row(n_f, &ms_f, &p_flt), row(n_fr, &ms_fr, &p_flt_r), row(n_fh, &ms_fh, &p_fhts)],
                );
            }
            if let Some(blk) = blocks {
                match speedup(ms(&ms_fh), ms(&ms_f)) {
                    Some(x) => println!("      output blocks {blk}, copied {c_flt}; par vs htslib {x:.2}x"),
                    None => println!("      output blocks {blk}, copied {c_flt}"),
                }
            }

            // ~1000 regions
            bench::section(format!("[subset] level {l}: {} regions", regions.len()));
            let hts_label = format!("rust-htslib fetch x N + write ({threads}T+{threads}T)");
            let (n_g, n_gr, n_rh) = ("par_query_to_writer (pass-through)", "par_query_to_writer (recompress(true))", hts_label.as_str());
            let ms_g = time(n_g, iters, &p_reg, || {
                let mut w = par_writer(l, &p_reg, false)?;
                w.write_header(reader.header())?;
                let n = reader.par_query_to_writer(&regions, &mut w, |_| Ok(true))?;
                {
                    copied.0 = w.copied_blocks();
                }
                w.finish()?;
                Ok(n)
            })?;
            let c_reg = copied.0;
            let ms_gr = time(n_gr, iters, &p_reg_r, || {
                let mut w = par_writer(l, &p_reg_r, true)?;
                w.write_header(reader.header())?;
                let n = reader.par_query_to_writer(&regions, &mut w, |_| Ok(true))?;
                w.finish()?;
                Ok(n)
            })?;
            let ms_rh = time(n_rh, iters, &p_rhts, || {
                let mut r = hts::IndexedReader::from_path(&input)?;
                r.set_threads(threads)?;
                let h = hts::Header::from_template(r.header());
                let mut w = hts::Writer::from_path(&p_rhts, &h, hts::Format::Bam)?;
                w.set_threads(threads)?;
                w.set_compression_level(hts_level(l))?;
                let mut rec = hts::Record::new();
                let mut n = 0u64;
                let mut prev_end = 0i64;
                for reg in &regions {
                    let s = usize::from(reg.interval().start().unwrap()) as i64 - 1;
                    let e = usize::from(reg.interval().end().unwrap()) as i64;
                    r.fetch((tid, s, e))?;
                    while let Some(x) = r.read(&mut rec) {
                        x?;
                        // match par_query_to_writer's dedup of records started in an earlier region
                        #[allow(clippy::int_plus_one)] // as in the measured baseline: the 1-based start
                        if prev_end > 0 && rec.pos() + 1 <= prev_end {
                            continue;
                        }
                        w.write(&rec)?;
                        n += 1;
                    }
                    prev_end = e;
                }
                Ok(n)
            })?;
            if let (Some((_, n_g)), Some((_, n_rh))) = (&ms_g, &ms_rh) {
                assert_eq!(n_g, n_rh, "region count par vs htslib");
            }
            let mut blocks = None;
            if let Some((_, n_g)) = &ms_g {
                let (blk, empty) = count_blocks(&p_reg)?;
                assert_eq!(empty, 1, "exactly one (EOF) empty block");
                assert_eq!(hts_count(&p_reg)?, *n_g, "rust-htslib reads the pass-through output");
                blocks = Some(blk);
            }
            let n_title = ms_g.as_ref().or(ms_gr.as_ref()).or(ms_rh.as_ref()).map(|r| r.1);
            if let Some(n) = n_title {
                report(
                    &format!("level {l}: {} regions ({n} records)", regions.len()),
                    &[row(n_g, &ms_g, &p_reg), row(n_gr, &ms_gr, &p_reg_r), row(n_rh, &ms_rh, &p_rhts)],
                );
            }
            if let Some(blk) = blocks {
                match speedup(ms(&ms_rh), ms(&ms_g)) {
                    Some(x) => println!("      output blocks {blk}, copied {c_reg}; par vs htslib {x:.2}x"),
                    None => println!("      output blocks {blk}, copied {c_reg}"),
                }
            }
            for p in [&p_par, &p_par_r, &p_hts, &p_flt, &p_flt_r, &p_fhts, &p_reg, &p_reg_r, &p_rhts] {
                let _ = fs::remove_file(p);
            }
        }
    }
    Ok(())
}
