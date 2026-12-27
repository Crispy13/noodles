//! General BAM I/O benchmark: (1) BAM -> BAM filter and write, (2) streaming read, (3) FASTQ-style
//! sequence and quality decode, stock noodles / rust-htslib / `noodles-bam-par`.
//!
//! Usage: bam_io_bench <input.bam> <out_dir> [threads=12] [iters=3]
//!        bam_io_bench --slice <src.bam> <region> <dst.bam>
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. Sections are the printed `[n]` headings.

use std::{
    env,
    fs::{self, File},
    io::{self, BufWriter, Read},
    num::NonZero,
    sync::Arc,
};

use noodles_bam::{self as bam, Record};
use noodles_bam_par::{
    ParallelReader, ParallelWriter, RecordFilter, RecordRefExt, StreamReader,
};
use noodles_bam_par_benchmarks as bench;
use noodles_bgzf as bgzf;
use noodles_sam::alignment::record::Flags;
use rust_htslib::bam::{self as hts_bam, Read as HtsRead};

fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let args: Vec<String> = env::args().collect();
    if args.get(1).map(String::as_str) == Some("--slice") && args.len() == 5 {
        let src = &args[2];
        let reg: noodles_core::Region = args[3].parse()?;
        let dst = &args[4];
        if let Some(parent) = std::path::Path::new(dst).parent() {
            fs::create_dir_all(parent)?;
        }
        let reader = ParallelReader::open(src)?;
        let mut pw = ParallelWriter::from_path(dst)?;
        pw.write_header(reader.header())?;
        let n = reader.par_query_to_writer(std::slice::from_ref(&reg), &mut pw, |_| Ok(true))?;
        pw.finish()?;
        println!("Sliced {n} records from {src} ({reg}) -> {dst}");
        return Ok(());
    }
    if args.len() < 3 {
        eprintln!(
            "Usage: {} <input.bam> <out_dir> [threads=12] [iters=3]",
            args[0]
        );
        std::process::exit(2);
    }
    let input_bam = &args[1];
    let out_dir = &args[2];
    let threads: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(12);
    let iters: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(3);
    fs::create_dir_all(out_dir)?;

    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()?,
    );
    let filter = RecordFilter::mapped_primary().min_mapq(20);
    let nz_threads = NonZero::new(threads).unwrap();
    let in_size = fs::metadata(input_bam)?.len();
    println!(
        "=== General BAM I/O {threads}T Fair Benchmark ===\nInput: {input_bam} ({:.2} MiB), threads={threads}, iters={iters}, CRC32=ON\nFilter: mapped_primary + min_mapq(20)",
        in_size as f64 / (1024.0 * 1024.0)
    );

    // -------------------------------------------------------------------------
    // 1. BAM -> BAM Filter & Compress (level 6 default)
    // -------------------------------------------------------------------------
    let stock_out = format!("{out_dir}/stock_mt_filter.bam");
    let hts_out = format!("{out_dir}/hts_mt_filter.bam");
    let par_out = format!("{out_dir}/par_filter.bam");

    bench::section("[1] BAM -> BAM Filter + Write");
    let label_stock = "noodles MT(reader+writer)";
    let label_hts = format!("rust-htslib MT({threads}T+{threads}T)");
    let label_par = format!("noodles-bam-par ({threads}T)");

    // A. Stock noodles-bam over noodles-bgzf::MultithreadedReader + MultithreadedWriter
    let mut stock_row = None;
    if bench::want(label_stock) {
        let (times, kept) = bench::try_sample(iters, || {
            let in_f = File::open(input_bam)?;
            let bgzf_r = bgzf::io::MultithreadedReader::with_worker_count(nz_threads, in_f);
            let mut reader = bam::io::Reader::from(bgzf_r);
            let header = reader.read_header()?;

            let out_f = BufWriter::with_capacity(256 * 1024, File::create(&stock_out)?);
            let bgzf_w = bgzf::io::MultithreadedWriter::with_worker_count(nz_threads, out_f);
            let mut writer = bam::io::Writer::from(bgzf_w);
            writer.write_header(&header)?;

            let mut rec = Record::default();
            let mut kept = 0u64;
            while reader.read_record(&mut rec)? != 0 {
                if rec.matches_filter(filter) {
                    writer.write_record(&header, &rec)?;
                    kept += 1;
                }
            }
            writer.into_inner().finish()?;
            Ok::<u64, io::Error>(kept)
        })?;
        // Only the stock output size is in the check; the other writers' sizes are not known to be
        // independent of scheduling.
        bench::record(label_stock, &times, format!("{kept} {}", fs::metadata(&stock_out)?.len()));
        stock_row = Some((bench::median(&times), kept));
    }

    // B. rust-htslib (threads reading + threads writing)
    let excl_bits = Flags::UNMAPPED.bits()
        | Flags::SECONDARY.bits()
        | Flags::SUPPLEMENTARY.bits()
        | Flags::DUPLICATE.bits()
        | Flags::QC_FAIL.bits();
    let mut hts_row = None;
    if bench::want(&label_hts) {
        let (times, kept) = bench::try_sample(iters, || {
            let mut reader = hts_bam::Reader::from_path(input_bam)?;
            reader.set_threads(threads)?;
            let header = hts_bam::Header::from_template(reader.header());
            let mut writer =
                hts_bam::Writer::from_path(&hts_out, &header, hts_bam::Format::Bam)?;
            writer.set_threads(threads)?;
            let mut rec = hts_bam::Record::new();
            let mut kept = 0u64;
            while let Some(res) = reader.read(&mut rec) {
                res?;
                if (rec.flags() & excl_bits) == 0 && rec.mapq() >= 20 && rec.mapq() != 255 {
                    writer.write(&rec)?;
                    kept += 1;
                }
            }
            drop(writer);
            Ok::<u64, Box<dyn std::error::Error>>(kept)
        })?;
        bench::record(&label_hts, &times, kept);
        hts_row = Some((bench::median(&times), kept));
    }

    // C. noodles-bam-par (ParallelReader + par_filter_to_writer + ParallelWriter)
    let mut par_row = None;
    if bench::want(&label_par) {
        let (times, kept) = bench::try_sample(iters, || {
            let reader = ParallelReader::builder(input_bam)
                .allow_unindexed(true)
                .thread_pool(Arc::clone(&pool))
                .filter(filter)
                .build()?;
            let mut writer = ParallelWriter::builder()
                .thread_pool(Arc::clone(&pool))
                .build_from_path(&par_out)?;
            writer.write_header(reader.header())?;
            let kept = reader.par_filter_to_writer(&mut writer, |_| Ok(true))?;
            writer.finish()?;
            Ok::<u64, io::Error>(kept as u64)
        })?;
        bench::record(&label_par, &times, kept);
        par_row = Some((bench::median(&times), kept));
    }

    if let (Some((_, s)), Some((_, h))) = (stock_row, hts_row) {
        assert_eq!(s, h, "stock vs htslib kept mismatch");
    }
    if let (Some((_, p)), Some((_, s))) = (par_row, stock_row) {
        assert_eq!(p, s, "par vs stock kept mismatch");
    }

    if let Some(kept) = par_row.or(stock_row).or(hts_row).map(|r| r.1) {
        println!("\n[1] BAM -> BAM Filter + Write ({kept} kept records):");
        if let Some((m, _)) = stock_row {
            println!("  noodles MT(reader+writer): {m:8.1} ms");
        }
        if let Some((m, _)) = hts_row {
            println!("  rust-htslib MT({threads}T+{threads}T): {m:8.1} ms");
        }
        if let Some((m, _)) = par_row {
            let vs = |o: Option<(f64, u64)>, what: &str| {
                o.map_or_else(String::new, |o| format!("{:.2}x vs {what}", o.0 / m))
            };
            let parts = [vs(stock_row, "noodles-MT"), vs(hts_row, "rust-htslib")];
            let parts: Vec<_> = parts.iter().filter(|p| !p.is_empty()).collect();
            let ratios = if parts.is_empty() {
                String::new()
            } else {
                format!("  ({})", parts.iter().map(|p| p.as_str()).collect::<Vec<_>>().join(", "))
            };
            println!("  noodles-bam-par ({threads}T):   {m:8.1} ms{ratios}");
        }
    }

    // -------------------------------------------------------------------------
    // 2. Unseekable Stream Reading (StreamReader vs stock MultithreadedReader)
    // -------------------------------------------------------------------------
    bench::section("[2] Streaming Read (File / pipe R: Read)");
    let label_ss = "noodles bgzf::MultithreadedReader";
    let label_sp = "noodles-bam-par StreamReader";
    let mut ss_row = None;
    if bench::want(label_ss) {
        let (times, cnt) = bench::try_sample(iters, || {
            let f = File::open(input_bam)?;
            let bgzf_r = bgzf::io::MultithreadedReader::with_worker_count(nz_threads, f);
            let mut reader = bam::io::Reader::from(bgzf_r);
            let _hdr = reader.read_header()?;
            let mut rec = Record::default();
            let mut cnt = 0u64;
            while reader.read_record(&mut rec)? != 0 {
                if rec.matches_filter(filter) {
                    cnt += 1;
                }
            }
            Ok::<u64, io::Error>(cnt)
        })?;
        bench::record(label_ss, &times, cnt);
        ss_row = Some((bench::median(&times), cnt));
    }

    let mut sp_row = None;
    if bench::want(label_sp) {
        let (times, cnt) = bench::try_sample(iters, || {
            let f = File::open(input_bam)?;
            let mut sr = StreamReader::builder()
                .thread_pool(Arc::clone(&pool))
                .filter(filter)
                .build(f)?;
            let mut cnt = 0u64;
            sr.for_each_record(|_| {
                cnt += 1;
                Ok(())
            })?;
            Ok::<u64, io::Error>(cnt)
        })?;
        bench::record(label_sp, &times, cnt);
        sp_row = Some((bench::median(&times), cnt));
    }
    if let (Some((_, p)), Some((_, s))) = (sp_row, ss_row) {
        assert_eq!(p, s);
    }
    if let Some(cnt) = sp_row.or(ss_row).map(|r| r.1) {
        println!("\n[2] Streaming Read (File / pipe R: Read, {cnt} matched):");
        if let Some((m, _)) = ss_row {
            println!("  noodles bgzf::MultithreadedReader: {m:8.1} ms");
        }
        if let Some((m, _)) = sp_row {
            match ss_row {
                Some((s, _)) => println!("  noodles-bam-par StreamReader:      {m:8.1} ms  ({:.2}x speedup)", s / m),
                None => println!("  noodles-bam-par StreamReader:      {m:8.1} ms"),
            }
        }
    }

    // -------------------------------------------------------------------------
    // 3. BAM -> FASTQ-style Sequence + Quality ASCII Decoding
    // -------------------------------------------------------------------------
    bench::section(format!("[3] BAM -> FASTQ Sequence + Quality Decode ({threads}T end-to-end)"));
    let label_fs = "stock Sequence::iter + QualityScores::iter";
    let label_fa = "RecordRefExt AVX2 seq + qual ASCII";
    let fastq_reader = ParallelReader::builder(input_bam)
        .allow_unindexed(true)
        .thread_pool(Arc::clone(&pool))
        .filter(filter)
        .build()?;

    let mut fs_row = None;
    if bench::want(label_fs) {
        let (times, checksum) = bench::try_sample(iters, || {
            let parts = fastq_reader.par_fold_records(
                || (0u64, Vec::<u8>::with_capacity(256)),
                |(sum, scratch), rec| {
                    scratch.clear();
                    #[allow(clippy::useless_conversion)] // the measured stock conversion
                    for base in rec.sequence().iter() {
                        scratch.push(u8::from(base));
                    }
                    for q in rec.quality_scores().iter() {
                        scratch.push(q.min(93) + 33);
                    }
                    *sum = sum.wrapping_add(
                        scratch.first().copied().unwrap_or(0) as u64
                            + scratch.last().copied().unwrap_or(0) as u64
                            + scratch.len() as u64,
                    );
                    Ok(())
                },
            )?;
            Ok::<u64, io::Error>(parts.into_iter().map(|(s, _)| s).fold(0u64, u64::wrapping_add))
        })?;
        bench::record(label_fs, &times, checksum);
        fs_row = Some((bench::median(&times), checksum));
    }

    let mut fa_row = None;
    if bench::want(label_fa) {
        let (times, checksum) = bench::try_sample(iters, || {
            let parts = fastq_reader.par_fold_records(
                || (0u64, Vec::<u8>::with_capacity(256), Vec::<u8>::with_capacity(256)),
                |(sum, seq_buf, qual_buf), rec| {
                    rec.decode_sequence_into(seq_buf);
                    rec.decode_quality_ascii_into(qual_buf);
                    *sum = sum.wrapping_add(
                        seq_buf.first().copied().unwrap_or(0) as u64
                            + qual_buf.last().copied().unwrap_or(0) as u64
                            + (seq_buf.len() + qual_buf.len()) as u64,
                    );
                    Ok(())
                },
            )?;
            Ok::<u64, io::Error>(parts.into_iter().map(|(s, _, _)| s).fold(0u64, u64::wrapping_add))
        })?;
        bench::record(label_fa, &times, checksum);
        fa_row = Some((bench::median(&times), checksum));
    }
    if let (Some((_, a)), Some((_, s))) = (fa_row, fs_row) {
        assert_eq!(a, s, "FASTQ decode checksum mismatch");
    }
    if fs_row.is_some() || fa_row.is_some() {
        println!("\n[3] BAM -> FASTQ Sequence + Quality Decode ({threads}T end-to-end):");
        if let Some((m, _)) = fs_row {
            println!("  stock Sequence::iter + QualityScores::iter: {m:8.1} ms");
        }
        if let Some((m, _)) = fa_row {
            match fs_row {
                Some((s, _)) => println!("  RecordRefExt AVX2 seq + qual ASCII:         {m:8.1} ms  ({:.2}x speedup)", s / m),
                None => println!("  RecordRefExt AVX2 seq + qual ASCII:         {m:8.1} ms"),
            }
        }
    }

    // Quick sanity check that par_out is cleanly readable by stock noodles-bam and Read/Pull APIs
    if let Some((_, par_kept)) = par_row {
        let check_raw: Vec<u8> = {
            let mut v = Vec::new();
            File::open(&par_out)?.read_to_end(&mut v)?;
            v
        };
        let pull_cnt = ParallelReader::from_source_unindexed(Arc::new(check_raw) as Arc<dyn noodles_bam_par::ReadAt>)?
            .raw_records()?
            .count();
        assert_eq!(pull_cnt as u64, par_kept);
    }

    Ok(())
}
