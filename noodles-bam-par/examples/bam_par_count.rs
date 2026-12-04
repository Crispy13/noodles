//! Fair A/B benchmark and parity verifier: stock `noodles` vs `ParallelReader`
//! across `Pread`, `Mmap`, unindexed sync, SIMD/scalar parity (`--scalar`), `--tlen`, `--ordered`, and `--unmapped`.

use std::{
    env,
    fs::{self, File},
    io,
    time::Instant,
};

use noodles_bam_par::{
    IoMode, ParallelReader, Progress, RecordFilter, bam, count_gc_fast, discover_associated_index,
    qual_stats_fast,
};
use noodles_bgzf as bgzf;
use noodles_sam::alignment::record::Flags;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct BamStats {
    total_reads: u64,
    mapped: u64,
    unmapped: u64,
    total_bases: u64,
    qual_sum: u64,
    q30_bases: u64,
    gc_bases: u64,
}

#[inline(always)]
fn count_gc_nibbles_scalar(raw: &[u8], len: usize) -> u64 {
    let pairs = len / 2;
    let mut gc = 0u64;
    for &byte in &raw[..pairs] {
        let hi = byte >> 4;
        let lo = byte & 0x0F;
        if hi == 2 || hi == 4 {
            gc += 1;
        }
        if lo == 2 || lo == 4 {
            gc += 1;
        }
    }
    if (len & 1) == 1 && matches!(raw[pairs] >> 4, 2 | 4) {
        gc += 1;
    }
    gc
}

#[inline(always)]
fn tally_seq_qual(
    st: &mut BamStats,
    flags: Flags,
    seq_raw: &[u8],
    seq_len: usize,
    qual_raw: &[u8],
    use_simd: bool,
) {
    st.total_reads += 1;
    if flags.is_unmapped() {
        st.unmapped += 1;
    } else {
        st.mapped += 1;
    }
    st.total_bases += seq_len as u64;

    if use_simd {
        st.gc_bases += count_gc_fast(seq_raw, seq_len);
        let (qsum, q30) = qual_stats_fast(qual_raw, 30);
        st.qual_sum += qsum;
        st.q30_bases += q30;
    } else {
        st.gc_bases += count_gc_nibbles_scalar(seq_raw, seq_len);
        let mut qsum = 0u64;
        let mut q30 = 0u64;
        for &q in qual_raw {
            if q != 0xFF {
                qsum += u64::from(q);
                if q >= 30 {
                    q30 += 1;
                }
            }
        }
        st.qual_sum += qsum;
        st.q30_bases += q30;
    }
}

fn median(mut values: Vec<f64>) -> f64 {
    values.sort_by(f64::total_cmp);
    values[values.len() / 2]
}

fn peak_rss_mb() -> Option<f64> {
    let status = fs::read_to_string("/proc/self/status").ok()?;
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb: f64 = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb / 1024.0);
        }
    }
    None
}

fn run_stock_pass(
    bam_path: &str,
    n_threads: usize,
    filter: RecordFilter,
    unmapped_only: bool,
    unindexed: bool,
    use_simd: bool,
) -> io::Result<(f64, BamStats)> {
    let t0 = Instant::now();
    let mut st = BamStats::default();

    if unmapped_only && !unindexed {
        let index = discover_associated_index(bam_path)?.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("no associated .bai/.csi index found for {bam_path}"),
            )
        })?;
        let file = File::open(bam_path)?;
        let mut reader = bam::io::Reader::new(file);
        let _header = reader.read_header()?;
        for res in reader.query_unmapped(&index)? {
            let rec = res?;
            if rec.reference_sequence_id().transpose()?.is_some() {
                continue;
            }
            if !filter.is_noop()
                && !filter.matches_decoded(
                    rec.flags(),
                    rec.mapping_quality(),
                    None,
                    rec.sequence().len(),
                    rec.template_length(),
                )
            {
                continue;
            }
            let seq = rec.sequence();
            tally_seq_qual(
                &mut st,
                rec.flags(),
                seq.as_bytes(),
                seq.len(),
                rec.quality_scores().as_bytes(),
                use_simd,
            );
        }
    } else {
        let file = File::open(bam_path)?;
        let workers = std::num::NonZeroUsize::new(n_threads).unwrap_or(std::num::NonZeroUsize::MIN);
        let bgzf_reader = bgzf::io::MultithreadedReader::with_worker_count(workers, file);
        let mut reader = bam::io::Reader::from(bgzf_reader);
        let _header = reader.read_header()?;
        let mut rec = bam::Record::default();
        while reader.read_record(&mut rec)? != 0 {
            if !filter.is_noop() {
                let ref_id = rec.reference_sequence_id().transpose()?;
                if !filter.matches_decoded(
                    rec.flags(),
                    rec.mapping_quality(),
                    ref_id,
                    rec.sequence().len(),
                    rec.template_length(),
                ) {
                    continue;
                }
            }
            let seq = rec.sequence();
            tally_seq_qual(
                &mut st,
                rec.flags(),
                seq.as_bytes(),
                seq.len(),
                rec.quality_scores().as_bytes(),
                use_simd,
            );
        }
    }

    Ok((t0.elapsed().as_secs_f64() * 1000.0, st))
}

#[allow(clippy::too_many_arguments)]
fn run_par_pass(
    bam_path: &str,
    n_threads: usize,
    verify_crc: bool,
    io_mode: IoMode,
    unindexed: bool,
    filter: RecordFilter,
    ordered: bool,
    unmapped_only: bool,
    use_simd: bool,
    progress: &std::sync::Arc<Progress>,
) -> io::Result<(f64, f64, f64, BamStats)> {
    progress.reset();

    let t0 = Instant::now();
    let par = ParallelReader::builder(bam_path)
        .ignore_index(unindexed)
        .threads(n_threads)
        .verify_crc(verify_crc)
        .io_mode(io_mode)
        .filter(filter)
        .progress(progress.clone())
        .build()?;
    let open_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let tally_rec = |st: &mut BamStats, rec: bam::RecordRef<'_>| {
        let seq = rec.sequence();
        tally_seq_qual(
            st,
            rec.flags(),
            seq.as_bytes(),
            seq.len(),
            rec.quality_scores().as_bytes(),
            use_simd,
        );
    };

    let t1 = Instant::now();
    let mut par_stats = BamStats::default();
    if unmapped_only && !unindexed {
        let chunks = par.par_unmapped(|_, stream| {
            let mut st = BamStats::default();
            stream.for_each_record(|rec| {
                tally_rec(&mut st, rec);
                Ok(())
            })?;
            Ok(st)
        })?;
        for st in chunks {
            par_stats = BamStats {
                total_reads: par_stats.total_reads + st.total_reads,
                mapped: par_stats.mapped + st.mapped,
                unmapped: par_stats.unmapped + st.unmapped,
                total_bases: par_stats.total_bases + st.total_bases,
                qual_sum: par_stats.qual_sum + st.qual_sum,
                q30_bases: par_stats.q30_bases + st.q30_bases,
                gc_bases: par_stats.gc_bases + st.gc_bases,
            };
        }
    } else if ordered {
        par.par_chunks_ordered(
            n_threads * 2,
            || (),
            |_, stream| {
                let mut st = BamStats::default();
                stream.for_each_record(|rec| {
                    tally_rec(&mut st, rec);
                    Ok(())
                })?;
                Ok(st)
            },
            |_, st| {
                par_stats.total_reads += st.total_reads;
                par_stats.mapped += st.mapped;
                par_stats.unmapped += st.unmapped;
                par_stats.total_bases += st.total_bases;
                par_stats.qual_sum += st.qual_sum;
                par_stats.q30_bases += st.q30_bases;
                par_stats.gc_bases += st.gc_bases;
                Ok(())
            },
        )?;
    } else {
        let chunks = par.par_map_chunks(|_, stream| {
            let mut st = BamStats::default();
            stream.for_each_record(|rec| {
                tally_rec(&mut st, rec);
                Ok(())
            })?;
            Ok(st)
        })?;
        for st in chunks {
            par_stats.total_reads += st.total_reads;
            par_stats.mapped += st.mapped;
            par_stats.unmapped += st.unmapped;
            par_stats.total_bases += st.total_bases;
            par_stats.qual_sum += st.qual_sum;
            par_stats.q30_bases += st.q30_bases;
            par_stats.gc_bases += st.gc_bases;
        }
    }
    let scan_ms = t1.elapsed().as_secs_f64() * 1000.0;
    Ok((open_ms, scan_ms, open_ms + scan_ms, par_stats))
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let bam_path = args.next().expect(
        "usage: bam_par_count <bam_path> [--threads N] [--iters N] [--scalar] [--no-crc] [--skip-stock] [--mmap] [--unindexed] [--filter-mapped] [--tlen MIN-MAX] [--ordered] [--unmapped]",
    );

    let mut threads: Option<usize> = None;
    let mut iters: usize = 3;
    let mut use_simd = true;
    let mut verify_crc = true;
    let mut skip_stock = false;
    let mut io_mode = IoMode::Pread;
    let mut unindexed = false;
    let mut filter_mapped = false;
    let mut tlen_range: Option<(u32, u32)> = None;
    let mut ordered = false;
    let mut unmapped_only = false;

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--threads" => {
                threads = Some(args.next().expect("missing value for --threads").parse()?);
            }
            "--iters" => {
                iters = args
                    .next()
                    .expect("missing value for --iters")
                    .parse::<usize>()?
                    .max(1);
            }
            "--scalar" => use_simd = false,
            "--no-crc" => verify_crc = false,
            "--skip-stock" => skip_stock = true,
            "--mmap" => io_mode = IoMode::Mmap,
            "--unindexed" => unindexed = true,
            "--filter-mapped" => filter_mapped = true,
            "--ordered" => ordered = true,
            "--unmapped" => unmapped_only = true,
            "--tlen" => {
                let spec = args.next().expect("missing value for --tlen MIN-MAX");
                let (lo, hi) = spec
                    .split_once('-')
                    .ok_or("expected --tlen MIN-MAX (e.g. 90-150)")?;
                tlen_range = Some((lo.parse()?, hi.parse()?));
            }
            other => return Err(format!("unknown flag: {other}").into()),
        }
    }

    let n_threads = threads.unwrap_or_else(rayon::current_num_threads);
    let mut filter = if filter_mapped {
        RecordFilter::mapped_primary()
    } else {
        RecordFilter::all()
    };
    if let Some((min_t, max_t)) = tlen_range {
        filter = filter.abs_tlen_range(min_t, max_t);
    }
    if unmapped_only {
        filter.ref_id = Some(-1);
    }

    let progress = Progress::new();

    // Warmup pass when running multiple timed iterations so page cache is hot for both.
    let warmup = iters > 1;
    if warmup {
        if !skip_stock {
            let _ = run_stock_pass(
                &bam_path,
                n_threads,
                filter,
                unmapped_only,
                unindexed,
                use_simd,
            )?;
        }
        let _ = run_par_pass(
            &bam_path,
            n_threads,
            verify_crc,
            io_mode,
            unindexed,
            filter,
            ordered,
            unmapped_only,
            use_simd,
            &progress,
        )?;
    }

    let mut stock_times = Vec::with_capacity(iters);
    let mut stock_stats: Option<BamStats> = None;
    let mut par_open_times = Vec::with_capacity(iters);
    let mut par_scan_times = Vec::with_capacity(iters);
    let mut par_total_times = Vec::with_capacity(iters);
    let mut last_par_stats = BamStats::default();

    for _ in 0..iters {
        if !skip_stock {
            let (ms, st) = run_stock_pass(
                &bam_path,
                n_threads,
                filter,
                unmapped_only,
                unindexed,
                use_simd,
            )?;
            stock_times.push(ms);
            stock_stats = Some(st);
        }

        let (open_ms, scan_ms, tot_ms, pst) = run_par_pass(
            &bam_path,
            n_threads,
            verify_crc,
            io_mode,
            unindexed,
            filter,
            ordered,
            unmapped_only,
            use_simd,
            &progress,
        )?;
        par_open_times.push(open_ms);
        par_scan_times.push(scan_ms);
        par_total_times.push(tot_ms);
        last_par_stats = pst;

        if let Some(expected) = stock_stats {
            assert_eq!(
                last_par_stats, expected,
                "PARITY MISMATCH between stock noodles and ParallelReader!"
            );
        }
    }

    let par_med_tot = median(par_total_times.clone());
    let par_med_open = median(par_open_times);
    let par_med_scan = median(par_scan_times);
    let par_min = par_total_times
        .iter()
        .copied()
        .fold(f64::INFINITY, f64::min);
    let par_max = par_total_times.iter().copied().fold(0.0f64, f64::max);

    if let Some(st) = stock_stats {
        let stock_med = median(stock_times.clone());
        let stock_min = stock_times.iter().copied().fold(f64::INFINITY, f64::min);
        let stock_max = stock_times.iter().copied().fold(0.0f64, f64::max);
        let stock_label = if unmapped_only && !unindexed {
            "1T query_unmapped"
        } else {
            &format!("{n_threads}T MultithreadedReader")
        };
        println!(
            "[stock noodles ({stock_label}) simd={use_simd} filter={} iters={iters} warmup={warmup}] median={stock_med:.1} ms (min={stock_min:.1}, max={stock_max:.1}) | reads={} (mapped={}, unmapped={}) bases={} gc={} q30={} qual_sum={}",
            !filter.is_noop(),
            st.total_reads,
            st.mapped,
            st.unmapped,
            st.total_bases,
            st.gc_bases,
            st.q30_bases,
            st.qual_sum
        );
    }

    let snap = progress.snapshot();
    let rss_str = peak_rss_mb()
        .map(|m| format!("{m:.1} MB"))
        .unwrap_or_else(|| "n/a".to_string());

    println!(
        "[parallel noodles-bam-par {n_threads}T mode={io_mode:?} simd={use_simd} unindexed={unindexed} ordered={ordered} crc={verify_crc} iters={iters} warmup={warmup}] median={par_med_tot:.1} ms (open={par_med_open:.1}, scan={par_med_scan:.1}, min={par_min:.1}, max={par_max:.1}) | peak_rss={rss_str} | blocks={} ({:.1} MiB) passed={} filtered={} | reads={} (mapped={}, unmapped={}) bases={} gc={} q30={} qual_sum={}",
        snap.blocks_inflated,
        snap.comp_bytes_done as f64 / (1024.0 * 1024.0),
        snap.records_passed,
        snap.records_filtered,
        last_par_stats.total_reads,
        last_par_stats.mapped,
        last_par_stats.unmapped,
        last_par_stats.total_bases,
        last_par_stats.gc_bases,
        last_par_stats.q30_bases,
        last_par_stats.qual_sum
    );

    if let Some(st) = stock_stats {
        let stock_med = median(stock_times);
        println!(
            "[fairness & parity] speedup={:.2}x | EXACT MATCH across all {} reads.",
            stock_med / par_med_tot,
            st.total_reads
        );
    }

    Ok(())
}
