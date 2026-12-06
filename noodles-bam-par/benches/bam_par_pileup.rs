//! Fair reusable-scratch CIGAR-walking parallel pileup & Tumor/Normal `MultiBamReader` benchmark.

use std::{
    collections::HashMap,
    env,
    fs::{self, File},
    io,
    sync::Arc,
    time::Instant,
};

use noodles_bam_par::{
    Indel, IoMode, MultiBamReader, ParallelReader, PileupConfig, PlanConfig, RecordFilter, bam,
    discover_associated_index,
};
use noodles_bgzf as bgzf;
use noodles_core::{Position, Region};
use noodles_sam::alignment::record::Flags;
use rayon::prelude::*;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct PileupCol {
    bases: [u32; 5], // A, C, G, T, N
    del: u32,
    ins: u32,
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct PileupSummary {
    covered_bases: u64,
    total_depth: u64,
    total_del: u64,
    total_ins: u64,
}

const NIBBLE_TO_BASE: [usize; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

#[inline(always)]
fn bam_nibble_base(raw: &[u8], i: usize) -> usize {
    let byte = raw[i >> 1];
    let nibble = if (i & 1) == 0 { byte >> 4 } else { byte & 0x0F };
    NIBBLE_TO_BASE[usize::from(nibble)]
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

/// Shared CIGAR-walking pileup kernel invoked identically by stock `bam::Record` and `ParallelReader` `RecordRef`.
#[allow(clippy::too_many_arguments)]
#[inline]
fn accumulate_cigar_pileup_raw(
    start_pos: Option<io::Result<Position>>,
    flags: Flags,
    seq_raw: &[u8],
    seq_len: usize,
    cigar_raw: &[u8],
    emit_start: usize,
    emit_end: usize,
    cols: &mut [PileupCol],
) -> io::Result<()> {
    let Some(start_pos) = start_pos.transpose()? else {
        return Ok(());
    };
    if flags.is_unmapped() || flags.is_duplicate() || flags.is_secondary() {
        return Ok(());
    }

    let mut ref_pos = start_pos.get();
    let mut read_pos = 0usize;

    let (ops, []) = cigar_raw.as_chunks::<4>() else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid CIGAR byte length",
        ));
    };

    for &chunk in ops {
        let word = u32::from_le_bytes(chunk);
        let code = word & 0x0F;
        let len = (word >> 4) as usize;
        match code {
            0 | 7 | 8 => {
                if len > 0 {
                    let seg_end = ref_pos + len - 1;
                    if seg_end >= emit_start && ref_pos <= emit_end {
                        let lo = emit_start.saturating_sub(ref_pos);
                        let hi = (emit_end - ref_pos + 1).min(len);
                        for k in lo..hi {
                            let ridx = read_pos + k;
                            let b = if ridx < seq_len {
                                bam_nibble_base(seq_raw, ridx)
                            } else {
                                4
                            };
                            cols[ref_pos + k - emit_start].bases[b] += 1;
                        }
                    }
                }
                ref_pos += len;
                read_pos += len;
            }
            1 => {
                if ref_pos >= emit_start && ref_pos <= emit_end {
                    cols[ref_pos - emit_start].ins += 1;
                }
                read_pos += len;
            }
            4 => read_pos += len,
            2 => {
                if len > 0 {
                    let seg_end = ref_pos + len - 1;
                    if seg_end >= emit_start && ref_pos <= emit_end {
                        let lo = emit_start.saturating_sub(ref_pos);
                        let hi = (emit_end - ref_pos + 1).min(len);
                        for k in lo..hi {
                            cols[ref_pos + k - emit_start].del += 1;
                        }
                    }
                }
                ref_pos += len;
            }
            3 => ref_pos += len,
            5 | 6 => {}
            _ => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM CIGAR op {code}"),
                ));
            }
        }
    }

    Ok(())
}

fn summarize_cols(cols: &[PileupCol]) -> PileupSummary {
    let mut s = PileupSummary::default();
    for c in cols {
        let d: u64 = c.bases.iter().map(|&x| u64::from(x)).sum();
        if d > 0 {
            s.covered_bases += 1;
            s.total_depth += d;
        }
        s.total_del += u64::from(c.del);
        s.total_ins += u64::from(c.ins);
    }
    s
}

fn region_bounds(header: &noodles_sam::Header, region: &Region) -> io::Result<(usize, usize)> {
    let tid = header
        .reference_sequences()
        .get_index_of(region.name())
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "region contig not found"))?;
    let contig_len = header
        .reference_sequences()
        .get_index(tid)
        .map(|(_, rs)| rs.length().get())
        .unwrap_or(0);
    let rs = match region.start() {
        std::ops::Bound::Included(p) => p.get(),
        _ => 1,
    };
    let re = match region.end() {
        std::ops::Bound::Included(p) => p.get().min(contig_len),
        _ => contig_len,
    };
    Ok((rs, re))
}

fn run_stock_region_pileup(
    bam_path: &str,
    index: &bam::Index,
    region: &Region,
    cols_buf: Option<&mut Vec<PileupCol>>,
) -> io::Result<(f64, PileupSummary)> {
    let t0 = Instant::now();
    let mut reader = File::open(bam_path).map(bam::io::Reader::new)?;
    let header = reader.read_header()?;
    let (rs, re) = region_bounds(&header, region)?;

    let mut local_cols;
    let cols = match cols_buf {
        Some(v) => {
            v.clear();
            v.resize(re - rs + 1, PileupCol::default());
            v
        }
        None => {
            local_cols = vec![PileupCol::default(); re - rs + 1];
            &mut local_cols
        }
    };

    let mut rec = bam::Record::default();
    let mut q = reader.query(&header, index, region)?;
    while q.read_record(&mut rec)? != 0 {
        let seq = rec.sequence();
        accumulate_cigar_pileup_raw(
            rec.alignment_start(),
            rec.flags(),
            seq.as_bytes(),
            seq.len(),
            rec.cigar().as_bytes(),
            rs,
            re,
            cols,
        )?;
    }

    let summary = summarize_cols(cols);
    Ok((t0.elapsed().as_secs_f64() * 1000.0, summary))
}

fn sample_bed_regions_from_bai(
    header: &noodles_sam::Header,
    index: &bam::bai::Index,
    target_count: usize,
) -> Vec<(Region, usize, usize, usize)> {
    let mut non_empty_bins = Vec::new();
    for (tid, ((name, rs_map), bai_rs)) in header
        .reference_sequences()
        .iter()
        .zip(index.reference_sequences().iter())
        .enumerate()
    {
        let contig_len = rs_map.length().get();
        let linear = bai_rs.index();
        for (bin_idx, &vpos) in linear.iter().enumerate() {
            if vpos != bgzf::VirtualPosition::MIN {
                let bp = bin_idx * 16_384 + 1000;
                if bp + 200 <= contig_len {
                    non_empty_bins.push((tid, name.clone(), bp, bp + 199));
                }
            }
        }
    }

    if non_empty_bins.is_empty() {
        return Vec::new();
    }

    let step = (non_empty_bins.len() / target_count).max(1);
    non_empty_bins
        .into_iter()
        .step_by(step)
        .take(target_count)
        .map(|(tid, name, s, e)| {
            let p1 = Position::try_from(s).unwrap();
            let p2 = Position::try_from(e).unwrap();
            (Region::new(name, p1..=p2), tid, s, e)
        })
        .collect()
}

#[derive(Default)]
struct BedTaskScratch {
    cols: Vec<Vec<PileupCol>>,
    idx_map: HashMap<usize, Vec<usize>>,
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mut bam_path: Option<String> = None;
    let mut saw_bench = false;

    let mut threads: Option<usize> = None;
    let mut iters: usize = 3;
    let mut bed_count = 10_000usize;
    let mut verify_region: Option<String> = None;
    let mut verify_columns: Option<String> = None;
    let mut verify_mpileup: Option<String> = None;
    let mut normal_path: Option<String> = None;
    let mut io_mode = IoMode::Pread;

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--bench" => saw_bench = true,
            "--threads" => {
                threads = Some(args.next().expect("missing --threads value").parse()?);
            }
            "--iters" => {
                iters = args
                    .next()
                    .expect("missing --iters value")
                    .parse::<usize>()?
                    .max(1);
            }
            "--bed-count" => {
                bed_count = args.next().expect("missing --bed-count value").parse()?;
            }
            "--verify-region" => {
                verify_region = Some(args.next().expect("missing --verify-region value"));
            }
            "--verify-columns" => {
                verify_columns = Some(args.next().expect("missing --verify-columns value"));
            }
            "--verify-mpileup" => {
                verify_mpileup = Some(args.next().expect("missing --verify-mpileup value"));
            }
            "--normal" => {
                normal_path = Some(args.next().expect("missing --normal value"));
            }
            "--mmap" => io_mode = IoMode::Mmap,
            other if !other.starts_with('-') && bam_path.is_none() => {
                bam_path = Some(arg);
            }
            other => return Err(format!("unknown flag: {other}").into()),
        }
    }

    let Some(bam_path) = bam_path else {
        if saw_bench {
            eprintln!("skipping bam_par_pileup bench (pass `<bam_path> [flags...]` after `--`)");
            return Ok(());
        }
        return Err("usage: bam_par_pileup <bam_path> [--threads N] [--iters N] [--bed-count K] [--verify-region chr:start-end] [--verify-columns chr:start-end] [--normal <normal_bam>] [--verify-mpileup chr:start-end] [--mmap]".into());
    };

    let n_threads = threads.unwrap_or_else(rayon::current_num_threads);
    let warmup = iters > 1;
    let pileup_filter =
        RecordFilter::all().exclude_flags(Flags::UNMAPPED | Flags::DUPLICATE | Flags::SECONDARY);

    // -------------------------------------------------------------------------
    // Mode A: Paired Tumor / Normal `MultiBamReader` vs fair Stock 1T & Stock 2T
    // -------------------------------------------------------------------------
    if let Some(norm_bam) = normal_path {
        let reg_str = verify_region
            .as_deref()
            .unwrap_or("chr20:1-20000000")
            .to_string();
        let region: Region = reg_str.parse()?;
        let t_index = Arc::new(discover_associated_index(&bam_path)?.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("no associated .bai/.csi index found for {bam_path}"),
            )
        })?);
        let n_index = Arc::new(discover_associated_index(&norm_bam)?.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("no associated .bai/.csi index found for {norm_bam}"),
            )
        })?);

        if verify_region.is_some() || verify_mpileup.is_none() {
            struct TnScratch {
                t_cols: Vec<PileupCol>,
                n_cols: Vec<PileupCol>,
            }

            let run_paired_par = || -> io::Result<(f64, usize, PileupSummary, PileupSummary)> {
                let t0 = Instant::now();
                let tumor = ParallelReader::builder(&bam_path)
                    .index(t_index.clone())
                    .threads(n_threads)
                    .io_mode(io_mode)
                    .filter(pileup_filter)
                    .plan_config(PlanConfig::default().with_target_chunk_bytes(2 * 1024 * 1024))
                    .build()?;
                let normal = ParallelReader::builder(&norm_bam)
                    .index(n_index.clone())
                    .threads(n_threads)
                    .io_mode(io_mode)
                    .filter(pileup_filter)
                    .plan_config(PlanConfig::default().with_target_chunk_bytes(2 * 1024 * 1024))
                    .build()?;
                let multi = MultiBamReader::new(vec![tumor, normal])?;

                let per_win = multi.par_windows_with(
                    Some(std::slice::from_ref(&region)),
                    || TnScratch {
                        t_cols: Vec::new(),
                        n_cols: Vec::new(),
                    },
                    |scratch, task, streams| {
                        let es = task.emit_interval.start().unwrap().get();
                        let ee = task.emit_interval.end().unwrap().get();
                        let len = ee - es + 1;
                        scratch.t_cols.clear();
                        scratch.t_cols.resize(len, PileupCol::default());
                        scratch.n_cols.clear();
                        scratch.n_cols.resize(len, PileupCol::default());

                        streams.for_each_record(0, |rec| {
                            let seq = rec.sequence();
                            accumulate_cigar_pileup_raw(
                                rec.alignment_start(),
                                rec.flags(),
                                seq.as_bytes(),
                                seq.len(),
                                rec.cigar().as_bytes(),
                                es,
                                ee,
                                &mut scratch.t_cols,
                            )
                        })?;
                        streams.for_each_record(1, |rec| {
                            let seq = rec.sequence();
                            accumulate_cigar_pileup_raw(
                                rec.alignment_start(),
                                rec.flags(),
                                seq.as_bytes(),
                                seq.len(),
                                rec.cigar().as_bytes(),
                                es,
                                ee,
                                &mut scratch.n_cols,
                            )
                        })?;

                        Ok((
                            summarize_cols(&scratch.t_cols),
                            summarize_cols(&scratch.n_cols),
                        ))
                    },
                )?;
                let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
                let wins = per_win.len();
                let mut t_tot = PileupSummary::default();
                let mut n_tot = PileupSummary::default();
                for (ts, ns) in per_win {
                    t_tot.covered_bases += ts.covered_bases;
                    t_tot.total_depth += ts.total_depth;
                    t_tot.total_del += ts.total_del;
                    t_tot.total_ins += ts.total_ins;
                    n_tot.covered_bases += ns.covered_bases;
                    n_tot.total_depth += ns.total_depth;
                    n_tot.total_del += ns.total_del;
                    n_tot.total_ins += ns.total_ins;
                }
                Ok((elapsed_ms, wins, t_tot, n_tot))
            };

            let run_stock_1t = || -> io::Result<(f64, PileupSummary, PileupSummary)> {
                let t0 = Instant::now();
                let (_, ts) = run_stock_region_pileup(&bam_path, &t_index, &region, None)?;
                let (_, ns) = run_stock_region_pileup(&norm_bam, &n_index, &region, None)?;
                Ok((t0.elapsed().as_secs_f64() * 1000.0, ts, ns))
            };

            let run_stock_2t = || -> io::Result<(f64, PileupSummary, PileupSummary)> {
                let t0 = Instant::now();
                let (ts_res, ns_res) = std::thread::scope(|s| {
                    let h_t =
                        s.spawn(|| run_stock_region_pileup(&bam_path, &t_index, &region, None));
                    let h_n =
                        s.spawn(|| run_stock_region_pileup(&norm_bam, &n_index, &region, None));
                    (h_t.join().unwrap(), h_n.join().unwrap())
                });
                let (_, ts) = ts_res?;
                let (_, ns) = ns_res?;
                Ok((t0.elapsed().as_secs_f64() * 1000.0, ts, ns))
            };

            if warmup {
                let _ = run_stock_2t()?;
                let _ = run_paired_par()?;
            }

            let mut stock_1t_times = Vec::with_capacity(iters);
            let mut stock_2t_times = Vec::with_capacity(iters);
            let mut par_times = Vec::with_capacity(iters);
            let mut last_wins = 0usize;
            let mut last_t = PileupSummary::default();
            let mut last_n = PileupSummary::default();

            for _ in 0..iters {
                let (s1_ms, s1_t, s1_n) = run_stock_1t()?;
                let (s2_ms, s2_t, s2_n) = run_stock_2t()?;
                let (p_ms, wins, p_t, p_n) = run_paired_par()?;

                assert_eq!(
                    (p_t, p_n),
                    (s1_t, s1_n),
                    "PAIRED PARITY MISMATCH vs Stock 1T!"
                );
                assert_eq!(
                    (p_t, p_n),
                    (s2_t, s2_n),
                    "PAIRED PARITY MISMATCH vs Stock 2T!"
                );

                stock_1t_times.push(s1_ms);
                stock_2t_times.push(s2_ms);
                par_times.push(p_ms);
                last_wins = wins;
                last_t = p_t;
                last_n = p_n;
            }

            let s1_med = median(stock_1t_times);
            let s2_med = median(stock_2t_times);
            let p_med = median(par_times);
            let rss_str = peak_rss_mb()
                .map(|m| format!("{m:.1} MB"))
                .unwrap_or_else(|| "n/a".to_string());

            println!(
                "[stock paired {reg_str} | iters={iters} warmup={warmup}] 1T_seq_median={s1_med:.1} ms | 2T_concurrent_median={s2_med:.1} ms | tumor_depth={} (del={}, ins={}) | normal_depth={} (del={}, ins={})",
                last_t.total_depth,
                last_t.total_del,
                last_t.total_ins,
                last_n.total_depth,
                last_n.total_del,
                last_n.total_ins
            );
            println!(
                "[paired MultiBamReader {reg_str} | {n_threads}T mode={io_mode:?} ({last_wins} joint wins) iters={iters}] median={p_med:.1} ms ({:.2}x vs Stock 1T, {:.2}x vs Stock 2T) | peak_rss={rss_str} | EXACT MATCH!",
                s1_med / p_med,
                s2_med / p_med
            );
        }

        if let Some(ref mreg_str) = verify_mpileup {
            let mreg: Region = mreg_str.parse()?;
            let cfg = PileupConfig::default().with_max_depth(usize::MAX);
            let run_mpileup = |t: usize| -> io::Result<(f64, usize, u64, u64, u64, u64, u64)> {
                let t0 = Instant::now();
                let tumor = ParallelReader::builder(&bam_path)
                    .index(t_index.clone())
                    .threads(t)
                    .io_mode(io_mode)
                    .filter(pileup_filter)
                    .plan_config(PlanConfig::default().with_target_chunk_bytes(2 * 1024 * 1024))
                    .build()?;
                let normal = ParallelReader::builder(&norm_bam)
                    .index(n_index.clone())
                    .threads(t)
                    .io_mode(io_mode)
                    .filter(pileup_filter)
                    .plan_config(PlanConfig::default().with_target_chunk_bytes(2 * 1024 * 1024))
                    .build()?;
                let multi = MultiBamReader::new(vec![tumor, normal])?;
                let parts = multi.par_pileup_windows(
                    Some(std::slice::from_ref(&mreg)),
                    cfg,
                    || (0u64, 0u64, 0u64, 0u64, 0u64),
                    |(cols, ta, td, na, nd), _task, col| {
                        *cols += 1;
                        let ts = col.sample(0);
                        let ns = col.sample(1);
                        let t_ad = ts.aligned_depth() as u64;
                        let n_ad = ns.aligned_depth() as u64;
                        *ta += t_ad;
                        *td += ts.depth() as u64 - t_ad;
                        *na += n_ad;
                        *nd += ns.depth() as u64 - n_ad;
                        Ok(())
                    },
                )?;
                let wins = parts.len();
                let (mut c, mut ta, mut td, mut na, mut nd) = (0, 0, 0, 0, 0);
                for (pc, pta, ptd, pna, pnd) in parts {
                    c += pc;
                    ta += pta;
                    td += ptd;
                    na += pna;
                    nd += pnd;
                }
                Ok((t0.elapsed().as_secs_f64() * 1000.0, wins, c, ta, td, na, nd))
            };

            let exp_t_aligned: u64 = ParallelReader::builder(&bam_path)
                .index(t_index.clone())
                .threads(n_threads)
                .io_mode(io_mode)
                .filter(pileup_filter)
                .build()?
                .par_depth(&mreg)?
                .into_iter()
                .map(u64::from)
                .sum();
            let exp_n_aligned: u64 = ParallelReader::builder(&norm_bam)
                .index(n_index.clone())
                .threads(n_threads)
                .io_mode(io_mode)
                .filter(pileup_filter)
                .build()?
                .par_depth(&mreg)?
                .into_iter()
                .map(u64::from)
                .sum();

            if warmup {
                let _ = run_mpileup(1)?;
                let _ = run_mpileup(n_threads)?;
            }
            let mut m1_times = Vec::with_capacity(iters);
            let mut mn_times = Vec::with_capacity(iters);
            let mut last_wins = 0usize;
            let mut last_stats = (0u64, 0u64, 0u64, 0u64, 0u64);
            for _ in 0..iters {
                let (ms1, _w1, c1, ta1, td1, na1, nd1) = run_mpileup(1)?;
                let (msn, wn, cn, tan, tdn, nan, ndn) = run_mpileup(n_threads)?;
                assert_eq!(
                    (c1, ta1, td1, na1, nd1),
                    (cn, tan, tdn, nan, ndn),
                    "mpileup 1T vs NT mismatch!"
                );
                assert_eq!(tan, exp_t_aligned, "mpileup tumor aligned != par_depth!");
                assert_eq!(nan, exp_n_aligned, "mpileup normal aligned != par_depth!");
                m1_times.push(ms1);
                mn_times.push(msn);
                last_wins = wn;
                last_stats = (cn, tan, tdn, nan, ndn);
            }
            let m1_med = median(m1_times);
            let mn_med = median(mn_times);
            let rss_str = peak_rss_mb()
                .map(|m| format!("{m:.1} MB"))
                .unwrap_or_else(|| "n/a".to_string());
            println!(
                "[MultiBamReader::par_pileup {mreg_str} | {last_wins} joint wins iters={iters}] 1T={m1_med:.1} ms vs {n_threads}T={mn_med:.1} ms ({:.2}x) | peak_rss={rss_str} | cols={} tumor_aligned={} normal_aligned={} | EXACT par_depth + 1T/{n_threads}T parity!",
                m1_med / mn_med,
                last_stats.0,
                last_stats.1,
                last_stats.3
            );
        }
        return Ok(());
    }

    // -------------------------------------------------------------------------
    // Mode B: Single-region windowed pileup (`--verify-region`)
    // -------------------------------------------------------------------------
    if let Some(ref reg_str) = verify_region {
        let region: Region = reg_str.parse()?;
        let index = Arc::new(discover_associated_index(&bam_path)?.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("no associated .bai/.csi index found for {bam_path}"),
            )
        })?);

        // 1. Dedicated full column-by-column exact parity check first.
        let mut stock_cols = Vec::new();
        let (_, stock_sum_check) =
            run_stock_region_pileup(&bam_path, &index, &region, Some(&mut stock_cols))?;
        let header_reader = File::open(&bam_path).map(bam::io::Reader::new)?;
        let header = {
            let mut r = header_reader;
            r.read_header()?
        };
        let (rs, re) = region_bounds(&header, &region)?;
        let par_verify = ParallelReader::builder(&bam_path)
            .index(index.clone())
            .threads(n_threads)
            .io_mode(io_mode)
            .filter(pileup_filter)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(1024 * 1024))
            .build()?;
        let win_cols = par_verify.par_windows_with(
            Some(std::slice::from_ref(&region)),
            Vec::new,
            |scratch: &mut Vec<PileupCol>, task, stream| {
                let es = task.emit_interval.start().unwrap().get();
                let ee = task.emit_interval.end().unwrap().get();
                let len = ee - es + 1;
                scratch.clear();
                scratch.resize(len, PileupCol::default());
                stream.for_each_record(|rec| {
                    let seq = rec.sequence();
                    accumulate_cigar_pileup_raw(
                        rec.alignment_start(),
                        rec.flags(),
                        seq.as_bytes(),
                        seq.len(),
                        rec.cigar().as_bytes(),
                        es,
                        ee,
                        scratch,
                    )
                })?;
                Ok((es, scratch.clone()))
            },
        )?;
        let mut par_cols = vec![PileupCol::default(); re - rs + 1];
        for (es, cols) in win_cols {
            let off = es - rs;
            for (i, c) in cols.into_iter().enumerate() {
                for b in 0..5 {
                    par_cols[off + i].bases[b] += c.bases[b];
                }
                par_cols[off + i].del += c.del;
                par_cols[off + i].ins += c.ins;
            }
        }
        assert_eq!(par_cols, stock_cols, "PILEUP COLUMN MISMATCH!");
        drop(stock_cols);
        drop(par_cols);

        // 2. Fair timed benchmark: identical in-place summarization without 560 MB vector cloning.
        let run_par_inplace = || -> io::Result<(f64, usize, PileupSummary)> {
            let t0 = Instant::now();
            let par = ParallelReader::builder(&bam_path)
                .index(index.clone())
                .threads(n_threads)
                .io_mode(io_mode)
                .filter(pileup_filter)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(1024 * 1024))
                .build()?;
            let part_sums = par.par_windows_with(
                Some(std::slice::from_ref(&region)),
                Vec::new,
                |scratch: &mut Vec<PileupCol>, task, stream| {
                    let es = task.emit_interval.start().unwrap().get();
                    let ee = task.emit_interval.end().unwrap().get();
                    let len = ee - es + 1;
                    scratch.clear();
                    scratch.resize(len, PileupCol::default());
                    stream.for_each_record(|rec| {
                        let seq = rec.sequence();
                        accumulate_cigar_pileup_raw(
                            rec.alignment_start(),
                            rec.flags(),
                            seq.as_bytes(),
                            seq.len(),
                            rec.cigar().as_bytes(),
                            es,
                            ee,
                            scratch,
                        )
                    })?;
                    Ok(summarize_cols(scratch))
                },
            )?;
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            let wins = part_sums.len();
            let mut tot = PileupSummary::default();
            for s in part_sums {
                tot.covered_bases += s.covered_bases;
                tot.total_depth += s.total_depth;
                tot.total_del += s.total_del;
                tot.total_ins += s.total_ins;
            }
            Ok((elapsed_ms, wins, tot))
        };

        if warmup {
            let _ = run_stock_region_pileup(&bam_path, &index, &region, None)?;
            let _ = run_par_inplace()?;
        }

        let mut stock_times = Vec::with_capacity(iters);
        let mut par_times = Vec::with_capacity(iters);
        let mut last_wins = 0usize;
        for _ in 0..iters {
            let (s_ms, s_sum) = run_stock_region_pileup(&bam_path, &index, &region, None)?;
            let (p_ms, wins, p_sum) = run_par_inplace()?;
            assert_eq!(s_sum, stock_sum_check);
            assert_eq!(p_sum, stock_sum_check);
            stock_times.push(s_ms);
            par_times.push(p_ms);
            last_wins = wins;
        }

        let s_med = median(stock_times);
        let p_med = median(par_times);
        println!(
            "[stock 1T query.read_record {reg_str} iters={iters} warmup={warmup}] median={s_med:.1} ms | covered={} depth={} del={} ins={}",
            stock_sum_check.covered_bases,
            stock_sum_check.total_depth,
            stock_sum_check.total_del,
            stock_sum_check.total_ins
        );
        println!(
            "[parallel {n_threads}T mode={io_mode:?} par_windows_with ({last_wins} wins) iters={iters}] median={p_med:.1} ms ({:.2}x) | EXACT 0-mismatch column parity!",
            s_med / p_med
        );
    }

    // -------------------------------------------------------------------------
    // Mode B2: Tier 2 `par_pileup_windows` 1T vs NT column parity & speedup
    // -------------------------------------------------------------------------
    if let Some(ref reg_str) = verify_columns {
        #[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
        struct ColTotals {
            columns: u64,
            total_segments: u64,
            aligned_bases: u64,
            bases: [u64; 5], // A, C, G, T, other
            dels: u64,
            refskips: u64,
            ins_events: u64,
            del_events: u64,
        }

        let region: Region = reg_str.parse()?;
        let index = Arc::new(discover_associated_index(&bam_path)?.ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                format!("no associated .bai/.csi index found for {bam_path}"),
            )
        })?);
        let cfg = PileupConfig::default().with_max_depth(usize::MAX);

        let run_col_pileup = |t: usize| -> io::Result<(f64, usize, ColTotals)> {
            let t0 = Instant::now();
            let reader = ParallelReader::builder(&bam_path)
                .index(index.clone())
                .threads(t)
                .io_mode(io_mode)
                .filter(pileup_filter)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(1024 * 1024))
                .build()?;
            let part_totals = reader.par_pileup_windows(
                Some(std::slice::from_ref(&region)),
                cfg,
                ColTotals::default,
                |acc, _task, col| {
                    acc.columns += 1;
                    acc.total_segments += col.depth() as u64;
                    for seg in col.segments() {
                        if seg.is_del() {
                            acc.dels += 1;
                        } else if seg.is_refskip() {
                            acc.refskips += 1;
                        } else {
                            acc.aligned_bases += 1;
                            if let Some(b) = seg.base() {
                                let idx = match b {
                                    b'A' => 0,
                                    b'C' => 1,
                                    b'G' => 2,
                                    b'T' => 3,
                                    _ => 4,
                                };
                                acc.bases[idx] += 1;
                            }
                        }
                        match seg.indel() {
                            Indel::Insertion(_) => acc.ins_events += 1,
                            Indel::Deletion(_) => acc.del_events += 1,
                            Indel::None => {}
                        }
                    }
                    Ok(())
                },
            )?;
            let wins = part_totals.len();
            let mut tot = ColTotals::default();
            for p in part_totals {
                tot.columns += p.columns;
                tot.total_segments += p.total_segments;
                tot.aligned_bases += p.aligned_bases;
                for i in 0..5 {
                    tot.bases[i] += p.bases[i];
                }
                tot.dels += p.dels;
                tot.refskips += p.refskips;
                tot.ins_events += p.ins_events;
                tot.del_events += p.del_events;
            }
            Ok((t0.elapsed().as_secs_f64() * 1000.0, wins, tot))
        };

        // Cross-check aligned_bases against `par_depth`.
        let depth_reader = ParallelReader::builder(&bam_path)
            .index(index.clone())
            .threads(n_threads)
            .io_mode(io_mode)
            .filter(pileup_filter)
            .build()?;
        let expected_aligned_bases: u64 = depth_reader
            .par_depth(&region)?
            .into_iter()
            .map(u64::from)
            .sum();

        if warmup {
            let _ = run_col_pileup(1)?;
            let _ = run_col_pileup(n_threads)?;
        }

        let mut t1_times = Vec::with_capacity(iters);
        let mut tn_times = Vec::with_capacity(iters);
        let mut last_wins = 0usize;
        let mut ref_totals = ColTotals::default();
        for iter in 0..iters {
            let (ms1, _w1, tot1) = run_col_pileup(1)?;
            let (msn, wn, totn) = run_col_pileup(n_threads)?;
            assert_eq!(tot1, totn, "par_pileup 1T vs {n_threads}T mismatch!");
            assert_eq!(
                totn.aligned_bases, expected_aligned_bases,
                "par_pileup aligned_bases != par_depth sum!"
            );
            if iter == 0 {
                ref_totals = totn;
            }
            t1_times.push(ms1);
            tn_times.push(msn);
            last_wins = wn;
        }

        let t1_med = median(t1_times);
        let tn_med = median(tn_times);
        let rss_str = peak_rss_mb()
            .map(|m| format!("{m:.1} MB"))
            .unwrap_or_else(|| "n/a".to_string());
        println!(
            "[par_pileup {reg_str} | {last_wins} wins mode={io_mode:?} iters={iters} warmup={warmup}] 1T={t1_med:.1} ms vs {n_threads}T={tn_med:.1} ms ({:.2}x) | peak_rss={rss_str} | cols={} aligned={} dels={} refskips={} ins_ev={} del_ev={} | EXACT par_depth + 1T/{n_threads}T parity!",
            t1_med / tn_med,
            ref_totals.columns,
            ref_totals.aligned_bases,
            ref_totals.dels,
            ref_totals.refskips,
            ref_totals.ins_events,
            ref_totals.del_events
        );
    }

    if bed_count == 0 {
        return Ok(());
    }

    // -------------------------------------------------------------------------
    // Mode C: 10,000 BED regions (`par_fetch_regions_with` vs Naive Rayon + `query.read_record`)
    // -------------------------------------------------------------------------
    let par = ParallelReader::builder(&bam_path)
        .threads(n_threads)
        .io_mode(io_mode)
        .filter(pileup_filter)
        .build()?;
    let Some(bai_idx) = par.bai_index() else {
        return Ok(());
    };
    let bed_entries = sample_bed_regions_from_bai(par.header(), bai_idx, bed_count);
    if !bed_entries.is_empty() {
        let regions: Vec<Region> = bed_entries.iter().map(|x| x.0.clone()).collect();
        let spans: Vec<(usize, usize)> = bed_entries.iter().map(|x| (x.2, x.3)).collect();
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n_threads)
            .build()?;

        let run_naive_bed = || -> io::Result<(f64, PileupSummary)> {
            let t0 = Instant::now();
            let naive_summary = pool.install(|| -> io::Result<PileupSummary> {
                let parts: Vec<PileupSummary> = regions
                    .par_iter()
                    .zip(spans.par_iter())
                    .map_init(
                        || -> io::Result<_> {
                            let f = File::open(&bam_path)?;
                            let dec = bgzf::io::Reader::new(f);
                            let mut r = bam::io::Reader::from(dec);
                            let _ = r.read_header()?;
                            Ok((r, bam::Record::default(), Vec::<PileupCol>::new()))
                        },
                        |state_res, (reg, &(s, e))| {
                            let (reader, rec, cols) = match state_res {
                                Ok(pair) => pair,
                                Err(err) => {
                                    return Err(io::Error::new(err.kind(), err.to_string()));
                                }
                            };
                            cols.clear();
                            cols.resize(e - s + 1, PileupCol::default());
                            let mut q = reader.query(par.header(), bai_idx, reg)?;
                            while q.read_record(rec)? != 0 {
                                let seq = rec.sequence();
                                accumulate_cigar_pileup_raw(
                                    rec.alignment_start(),
                                    rec.flags(),
                                    seq.as_bytes(),
                                    seq.len(),
                                    rec.cigar().as_bytes(),
                                    s,
                                    e,
                                    cols,
                                )?;
                            }
                            Ok(summarize_cols(cols))
                        },
                    )
                    .collect::<io::Result<Vec<_>>>()?;

                let mut tot = PileupSummary::default();
                for p in parts {
                    tot.covered_bases += p.covered_bases;
                    tot.total_depth += p.total_depth;
                    tot.total_del += p.total_del;
                    tot.total_ins += p.total_ins;
                }
                Ok(tot)
            })?;
            Ok((t0.elapsed().as_secs_f64() * 1000.0, naive_summary))
        };

        let run_coal_bed = || -> io::Result<(f64, usize, PileupSummary)> {
            let t0 = Instant::now();
            let coal_parts = par.par_fetch_regions_with(
                &regions,
                BedTaskScratch::default,
                |scratch, task, stream| {
                    scratch.cols.resize_with(task.targets.len(), Vec::new);
                    scratch.idx_map.clear();
                    for (li, t) in task.targets.iter().enumerate() {
                        scratch.cols[li].clear();
                        scratch.cols[li]
                            .resize(t.end.get() - t.start.get() + 1, PileupCol::default());
                        scratch
                            .idx_map
                            .entry(t.original_index)
                            .or_default()
                            .push(li);
                    }
                    stream.for_each_record(|orig_idx, rec| {
                        if let Some(list) = scratch.idx_map.get(&orig_idx) {
                            let seq = rec.sequence();
                            let seq_raw = seq.as_bytes();
                            let seq_len = seq.len();
                            let flags = rec.flags();
                            let cigar_raw = rec.cigar().as_bytes();
                            for &li in list {
                                let t = &task.targets[li];
                                accumulate_cigar_pileup_raw(
                                    rec.alignment_start(),
                                    flags,
                                    seq_raw,
                                    seq_len,
                                    cigar_raw,
                                    t.start.get(),
                                    t.end.get(),
                                    &mut scratch.cols[li],
                                )?;
                            }
                        }
                        Ok(())
                    })?;
                    let mut s = PileupSummary::default();
                    for cols in &scratch.cols[..task.targets.len()] {
                        let cs = summarize_cols(cols);
                        s.covered_bases += cs.covered_bases;
                        s.total_depth += cs.total_depth;
                        s.total_del += cs.total_del;
                        s.total_ins += cs.total_ins;
                    }
                    Ok(s)
                },
            )?;
            let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
            let tasks = coal_parts.len();
            let mut coal_summary = PileupSummary::default();
            for p in coal_parts {
                coal_summary.covered_bases += p.covered_bases;
                coal_summary.total_depth += p.total_depth;
                coal_summary.total_del += p.total_del;
                coal_summary.total_ins += p.total_ins;
            }
            Ok((elapsed_ms, tasks, coal_summary))
        };

        if warmup {
            let _ = run_naive_bed()?;
            let _ = run_coal_bed()?;
        }

        let mut naive_times = Vec::with_capacity(iters);
        let mut coal_times = Vec::with_capacity(iters);
        let mut last_tasks = 0usize;
        let mut last_summary = PileupSummary::default();

        for _ in 0..iters {
            let (n_ms, n_sum) = run_naive_bed()?;
            let (c_ms, tasks, c_sum) = run_coal_bed()?;
            assert_eq!(c_sum, n_sum, "BED pileup summary mismatch!");
            naive_times.push(n_ms);
            coal_times.push(c_ms);
            last_tasks = tasks;
            last_summary = c_sum;
        }

        let n_med = median(naive_times);
        let c_med = median(coal_times);
        let rss_str = peak_rss_mb()
            .map(|m| format!("{m:.1} MB"))
            .unwrap_or_else(|| "n/a".to_string());
        println!(
            "[BED {} regions | {n_threads}T mode={io_mode:?} iters={iters} warmup={warmup}] naive Rayon+query.read_record median={n_med:.1} ms vs coalesced ParallelReader median={c_med:.1} ms ({last_tasks} tasks, {:.2}x) | peak_rss={rss_str} | depth={} del={} ins={}",
            regions.len(),
            n_med / c_med,
            last_summary.total_depth,
            last_summary.total_del,
            last_summary.total_ins
        );
    }

    Ok(())
}
