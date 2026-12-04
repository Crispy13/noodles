//! Zero-alloc read-driven flat-array CIGAR-walking parallel pileup & WES BED benchmark.

use std::{
    env,
    fs::{self, File},
    io,
    sync::Arc,
    time::Instant,
};

use noodles_bam_par::{
    IoMode, ParallelReader, PlanConfig, RecordFilter,
    bam::{self, RecordRef, bai},
};
use noodles_bgzf as bgzf;
use noodles_core::{Position, Region};
use noodles_sam::alignment::record::cigar::op::Kind;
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

// Map 4-bit BAM nibble (`=ACMGRSVTWYHKDBN`) to index `0=A, 1=C, 2=G, 3=T, 4=N`.
const NIBBLE_TO_BASE: [usize; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

#[inline(always)]
fn bam_nibble_base(raw: &[u8], i: usize) -> usize {
    let byte = raw[i >> 1];
    let nibble = if (i & 1) == 0 { byte >> 4 } else { byte & 0x0F };
    NIBBLE_TO_BASE[usize::from(nibble)]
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

/// Zero-allocation fast path walking `RecordRef` raw CIGAR + 4-bit sequence bytes directly.
#[inline]
fn accumulate_cigar_pileup_ref(
    rec: &RecordRef<'_>,
    emit_start: usize,
    emit_end: usize,
    cols: &mut [PileupCol],
) -> io::Result<()> {
    let Some(start_pos) = rec.alignment_start().transpose()? else {
        return Ok(());
    };
    let flags = rec.flags();
    if flags.is_unmapped() || flags.is_duplicate() || flags.is_secondary() {
        return Ok(());
    }

    let mut ref_pos = start_pos.get();
    let mut read_pos = 0usize;
    let seq = rec.sequence();
    let seq_raw = seq.as_bytes();
    let seq_len = seq.len();

    let (ops, []) = rec.cigar().as_bytes().as_chunks::<4>() else {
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
            // M, =, X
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
            // I
            1 => {
                if ref_pos >= emit_start && ref_pos <= emit_end {
                    cols[ref_pos - emit_start].ins += 1;
                }
                read_pos += len;
            }
            // S
            4 => {
                read_pos += len;
            }
            // D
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
            // N
            3 => {
                ref_pos += len;
            }
            // H, P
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

/// Stock `bam::Record` reference accumulator (concrete type, no `dyn` dispatch).
#[inline]
fn accumulate_cigar_pileup_stock(
    rec: &bam::Record,
    emit_start: usize,
    emit_end: usize,
    cols: &mut [PileupCol],
) -> io::Result<()> {
    let Some(start_pos) = rec.alignment_start().transpose()? else {
        return Ok(());
    };
    let flags = rec.flags();
    if flags.is_unmapped() || flags.is_duplicate() || flags.is_secondary() {
        return Ok(());
    }

    let mut ref_pos = start_pos.get();
    let mut read_pos = 0usize;
    let seq = rec.sequence();
    let seq_raw = seq.as_bytes();
    let seq_len = seq.len();

    for op_res in rec.cigar().iter() {
        let op = op_res?;
        let len = op.len();
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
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
            Kind::Insertion => {
                if ref_pos >= emit_start && ref_pos <= emit_end {
                    cols[ref_pos - emit_start].ins += 1;
                }
                read_pos += len;
            }
            Kind::SoftClip => read_pos += len,
            Kind::Deletion => {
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
            Kind::Skip => ref_pos += len,
            Kind::HardClip | Kind::Pad => {}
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

fn sample_bed_regions_from_bai(
    header: &noodles_sam::Header,
    index: &bai::Index,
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

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let bam_path = args.next().expect(
        "usage: bam_par_pileup <bam_path> [--threads N] [--bed-count K] [--verify-region chr:start-end] [--mmap]",
    );

    let mut threads: Option<usize> = None;
    let mut bed_count = 10_000usize;
    let mut verify_region: Option<String> = None;
    let mut io_mode = IoMode::Pread;

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--threads" => {
                threads = Some(args.next().expect("missing --threads value").parse()?);
            }
            "--bed-count" => {
                bed_count = args.next().expect("missing --bed-count value").parse()?;
            }
            "--verify-region" => {
                verify_region = Some(args.next().expect("missing --verify-region value"));
            }
            "--mmap" => io_mode = IoMode::Mmap,
            other => return Err(format!("unknown flag: {other}").into()),
        }
    }

    let n_threads = threads.unwrap_or_else(rayon::current_num_threads);
    let pileup_filter = RecordFilter::all().exclude_flags(
        noodles_sam::alignment::record::Flags::UNMAPPED
            | noodles_sam::alignment::record::Flags::DUPLICATE
            | noodles_sam::alignment::record::Flags::SECONDARY,
    );

    if let Some(reg_str) = verify_region {
        let region: Region = reg_str.parse()?;
        let t_stock = Instant::now();
        let mut stock_reader = File::open(&bam_path).map(bam::io::Reader::new)?;
        let header = stock_reader.read_header()?;
        let bai_path = {
            let p1 = std::path::Path::new(&bam_path).with_added_extension("bai");
            if p1.exists() {
                p1
            } else {
                std::path::Path::new(&bam_path).with_extension("bai")
            }
        };
        let index = Arc::new(bai::fs::read(&bai_path)?);

        let tid = header
            .reference_sequences()
            .get_index_of(region.name())
            .ok_or("region contig not found")?;
        let contig_len = header
            .reference_sequences()
            .get_index(tid)
            .unwrap()
            .1
            .length()
            .get();
        let rs = match region.start() {
            std::ops::Bound::Included(p) => p.get(),
            _ => 1,
        };
        let re = match region.end() {
            std::ops::Bound::Included(p) => p.get().min(contig_len),
            _ => contig_len,
        };
        let mut stock_cols = vec![PileupCol::default(); re - rs + 1];
        for res in stock_reader.query(&header, &*index, &region)?.records() {
            let rec = res?;
            accumulate_cigar_pileup_stock(&rec, rs, re, &mut stock_cols)?;
        }
        let stock_ms = t_stock.elapsed().as_secs_f64() * 1000.0;
        let stock_sum = summarize_cols(&stock_cols);
        println!(
            "[stock 1T query pileup {reg_str}] time={stock_ms:.1} ms | covered={} depth={} del={} ins={}",
            stock_sum.covered_bases, stock_sum.total_depth, stock_sum.total_del, stock_sum.total_ins
        );

        let t_par = Instant::now();
        let par = ParallelReader::builder(&bam_path)
            .index(Arc::clone(&index))
            .threads(n_threads)
            .io_mode(io_mode)
            .filter(pileup_filter)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(1024 * 1024))
            .build()?;

        let win_cols = par.par_windows(Some(std::slice::from_ref(&region)), |task, stream| {
            let es = task.emit_interval.start().unwrap().get();
            let ee = task.emit_interval.end().unwrap().get();
            let mut cols = vec![PileupCol::default(); ee - es + 1];
            stream.for_each_record(|rec| accumulate_cigar_pileup_ref(&rec, es, ee, &mut cols))?;
            Ok((es, cols))
        })?;
        let par_ms = t_par.elapsed().as_secs_f64() * 1000.0;

        let mut par_cols = vec![PileupCol::default(); re - rs + 1];
        let num_windows = win_cols.len();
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
        println!(
            "[parallel {n_threads}T mode={io_mode:?} par_windows ({num_windows} wins)] time={par_ms:.1} ms ({:.2}x) | EXACT 0-mismatch column parity!",
            stock_ms / par_ms
        );
    }

    let par = ParallelReader::builder(&bam_path)
        .threads(n_threads)
        .io_mode(io_mode)
        .filter(pileup_filter)
        .build()?;
    let index = par.index().expect(".bai index required");
    let bed_entries = sample_bed_regions_from_bai(par.header(), index, bed_count);
    if !bed_entries.is_empty() {
        let regions: Vec<Region> = bed_entries.iter().map(|x| x.0.clone()).collect();
        let spans: Vec<(usize, usize)> = bed_entries.iter().map(|x| (x.2, x.3)).collect();

        let pool = rayon::ThreadPoolBuilder::new().num_threads(n_threads).build()?;
        let t_naive = Instant::now();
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
                        Ok(r)
                    },
                    |r_res, (reg, &(s, e))| {
                        let reader = match r_res {
                            Ok(r) => r,
                            Err(err) => return Err(io::Error::new(err.kind(), err.to_string())),
                        };
                        let mut cols = vec![PileupCol::default(); e - s + 1];
                        let q = reader.query(par.header(), index, reg)?;
                        for rec_res in q.records() {
                            let rec = rec_res?;
                            accumulate_cigar_pileup_stock(&rec, s, e, &mut cols)?;
                        }
                        Ok(summarize_cols(&cols))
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
        let naive_ms = t_naive.elapsed().as_secs_f64() * 1000.0;

        let t_coal = Instant::now();
        let coal_parts = par.par_fetch_regions(&regions, |task, stream| {
            let mut local_cols: Vec<Vec<PileupCol>> = task
                .targets
                .iter()
                .map(|t| vec![PileupCol::default(); t.end.get() - t.start.get() + 1])
                .collect();
            let mut idx_map: std::collections::HashMap<usize, Vec<usize>> =
                std::collections::HashMap::with_capacity(task.targets.len());
            for (li, t) in task.targets.iter().enumerate() {
                idx_map.entry(t.original_index).or_default().push(li);
            }
            stream.for_each_record(|orig_idx, rec| {
                if let Some(list) = idx_map.get(&orig_idx) {
                    for &li in list {
                        let t = &task.targets[li];
                        accumulate_cigar_pileup_ref(
                            rec,
                            t.start.get(),
                            t.end.get(),
                            &mut local_cols[li],
                        )?;
                    }
                }
                Ok(())
            })?;
            let mut s = PileupSummary::default();
            for cols in &local_cols {
                let cs = summarize_cols(cols);
                s.covered_bases += cs.covered_bases;
                s.total_depth += cs.total_depth;
                s.total_del += cs.total_del;
                s.total_ins += cs.total_ins;
            }
            Ok(s)
        })?;
        let coal_ms = t_coal.elapsed().as_secs_f64() * 1000.0;

        let mut coal_summary = PileupSummary::default();
        for p in &coal_parts {
            coal_summary.covered_bases += p.covered_bases;
            coal_summary.total_depth += p.total_depth;
            coal_summary.total_del += p.total_del;
            coal_summary.total_ins += p.total_ins;
        }
        assert_eq!(coal_summary, naive_summary, "BED pileup summary mismatch!");

        let rss_str = peak_rss_mb()
            .map(|m| format!("{m:.1} MB"))
            .unwrap_or_else(|| "n/a".to_string());
        println!(
            "[BED {} regions | {n_threads}T mode={io_mode:?}] naive Rayon+query={naive_ms:.1} ms vs coalesced ParallelReader={coal_ms:.1} ms ({} tasks, {:.2}x) | peak_rss={rss_str} | depth={} del={} ins={}",
            regions.len(),
            coal_parts.len(),
            naive_ms / coal_ms,
            coal_summary.total_depth,
            coal_summary.total_del,
            coal_summary.total_ins
        );
    }

    Ok(())
}
