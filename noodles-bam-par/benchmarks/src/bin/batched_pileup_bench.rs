//! Batched single-site pileup (SNV panels): pre-opened rust-htslib 12T fetch + pileup against
//! `par_pileup_sites`, `par_pileup_windows` and `par_fetch_regions` of `noodles-bam-par`, on three
//! site workloads and a dense chr20 pileup.
//!
//! Usage: batched_pileup_bench <input.bam> [threads=12] (needs the index; 3 samples per row at least, the time
//! budget and the row output are described in the package's `src/lib.rs`). Sections are the
//! printed `WORKLOAD` headings, rows the printed labels without the counts. Times are the
//! functions' own (the `ms` they return), as before.

use std::{
    cell::RefCell,
    env,
    fs::File,
    io,
    ops::Range,
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
    time::Instant,
};

use noodles_bam::{self as bam, Index as BamIndex};
use noodles_bam_par::{
    Indel, ParallelReader, PileupConfig, PlanConfig, RecordFilter, discover_associated_index,
};
use noodles_bam_par_benchmarks as bench;
use noodles_core::{Position, Region};
use noodles_sam::alignment::record::Flags;
use rust_htslib::bam::{self as hts_bam, Read as HtsRead, pileup::Indel as HtsIndel};

thread_local! {
    static HTS_LOCAL_READER: RefCell<Option<hts_bam::IndexedReader>> = const { RefCell::new(None) };
}

const MIN_BASE_Q: u8 = 15;
const BAM_BASE_LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct SiteCount {
    depth: u32,
    ref_cnt: u32,
    alt_cnt: u32,
    other_cnt: u32,
    del_cnt: u32,
}

impl SiteCount {
    #[inline(always)]
    fn add_assign(&mut self, other: Self) {
        self.depth += other.depth;
        self.ref_cnt += other.ref_cnt;
        self.alt_cnt += other.alt_cnt;
        self.other_cnt += other.other_cnt;
        self.del_cnt += other.del_cnt;
    }
}

#[derive(Clone, Debug)]
struct SnvSite {
    ref_id: usize,
    hts_tid: u32,
    chrom: String,
    pos: usize, // 1-based
    ref_base: u8,
    alt_base: u8,
    region: Region,
}

#[allow(dead_code)]
#[derive(Clone, Debug)]
struct SiteBatch {
    ref_id: usize,
    hts_tid: u32,
    chrom: String,
    first_pos: usize,
    last_pos: usize,
    site_range: Range<usize>,
    region: Region,
}

#[inline(always)]
fn ascii_upper(b: u8) -> u8 {
    match b {
        b'a' | b'A' => b'A',
        b'c' | b'C' => b'C',
        b'g' | b'G' => b'G',
        b't' | b'T' => b'T',
        _ => b'N',
    }
}

#[inline(always)]
fn bam_nibble_ascii(raw: &[u8], idx: usize) -> u8 {
    let byte = raw[idx >> 1];
    let nib = if (idx & 1) == 0 { byte >> 4 } else { byte & 0x0F };
    BAM_BASE_LUT[usize::from(nib)]
}

/// Like [`bench::try_sample`], but the samples are the `ms` the runs report themselves (they time
/// their own body), sorted; the time budget and the instruction counts cover the whole call.
fn sample_ms<T, E>(
    iters: usize,
    mut f: impl FnMut() -> Result<T, E>,
    ms: impl Fn(&T) -> f64,
) -> Result<(bench::Samples, T), E> {
    let mut ts = Vec::new();
    let (samples, last) = bench::try_sample(iters, || {
        let r = f()?;
        ts.push(ms(&r));
        Ok(r)
    })?;
    ts.sort_by(f64::total_cmp);
    Ok((samples.with_times(ts), last))
}

/// Depth, alt and del sums over the sites, the row's deterministic result.
fn totals(c: &[SiteCount]) -> String {
    let sum = |f: fn(&SiteCount) -> u32| c.iter().map(|x| u64::from(f(x))).sum::<u64>();
    format!("{} {} {}", sum(|x| x.depth), sum(|x| x.alt_cnt), sum(|x| x.del_cnt))
}

fn generate_clustered_sites(
    bam_path: &str,
    target_count: usize,
    cluster_size: usize,
    dense_hotspots_only: bool,
) -> io::Result<(noodles_sam::Header, Arc<BamIndex>, Vec<SnvSite>)> {
    const SNV_BASES: [(u8, u8); 4] = [(b'A', b'G'), (b'C', b'T'), (b'G', b'A'), (b'T', b'C')];
    const CLUSTER_OFFSETS: [usize; 12] = [0, 3, 19, 34, 62, 95, 131, 168, 205, 241, 279, 315];

    let index = Arc::new(
        discover_associated_index(bam_path)?.ok_or_else(|| {
            io::Error::new(io::ErrorKind::NotFound, "missing .bai/.csi index")
        })?,
    );
    let mut reader = bam::io::Reader::new(File::open(bam_path)?);
    let header = reader.read_header()?;

    // Collect covered 16kb BAI bins weighted/filtered by presence in linear index.
    let mut covered_bins: Vec<(u64, usize, String, usize, usize, usize)> = Vec::new();
    match index.as_ref() {
        BamIndex::Bai(bai) => {
            for (tid, (name, rs_map)) in header.reference_sequences().iter().enumerate() {
                let contig_len = rs_map.length().get();
                let cname = String::from_utf8_lossy(name.as_slice()).into_owned();
                if let Some(bai_rs) = bai.reference_sequences().get(tid) {
                    let lin = bai_rs.index();
                    for (bin_idx, &vpos) in lin.iter().enumerate() {
                        if vpos.compressed() > 0 || vpos.uncompressed() > 0 {
                            let next_c = lin
                                .get(bin_idx + 1)
                                .map(|v| v.compressed())
                                .unwrap_or(vpos.compressed());
                            let byte_delta = next_c.saturating_sub(vpos.compressed());
                            let s = bin_idx * 16_384 + 1;
                            let e = ((bin_idx + 1) * 16_384).min(contig_len);
                            if s + 512 < e {
                                covered_bins.push((byte_delta, tid, cname.clone(), s, e, contig_len));
                            }
                        }
                    }
                }
            }
        }
        BamIndex::Csi(_) => {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "expected .bai index",
            ));
        }
    }

    if covered_bins.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidInput, "no covered bins"));
    }

    if dense_hotspots_only {
        covered_bins.sort_by(|a, b| b.0.cmp(&a.0).then_with(|| a.1.cmp(&b.1)).then_with(|| a.3.cmp(&b.3)));
        covered_bins.truncate((covered_bins.len() / 8).max(32));
        covered_bins.sort_by(|a, b| a.1.cmp(&b.1).then_with(|| a.3.cmp(&b.3)));
    }

    let csize = cluster_size.clamp(1, CLUSTER_OFFSETS.len());
    let num_clusters_needed = target_count.div_ceil(csize);
    let anchor_spacing = if dense_hotspots_only { 400 } else { 600 };
    let anchors_per_bin = if dense_hotspots_only {
        (num_clusters_needed / covered_bins.len().min(600)).clamp(4, 16)
    } else {
        num_clusters_needed.div_ceil(covered_bins.len()).max(1)
    };
    let bin_step = if dense_hotspots_only {
        1
    } else {
        (covered_bins.len() / num_clusters_needed).max(1)
    };

    let mut raw_sites: Vec<(usize, usize)> = Vec::with_capacity(target_count + csize);
    let mut rec = bam::Record::default();

    'outer: for &(_, tid, ref cname, bin_s, bin_e, contig_len) in
        covered_bins.iter().step_by(bin_step)
    {
        let p1 = Position::try_from(bin_s).unwrap();
        let p2 = Position::try_from(bin_e).unwrap();
        let reg = Region::new(cname.as_str(), p1..=p2);
        let mut q = match index.as_ref() {
            BamIndex::Bai(bai) => reader.query(&header, bai, &reg)?,
            BamIndex::Csi(_) => unreachable!(),
        };

        let mut picked_in_bin = 0usize;
        let mut last_anchor = 0usize;
        while q.read_record(&mut rec)? != 0 {
            let flags = rec.flags();
            if flags.is_unmapped() || flags.is_secondary() || flags.is_duplicate() {
                continue;
            }
            let Some(Ok(start_pos)) = rec.alignment_start() else {
                continue;
            };
            let pos = start_pos.get();
            if pos < bin_s || pos > bin_e {
                continue;
            }
            if last_anchor == 0 || pos >= last_anchor + anchor_spacing {
                last_anchor = pos;
                for &off in &CLUSTER_OFFSETS[..csize] {
                    let p = pos + off;
                    if p <= contig_len {
                        raw_sites.push((tid, p));
                    }
                }
                picked_in_bin += 1;
                if raw_sites.len() >= target_count {
                    break 'outer;
                }
                if picked_in_bin >= anchors_per_bin {
                    break;
                }
            }
        }
    }

    raw_sites.sort_unstable();
    raw_sites.dedup();
    raw_sites.truncate(target_count);

    let mut hts_name_to_tid = std::collections::HashMap::new();
    {
        let hr = hts_bam::IndexedReader::from_path(bam_path)
            .map_err(|e| io::Error::other(format!("hts header: {e}")))?;
        let hdr = hr.header();
        for (i, name) in hdr.target_names().iter().enumerate() {
            hts_name_to_tid.insert(String::from_utf8_lossy(name).into_owned(), i as u32);
        }
    }

    let mut sites = Vec::with_capacity(raw_sites.len());
    for (idx, (tid, pos)) in raw_sites.into_iter().enumerate() {
        let cname = String::from_utf8_lossy(
            header
                .reference_sequences()
                .get_index(tid)
                .unwrap()
                .0
                .as_slice(),
        )
        .into_owned();
        let hts_tid = *hts_name_to_tid.get(&cname).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, format!("missing tid {cname}"))
        })?;
        let (ref_base, alt_base) = SNV_BASES[idx % SNV_BASES.len()];
        let p = Position::try_from(pos).unwrap();
        let region = Region::new(cname.as_str(), p..=p);
        sites.push(SnvSite {
            ref_id: tid,
            hts_tid,
            chrom: cname,
            pos,
            ref_base,
            alt_base,
            region,
        });
    }

    Ok((header, index, sites))
}

fn build_batches(sites: &[SnvSite], max_window_bp: usize) -> Vec<SiteBatch> {
    let mut batches = Vec::new();
    let mut i = 0usize;
    while i < sites.len() {
        let ref_id = sites[i].ref_id;
        let first_pos = sites[i].pos;
        let mut j = i + 1;
        while j < sites.len()
            && sites[j].ref_id == ref_id
            && sites[j].pos - first_pos <= max_window_bp
        {
            j += 1;
        }
        let last_pos = sites[j - 1].pos;
        let p1 = Position::try_from(first_pos).unwrap();
        let p2 = Position::try_from(last_pos).unwrap();
        let region = Region::new(sites[i].chrom.as_str(), p1..=p2);
        batches.push(SiteBatch {
            ref_id,
            hts_tid: sites[i].hts_tid,
            chrom: sites[i].chrom.clone(),
            first_pos,
            last_pos,
            site_range: i..j,
            region,
        });
        i = j;
    }
    batches
}

#[inline(always)]
fn tally_single_site_record(
    site: &SnvSite,
    align_start: usize,
    seq_raw: &[u8],
    l_seq: usize,
    qual_raw: &[u8],
    cigar_raw: &[u8],
    out: &mut SiteCount,
) {
    let (ops, []) = cigar_raw.as_chunks::<4>() else {
        return;
    };
    let target = site.pos;
    let mut ref_pos = align_start;
    let mut read_pos = 0usize;

    for &chunk in ops {
        let word = u32::from_le_bytes(chunk);
        let code = word & 0x0F;
        let len = (word >> 4) as usize;
        if ref_pos > target {
            break;
        }
        match code {
            0 | 7 | 8 if len > 0 => {
                if target >= ref_pos && target < ref_pos + len {
                    let qpos = read_pos + (target - ref_pos);
                    if qpos >= qual_raw.len() || qual_raw[qpos] == 0xFF || qual_raw[qpos] < MIN_BASE_Q
                    {
                        return;
                    }
                    let base = if qpos < l_seq {
                        bam_nibble_ascii(seq_raw, qpos)
                    } else {
                        b'N'
                    };
                    out.depth += 1;
                    if base == site.ref_base {
                        out.ref_cnt += 1;
                    } else if base == site.alt_base {
                        out.alt_cnt += 1;
                    } else {
                        out.other_cnt += 1;
                    }
                    return;
                }
                ref_pos += len;
                read_pos += len;
            }
            2 if len > 0 => {
                if target >= ref_pos && target < ref_pos + len {
                    out.depth += 1;
                    out.del_cnt += 1;
                    return;
                }
                ref_pos += len;
            }
            3 => ref_pos += len,
            1 | 4 => read_pos += len,
            _ => {}
        }
    }
}

#[inline(always)]
fn tally_batch_sites_record(
    batch_sites: &[SnvSite],
    align_start: usize,
    seq_raw: &[u8],
    l_seq: usize,
    qual_raw: &[u8],
    cigar_raw: &[u8],
    out: &mut [SiteCount],
) {
    let (ops, []) = cigar_raw.as_chunks::<4>() else {
        return;
    };
    let mut cursor = batch_sites.partition_point(|s| s.pos < align_start);
    if cursor >= batch_sites.len() {
        return;
    }

    let mut ref_pos = align_start;
    let mut read_pos = 0usize;

    for &chunk in ops {
        if cursor >= batch_sites.len() {
            break;
        }
        let word = u32::from_le_bytes(chunk);
        let code = word & 0x0F;
        let len = (word >> 4) as usize;
        match code {
            0 | 7 | 8 if len > 0 => {
                let op_end = ref_pos + len;
                while cursor < batch_sites.len() && batch_sites[cursor].pos < op_end {
                    let s = &batch_sites[cursor];
                    if s.pos >= ref_pos {
                        let qpos = read_pos + (s.pos - ref_pos);
                        if qpos < qual_raw.len()
                            && qual_raw[qpos] != 0xFF
                            && qual_raw[qpos] >= MIN_BASE_Q
                        {
                            let base = if qpos < l_seq {
                                bam_nibble_ascii(seq_raw, qpos)
                            } else {
                                b'N'
                            };
                            out[cursor].depth += 1;
                            if base == s.ref_base {
                                out[cursor].ref_cnt += 1;
                            } else if base == s.alt_base {
                                out[cursor].alt_cnt += 1;
                            } else {
                                out[cursor].other_cnt += 1;
                            }
                        }
                    }
                    cursor += 1;
                }
                ref_pos = op_end;
                read_pos += len;
            }
            2 if len > 0 => {
                let op_end = ref_pos + len;
                while cursor < batch_sites.len() && batch_sites[cursor].pos < op_end {
                    if batch_sites[cursor].pos >= ref_pos {
                        out[cursor].depth += 1;
                        out[cursor].del_cnt += 1;
                    }
                    cursor += 1;
                }
                ref_pos = op_end;
            }
            3 => {
                ref_pos += len;
                while cursor < batch_sites.len() && batch_sites[cursor].pos < ref_pos {
                    cursor += 1;
                }
            }
            1 | 4 => read_pos += len,
            _ => {}
        }
    }
}

fn run_htslib_batched_pileup(
    sites: &[SnvSite],
    batches: &[SiteBatch],
    pool: &rayon::ThreadPool,
) -> (f64, Vec<SiteCount>) {
    let t0 = Instant::now();
    let next_idx = AtomicUsize::new(0);
    let per_thread: Vec<Vec<(Range<usize>, Vec<SiteCount>)>> = pool.broadcast(|_| {
        let mut local_out = Vec::new();
        HTS_LOCAL_READER.with(|cell| {
            let mut opt = cell.borrow_mut();
            let reader = opt.as_mut().expect("pre-opened htslib IndexedReader");
            loop {
                let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                let Some(batch) = batches.get(idx) else {
                    break;
                };
                let bsites = &sites[batch.site_range.clone()];
                let mut counts = vec![SiteCount::default(); bsites.len()];
                reader
                    .fetch((
                        batch.hts_tid,
                        (batch.first_pos - 1) as i64,
                        batch.last_pos as i64,
                    ))
                    .expect("hts fetch");
                let mut p = reader.pileup();
                p.set_max_depth(i32::MAX as u32);

                let mut cursor = 0usize;
                for col_res in p {
                    let col = col_res.expect("hts col");
                    let pos1 = col.pos() as usize + 1;
                    while cursor < bsites.len() && bsites[cursor].pos < pos1 {
                        cursor += 1;
                    }
                    if cursor >= bsites.len() || pos1 > batch.last_pos {
                        break;
                    }
                    if bsites[cursor].pos != pos1 {
                        continue;
                    }

                    let site = &bsites[cursor];
                    let out = &mut counts[cursor];
                    for aln in col.alignments() {
                        let rec = aln.record();
                        if (rec.flags() & 0x704) != 0 {
                            continue;
                        }
                        if aln.is_refskip() {
                            continue;
                        }
                        if aln.is_del() {
                            out.depth += 1;
                            out.del_cnt += 1;
                        } else if let Some(qpos) = aln.qpos() {
                            let quals = rec.qual();
                            if qpos >= quals.len()
                                || quals[qpos] == 0xFF
                                || quals[qpos] < MIN_BASE_Q
                            {
                                continue;
                            }
                            let seq = rec.seq();
                            let base = if qpos < seq.len() {
                                ascii_upper(seq[qpos])
                            } else {
                                b'N'
                            };
                            out.depth += 1;
                            if base == site.ref_base {
                                out.ref_cnt += 1;
                            } else if base == site.alt_base {
                                out.alt_cnt += 1;
                            } else {
                                out.other_cnt += 1;
                            }
                        }
                    }
                    cursor += 1;
                }
                local_out.push((batch.site_range.clone(), counts));
            }
        });
        local_out
    });

    let mut out = vec![SiteCount::default(); sites.len()];
    for thread_batches in per_thread {
        for (range, counts) in thread_batches {
            out[range].copy_from_slice(&counts);
        }
    }
    (t0.elapsed().as_secs_f64() * 1000.0, out)
}

fn build_bam_par_reader(
    bam_path: &str,
    index: &Arc<BamIndex>,
    threads: usize,
    merge_gap_bytes: u64,
    target_chunk_bytes: u64,
) -> io::Result<ParallelReader> {
    let filter = RecordFilter::all()
        .exclude_flags(Flags::UNMAPPED | Flags::SECONDARY | Flags::QC_FAIL | Flags::DUPLICATE);
    let plan_cfg = PlanConfig::default()
        .with_target_chunk_bytes(target_chunk_bytes)
        .with_merge_gap_bytes(merge_gap_bytes);
    ParallelReader::builder(bam_path)
        .index(index.clone())
        .threads(threads)
        .verify_crc(true)
        .filter(filter)
        .plan_config(plan_cfg)
        .build()
}

fn run_par_pileup_windows_sites(
    reader: &ParallelReader,
    sites: &[SnvSite],
    regions: &[Region],
) -> io::Result<(f64, usize, Vec<SiteCount>)> {
    let t0 = Instant::now();
    let plp_cfg = PileupConfig::default()
        .with_max_depth(usize::MAX)
        .with_min_base_quality(MIN_BASE_Q);

    let per_win = reader.par_pileup_windows(
        Some(regions),
        plp_cfg,
        || (None::<usize>, Vec::<(usize, SiteCount)>::new()),
        |(cursor_opt, local), _task, col| {
            let tid = col.reference_sequence_id();
            let pos = col.pos();
            let cursor = cursor_opt.get_or_insert_with(|| {
                sites.partition_point(|s| (s.ref_id, s.pos) < (tid, pos))
            });
            while *cursor < sites.len() && (sites[*cursor].ref_id, sites[*cursor].pos) < (tid, pos)
            {
                *cursor += 1;
            }
            if *cursor >= sites.len() || (sites[*cursor].ref_id, sites[*cursor].pos) != (tid, pos) {
                return Ok(());
            }

            let site = &sites[*cursor];
            let mut cnt = SiteCount::default();
            for seg in col.segments() {
                if seg.is_refskip() {
                    continue;
                }
                if seg.is_del() {
                    cnt.depth += 1;
                    cnt.del_cnt += 1;
                } else {
                    let base = seg.base().unwrap_or(b'N');
                    cnt.depth += 1;
                    if base == site.ref_base {
                        cnt.ref_cnt += 1;
                    } else if base == site.alt_base {
                        cnt.alt_cnt += 1;
                    } else {
                        cnt.other_cnt += 1;
                    }
                }
            }
            local.push((*cursor, cnt));
            *cursor += 1;
            Ok(())
        },
    )?;

    let wins = per_win.len();
    let mut out = vec![SiteCount::default(); sites.len()];
    for (_, entries) in per_win {
        for (idx, cnt) in entries {
            out[idx].add_assign(cnt);
        }
    }
    Ok((t0.elapsed().as_secs_f64() * 1000.0, wins, out))
}

fn run_par_pileup_sites_bench(
    reader: &ParallelReader,
    sites: &[SnvSite],
    site_regions: &[Region],
) -> io::Result<(f64, usize, Vec<SiteCount>)> {
    let t0 = Instant::now();
    let plp_cfg = PileupConfig::default()
        .with_max_depth(usize::MAX)
        .with_min_base_quality(MIN_BASE_Q);

    let per_task = reader.par_pileup_sites(
        site_regions,
        plp_cfg,
        || (None::<usize>, Vec::<(usize, SiteCount)>::new()),
        |(cursor_opt, local), col| {
            let tid = col.reference_sequence_id();
            let pos = col.pos();
            let cursor = cursor_opt.get_or_insert_with(|| {
                sites.partition_point(|s| (s.ref_id, s.pos) < (tid, pos))
            });
            while *cursor < sites.len() && (sites[*cursor].ref_id, sites[*cursor].pos) < (tid, pos)
            {
                *cursor += 1;
            }
            if *cursor >= sites.len() || (sites[*cursor].ref_id, sites[*cursor].pos) != (tid, pos) {
                return Ok(());
            }

            let site = &sites[*cursor];
            let mut cnt = SiteCount::default();
            for seg in col.segments() {
                if seg.is_refskip() {
                    continue;
                }
                if seg.is_del() {
                    cnt.depth += 1;
                    cnt.del_cnt += 1;
                } else {
                    let base = seg.base().unwrap_or(b'N');
                    cnt.depth += 1;
                    if base == site.ref_base {
                        cnt.ref_cnt += 1;
                    } else if base == site.alt_base {
                        cnt.alt_cnt += 1;
                    } else {
                        cnt.other_cnt += 1;
                    }
                }
            }
            local.push((*cursor, cnt));
            *cursor += 1;
            Ok(())
        },
    )?;

    let tasks = per_task.len();
    let mut out = vec![SiteCount::default(); sites.len()];
    for (_, entries) in per_task {
        for (idx, cnt) in entries {
            out[idx].add_assign(cnt);
        }
    }
    Ok((t0.elapsed().as_secs_f64() * 1000.0, tasks, out))
}

fn run_par_fetch_1bp_sites(
    reader: &ParallelReader,
    sites: &[SnvSite],
    site_regions: &[Region],
) -> io::Result<(f64, usize, Vec<SiteCount>)> {
    let t0 = Instant::now();

    let per_task = reader.par_fetch_regions(site_regions, |task, stream| {
        let mut map_by_orig: Vec<(usize, SiteCount)> = task
            .targets
            .iter()
            .map(|t| (t.original_index, SiteCount::default()))
            .collect();
        map_by_orig.sort_unstable_by_key(|x| x.0);

        stream.for_each_record(|orig_idx, rec| {
            let Some(start_pos) = rec.alignment_start().transpose()? else {
                return Ok(());
            };
            let seq = rec.sequence();
            let qual = rec.quality_scores();
            let slot = map_by_orig
                .binary_search_by_key(&orig_idx, |x| x.0)
                .expect("target index present");
            tally_single_site_record(
                &sites[orig_idx],
                start_pos.get(),
                seq.as_bytes(),
                seq.len(),
                qual.as_bytes(),
                rec.cigar().as_bytes(),
                &mut map_by_orig[slot].1,
            );
            Ok(())
        })?;
        Ok(map_by_orig)
    })?;

    let tasks = per_task.len();
    let mut out = vec![SiteCount::default(); sites.len()];
    for entries in per_task {
        for (idx, cnt) in entries {
            out[idx].add_assign(cnt);
        }
    }
    Ok((t0.elapsed().as_secs_f64() * 1000.0, tasks, out))
}

fn run_par_fetch_batched_sites(
    reader: &ParallelReader,
    sites: &[SnvSite],
    batches: &[SiteBatch],
) -> io::Result<(f64, usize, Vec<SiteCount>)> {
    let t0 = Instant::now();
    let batch_regions: Vec<Region> = batches.iter().map(|b| b.region.clone()).collect();

    let per_task = reader.par_fetch_regions(&batch_regions, |task, stream| {
        let mut by_orig: Vec<(usize, Range<usize>, Vec<SiteCount>)> = task
            .targets
            .iter()
            .map(|t| {
                let r = batches[t.original_index].site_range.clone();
                let len = r.len();
                (t.original_index, r, vec![SiteCount::default(); len])
            })
            .collect();
        by_orig.sort_unstable_by_key(|x| x.0);

        stream.for_each_record(|orig_idx, rec| {
            let Some(start_pos) = rec.alignment_start().transpose()? else {
                return Ok(());
            };
            let pos = by_orig
                .binary_search_by_key(&orig_idx, |x| x.0)
                .expect("batch index present");
            let range = by_orig[pos].1.clone();
            let seq = rec.sequence();
            let qual = rec.quality_scores();
            tally_batch_sites_record(
                &sites[range],
                start_pos.get(),
                seq.as_bytes(),
                seq.len(),
                qual.as_bytes(),
                rec.cigar().as_bytes(),
                &mut by_orig[pos].2,
            );
            Ok(())
        })?;
        Ok(by_orig)
    })?;

    let tasks = per_task.len();
    let mut out = vec![SiteCount::default(); sites.len()];
    for entries in per_task {
        for (_, range, counts) in entries {
            for (dst, src) in out[range].iter_mut().zip(counts) {
                dst.add_assign(src);
            }
        }
    }
    Ok((t0.elapsed().as_secs_f64() * 1000.0, tasks, out))
}

#[allow(clippy::too_many_arguments)] // a bench entry point; the arguments are the workload's knobs
fn bench_workload(
    bam_path: &str,
    index: &Arc<BamIndex>,
    label: &str,
    target_sites: usize,
    cluster_size: usize,
    dense_hotspots_only: bool,
    threads: usize,
    iters: usize,
    pool: &rayon::ThreadPool,
) -> io::Result<()> {
    let windows_ns = [500usize, 2_000usize, 10_000usize];
    bench::section(label);
    // Every row of this workload (the labels carry no counts), for skipping the whole workload.
    let hts_label = |n_bp: usize| format!("rust-htslib fetch+pileup (N={n_bp} bp)");
    let win_label = |n_bp: usize| format!("par_pileup_windows (N={n_bp} bp)");
    let fetch1_label = |gap_kb: u64| format!("par_fetch_regions (1bp, gap={gap_kb}K)");
    let fetchb_label = |n_bp: usize, gap_kb: u64| format!("par_fetch_regions (N={n_bp}bp, gap={gap_kb}K)");
    let sites_label = "par_pileup_sites (1-bp sites)";
    let win1_label = "par_pileup_windows (1-bp sites)";
    let fetch1_cfgs = [(64u64, 512u64), (256u64, 1024u64), (512u64, 1024u64)];
    let fetchb_ns = [2_000usize, 10_000usize];
    let fetchb_gaps = [64u64, 256u64];
    let mut all_labels: Vec<String> = windows_ns.iter().map(|&n| hts_label(n)).collect();
    all_labels.push(sites_label.into());
    all_labels.push(win1_label.into());
    all_labels.extend(windows_ns.iter().map(|&n| win_label(n)));
    all_labels.extend(fetch1_cfgs.iter().map(|&(g, _)| fetch1_label(g)));
    for &n in &fetchb_ns {
        all_labels.extend(fetchb_gaps.iter().map(|&g| fetchb_label(n, g)));
    }
    if !bench::want_any(&all_labels) {
        return Ok(());
    }

    let (_header, _idx, sites) =
        generate_clustered_sites(bam_path, target_sites, cluster_size, dense_hotspots_only)?;
    let site_regions: Vec<Region> = sites.iter().map(|s| s.region.clone()).collect();

    let par_reader_1m = build_bam_par_reader(bam_path, index, threads, 512 * 1024, 1024 * 1024)?;

    println!("=========================================================================");
    println!(
        "{label} ({} sites, cluster_size={cluster_size}, {threads}T pre-opened vs {threads}T pre-opened, CRC32 ON)",
        sites.len()
    );
    // Compute oracle from pre-opened rust-htslib N=2000 batched pileup and verify coverage.
    let batches_2k = build_batches(&sites, 2_000);
    let (_, ref_counts) = run_htslib_batched_pileup(&sites, &batches_2k, pool);
    let covered = ref_counts.iter().filter(|c| c.depth > 0).count();
    let sum_depth: u64 = ref_counts.iter().map(|c| u64::from(c.depth)).sum();
    let sum_alt: u64 = ref_counts.iter().map(|c| u64::from(c.alt_cnt)).sum();
    let sum_del: u64 = ref_counts.iter().map(|c| u64::from(c.del_cnt)).sum();
    println!(
        "Coverage check: {covered}/{} sites have depth>0 | total_depth={sum_depth} (avg {:.1}x) | alt={sum_alt} | del={sum_del}",
        sites.len(),
        sum_depth as f64 / sites.len().max(1) as f64
    );
    bench::check("Coverage check", format!("{covered} {sum_depth} {sum_alt} {sum_del}"));

    // 1. Baseline: pre-opened rust-htslib 12T batched fetch+pileup across N = 500, 2000, 10000
    let mut best_hts_ms = f64::MAX;
    let mut best_hts_n = 0usize;
    let mut all_hts_ran = true;
    for &n_bp in &windows_ns {
        let row = hts_label(n_bp);
        if !bench::want(&row) {
            all_hts_ran = false;
            continue;
        }
        let batches = build_batches(&sites, n_bp);
        let (_, c_warm) = run_htslib_batched_pileup(&sites, &batches, pool);
        assert_eq!(c_warm, ref_counts, "htslib parity mismatch at N={n_bp}");
        let (times, (_, c)) = sample_ms(
            iters,
            || Ok::<_, io::Error>(run_htslib_batched_pileup(&sites, &batches, pool)),
            |r| r.0,
        )?;
        bench::record(&row, &times, totals(&c));
        let m = times[times.len() / 2];
        if m < best_hts_ms {
            best_hts_ms = m;
            best_hts_n = n_bp;
        }
        println!(
            "  [Baseline] rust-htslib {threads}T pre-opened fetch+pileup (N={n_bp:>5} bp, {:>5} batches, CRC ON): {:>7.1} ms",
            batches.len(),
            m
        );
    }
    // The ratios are against the best baseline, which is only known when every baseline row ran.
    let vs = |m: f64| {
        if all_hts_ran { format!("  ({:.2}x vs best baseline)", best_hts_ms / m) } else { String::new() }
    };
    let vs_n = |m: f64| {
        if all_hts_ran { format!("  ({:.2}x vs best N={best_hts_n} baseline)", best_hts_ms / m) } else { String::new() }
    };

    // 2. noodles-bam-par par_pileup_sites (raw 1-bp sites, coalesced + site-jumping PileupColumn)
    if bench::want(sites_label) {
        let (_, tasks, c_sites) =
            run_par_pileup_sites_bench(&par_reader_1m, &sites, &site_regions)?;
        assert_eq!(c_sites, ref_counts, "par_pileup_sites 1bp mismatch");
        let (times, (_, _, c)) = sample_ms(
            iters,
            || run_par_pileup_sites_bench(&par_reader_1m, &sites, &site_regions),
            |r| r.0,
        )?;
        bench::record(sites_label, &times, totals(&c));
        let m = times[times.len() / 2];
        println!(
            "  [noodles-bam-par] {threads}T par_pileup_sites   (1-bp sites, {:>5} tasks,    CRC ON): {:>7.1} ms{}",
            tasks,
            m,
            vs(m)
        );
    }

    // 3. noodles-bam-par par_pileup_windows on raw 1-bp sites + batched [first..last] windows
    if bench::want(win1_label) {
        let (_, wins, c_1bp) =
            run_par_pileup_windows_sites(&par_reader_1m, &sites, &site_regions)?;
        assert_eq!(c_1bp, ref_counts, "par_pileup_windows 1bp mismatch");
        let (times, (_, _, c)) = sample_ms(
            iters,
            || run_par_pileup_windows_sites(&par_reader_1m, &sites, &site_regions),
            |r| r.0,
        )?;
        bench::record(win1_label, &times, totals(&c));
        let m = times[times.len() / 2];
        println!(
            "  [noodles-bam-par] {threads}T par_pileup_windows (1-bp sites,  {:>5} wins,    CRC ON): {:>7.1} ms{}",
            wins,
            m,
            vs(m)
        );
    }
    for &n_bp in &windows_ns {
        let row = win_label(n_bp);
        if !bench::want(&row) {
            continue;
        }
        let batches = build_batches(&sites, n_bp);
        let batch_regions: Vec<Region> = batches.iter().map(|b| b.region.clone()).collect();
        let (_, wins, c_w) =
            run_par_pileup_windows_sites(&par_reader_1m, &sites, &batch_regions)?;
        assert_eq!(c_w, ref_counts, "par_pileup_windows N={n_bp} mismatch");
        let (times, (_, _, c)) = sample_ms(
            iters,
            || run_par_pileup_windows_sites(&par_reader_1m, &sites, &batch_regions),
            |r| r.0,
        )?;
        bench::record(&row, &times, totals(&c));
        let m = times[times.len() / 2];
        println!(
            "  [noodles-bam-par] {threads}T par_pileup_windows (N={n_bp:>5} bp,  {:>5} wins,    CRC ON): {:>7.1} ms{}",
            wins,
            m,
            vs(m)
        );
    }

    // 3. noodles-bam-par par_fetch_regions (1-bp raw sites coalesced by byte proximity)
    for &(gap_kb, chunk_kb) in &fetch1_cfgs {
        let row = fetch1_label(gap_kb);
        if !bench::want(&row) {
            continue;
        }
        let par_r = build_bam_par_reader(bam_path, index, threads, gap_kb * 1024, chunk_kb * 1024)?;
        let (_, tasks, c_f) = run_par_fetch_1bp_sites(&par_r, &sites, &site_regions)?;
        assert_eq!(c_f, ref_counts, "par_fetch 1bp mismatch gap={gap_kb}");
        let (times, (_, _, c)) = sample_ms(
            iters,
            || run_par_fetch_1bp_sites(&par_r, &sites, &site_regions),
            |r| r.0,
        )?;
        bench::record(&row, &times, totals(&c));
        let m = times[times.len() / 2];
        println!(
            "  [noodles-bam-par] {threads}T par_fetch_regions (1bp, gap={gap_kb:>3}K, {:>5} tasks, CRC ON): {:>7.1} ms{}",
            tasks,
            m,
            vs_n(m)
        );
    }

    // 4. noodles-bam-par par_fetch_regions (batched + byte-coalesced, single CIGAR walk per read)
    for &n_bp in &fetchb_ns {
        let batches = build_batches(&sites, n_bp);
        for &gap_kb in &fetchb_gaps {
            let row = fetchb_label(n_bp, gap_kb);
            if !bench::want(&row) {
                continue;
            }
            let par_r = build_bam_par_reader(bam_path, index, threads, gap_kb * 1024, 512 * 1024)?;
            let (_, tasks, c_fb) = run_par_fetch_batched_sites(&par_r, &sites, &batches)?;
            assert_eq!(c_fb, ref_counts, "par_fetch batched mismatch N={n_bp}");
            let (times, (_, _, c)) = sample_ms(
                iters,
                || run_par_fetch_batched_sites(&par_r, &sites, &batches),
                |r| r.0,
            )?;
            bench::record(&row, &times, totals(&c));
            let m = times[times.len() / 2];
            println!(
                "  [noodles-bam-par] {threads}T par_fetch_regions (N={n_bp:>5}bp, gap={gap_kb:>3}K, {:>4} tasks, CRC ON): {:>7.1} ms{}",
                tasks,
                m,
                vs_n(m)
            );
        }
    }

    Ok(())
}

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct DenseColTotals {
    columns: u64,
    aligned_bases: u64,
    bases: [u64; 5],
    dels: u64,
    refskips: u64,
    ins_events: u64,
    del_events: u64,
}

impl DenseColTotals {
    fn add_assign(&mut self, other: Self) {
        self.columns += other.columns;
        self.aligned_bases += other.aligned_bases;
        for i in 0..5 {
            self.bases[i] += other.bases[i];
        }
        self.dels += other.dels;
        self.refskips += other.refskips;
        self.ins_events += other.ins_events;
        self.del_events += other.del_events;
    }
}

#[inline(always)]
fn dense_base_slot(b: u8) -> usize {
    match b {
        b'A' => 0,
        b'C' => 1,
        b'G' => 2,
        b'T' => 3,
        _ => 4,
    }
}

fn bench_dense_chr20(
    bam_path: &str,
    index: &Arc<BamIndex>,
    threads: usize,
    iters: usize,
    pool: &rayon::ThreadPool,
) -> io::Result<()> {
    let reg_str = "chr20:1-20000000";
    bench::section(format!("WORKLOAD D (Dense {reg_str})"));
    let (hts_label, par_label) = ("rust-htslib byte-win", "par_pileup_windows");
    let (run_h, run_p) = (bench::want(hts_label), bench::want(par_label));
    if !run_h && !run_p {
        return Ok(());
    }
    let region: Region = reg_str.parse().unwrap();
    let par_reader = build_bam_par_reader(bam_path, index, threads, 512 * 1024, 1024 * 1024)?;
    let cfg = PileupConfig::default().with_max_depth(usize::MAX);
    let byte_windows: Vec<(usize, usize)> = par_reader
        .par_windows(Some(std::slice::from_ref(&region)), |task, _| {
            Ok(task.emit_range())
        })?;

    let hts_tid = {
        let r = hts_bam::IndexedReader::from_path(bam_path).expect("open");
        r.header().tid(b"chr20").expect("chr20 tid")
    };

    let run_hts_dense = || -> (f64, DenseColTotals) {
        let t0 = Instant::now();
        let next_idx = AtomicUsize::new(0);
        let parts: Vec<DenseColTotals> = pool.broadcast(|_| {
            let mut tot = DenseColTotals::default();
            HTS_LOCAL_READER.with(|cell| {
                let mut opt = cell.borrow_mut();
                let reader = opt.as_mut().expect("pre-opened htslib reader");
                loop {
                    let i = next_idx.fetch_add(1, Ordering::Relaxed);
                    let Some(&(es, ee)) = byte_windows.get(i) else {
                        break;
                    };
                    reader
                        .fetch((hts_tid, (es - 1) as i64, ee as i64))
                        .expect("hts fetch");
                    let mut p = reader.pileup();
                    p.set_max_depth(i32::MAX as u32);
                    let lo0 = (es - 1) as u32;
                    let hi0 = (ee - 1) as u32;
                    for col_res in p {
                        let col = col_res.expect("col");
                        let pos0 = col.pos();
                        if pos0 < lo0 {
                            continue;
                        }
                        if pos0 > hi0 {
                            break;
                        }
                        let mut any_kept = false;
                        for aln in col.alignments() {
                            let rec = aln.record();
                            if (rec.flags() & 0x704) != 0 {
                                continue;
                            }
                            any_kept = true;
                            if aln.is_refskip() {
                                tot.refskips += 1;
                            } else if aln.is_del() {
                                tot.dels += 1;
                            } else if let Some(qpos) = aln.qpos() {
                                tot.aligned_bases += 1;
                                let seq = rec.seq();
                                let b = if qpos < seq.len() { seq[qpos] } else { b'N' };
                                tot.bases[dense_base_slot(b)] += 1;
                            }
                            match aln.indel() {
                                HtsIndel::Ins(_) => tot.ins_events += 1,
                                HtsIndel::Del(_) => tot.del_events += 1,
                                HtsIndel::None => {}
                            }
                        }
                        if any_kept {
                            tot.columns += 1;
                        }
                    }
                }
            });
            tot
        });
        let mut sum = DenseColTotals::default();
        for p in parts {
            sum.add_assign(p);
        }
        (t0.elapsed().as_secs_f64() * 1000.0, sum)
    };

    let run_par_dense = || -> io::Result<(f64, DenseColTotals)> {
        let t0 = Instant::now();
        let parts = par_reader.par_pileup_windows(
            Some(std::slice::from_ref(&region)),
            cfg,
            DenseColTotals::default,
            |acc, _task, col| {
                acc.columns += 1;
                for seg in col.segments() {
                    if seg.is_refskip() {
                        acc.refskips += 1;
                    } else if seg.is_del() {
                        acc.dels += 1;
                    } else if let Some(b) = seg.base() {
                        acc.aligned_bases += 1;
                        acc.bases[dense_base_slot(b)] += 1;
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
        let mut sum = DenseColTotals::default();
        for p in parts {
            sum.add_assign(p);
        }
        Ok((t0.elapsed().as_secs_f64() * 1000.0, sum))
    };

    let s_par = if run_p { Some(run_par_dense()?.1) } else { None };
    let s_hts = if run_h { Some(run_hts_dense().1) } else { None };
    if let (Some(p), Some(h)) = (s_par, s_hts) {
        assert_eq!(p, h, "dense chr20 parity mismatch!");
    }

    // The two runs are interleaved within one iteration, so this keeps the plain fixed-count loop
    // (no time budget): sampling them separately would change the measurement.
    let mut t_hts = bench::Samples::default();
    let mut t_par = bench::Samples::default();
    for _ in 0..iters {
        if run_h {
            let count = bench::Count::start();
            let ms = run_hts_dense().0;
            t_hts.push(ms, count.stop());
        }
        if run_p {
            let count = bench::Count::start();
            let ms = run_par_dense()?.0;
            t_par.push(ms, count.stop());
        }
    }
    t_hts.sort();
    t_par.sort();
    if let Some(s) = s_hts {
        bench::record(hts_label, &t_hts, format!("{s:?}"));
    }
    if let Some(s) = s_par {
        bench::record(par_label, &t_par, format!("{s:?}"));
    }
    let totals = s_par.or(s_hts).expect("one row ran");
    let m_hts = t_hts.get(t_hts.len() / 2).copied();
    let m_par = t_par.get(t_par.len() / 2).copied();

    println!("=========================================================================");
    println!(
        "WORKLOAD D (Dense {reg_str}, {} byte-balanced windows, cols={}, aligned={}, CRC32 ON)",
        byte_windows.len(),
        totals.columns,
        totals.aligned_bases
    );
    if let Some(m_hts) = m_hts {
        println!("  [Baseline] rust-htslib {threads}T pre-opened byte-win: {m_hts:>7.1} ms");
    }
    if let Some(m_par) = m_par {
        let vs = m_hts.map_or_else(String::new, |h| format!("  ({:.2}x vs pre-opened rust-htslib)", h / m_par));
        println!("  [noodles-bam-par] {threads}T pre-opened par_pileup_windows: {m_par:>7.1} ms{vs}");
    }
    Ok(())
}

fn main() -> io::Result<()> {
    bench::init();
    let Some(bam_path) = env::args().nth(1) else {
        eprintln!("usage: batched_pileup_bench <input.bam> [threads=12]");
        std::process::exit(2);
    };
    let threads: usize = env::args()
        .nth(2)
        .and_then(|s| s.parse().ok())
        .unwrap_or(12);
    let iters = 3usize;
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| io::Error::other(format!("rayon pool: {e}")))?;

    let t_par_open = Instant::now();
    let index = Arc::new(
        discover_associated_index(&bam_path)?
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "missing index"))?,
    );
    let _par_once = build_bam_par_reader(&bam_path, &index, threads, 512 * 1024, 1024 * 1024)?;
    let par_open_ms = t_par_open.elapsed().as_secs_f64() * 1000.0;

    let t_hts_open = Instant::now();
    pool.broadcast(|_| {
        HTS_LOCAL_READER.with(|cell| {
            *cell.borrow_mut() =
                Some(hts_bam::IndexedReader::from_path(&bam_path).expect("open hts"));
        });
    });
    let hts_open_12t_ms = t_hts_open.elapsed().as_secs_f64() * 1000.0;

    println!("BAM: {bam_path}");
    println!(
        "One-time open (excluded from steady-state timings): noodles-bam-par (1x .bai) = {par_open_ms:.1} ms | rust-htslib (12x parallel .bai) = {hts_open_12t_ms:.1} ms"
    );

    bench_workload(
        &bam_path,
        &index,
        "WORKLOAD A (Genome-wide WES clusters)",
        10_000,
        5,
        false,
        threads,
        iters,
        &pool,
    )?;
    bench_workload(
        &bam_path,
        &index,
        "WORKLOAD B (High-depth hotspot exons)",
        20_000,
        5,
        true,
        threads,
        iters,
        &pool,
    )?;
    bench_workload(
        &bam_path,
        &index,
        "WORKLOAD C (50k WES clusters)",
        50_000,
        10,
        false,
        threads,
        iters,
        &pool,
    )?;
    bench_dense_chr20(&bam_path, &index, threads, iters, &pool)?;
    Ok(())
}
