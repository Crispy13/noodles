//! depth_cap_bench: pileup at the DEFAULT `max_depth` cap (8000) on both sides, CRC on, 12T vs 12T.
//!
//! Rows (stable labels, one `[Label] ... : X.X ms` line each, first decimal on a line is the time):
//!   A/B/C workloads (sites as in batched_pileup_bench): par_pileup_sites, par_pileup_windows on 500 bp
//!   batches, rust-htslib per batch fetch+pileup (500/2000/10000) and one fetch per site;
//!   TILED: 1 kb touching tiles over the covered span of the first contig with reads;
//!   WHOLE: one region over that span (noodles pileup vs htslib in 12 equal fetched chunks).
//! Counts (columns / depth sums) are printed as a checksum and NOT asserted: the max_depth rules of the
//! two sides are allowed to differ.
//!
//! Usage: depth_cap_bench <bam> [iters=5] [--threads N (default 12)] [--sites <tsv>] [--all] [--uncapped]
//! [--same-filter] [--par-only]
//!   `--sites <tsv>` (columns `chrom pos(1-based) ref alt`) replaces A/B/C by one workload V (tag `V`) and skips
//!   TILED/WHOLE unless `--all`; `--uncapped` then re-runs V with no cap on both sides (tag `V-uncapped`).
//!   `--same-filter`: noodles excludes only UNMAPPED before `max_depth` admission and the tally skips
//!   SECONDARY/QC_FAIL/DUPLICATE, like the htslib side; par rows also compare against the matching
//!   htslib fetch (`vs-hts-persite`, `vs-hts-batch-500`).
//!
//! `iters` is the least number of samples per row; the time budget and the row output are
//! described in the package's `src/lib.rs`. Sections are the `WORKLOAD` headings (`V` ones without
//! the TSV path) and `TILED` / `WHOLE`, rows the row tags without the workload prefix
//! (`hts-batch-500`, `par-sites`, ...). Times are the runs' own `ms`, as before; the check is
//! `sites_with_depth depth` (`cols depth` for TILED / WHOLE).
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
use noodles_bam_par_benchmarks as bench;
use noodles_bam_par::{
    ParallelReader, PileupConfig, PlanConfig, Progress, RecordFilter, RecordRefExt,
    discover_associated_index,
};
use noodles_core::{Position, Region};
use noodles_sam::alignment::record::Flags;
use rust_htslib::bam::{self as hts_bam, Read as HtsRead};

thread_local! {
    static HTS_LOCAL_READER: RefCell<Option<hts_bam::IndexedReader>> = const { RefCell::new(None) };
}

const MIN_BASE_Q: u8 = 15;
/// The default cap, used on both sides.
const CAP: u32 = 8000;
/// `--same-filter`: the noodles reader excludes only UNMAPPED (as htslib's pileup does) and the
/// column tally skips SECONDARY / QC_FAIL / DUPLICATE (as the htslib tally does), so capped counts
/// are comparable read for read.
/// `--par-only`: skip the timed htslib rows (the one untimed htslib reference run stays), for profiling.
static PAR_ONLY: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);
static SAME_FILTER: std::sync::atomic::AtomicBool = std::sync::atomic::AtomicBool::new(false);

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

/// The median of sorted samples.
fn med(ts: &[f64]) -> f64 {
    ts[ts.len() / 2]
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

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct ColTotals {
    cols: u64,
    depth: u64,
}

impl ColTotals {
    fn add(&mut self, o: Self) {
        self.cols += o.cols;
        self.depth += o.depth;
    }
}

/// A noodles-bam-par reader together with its progress counters.
struct Par {
    reader: ParallelReader,
    progress: Arc<Progress>,
}

fn restarts(p: &Progress) -> String {
    format!("restarts={}", p.pileup_restarts())
}

fn build_par(
    bam_path: &str,
    index: &Arc<BamIndex>,
    threads: usize,
    merge_gap_bytes: u64,
    target_chunk_bytes: u64,
) -> io::Result<Par> {
    let filter = if SAME_FILTER.load(Ordering::Relaxed) {
        RecordFilter::all().exclude_flags(Flags::UNMAPPED)
    } else {
        RecordFilter::all()
            .exclude_flags(Flags::UNMAPPED | Flags::SECONDARY | Flags::QC_FAIL | Flags::DUPLICATE)
    };
    let plan_cfg = PlanConfig::default()
        .with_target_chunk_bytes(target_chunk_bytes)
        .with_merge_gap_bytes(merge_gap_bytes);
    let progress = Progress::new();
    let reader = ParallelReader::builder(bam_path)
        .index(index.clone())
        .threads(threads)
        .verify_crc(true)
        .filter(filter)
        .plan_config(plan_cfg)
        .progress(progress.clone())
        .build()?;
    Ok(Par { reader, progress })
}

fn ms_since(t0: Instant) -> f64 {
    t0.elapsed().as_secs_f64() * 1000.0
}

fn hts_pool_alloc(pool: &rayon::ThreadPool, bam_path: &str) {
    pool.broadcast(|_| {
        HTS_LOCAL_READER.with(|cell| {
            *cell.borrow_mut() =
                Some(hts_bam::IndexedReader::from_path(bam_path).expect("open hts"));
        });
    });
}

fn site_totals(c: &[SiteCount]) -> (u64, u64) {
    (
        c.iter().filter(|c| c.depth > 0).count() as u64,
        c.iter().map(|c| u64::from(c.depth)).sum(),
    )
}

// ---------------------------------------------------------------- rust-htslib, site workloads

fn run_htslib_batched_pileup(
    sites: &[SnvSite],
    batches: &[SiteBatch],
    pool: &rayon::ThreadPool,
    cap: u32,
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
                p.set_max_depth(cap);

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
    (ms_since(t0), out)
}

// ---------------------------------------------------------------- noodles-bam-par, site workloads

#[inline(always)]
fn tally_site_col(
    sites: &[SnvSite],
    cursor_opt: &mut Option<usize>,
    local: &mut Vec<(usize, SiteCount)>,
    col: &noodles_bam_par::PileupColumn<'_>,
) {
    let tid = col.reference_sequence_id();
    let pos = col.pos();
    let cursor = cursor_opt
        .get_or_insert_with(|| sites.partition_point(|s| (s.ref_id, s.pos) < (tid, pos)));
    while *cursor < sites.len() && (sites[*cursor].ref_id, sites[*cursor].pos) < (tid, pos) {
        *cursor += 1;
    }
    if *cursor >= sites.len() || (sites[*cursor].ref_id, sites[*cursor].pos) != (tid, pos) {
        return;
    }
    let site = &sites[*cursor];
    let mut cnt = SiteCount::default();
    let same_filter = SAME_FILTER.load(Ordering::Relaxed);
    for seg in col.segments() {
        if seg.is_refskip() {
            continue;
        }
        if same_filter
            && seg
                .record()
                .flags()
                .intersects(Flags::SECONDARY | Flags::QC_FAIL | Flags::DUPLICATE)
        {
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
}

fn site_cfg(cap: u32) -> PileupConfig {
    // default cap (8000) unless overridden; `i32::MAX` means unlimited on both sides; the
    // base-quality cut matches the htslib side's SiteCount tally
    PileupConfig::default().with_max_depth(cap as usize).with_min_base_quality(MIN_BASE_Q)
}

fn run_par_pileup_windows_sites(
    reader: &ParallelReader,
    sites: &[SnvSite],
    regions: &[Region],
    cap: u32,
) -> io::Result<(f64, usize, Vec<SiteCount>)> {
    let t0 = Instant::now();
    let per_win = reader.par_pileup_windows(
        Some(regions),
        site_cfg(cap),
        || (None::<usize>, Vec::<(usize, SiteCount)>::new()),
        |(cursor_opt, local), _task, col| {
            tally_site_col(sites, cursor_opt, local, &col);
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
    Ok((ms_since(t0), wins, out))
}

fn run_par_pileup_sites_bench(
    reader: &ParallelReader,
    sites: &[SnvSite],
    site_regions: &[Region],
    cap: u32,
) -> io::Result<(f64, usize, Vec<SiteCount>)> {
    let t0 = Instant::now();
    let per_task = reader.par_pileup_sites(
        site_regions,
        site_cfg(cap),
        || (None::<usize>, Vec::<(usize, SiteCount)>::new()),
        |(cursor_opt, local), col| {
            tally_site_col(sites, cursor_opt, local, &col);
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
    Ok((ms_since(t0), tasks, out))
}

#[allow(clippy::too_many_arguments)] // a bench entry point; the arguments are the workload's knobs
fn bench_workload(
    bam_path: &str,
    index: &Arc<BamIndex>,
    tag: &str,
    label: &str,
    target_sites: usize,
    cluster_size: usize,
    dense_hotspots_only: bool,
    iters: usize,
    pool: &rayon::ThreadPool,
) -> io::Result<()> {
    let (_header, _idx, sites) =
        generate_clustered_sites(bam_path, target_sites, cluster_size, dense_hotspots_only)?;
    bench_sites(bam_path, index, tag, label, &format!("cluster_size={cluster_size}, "), sites, iters, pool, CAP)
}

/// The shared body of every site workload: `cap` applies to both sides (`i32::MAX` = unlimited).
#[allow(clippy::too_many_arguments)]
fn bench_sites(
    bam_path: &str,
    index: &Arc<BamIndex>,
    tag: &str,
    label: &str,
    detail: &str,
    sites: Vec<SnvSite>,
    iters: usize,
    pool: &rayon::ThreadPool,
    cap: u32,
) -> io::Result<()> {
    // Pool threads on both sides (`--threads`).
    let nt = pool.current_num_threads();
    let cap_txt = if cap >= i32::MAX as u32 { "unlimited".to_string() } else { cap.to_string() };
    let site_regions: Vec<Region> = sites.iter().map(|s| s.region.clone()).collect();
    let par = build_par(bam_path, index, nt, 512 * 1024, 1024 * 1024)?;

    // The section is the heading without the TSV path.
    bench::section(label.split(" (sites from ").next().unwrap_or(label));
    let par_only = PAR_ONLY.load(Ordering::Relaxed);
    let batch_ns = [500usize, 2_000, 10_000];
    let batch_row = |n_bp: usize| format!("hts-batch-{n_bp}");
    if !bench::want_any(["hts-persite", "par-sites", "par-windows-500"].map(String::from).into_iter().chain(batch_ns.map(batch_row))) {
        return Ok(());
    }

    println!("=========================================================================");
    println!(
        "{label} ({} sites, {detail}{nt}T vs {nt}T, cap {cap_txt} both sides, CRC32 ON)",
        sites.len()
    );

    // reference counts: htslib 2 kb batches
    let batches_2k = build_batches(&sites, 2_000);
    let (_, ref_counts) = run_htslib_batched_pileup(&sites, &batches_2k, pool, cap);
    let (cov, dsum) = site_totals(&ref_counts);
    println!(
        "  Coverage check ({tag}): {cov}/{} sites have depth>0, total_depth={dsum}",
        sites.len()
    );
    bench::check("Coverage check", format!("{cov} {dsum}"));

    let eq = |c: &[SiteCount]| if c == ref_counts.as_slice() { "same-as-hts" } else { "DIFFERS-from-hts" };

    // rust-htslib per batch and per site
    let mut best_hts_ms = f64::MAX;
    let mut best_n = 0usize;
    let mut counts_500: Option<Vec<SiteCount>> = None;
    let counts_persite: Option<Vec<SiteCount>>;
    // The best baseline (chosen by timing) is only known when every batch row ran.
    let mut all_batches_ran = true;
    for &n_bp in &batch_ns {
        if par_only {
            counts_500 = Some(run_htslib_batched_pileup(&sites, &build_batches(&sites, 500), pool, cap).1);
            best_hts_ms = f64::NAN;
            break;
        }
        let row = batch_row(n_bp);
        if !bench::want(&row) {
            all_batches_ran = false;
            continue;
        }
        let batches = build_batches(&sites, n_bp);
        let (_, c) = run_htslib_batched_pileup(&sites, &batches, pool, cap);
        if n_bp == 500 {
            counts_500 = Some(c.clone());
        }
        let (cov, dsum) = site_totals(&c);
        let (times, _) = sample_ms(
            iters,
            || Ok::<_, io::Error>(run_htslib_batched_pileup(&sites, &batches, pool, cap)),
            |r| r.0,
        )?;
        bench::record(&row, &times, format!("{cov} {dsum}"));
        let m = med(&times);
        if m < best_hts_ms {
            best_hts_ms = m;
            best_n = n_bp;
        }
        println!(
            "  [{tag}-hts-batch-{n_bp}] rust-htslib {nt}T fetch+pileup ({:>5} batches of {n_bp} bp) : {m:>8.1} ms | sites_with_depth={cov} depth={dsum}",
            batches.len()
        );
    }
    if par_only {
        counts_persite = Some(Vec::new());
    } else if bench::want("hts-persite") {
        let per_site = build_batches(&sites, 0);
        let (_, c) = run_htslib_batched_pileup(&sites, &per_site, pool, cap);
        counts_persite = Some(c.clone());
        let (cov, dsum) = site_totals(&c);
        let (times, _) = sample_ms(
            iters.min(3),
            || Ok::<_, io::Error>(run_htslib_batched_pileup(&sites, &per_site, pool, cap)),
            |r| r.0,
        )?;
        bench::record("hts-persite", &times, format!("{cov} {dsum}"));
        let m = med(&times);
        println!(
            "  [{tag}-hts-persite] rust-htslib {nt}T one fetch per site ({:>5} fetches) : {m:>8.1} ms | sites_with_depth={cov} depth={dsum}",
            per_site.len()
        );
    } else {
        counts_persite = None;
    }
    let best_known = par_only || all_batches_ran;
    if best_known {
        println!("  [{tag}-hts-best] best batch size {best_n} bp : {best_hts_ms:>8.1} ms");
    }
    let vs_best = |m: f64| if best_known { format!("{:.2}x vs best hts | ", best_hts_ms / m) } else { String::new() };
    let same = |a: &[SiteCount], b: &Option<Vec<SiteCount>>, what: &str| {
        b.as_ref().map_or(String::new(), |b| format!(" {what}:{}", if a == b.as_slice() { "same" } else { "DIFFERS" }))
    };

    // noodles par_pileup_sites
    if bench::want("par-sites") {
        par.progress.reset();
        let (_, tasks, c) = run_par_pileup_sites_bench(&par.reader, &sites, &site_regions, cap)?;
        let rs = restarts(&par.progress);
        let (cov, dsum) = site_totals(&c);
        let (times, _) = sample_ms(
            iters,
            || run_par_pileup_sites_bench(&par.reader, &sites, &site_regions, cap),
            |r| r.0,
        )?;
        bench::record("par-sites", &times, format!("{cov} {dsum}"));
        let m = med(&times);
        println!(
            "  [{tag}-par-sites] noodles-bam-par {nt}T par_pileup_sites (raw 1-bp sites, {tasks:>5} tasks) : {m:>8.1} ms | {}sites_with_depth={cov} depth={dsum} {rs} {}{}",
            vs_best(m),
            eq(&c),
            same(&c, &counts_persite, "vs-hts-persite")
        );
    }
    // noodles par_pileup_windows on 500 bp batches
    if bench::want("par-windows-500") {
        let batches = build_batches(&sites, 500);
        let regions: Vec<Region> = batches.iter().map(|b| b.region.clone()).collect();
        par.progress.reset();
        let (_, wins, c) = run_par_pileup_windows_sites(&par.reader, &sites, &regions, cap)?;
        let rs = restarts(&par.progress);
        let (cov, dsum) = site_totals(&c);
        let (times, _) = sample_ms(
            iters,
            || run_par_pileup_windows_sites(&par.reader, &sites, &regions, cap),
            |r| r.0,
        )?;
        bench::record("par-windows-500", &times, format!("{cov} {dsum}"));
        let m = med(&times);
        println!(
            "  [{tag}-par-windows-500] noodles-bam-par {nt}T par_pileup_windows (500 bp batches, {wins:>5} wins) : {m:>8.1} ms | {}sites_with_depth={cov} depth={dsum} {rs} {}{}",
            vs_best(m),
            eq(&c),
            same(&c, &counts_500, "vs-hts-batch-500")
        );
    }
    Ok(())
}

// ---------------------------------------------------------------- tiled / whole region

/// (ref_id, name, first base, last base) (1-based inclusive) covered by reads on the first contig with reads.
fn covered_span(par: &Par) -> io::Result<(usize, String, usize, usize)> {
    #[derive(Clone, Copy)]
    struct Acc(Option<(usize, usize, usize)>);
    let parts = par.reader.par_fold_records(
        || Acc(None),
        |acc, rec| {
            let (Some(Ok(tid)), Some(Ok(start))) =
                (rec.reference_sequence_id(), rec.alignment_start())
            else {
                return Ok(());
            };
            let end = rec
                .alignment_end_fast()
                .and_then(Result::ok)
                .map_or(start.get(), |p| p.get());
            acc.0 = Some(match acc.0 {
                None => (tid, start.get(), end),
                Some((t, lo, hi)) if tid == t => (t, lo.min(start.get()), hi.max(end)),
                Some((t, lo, hi)) if tid < t => {
                    let _ = (lo, hi);
                    (tid, start.get(), end)
                }
                Some(x) => x,
            });
            Ok(())
        },
    )?;
    let mut best: Option<(usize, usize, usize)> = None;
    for Acc(p) in parts {
        let Some((t, lo, hi)) = p else { continue };
        best = Some(match best {
            None => (t, lo, hi),
            Some((bt, blo, bhi)) if bt == t => (t, blo.min(lo), bhi.max(hi)),
            Some(b) if b.0 < t => b,
            Some(_) => (t, lo, hi),
        });
    }
    let (tid, lo, hi) = best.ok_or_else(|| io::Error::other("no mapped records"))?;
    let name = par
        .reader
        .header()
        .reference_sequences()
        .get_index(tid)
        .map(|(n, _)| String::from_utf8_lossy(n.as_slice()).into_owned())
        .ok_or_else(|| io::Error::other("tid"))?;
    Ok((tid, name, lo, hi))
}

fn region_of(name: &str, s: usize, e: usize) -> Region {
    Region::new(
        name,
        Position::try_from(s).unwrap()..=Position::try_from(e).unwrap(),
    )
}

/// rust-htslib: every range in `ranges` (1-based inclusive) is fetched and piled up at cap 8000 by a
/// pool thread (work-stealing by an atomic counter); columns are restricted to the range.
fn run_hts_ranges(
    pool: &rayon::ThreadPool,
    hts_tid: u32,
    ranges: &[(usize, usize)],
) -> (f64, ColTotals) {
    let t0 = Instant::now();
    let next = AtomicUsize::new(0);
    let parts: Vec<ColTotals> = pool.broadcast(|_| {
        let mut tot = ColTotals::default();
        HTS_LOCAL_READER.with(|cell| {
            let mut opt = cell.borrow_mut();
            let reader = opt.as_mut().expect("pre-opened htslib reader");
            loop {
                let i = next.fetch_add(1, Ordering::Relaxed);
                let Some(&(s, e)) = ranges.get(i) else { break };
                reader
                    .fetch((hts_tid, (s - 1) as i64, e as i64))
                    .expect("hts fetch");
                let mut p = reader.pileup();
                p.set_max_depth(CAP);
                for col_res in p {
                    let col = col_res.expect("col");
                    let pos1 = col.pos() as usize + 1;
                    if pos1 < s {
                        continue;
                    }
                    if pos1 > e {
                        break;
                    }
                    let mut kept = 0u64;
                    for aln in col.alignments() {
                        if (aln.record().flags() & 0x704) == 0 {
                            kept += 1;
                        }
                    }
                    if kept > 0 {
                        tot.cols += 1;
                        tot.depth += kept;
                    }
                }
            }
        });
        tot
    });
    let mut sum = ColTotals::default();
    for p in parts {
        sum.add(p);
    }
    (ms_since(t0), sum)
}

fn print_row(label: &str, text: &str, ms: f64, vs: Option<f64>, t: ColTotals, extra: &str) {
    let vs = vs.map_or(String::new(), |b| format!(" | {:.2}x vs hts", b / ms));
    println!(
        "  [{label}] {text} : {ms:>8.1} ms{vs} | cols={} depth={}{extra}",
        t.cols, t.depth
    );
}

fn bench_tiled_and_whole(
    bam_path: &str,
    index: &Arc<BamIndex>,
    iters: usize,
    pool: &rayon::ThreadPool,
) -> io::Result<()> {
    // Pool threads on both sides (`--threads`).
    let nt = pool.current_num_threads();
    // The sections are fixed names (not the headings, which carry the span found below) so that
    // `BENCH_FILTER` can skip the span scan.
    const ROWS: [(&str, &[&str]); 2] = [
        ("TILED", &["TILED-hts", "TILED-par-pileup-regions", "TILED-par-windows"]),
        ("WHOLE", &["WHOLE-hts", "WHOLE-par-pileup"]),
    ];
    let wanted = ROWS.iter().any(|(section, rows)| {
        bench::section(*section);
        bench::want_any(*rows)
    });
    if !wanted {
        return Ok(());
    }
    let par = build_par(bam_path, index, nt, 512 * 1024, 1024 * 1024)?;
    let (tid, name, lo, hi) = covered_span(&par)?;
    let hts_tid = {
        let r = hts_bam::IndexedReader::from_path(bam_path).expect("open");
        r.header().tid(name.as_bytes()).expect("tid")
    };
    let cfg = PileupConfig::default(); // cap 8000
    let _ = tid;

    // ---- tiled
    const TILE: usize = 1_000;
    let mut ranges = Vec::new();
    let mut s = lo;
    while s <= hi {
        let e = (s + TILE - 1).min(hi);
        ranges.push((s, e));
        s = e + 1;
    }
    let tiles: Vec<Region> = ranges.iter().map(|&(s, e)| region_of(&name, s, e)).collect();
    println!("=========================================================================");
    println!(
        "TILED ({} touching 1 kb tiles over {name}:{lo}-{hi}, {nt}T vs {nt}T, cap {CAP} both sides, CRC32 ON)",
        tiles.len()
    );
    bench::section("TILED");
    let mut m_hts = None;
    let mut h = None;
    if bench::want("TILED-hts") {
        let (_, h0) = run_hts_ranges(pool, hts_tid, &ranges);
        let (times, _) = sample_ms(iters, || Ok::<_, io::Error>(run_hts_ranges(pool, hts_tid, &ranges)), |r| r.0)?;
        bench::record("TILED-hts", &times, format!("{} {}", h0.cols, h0.depth));
        let m = med(&times);
        print_row("TILED-hts", "rust-htslib fetch+pileup per tile (columns inside tile)", m, None, h0, "");
        (m_hts, h) = (Some(m), Some(h0));
    }
    let same = |t: ColTotals, h: Option<ColTotals>| match h {
        Some(h) if t == h => " same-as-hts",
        Some(_) => " DIFFERS-from-hts",
        None => "",
    };

    if bench::want("TILED-par-pileup-regions") {
        let run_pq = || -> io::Result<(f64, ColTotals)> {
            let t0 = Instant::now();
            let t = par.reader.pileup_regions(&tiles).config(cfg).reduce(
                ColTotals::default,
                |acc, col| {
                    acc.cols += 1;
                    acc.depth += col.depth() as u64;
                    Ok(())
                },
                |mut a, b| {
                    a.add(b);
                    a
                },
            )?;
            Ok((ms_since(t0), t))
        };
        par.progress.reset();
        let (_, t) = run_pq()?;
        let rs = restarts(&par.progress);
        let (times, _) = sample_ms(iters, run_pq, |r| r.0)?;
        bench::record("TILED-par-pileup-regions", &times, format!("{} {}", t.cols, t.depth));
        let m = med(&times);
        print_row("TILED-par-pileup-regions", "noodles-bam-par pileup_regions(&tiles).reduce", m, m_hts, t,
            &format!(" {rs}{}", same(t, h)));
    }

    if bench::want("TILED-par-windows") {
        let run_pw = || -> io::Result<(f64, ColTotals)> {
            let t0 = Instant::now();
            let parts = par.reader.par_pileup_windows(
                Some(&tiles),
                cfg,
                ColTotals::default,
                |acc, _task, col| {
                    acc.cols += 1;
                    acc.depth += col.depth() as u64;
                    Ok(())
                },
            )?;
            let mut sum = ColTotals::default();
            for p in parts {
                sum.add(p);
            }
            Ok((ms_since(t0), sum))
        };
        par.progress.reset();
        let (_, t) = run_pw()?;
        let rs = restarts(&par.progress);
        let (times, _) = sample_ms(iters, run_pw, |r| r.0)?;
        bench::record("TILED-par-windows", &times, format!("{} {}", t.cols, t.depth));
        let m = med(&times);
        print_row("TILED-par-windows", "noodles-bam-par par_pileup_windows(&tiles)", m, m_hts, t,
            &format!(" {rs}{}", same(t, h)));
    }

    // ---- whole region
    let chunk = (hi - lo + 1).div_ceil(nt);
    let mut chunks = Vec::new();
    let mut s = lo;
    while s <= hi {
        let e = (s + chunk - 1).min(hi);
        chunks.push((s, e));
        s = e + 1;
    }
    let whole = region_of(&name, lo, hi);
    println!("=========================================================================");
    println!(
        "WHOLE (one region {name}:{lo}-{hi}; htslib in {} equal fetched chunks, {nt}T vs {nt}T, cap {CAP} both sides, CRC32 ON)",
        chunks.len()
    );
    bench::section("WHOLE");
    let mut m_hts = None;
    let mut h = None;
    if bench::want("WHOLE-hts") {
        let (_, h0) = run_hts_ranges(pool, hts_tid, &chunks);
        let (times, _) = sample_ms(iters, || Ok::<_, io::Error>(run_hts_ranges(pool, hts_tid, &chunks)), |r| r.0)?;
        bench::record("WHOLE-hts", &times, format!("{} {}", h0.cols, h0.depth));
        let m = med(&times);
        print_row("WHOLE-hts", &format!("rust-htslib fetch+pileup in {nt} equal chunks"), m, None, h0, "");
        (m_hts, h) = (Some(m), Some(h0));
    }

    if bench::want("WHOLE-par-pileup") {
        let run_pp = || -> io::Result<(f64, ColTotals)> {
            let t0 = Instant::now();
            let t = par.reader.pileup(&whole).config(cfg).reduce(
                ColTotals::default,
                |acc, col| {
                    acc.cols += 1;
                    acc.depth += col.depth() as u64;
                    Ok(())
                },
                |mut a, b| {
                    a.add(b);
                    a
                },
            )?;
            Ok((ms_since(t0), t))
        };
        par.progress.reset();
        let (_, t) = run_pp()?;
        let rs = restarts(&par.progress);
        let (times, _) = sample_ms(iters, run_pp, |r| r.0)?;
        bench::record("WHOLE-par-pileup", &times, format!("{} {}", t.cols, t.depth));
        let m = med(&times);
        print_row("WHOLE-par-pileup", "noodles-bam-par pileup(&region).reduce", m, m_hts, t,
            &format!(" {rs}{}", same(t, h)));
    }
    Ok(())
}

/// Loads `chrom\tpos(1-based)\tref\talt` sites as 1-bp `SnvSite`s (ref ids from the BAM header, htslib
/// tids by contig name), sorted by (ref_id, pos).
fn load_sites_tsv(bam_path: &str, tsv: &str) -> io::Result<Vec<SnvSite>> {
    let mut reader = bam::io::Reader::new(File::open(bam_path)?);
    let header = reader.read_header()?;
    let hr = hts_bam::IndexedReader::from_path(bam_path)
        .map_err(|e| io::Error::other(format!("hts header: {e}")))?;
    let mut sites = Vec::new();
    for line in std::fs::read_to_string(tsv)?.lines() {
        if line.is_empty() || line.starts_with('#') {
            continue;
        }
        let f: Vec<&str> = line.split('\t').collect();
        let bad = || io::Error::new(io::ErrorKind::InvalidData, format!("bad sites line: {line}"));
        if f.len() < 4 {
            return Err(bad());
        }
        let ref_id = header
            .reference_sequences()
            .get_index_of(f[0].as_bytes())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("unknown contig {}", f[0])))?;
        let hts_tid = hr
            .header()
            .tid(f[0].as_bytes())
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, format!("htslib: unknown contig {}", f[0])))?;
        let pos: usize = f[1].parse().map_err(|_| bad())?;
        let p = Position::try_from(pos).map_err(|_| bad())?;
        sites.push(SnvSite {
            ref_id,
            hts_tid,
            chrom: f[0].to_string(),
            pos,
            ref_base: ascii_upper(f[2].as_bytes()[0]),
            alt_base: ascii_upper(f[3].as_bytes()[0]),
            region: Region::new(f[0], p..=p),
        });
    }
    sites.sort_by_key(|s| (s.ref_id, s.pos));
    if sites.is_empty() {
        return Err(io::Error::new(io::ErrorKind::InvalidData, "no sites in TSV"));
    }
    Ok(sites)
}

fn main() -> io::Result<()> {
    bench::init();
    // Positional `[bam] [iters]` as before; flags `--threads N`, `--sites <tsv>`, `--all`, `--uncapped` anywhere.
    let mut pos_args: Vec<String> = Vec::new();
    let (mut sites_tsv, mut all, mut uncapped) = (None::<String>, false, false);
    let mut threads = 12usize;
    let mut it = env::args().skip(1);
    while let Some(a) = it.next() {
        match a.as_str() {
            "--sites" => sites_tsv = Some(it.next().expect("--sites needs a path")),
            "--threads" => {
                threads = it
                    .next()
                    .and_then(|v| v.parse().ok())
                    .filter(|&n| n > 0)
                    .expect("--threads needs a positive count")
            }
            "--all" => all = true,
            "--uncapped" => uncapped = true,
            "--par-only" => PAR_ONLY.store(true, Ordering::Relaxed),
            "--same-filter" => SAME_FILTER.store(true, Ordering::Relaxed),
            _ => pos_args.push(a),
        }
    }
    let bam_path = pos_args
        .first()
        .cloned()
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "usage: depth_cap_bench <bam> [iters=5] [--sites <tsv>] ..."))?;
    let iters: usize = pos_args.get(1).and_then(|s| s.parse().ok()).unwrap_or(5).max(1);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .map_err(|e| io::Error::other(format!("rayon pool: {e}")))?;
    let index = Arc::new(
        discover_associated_index(&bam_path)?
            .ok_or_else(|| io::Error::new(io::ErrorKind::NotFound, "missing index"))?,
    );
    hts_pool_alloc(&pool, &bam_path);

    println!("BAM: {bam_path} (iters={iters}, default cap {CAP} on both sides)");
    if let Some(tsv) = &sites_tsv {
        let label = format!("WORKLOAD V (sites from {tsv})");
        let detail = "";
        bench_sites(&bam_path, &index, "V", &label, detail, load_sites_tsv(&bam_path, tsv)?, iters, &pool, CAP)?;
        if uncapped {
            let label = format!("WORKLOAD V-uncapped (sites from {tsv})");
            bench_sites(&bam_path, &index, "V-uncapped", &label, detail, load_sites_tsv(&bam_path, tsv)?, iters, &pool, i32::MAX as u32)?;
        }
        if all {
            bench_tiled_and_whole(&bam_path, &index, iters, &pool)?;
        }
        return Ok(());
    }
    bench_workload(&bam_path, &index, "A", "WORKLOAD A (Genome-wide WES clusters)", 10_000, 5, false, iters, &pool)?;
    bench_workload(&bam_path, &index, "B", "WORKLOAD B (High-depth hotspot exons)", 20_000, 5, true, iters, &pool)?;
    bench_workload(&bam_path, &index, "C", "WORKLOAD C (50k WES clusters)", 50_000, 10, false, iters, &pool)?;
    bench_tiled_and_whole(&bam_path, &index, iters, &pool)?;
    Ok(())
}
