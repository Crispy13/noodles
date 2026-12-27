//! Panel cohort (28 BAMs, SNV sites on several contigs): batched rust-htslib against `noodles-bam-par`
//! (`par_pileup_sites` per BAM sequentially, on a shared pool, and the fold + `decode_into` form),
//! with full read materialization and exact multiset parity verified.
//!
//! Usage: multi_bam_panel_bench --dir <cohort dir> [--threads <csv>] [--iters <n>] [--skip-seq] [--only-fold]
//!
//! `--iters` is the number of rounds (default 2); each round runs every variant once, interleaved,
//! and the printed time is the best round. There is no time budget (the variants are interleaved,
//! so they can't be sampled separately); every round is recorded. Sections are `<t>T`, rows the
//! printed variant names; the check is `sites depth_sum read_sum_hash read_xor_hash` of the
//! (parity-verified) result.

use std::{
    cell::RefCell,
    collections::HashMap,
    fs::{self, File},
    io,
    num::NonZero,
    path::{Path, PathBuf},
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
    time::Instant,
};

use noodles_bam::{bai, io::Writer};
use noodles_bam_par::{
    ParallelReader, PileupConfig, PlanConfig, PlanStats, Progress, RecordFilter,
};
use noodles_core::{Position, Region};
use noodles_sam::{
    self as sam,
    alignment::{
        RecordBuf,
        io::Write as _,
        record::{
            Flags, MappingQuality,
            cigar::{Op, op::Kind},
        },
        record_buf::{QualityScores, Sequence},
    },
    header::record::value::{
        Map,
        map::{
            ReferenceSequence,
            header::{Header as SamHeaderRecord, sort_order::COORDINATE, tag::SORT_ORDER},
        },
    },
};
use noodles_bam_par_benchmarks as bench;
use rayon::prelude::*;
use rust_htslib::bam::{self as hts_bam, Read as HtsRead};

thread_local! {
    static HTS_MULTI_READERS: RefCell<Vec<hts_bam::IndexedReader>> = const { RefCell::new(Vec::new()) };
}

struct XorShift64(u64);
impl XorShift64 {
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn gen_range(&mut self, n: usize) -> usize {
        (self.next_u64() % (n as u64)) as usize
    }
}

#[derive(Clone, Debug, Eq, PartialEq, Ord, PartialOrd, Hash)]
struct MaterializedRead {
    name: Vec<u8>,
    is_read2: bool,
    qpos: u32,
    seq: Vec<u8>,
    base: u8,
    base_qual: u8,
    mapq: u8,
    tlen: i32,
    tid: i32,
    pos: u32,
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct SiteSummary {
    tid: usize,
    pos: usize,
    depth: u32,
    sum_bq: u64,
    sum_mapq: u64,
    read_xor_hash: u64,
    read_sum_hash: u64,
    sample_reads: Option<Vec<MaterializedRead>>,
}

#[inline]
fn hash_bytes_64(mut h: u64, bytes: &[u8]) -> u64 {
    for &b in bytes {
        h ^= u64::from(b);
        h = h.wrapping_mul(0x1000_0000_01B3);
    }
    h
}

#[inline]
#[allow(clippy::too_many_arguments)]
fn hash_read_parts(
    name: &[u8],
    seq: &[u8],
    is_read2: bool,
    qpos: u32,
    base: u8,
    base_qual: u8,
    mapq: u8,
    tlen: i32,
    tid: i32,
    pos: u32,
) -> u64 {
    let mut h = 0xCBF2_9CE4_8422_2325u64;
    h = hash_bytes_64(h, name);
    h = hash_bytes_64(h, seq);
    h ^= (u64::from(is_read2) << 56)
        ^ (u64::from(qpos) << 32)
        ^ (u64::from(base) << 24)
        ^ (u64::from(base_qual) << 16)
        ^ (u64::from(mapq) << 8)
        ^ u64::from(tlen as u32)
        ^ (u64::from(tid as u32).rotate_left(19))
        ^ u64::from(pos);
    h = h.wrapping_mul(0x9E37_79B9_7F4A_7C15);
    h ^ (h >> 30)
}

#[inline]
fn hash_read(r: &MaterializedRead) -> u64 {
    hash_read_parts(
        &r.name, &r.seq, r.is_read2, r.qpos, r.base, r.base_qual, r.mapq, r.tlen, r.tid, r.pos,
    )
}

fn summarize_reads(
    tid: usize,
    pos: usize,
    reads: Vec<MaterializedRead>,
    sum_bq: u64,
    sum_mapq: u64,
    keep_reads: bool,
) -> Option<SiteSummary> {
    if reads.is_empty() {
        return None;
    }
    let mut read_xor_hash = 0u64;
    let mut read_sum_hash = 0u64;
    for r in &reads {
        let rh = hash_read(r);
        read_xor_hash ^= rh;
        read_sum_hash = read_sum_hash.wrapping_add(rh);
    }
    Some(SiteSummary {
        tid,
        pos,
        depth: reads.len() as u32,
        sum_bq,
        sum_mapq,
        read_xor_hash,
        read_sum_hash,
        sample_reads: keep_reads.then_some(reads),
    })
}

fn verify_exact_multiset_parity(label: &str, a: &[Vec<SiteSummary>], b: &[Vec<SiteSummary>]) {
    assert_eq!(a.len(), b.len(), "{label}: BAM count mismatch");
    for (bi, (sa, sb)) in a.iter().zip(b.iter()).enumerate() {
        let map_a: HashMap<(usize, usize), &SiteSummary> = sa
            .iter()
            .filter(|s| s.depth > 0)
            .map(|s| ((s.tid, s.pos), s))
            .collect();
        let map_b: HashMap<(usize, usize), &SiteSummary> = sb
            .iter()
            .filter(|s| s.depth > 0)
            .map(|s| ((s.tid, s.pos), s))
            .collect();
        assert_eq!(map_a.len(), map_b.len(), "{label} bam={bi}: site count mismatch");
        for (key, site_a) in &map_a {
            let site_b = map_b
                .get(key)
                .unwrap_or_else(|| panic!("{label} bam={bi} missing site {key:?}"));
            assert_eq!(site_a.depth, site_b.depth, "{label} bam={bi} site={key:?} depth");
            assert_eq!(site_a.sum_bq, site_b.sum_bq, "{label} bam={bi} site={key:?} sum_bq");
            assert_eq!(site_a.sum_mapq, site_b.sum_mapq, "{label} bam={bi} site={key:?} sum_mapq");
            assert_eq!(
                site_a.read_xor_hash, site_b.read_xor_hash,
                "{label} bam={bi} site={key:?} read_xor_hash"
            );
            assert_eq!(
                site_a.read_sum_hash, site_b.read_sum_hash,
                "{label} bam={bi} site={key:?} read_sum_hash"
            );
            if let (Some(ra0), Some(rb0)) = (&site_a.sample_reads, &site_b.sample_reads) {
                let mut ra = ra0.clone();
                let mut rb = rb0.clone();
                ra.sort();
                rb.sort();
                assert_eq!(ra, rb, "{label} bam={bi} site={key:?} full read mismatch");
            }
        }
    }
}

/// Per contig: (BAM index, contig name, position) of every site.
type GroupedSites = Vec<Vec<(usize, String, usize)>>;

fn generate_panel_cohort(dir: &Path) -> io::Result<(Vec<PathBuf>, GroupedSites, Vec<Region>)> {
    let n_bams = 28usize;
    let n_contigs = 23usize;
    let contig_len = 2_000_000usize;

    let mut hdr_builder = sam::Header::builder().set_header(
        Map::<SamHeaderRecord>::builder()
            .insert(SORT_ORDER, COORDINATE)
            .build()
            .unwrap(),
    );
    let mut contig_names = Vec::with_capacity(n_contigs);
    for c in 0..n_contigs {
        let name = format!("chr{}", c + 1);
        hdr_builder = hdr_builder.add_reference_sequence(
            name.clone(),
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        );
        contig_names.push(name);
    }
    let header = hdr_builder.build();

    let mut sites_coords: Vec<(usize, String, usize)> = Vec::with_capacity(6135);
    let mut rng = XorShift64(0xDEAD_BEEF_1234_5678);
    'outer: for (tid, cname) in contig_names.iter().enumerate() {
        for amp in 0..24usize {
            let amp_start = 20_000 + amp * 75_000;
            let mut p = amp_start;
            for _ in 0..12usize {
                sites_coords.push((tid, cname.clone(), p));
                if sites_coords.len() >= 6135 {
                    break 'outer;
                }
                p += 35 + rng.gen_range(50);
            }
        }
    }
    let site_regions: Vec<Region> = sites_coords
        .iter()
        .map(|(_, cname, pos)| format!("{cname}:{pos}-{pos}").parse().unwrap())
        .collect();

    let mut grouped_by_contig: Vec<Vec<(usize, String, usize)>> = vec![Vec::new(); n_contigs];
    for &(tid, ref cname, pos) in &sites_coords {
        grouped_by_contig[tid].push((tid, cname.clone(), pos));
    }

    fs::create_dir_all(dir)?;
    let mut paths = Vec::with_capacity(n_bams);
    for bi in 0..n_bams {
        paths.push(dir.join(format!("panel_{bi:02}.bam")));
    }

    let all_exist = paths
        .iter()
        .all(|p| p.exists() && p.with_added_extension("bai").exists());
    if all_exist {
        return Ok((paths, grouped_by_contig, site_regions));
    }

    let t_gen = Instant::now();
    let bases = *b"ACGT";
    (0..n_bams).into_par_iter().try_for_each(|bi| -> io::Result<()> {
        let bam_path = &paths[bi];
        let bai_path = bam_path.with_added_extension("bai");
        if bam_path.exists() && bai_path.exists() {
            return Ok(());
        }
        let target_depth = 120 + (bi * 360) / (n_bams - 1);
        let mut lrng = XorShift64(0x1000_0001 + (bi as u64) * 0x9E37_79B9);
        let seq_len = 120usize;

        let mut writer = Writer::new(File::create(bam_path)?);
        writer.write_header(&header)?;

        for (tid, amp_sites) in grouped_by_contig.iter().enumerate() {
            let mut idx = 0usize;
            while idx < amp_sites.len() {
                let first_pos = amp_sites[idx].2;
                let mut last_pos = first_pos;
                let mut end = idx + 1;
                while end < amp_sites.len() && amp_sites[end].2 - amp_sites[end - 1].2 < 5_000 {
                    last_pos = amp_sites[end].2;
                    end += 1;
                }
                let span_end = last_pos + 20;
                let n_reads = ((span_end - first_pos + 80) * target_depth) / seq_len;
                for r in 0..n_reads {
                    let start = (first_pos.saturating_sub(60))
                        + (r * (span_end - first_pos + 60)) / n_reads.max(1);
                    let mut flags = Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED;
                    if (r & 1) == 1 {
                        flags |= Flags::LAST_SEGMENT;
                    } else {
                        flags |= Flags::FIRST_SEGMENT;
                    }
                    if r % 23 == 0 {
                        flags |= Flags::SECONDARY;
                    } else if r % 31 == 0 {
                        flags.remove(Flags::PROPERLY_SEGMENTED);
                    }
                    let seq: Vec<u8> = (0..seq_len).map(|j| bases[(j + bi + r) & 3]).collect();
                    let qual: Vec<u8> = (0..seq_len)
                        .map(|j| if (r + j) % 19 == 0 { 8 } else { 25 + ((r + j) % 15) as u8 })
                        .collect();
                    let mapq = MappingQuality::new((40 + (r % 21)) as u8).unwrap();
                    let tlen = 180 + (lrng.gen_range(80) as i32);
                    let rec = RecordBuf::builder()
                        .set_name(format!("r_{bi}_{tid}_{first_pos}_{r}"))
                        .set_flags(flags)
                        .set_reference_sequence_id(tid)
                        .set_alignment_start(Position::try_from(start.max(1)).unwrap())
                        .set_mapping_quality(mapq)
                        .set_template_length(if (r & 1) == 0 { tlen } else { -tlen })
                        .set_cigar([Op::new(Kind::Match, seq_len)].into_iter().collect())
                        .set_sequence(Sequence::from(seq))
                        .set_quality_scores(QualityScores::from(qual))
                        .build();
                    writer.write_alignment_record(&header, &rec)?;
                }
                idx = end;
            }
        }
        writer.finish(&header)?;
        drop(writer);
        hts_bam::index::build(bam_path, Some(&bai_path), hts_bam::index::Type::Bai, 1)
            .map_err(|e| io::Error::other(format!("bai build: {e}")))?;
        let _ = bai::fs::read(&bai_path)?;
        Ok(())
    })?;
    println!("Generated 28 panel BAMs in {:.2}s.", t_gen.elapsed().as_secs_f64());
    Ok((paths, grouped_by_contig, site_regions))
}

#[derive(Clone, Debug)]
struct BatchTask {
    bam_idx: usize,
    tid: usize,
    first_pos: usize,
    last_pos: usize,
    site_positions: Vec<usize>,
}

fn build_hts_batches(grouped: &[Vec<(usize, String, usize)>], n_bams: usize) -> Vec<BatchTask> {
    let mut batches = Vec::new();
    for (tid, sites) in grouped.iter().enumerate() {
        let mut i = 0usize;
        while i < sites.len() {
            let first = sites[i].2;
            let mut j = i + 1;
            while j < sites.len() && sites[j].2 - first <= 500_000 {
                j += 1;
            }
            let last = sites[j - 1].2;
            let pos_list: Vec<usize> = sites[i..j].iter().map(|s| s.2).collect();
            for bi in 0..n_bams {
                batches.push(BatchTask {
                    bam_idx: bi,
                    tid,
                    first_pos: first,
                    last_pos: last,
                    site_positions: pos_list.clone(),
                });
            }
            i = j;
        }
    }
    batches
}

fn run_hts_batched(
    pool: &rayon::ThreadPool,
    batches: &[BatchTask],
    n_bams: usize,
    keep_sample_bam0: bool,
) -> (f64, Vec<Vec<SiteSummary>>) {
    let next_idx = AtomicUsize::new(0);
    let n_workers = pool.current_num_threads();
    let t0 = Instant::now();
    let per_worker: Vec<Vec<(usize, SiteSummary)>> = pool.install(|| {
        (0..n_workers)
            .into_par_iter()
            .map(|_| {
                let mut local = Vec::new();
                HTS_MULTI_READERS.with(|cell| {
                    let mut readers = cell.borrow_mut();
                    loop {
                        let idx = next_idx.fetch_add(1, Ordering::Relaxed);
                        if idx >= batches.len() {
                            break;
                        }
                        let task = &batches[idx];
                        let r = &mut readers[task.bam_idx];
                        r.fetch((task.tid as u32, (task.first_pos - 1) as u64, task.last_pos as u64))
                            .expect("hts fetch");
                        let mut p = r.pileup();
                        p.set_max_depth(100_000);
                        let mut s_cursor = 0usize;
                        for col_res in p {
                            let col = col_res.expect("col");
                            let pos1 = (col.pos() + 1) as usize;
                            while s_cursor < task.site_positions.len()
                                && task.site_positions[s_cursor] < pos1
                            {
                                s_cursor += 1;
                            }
                            if s_cursor >= task.site_positions.len() {
                                break;
                            }
                            if task.site_positions[s_cursor] != pos1 {
                                continue;
                            }
                            let mut reads = Vec::new();
                            let mut sum_bq = 0u64;
                            let mut sum_mapq = 0u64;
                            for aln in col.alignments() {
                                let rec = aln.record();
                                let flags = rec.flags();
                                if (flags & 0x904) != 0 || (flags & 0x2) == 0 {
                                    continue;
                                }
                                let Some(qp) = aln.qpos() else {
                                    continue;
                                };
                                let bq = rec.qual()[qp];
                                if bq < 13 {
                                    continue;
                                }
                                let seq = rec.seq().as_bytes();
                                let base = seq[qp];
                                let mapq = rec.mapq();
                                sum_bq += u64::from(bq);
                                sum_mapq += u64::from(mapq);
                                reads.push(MaterializedRead {
                                    name: rec.qname().to_vec(),
                                    is_read2: (flags & 0x80) != 0,
                                    qpos: qp as u32,
                                    seq,
                                    base,
                                    base_qual: bq,
                                    mapq,
                                    tlen: rec.insert_size() as i32,
                                    tid: task.tid as i32,
                                    pos: pos1 as u32,
                                });
                            }
                            if let Some(summary) = summarize_reads(
                                task.tid,
                                pos1,
                                reads,
                                sum_bq,
                                sum_mapq,
                                keep_sample_bam0 && task.bam_idx == 0,
                            ) {
                                local.push((task.bam_idx, summary));
                            }
                        }
                    }
                });
                local
            })
            .collect()
    });

    let mut out = vec![Vec::new(); n_bams];
    for part in per_worker {
        for (bi, site) in part {
            out[bi].push(site);
        }
    }
    (t0.elapsed().as_secs_f64() * 1000.0, out)
}

#[inline]
fn materialize_bam_par_col(
    col: &noodles_bam_par::PileupColumn<'_>,
    pushdown_filtered: bool,
    keep_reads: bool,
) -> io::Result<Option<SiteSummary>> {
    let mut reads = Vec::with_capacity(col.depth());
    let mut sum_bq = 0u64;
    let mut sum_mapq = 0u64;
    for seg in col.segments() {
        let Some(qp) = seg.query_pos() else {
            continue;
        };
        let Some(bq) = seg.qual() else {
            continue;
        };
        if bq < 13 {
            continue;
        }
        let rec = seg.record();
        if !pushdown_filtered {
            let flags = rec.flags();
            if flags.is_unmapped()
                || flags.is_secondary()
                || flags.is_supplementary()
                || !flags.is_properly_segmented()
            {
                continue;
            }
        }
        let Some(base) = seg.base() else {
            continue;
        };
        let mapq = rec.mapping_quality().map(u8::from).unwrap_or(255);
        let tlen = rec.template_length();
        let name = rec
            .name()
            .map(|n| {
                let s: &[u8] = n.as_ref();
                s.to_vec()
            })
            .unwrap_or_default();
        let is_read2 = rec.flags().is_last_segment();
        // The cast is the measured conversion (the iterator item type may change).
        #[allow(clippy::unnecessary_cast)]
        let seq: Vec<u8> = rec.sequence().iter().map(|b| b as u8).collect();
        sum_bq += u64::from(bq);
        sum_mapq += u64::from(mapq);
        reads.push(MaterializedRead {
            name,
            is_read2,
            qpos: qp as u32,
            seq,
            base,
            base_qual: bq,
            mapq,
            tlen,
            tid: col.reference_sequence_id() as i32,
            pos: col.pos() as u32,
        });
    }
    Ok(summarize_reads(
        col.reference_sequence_id(),
        col.pos(),
        reads,
        sum_bq,
        sum_mapq,
        keep_reads,
    ))
}

#[inline]
fn materialize_bam_par_col_fast(
    col: &noodles_bam_par::PileupColumn<'_>,
    seq_buf: &mut Vec<u8>,
    keep_reads: bool,
) -> io::Result<Option<SiteSummary>> {
    let mut depth = 0u32;
    let mut sum_bq = 0u64;
    let mut sum_mapq = 0u64;
    let mut read_xor_hash = 0u64;
    let mut read_sum_hash = 0u64;
    let mut reads = if keep_reads {
        Vec::with_capacity(col.depth())
    } else {
        Vec::new()
    };
    let tid_i32 = col.reference_sequence_id() as i32;
    let pos_u32 = col.pos() as u32;

    for seg in col.segments() {
        let Some(qp) = seg.query_pos() else {
            continue;
        };
        let Some(bq) = seg.qual() else {
            continue;
        };
        if bq < 13 {
            continue;
        }
        let Some(base) = seg.base() else {
            continue;
        };
        let is_read2 = seg.flags().is_last_segment();
        let mapq = seg.mapping_quality().map(u8::from).unwrap_or(255);
        let tlen = seg.template_length();
        let name = seg.raw_name_bytes();
        seg.decode_sequence_into(seq_buf);

        sum_bq += u64::from(bq);
        sum_mapq += u64::from(mapq);
        depth += 1;
        let rh = hash_read_parts(
            name,
            seq_buf,
            is_read2,
            qp as u32,
            base,
            bq,
            mapq,
            tlen,
            tid_i32,
            pos_u32,
        );
        read_xor_hash ^= rh;
        read_sum_hash = read_sum_hash.wrapping_add(rh);

        if keep_reads {
            reads.push(MaterializedRead {
                name: name.to_vec(),
                is_read2,
                qpos: qp as u32,
                seq: seq_buf.clone(),
                base,
                base_qual: bq,
                mapq,
                tlen,
                tid: tid_i32,
                pos: pos_u32,
            });
        }
    }
    if depth == 0 {
        return Ok(None);
    }
    Ok(Some(SiteSummary {
        tid: col.reference_sequence_id(),
        pos: col.pos(),
        depth,
        sum_bq,
        sum_mapq,
        read_xor_hash,
        read_sum_hash,
        sample_reads: keep_reads.then_some(reads),
    }))
}

/// Order-independent summary of a result: site count, depth sum, read hash sum and xor.
fn result_check(r: &[Vec<SiteSummary>]) -> String {
    let (mut n, mut depth, mut sum, mut xor) = (0u64, 0u64, 0u64, 0u64);
    for s in r.iter().flatten().filter(|s| s.depth > 0) {
        n += 1;
        depth += u64::from(s.depth);
        sum = sum.wrapping_add(s.read_sum_hash);
        xor ^= s.read_xor_hash;
    }
    format!("{n} {depth} {sum} {xor}")
}

/// `diagnostics`: print the plan and progress diagnostics (for the first thread count only).
#[allow(clippy::too_many_arguments)]
fn bench_threads(
    threads: usize,
    diagnostics: bool,
    iters: usize,
    skip_seq: bool,
    only_fold: bool,
    paths: &[PathBuf],
    grouped: &[Vec<(usize, String, usize)>],
    sites: &[Region],
) -> io::Result<()> {
    bench::section(format!("{threads}T"));
    let seq_label = format!("seq .threads({threads})");
    let (run_hts, run_seq, run_shared, run_fold) = (
        bench::want("batched htslib"),
        !skip_seq && !only_fold && bench::want(&seq_label),
        !only_fold && bench::want("shared pool"),
        bench::want("fold+decode_into"),
    );
    if !(run_hts || run_seq || run_shared || run_fold) {
        return Ok(());
    }
    let n_bams = paths.len();
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .map_err(|e| io::Error::other(format!("pool: {e}")))?,
    );
    let batches = build_hts_batches(grouped, n_bams);

    pool.broadcast(|_| {
        HTS_MULTI_READERS.with(|cell| {
            let mut v = Vec::with_capacity(n_bams);
            for p in paths {
                v.push(hts_bam::IndexedReader::from_path(p).expect("open hts"));
            }
            *cell.borrow_mut() = v;
        });
    });

    let unmapped_only = RecordFilter::all().exclude_flags(Flags::UNMAPPED);
    let seq_readers: Vec<ParallelReader> = if skip_seq {
        Vec::new()
    } else {
        pool.install(|| {
            paths
                .par_iter()
                .map(|p| {
                    ParallelReader::builder(p)
                        .threads(threads)
                        .filter(unmapped_only)
                        .plan_config(PlanConfig::default())
                        .build()
                })
                .collect::<io::Result<Vec<_>>>()
        })?
    };

    let pushdown = RecordFilter::all()
        .exclude_flags(Flags::UNMAPPED | Flags::SECONDARY | Flags::SUPPLEMENTARY)
        .proper_pair();
    let progress = Progress::new();
    let mut shared_readers: Vec<(usize, u64, ParallelReader)> = pool.install(|| {
        paths
            .par_iter()
            .enumerate()
            .map(|(orig_bi, p)| {
                let len = fs::metadata(p)?.len();
                let r = ParallelReader::builder(p)
                    .filter(pushdown)
                    .thread_pool(Arc::clone(&pool))
                    .progress(progress.clone())
                    .plan_config(PlanConfig::default())
                    .build()?;
                Ok((orig_bi, len, r))
            })
            .collect::<io::Result<Vec<_>>>()
    })?;
    shared_readers.sort_by_key(|r| std::cmp::Reverse(r.1));

    let pcfg = PileupConfig::default().with_max_depth(100_000);

    let run_seq_private = |keep_bam0: bool| -> io::Result<Vec<Vec<SiteSummary>>> {
        let mut out = Vec::with_capacity(n_bams);
        for (bi, r) in seq_readers.iter().enumerate() {
            let keep = keep_bam0 && bi == 0;
            let parts = r.par_pileup_sites(sites, pcfg, Vec::new, |local, col| {
                if let Some(m) = materialize_bam_par_col(&col, false, keep)? {
                    local.push(m);
                }
                Ok(())
            })?;
            out.push(parts.into_iter().flatten().collect());
        }
        Ok(out)
    };

    let run_shared_pool = |keep_bam0: bool| -> io::Result<Vec<Vec<SiteSummary>>> {
        let unordered: Vec<(usize, Vec<SiteSummary>)> = pool.install(|| {
            shared_readers
                .par_iter()
                .map(|(orig_bi, _, r)| {
                    let keep = keep_bam0 && *orig_bi == 0;
                    let parts = r.par_pileup_sites(sites, pcfg, Vec::new, |local, col| {
                        if let Some(m) = materialize_bam_par_col(&col, true, keep)? {
                            local.push(m);
                        }
                        Ok(())
                    })?;
                    Ok((*orig_bi, parts.into_iter().flatten().collect()))
                })
                .collect::<io::Result<Vec<_>>>()
        })?;
        let mut out = vec![Vec::new(); n_bams];
        for (orig_bi, v) in unordered {
            out[orig_bi] = v;
        }
        Ok(out)
    };

    let run_shared_fold_fast = |keep_bam0: bool| -> io::Result<Vec<Vec<SiteSummary>>> {
        let unordered: Vec<(usize, Vec<SiteSummary>)> = pool.install(|| {
            shared_readers
                .par_iter()
                .map(|(orig_bi, _, r)| {
                    let keep = keep_bam0 && *orig_bi == 0;
                    let workers = r.par_pileup_sites_fold(
                        sites,
                        pcfg,
                        || (Vec::new(), Vec::with_capacity(256)),
                        |(local, seq_buf), col| {
                            if let Some(m) = materialize_bam_par_col_fast(&col, seq_buf, keep)? {
                                local.push(m);
                            }
                            Ok(())
                        },
                    )?;
                    let total: usize = workers.iter().map(|(v, _)| v.len()).sum();
                    let mut merged = Vec::with_capacity(total);
                    for (mut v, _) in workers {
                        merged.append(&mut v);
                    }
                    Ok((*orig_bi, merged))
                })
                .collect::<io::Result<Vec<_>>>()
        })?;
        let mut out = vec![Vec::new(); n_bams];
        for (orig_bi, v) in unordered {
            out[orig_bi] = v;
        }
        Ok(out)
    };

    // Warmup + exact parity verification (full Vec<MaterializedRead> on bam 0 + per-site hashes on all 28 BAMs).
    let (_, hts_ref) = run_hts_batched(&pool, &batches, n_bams, true);
    if !skip_seq && !only_fold {
        let seq_ref = run_seq_private(true)?;
        verify_exact_multiset_parity("seq_private", &hts_ref, &seq_ref);
    }
    if !only_fold {
        progress.reset();
        let shared_ref = run_shared_pool(true)?;
        verify_exact_multiset_parity("shared_pool", &hts_ref, &shared_ref);
    }
    progress.reset();
    {
        let fold_ref = run_shared_fold_fast(true)?;
        verify_exact_multiset_parity("shared_fold_fast", &hts_ref, &fold_ref);
    }
    let snap = progress.snapshot();
    // Every variant is verified equal to this, so it is each row's check.
    let check = result_check(&hts_ref);
    drop(hts_ref);

    if diagnostics || skip_seq {
        let total_disk_bytes: u64 = paths
            .iter()
            .map(|p| fs::metadata(p).map(|m| m.len()).unwrap_or(0))
            .sum();
        let sample_plan = shared_readers[0].2.plan_sites(sites)?;
        let stats = PlanStats::from_region_tasks(&sample_plan);
        println!("--- Diagnostics (largest BAM PlanStats & 28-BAM ProgressSnapshot) ---");
        println!(
            "  PlanStats(largest): tasks={} targets={} chunks={} est_comp={:.2} MiB median_task={:.1} KiB max_targets_per_task={}",
            stats.task_count,
            stats.target_count,
            stats.bgzf_chunk_count,
            stats.total_estimated_comp_bytes as f64 / (1024.0 * 1024.0),
            stats.median_task_comp_bytes as f64 / 1024.0,
            stats.max_targets_per_task
        );
        println!(
            "  ProgressSnapshot(28 BAMs): disk={:.2} MiB comp_inflated={:.2} MiB uncomp_inflated={:.2} MiB blocks={} cache_hits={} passed={} filtered={}",
            total_disk_bytes as f64 / (1024.0 * 1024.0),
            snap.comp_bytes_done as f64 / (1024.0 * 1024.0),
            snap.uncomp_bytes_inflated as f64 / (1024.0 * 1024.0),
            snap.blocks_inflated,
            snap.cache_hits,
            snap.records_passed,
            snap.records_filtered,
        );
    }

    // The variants are interleaved within one round, so this keeps the fixed-count loop (no time
    // budget) and records every round.
    let [mut t_hts, mut t_seq, mut t_shared, mut t_fold]: [bench::Samples; 4] = Default::default();
    for _ in 0..iters {
        if run_hts {
            let count = bench::Count::start();
            let (ms_hts, r_h) = run_hts_batched(&pool, &batches, n_bams, false);
            std::hint::black_box(r_h);
            t_hts.push(ms_hts, count.stop());
        }

        if run_seq {
            let count = bench::Count::start();
            let t1 = Instant::now();
            let r_s = run_seq_private(false)?;
            std::hint::black_box(r_s);
            t_seq.push(t1.elapsed().as_secs_f64() * 1000.0, count.stop());
        }

        if run_shared {
            let count = bench::Count::start();
            let t2 = Instant::now();
            let r_p = run_shared_pool(false)?;
            std::hint::black_box(r_p);
            t_shared.push(t2.elapsed().as_secs_f64() * 1000.0, count.stop());
        }

        if run_fold {
            let count = bench::Count::start();
            let t3 = Instant::now();
            let r_f = run_shared_fold_fast(false)?;
            std::hint::black_box(r_f);
            t_fold.push(t3.elapsed().as_secs_f64() * 1000.0, count.stop());
        }
    }
    for (label, ts, ran) in [
        ("batched htslib", &mut t_hts, run_hts),
        (seq_label.as_str(), &mut t_seq, run_seq),
        ("shared pool", &mut t_shared, run_shared),
        ("fold+decode_into", &mut t_fold, run_fold),
    ] {
        if ran {
            ts.sort();
            bench::record(label, ts, &check);
        }
    }

    // The printed time is the best round.
    let best = |ts: &[f64], ran: bool| ran.then(|| ts[0]);
    let (best_hts, best_seq, best_shared, best_fold) = (
        best(&t_hts, run_hts),
        best(&t_seq, run_seq),
        best(&t_shared, run_shared),
        best(&t_fold, run_fold),
    );
    // " (N.NNx<suffix>)" against htslib, when both ran.
    let vs = |t: f64, suffix: &str| best_hts.map_or(String::new(), |h| format!(" ({:.2}x{suffix})", h / t));
    let mut line = format!("[{threads:>2}T]");
    let mut sep = " ";
    let mut push = |text: String| {
        line.push_str(sep);
        line.push_str(&text);
        sep = " | ";
    };
    if let Some(h) = best_hts {
        push(format!("batched htslib: {h:>7.1} ms"));
    }
    if only_fold {
        if let Some(f) = best_fold {
            push(format!("fold+decode_into shared pool: {f:>7.1} ms{}", vs(f, " vs htslib")));
        }
    } else {
        if let Some(q) = best_seq {
            push(format!("seq .threads({threads}): {q:>7.1} ms{}", vs(q, "")));
        }
        if let Some(p) = best_shared {
            push(format!("shared pool: {p:>7.1} ms{}", vs(p, "")));
        }
        if let Some(f) = best_fold {
            push(format!("fold+decode_into: {f:>7.1} ms{}", vs(f, " vs htslib")));
        }
    }
    println!("{line}");
    Ok(())
}

fn main() -> io::Result<()> {
    bench::init();
    let mut thread_list = vec![12usize];
    let mut iters = 2usize;
    let mut skip_seq = false;
    let mut only_fold = false;
    let mut dir: Option<PathBuf> = None;
    let mut args = std::env::args().skip(1);
    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--threads" => {
                let val = args.next().ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "missing --threads value")
                })?;
                thread_list = val
                    .split(',')
                    .map(|s| {
                        s.trim().parse::<usize>().map_err(|_| {
                            io::Error::new(io::ErrorKind::InvalidInput, format!("bad thread count: {s}"))
                        })
                    })
                    .collect::<io::Result<Vec<_>>>()?;
            }
            "--iters" => {
                let val = args.next().ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "missing --iters value")
                })?;
                iters = val.parse::<usize>().map_err(|_| {
                    io::Error::new(io::ErrorKind::InvalidInput, format!("bad iters: {val}"))
                })?;
            }
            "--dir" => {
                dir = Some(PathBuf::from(args.next().ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidInput, "missing --dir value")
                })?));
            }
            "--skip-seq" => skip_seq = true,
            "--only-fold" => only_fold = true,
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("unknown arg: {other} (supported: --dir <path>, --threads <csv>, --iters <n>, --skip-seq, --only-fold)"),
                ));
            }
        }
    }

    let dir = dir.ok_or_else(|| {
        io::Error::new(io::ErrorKind::InvalidInput, "usage: multi_bam_panel_bench --dir <cohort dir> [--threads <csv>] [--iters <n>]")
    })?;
    let (paths, grouped, sites) = generate_panel_cohort(&dir)?;
    let total_mb: f64 = paths
        .iter()
        .map(|p| fs::metadata(p).map(|m| m.len()).unwrap_or(0) as f64 / (1024.0 * 1024.0))
        .sum();
    println!(
        "Panel cohort: {} BAMs ({total_mb:.1} MiB total), {} sites on {} contigs (CRC32 ON, full read materialization + multiset parity verified)",
        paths.len(),
        sites.len(),
        grouped.len(),
    );
    for (i, &t) in thread_list.iter().enumerate() {
        bench_threads(t, i == 0, iters.max(1), skip_seq, only_fold, &paths, &grouped, &sites)?;
    }
    Ok(())
}
