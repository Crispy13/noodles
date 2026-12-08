//! Metamorphic property-invariant and work-amplification integration tests.

mod common;

use std::{collections::BTreeMap, fs, io, sync::Arc};

use noodles_bam_par::{
    IoMode, ParallelReader, PileupConfig, PlanConfig, PlanStats, Progress, RecordFilter,
};
use noodles_core::Region;
use rayon::prelude::*;

type SitePileupVec = Vec<(
    usize,
    Vec<(String, Option<usize>, Option<u8>, Option<u8>, bool, bool)>,
)>;

fn collect_sites_snapshot(
    reader: &ParallelReader,
    sites: &[Region],
    cfg: PileupConfig,
) -> io::Result<SitePileupVec> {
    let mut parts = reader.par_pileup_sites(sites, cfg, Vec::new, |local, col| {
        let mut segs = Vec::with_capacity(col.depth());
        for s in col.segments() {
            let name = s
                .record()
                .name()
                .map(|n| String::from_utf8_lossy(n.as_ref()).into_owned())
                .unwrap_or_default();
            segs.push((
                name,
                s.query_pos(),
                s.base(),
                s.qual(),
                s.is_del(),
                s.is_refskip(),
            ));
        }
        local.push((col.pos(), segs));
        Ok(())
    })?;
    let mut flat = Vec::new();
    for part in &mut parts {
        flat.append(part);
    }
    Ok(flat)
}

#[test]
fn metamorphic_invariant_matrix_across_io_index_threads_and_plan_configs() -> io::Result<()> {
    let header = common::make_multi_contig_header();
    let filter = RecordFilter::mapped_primary().min_mapq(10);
    let pileup_cfg = PileupConfig::default()
        .with_max_depth(8_000)
        .with_min_base_quality(12)
        .with_skip_empty(true);

    for (seed_idx, seed) in [
        0x1111_2222_3333_4444u64,
        0x9999_8888_7777_6666,
        0xCAFE_0123_4567_89AB,
    ]
    .into_iter()
    .enumerate()
    {
        let records = common::generate_rich_sorted_records(seed, 520 + seed_idx * 110);
        let bai_fix = common::ExtFixture::create_bai(&header, &records)?;
        let csi_fix = common::ExtFixture::create_csi(&header, &records)?;

        let chr1_sites: Vec<Region> = (0..28)
            .map(|k| {
                let p = 510 + (k / 4) * 18_000 + (k % 4) * 95;
                format!("chr1:{p}-{p}").parse().unwrap()
            })
            .collect();
        let reg_chr1: Region = "chr1:1-200000".parse().unwrap();

        // Canonical reference: BAI, Pread, 1 thread, default PlanConfig.
        let canonical = ParallelReader::builder(&bai_fix.bam_path)
            .threads(1)
            .io_mode(IoMode::Pread)
            .filter(filter)
            .build()?;
        let ref_whole_cnt: usize = canonical
            .par_fold_records(
                || 0usize,
                |acc, _| {
                    *acc += 1;
                    Ok(())
                },
            )?
            .into_iter()
            .sum();
        let ref_sites = collect_sites_snapshot(&canonical, &chr1_sites, pileup_cfg)?;
        let ref_depth = canonical.par_depth(&reg_chr1)?;

        // Cross-API consistency: par_pileup_sites (min_bq=0) == par_depth (aligned depth).
        let ref_sites_bq0 =
            collect_sites_snapshot(&canonical, &chr1_sites, pileup_cfg.with_min_base_quality(0))?;
        let mut by_pos_depth: BTreeMap<usize, usize> = BTreeMap::new();
        for (pos, segs) in &ref_sites_bq0 {
            let aligned = segs.iter().filter(|s| !s.4 && !s.5).count();
            by_pos_depth.insert(*pos, aligned);
        }
        for site in &chr1_sites {
            let std::ops::Bound::Included(p) = site.start() else {
                unreachable!()
            };
            let pos = p.get();
            let got_p_depth = by_pos_depth.get(&pos).copied().unwrap_or(0);
            assert_eq!(
                got_p_depth,
                ref_depth[pos - 1] as usize,
                "seed={seed:#x} pos={pos}: par_pileup_sites(min_bq=0) vs par_depth mismatch"
            );
        }

        // Sweep full Cartesian matrix: {BAI, CSI} x {Pread, Mmap} x {threads 2, 4} x {PlanConfigs}.
        let plan_variants = [
            PlanConfig::default(),
            PlanConfig::default()
                .with_target_chunk_bytes(1)
                .with_merge_gap_bytes(0)
                .with_max_targets_per_task(1),
            PlanConfig::default()
                .with_target_chunk_bytes(256)
                .with_merge_gap_bytes(128)
                .with_max_targets_per_task(7),
        ];

        for (idx_label, path) in [("bai", &bai_fix.bam_path), ("csi", &csi_fix.bam_path)] {
            for mode in [IoMode::Pread, IoMode::Mmap] {
                for &threads in &[2usize, 4] {
                    for &pcfg in &plan_variants {
                        let r = ParallelReader::builder(path)
                            .threads(threads)
                            .io_mode(mode)
                            .filter(filter)
                            .plan_config(pcfg)
                            .build()?;

                        let got_cnt: usize = r
                            .par_fold_records(
                                || 0usize,
                                |acc, _| {
                                    *acc += 1;
                                    Ok(())
                                },
                            )?
                            .into_iter()
                            .sum();
                        assert_eq!(
                            got_cnt, ref_whole_cnt,
                            "whole-file mismatch {idx_label} {mode:?} {threads}T"
                        );

                        let got_sites = collect_sites_snapshot(&r, &chr1_sites, pileup_cfg)?;
                        assert_eq!(
                            got_sites, ref_sites,
                            "sites mismatch {idx_label} {mode:?} {threads}T {pcfg:?}"
                        );

                        let got_depth = r.par_depth(&reg_chr1)?;
                        assert_eq!(
                            got_depth, ref_depth,
                            "depth mismatch {idx_label} {mode:?} {threads}T {pcfg:?}"
                        );

                        if let Some(cap) = pcfg.max_targets_per_task {
                            let planned = r.plan_sites(&chr1_sites)?;
                            let stats = PlanStats::from_region_tasks(&planned);
                            assert!(stats.max_targets_per_task <= cap);
                        }
                    }
                }
            }
        }

        // Unindexed parity against canonical BAI whole-file count across Pread & Mmap.
        for mode in [IoMode::Pread, IoMode::Mmap] {
            let unidx = ParallelReader::builder(&bai_fix.bam_path)
                .ignore_index(true)
                .io_mode(mode)
                .threads(4)
                .filter(filter)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(2048))
                .build()?;
            let got_cnt: usize = unidx
                .par_fold_records(
                    || 0usize,
                    |acc, _| {
                        *acc += 1;
                        Ok(())
                    },
                )?
                .into_iter()
                .sum();
            assert_eq!(got_cnt, ref_whole_cnt, "unindexed mismatch {mode:?}");
        }

        // Input order, duplicate, & overlapping slice invariance on `par_pileup_sites`.
        let mut shuffled_and_dup = chr1_sites.clone();
        shuffled_and_dup.reverse();
        shuffled_and_dup.extend_from_slice(&chr1_sites[..5]);
        let r4 = ParallelReader::builder(&bai_fix.bam_path)
            .threads(4)
            .filter(filter)
            .build()?;
        let got_shuffled = collect_sites_snapshot(&r4, &shuffled_and_dup, pileup_cfg)?;
        assert_eq!(got_shuffled, ref_sites, "shuffled+dup invariance failed");

        // Shared pool across identical readers produces identical output.
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(4)
                .build()
                .unwrap(),
        );
        let readers: Vec<ParallelReader> = (0..3)
            .map(|_| {
                ParallelReader::builder(&bai_fix.bam_path)
                    .thread_pool(Arc::clone(&pool))
                    .filter(filter)
                    .build()
            })
            .collect::<io::Result<Vec<_>>>()?;
        let multi_out: Vec<SitePileupVec> = pool.install(|| {
            readers
                .par_iter()
                .map(|r| collect_sites_snapshot(r, &chr1_sites, pileup_cfg))
                .collect::<io::Result<Vec<_>>>()
        })?;
        for out in multi_out {
            assert_eq!(out, ref_sites);
        }
    }

    Ok(())
}

#[test]
fn work_amplification_and_progress_accounting_invariants() -> io::Result<()> {
    let header = common::make_multi_contig_header();
    let records = common::generate_rich_sorted_records(0x7777_3333_1111_5555, 1_500);
    let fix = common::ExtFixture::create_bai(&header, &records)?;
    let file_len = fs::metadata(&fix.bam_path)?.len();
    let expected_total = common::stock_read_all_count(&fix.bam_path)?;

    let sites: Vec<Region> = (0..120)
        .map(|k| {
            let tid_name = match k % 3 {
                0 => "chr1",
                1 => "chr2",
                _ => "chr3",
            };
            let pos = 520 + (k % 6) * 18_000 + (k / 24) * 50;
            format!("{tid_name}:{pos}-{pos}").parse().unwrap()
        })
        .collect();

    let progress = Progress::new();
    let filter = RecordFilter::mapped_primary().proper_pair();
    let reader = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(filter)
        .progress(progress.clone())
        .build()?;

    let _ = reader.par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |v, c| {
        v.push((c.pos(), c.depth()));
        Ok(())
    })?;
    let snap = progress.snapshot();
    // Bounded work-amplification invariant: clustered query must not re-inflate > 1.25x file_len.
    assert!(
        snap.comp_bytes_done <= (file_len as f64 * 1.25) as u64 + 131_072,
        "excessive re-inflation: comp_bytes_done={} file_len={}",
        snap.comp_bytes_done,
        file_len
    );
    assert!(snap.uncomp_bytes_inflated >= snap.blocks_inflated);

    // Whole-file scan records_passed + records_filtered must equal exact BAM record count.
    progress.reset();
    let passed_counted: usize = reader
        .par_fold_records(
            || 0usize,
            |acc, _| {
                *acc += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    let snap_whole = progress.snapshot();
    assert_eq!(snap_whole.records_passed as usize, passed_counted);
    assert_eq!(
        (snap_whole.records_passed + snap_whole.records_filtered) as usize,
        expected_total
    );

    Ok(())
}
