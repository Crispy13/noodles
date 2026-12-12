//! Site planning keeps a task local: `par_pileup_sites` never puts two sites more than one
//! index leaf apart into one task.
//!
//! The index query of a site also returns chunks of the coarser bins, which reach far ahead in
//! the file. Sites 20 kb apart therefore looked adjacent in compressed bytes and were joined,
//! and the task then streamed every block between its first and its last site.
//!
//! Fixture: the cycle 8 batch A BAM (one 3 Mbp contig `chr1`, reads of 100 bp starting in
//! `1..=1_500_000`, BAI). Sites: 70 clusters of 5 one-base sites 100 bp apart (350 sites), one
//! cluster every 20_000 bp from position 1, the last cluster starting at 1_380_001.

use super::*;
use crate::{
    ParallelReaderBuilder, PileupConfig, RecordFilter, RegionTask,
    tests::cycle8_batch_a::{Big, big},
};

/// A BAI leaf (linear index window) is `2^14` bp (SAM spec, section 5.1).
const BAI_LEAF_BP: usize = 1 << 14;
const CLUSTERS: usize = 70;
const SITES_PER_CLUSTER: usize = 5;
const CLUSTER_STRIDE_BP: usize = 20_000;
const SITE_STRIDE_BP: usize = 100;

/// 1-based positions of the 350 sites, in genomic order.
fn site_positions() -> Vec<usize> {
    (0..CLUSTERS)
        .flat_map(|c| {
            (0..SITES_PER_CLUSTER).map(move |j| 1 + c * CLUSTER_STRIDE_BP + j * SITE_STRIDE_BP)
        })
        .collect()
}

fn site_regions() -> Vec<Region> {
    site_positions()
        .into_iter()
        .map(|p| format!("chr1:{p}-{p}").parse().unwrap())
        .collect()
}

fn reader(plan: PlanConfig) -> ParallelReader {
    let big: &Big = big();
    ParallelReaderBuilder::from_source(Arc::clone(&big.source))
        .index(Arc::clone(&big.bai))
        .threads(12)
        .plan_config(plan)
        .filter(RecordFilter::all())
        .build()
        .unwrap()
}

/// The default plan, and the plan of the benchmark (merge gap 512 KiB, target 1 MiB).
fn plans() -> [(&'static str, PlanConfig); 2] {
    [
        ("default", PlanConfig::default()),
        (
            "benchmark",
            PlanConfig::default()
                .with_merge_gap_bytes(512 * 1024)
                .with_target_chunk_bytes(1024 * 1024),
        ),
    ]
}

fn plan(par: &ParallelReader) -> Vec<RegionTask> {
    par.plan_sites(&site_regions()).unwrap()
}

#[test]
fn site_tasks_never_join_sites_more_than_one_index_leaf_apart() {
    let mut too_far: Vec<String> = Vec::new();
    for (label, plan_config) in plans() {
        for task in plan(&reader(plan_config)) {
            for pair in task.targets.windows(2) {
                let gap = pair[1].start.get().saturating_sub(pair[0].end.get());
                if gap > BAI_LEAF_BP {
                    too_far.push(format!(
                        "{label} plan, task {}: sites {} and {} are {gap} bp apart",
                        task.task_index, pair[0].start, pair[1].start
                    ));
                }
            }
        }
    }
    assert!(
        too_far.is_empty(),
        "{} pairs of sites in one task are more than {BAI_LEAF_BP} bp apart, e.g. {:#?}",
        too_far.len(),
        &too_far[..too_far.len().min(4)],
    );
}

/// Clusters every 8 kb: each gap is under one leaf, so a rule on gaps alone would chain them all.
fn chained_site_regions() -> Vec<Region> {
    (0..150usize)
        .flat_map(|c| (0..SITES_PER_CLUSTER).map(move |j| 1 + c * 8_000 + j * SITE_STRIDE_BP))
        .map(|p| format!("chr1:{p}-{p}").parse().unwrap())
        .collect()
}

#[test]
fn all_sites_of_a_site_task_lie_in_one_index_leaf() {
    let mut crossing: Vec<String> = Vec::new();
    for (label, plan_config) in plans() {
        for task in reader(plan_config)
            .plan_sites(&chained_site_regions())
            .unwrap()
        {
            let first = task.targets.iter().map(|t| t.start.get()).min().unwrap();
            let last = task.targets.iter().map(|t| t.end.get()).max().unwrap();
            // Leaves of a BAI are `[k * 2^14, (k + 1) * 2^14)` in 0-based positions.
            if (first - 1) / BAI_LEAF_BP != (last - 1) / BAI_LEAF_BP {
                crossing.push(format!(
                    "{label} plan, task {}: sites {first}..={last} cross a leaf boundary",
                    task.task_index
                ));
            }
        }
    }
    assert!(
        crossing.is_empty(),
        "{} site tasks hold sites of several {BAI_LEAF_BP} bp leaves, e.g. {:#?}",
        crossing.len(),
        &crossing[..crossing.len().min(4)],
    );
}

#[test]
fn every_site_is_in_exactly_one_site_task() {
    // `original_index` is 0 for every site target (sites are merged and re-numbered by the
    // planner), so the sites are matched by coordinate: each one-base site is covered by
    // exactly one target of exactly one task, and no target covers anything else.
    for (label, plan_config) in plans() {
        let tasks = plan(&reader(plan_config));
        let targets: Vec<(usize, usize)> = tasks
            .iter()
            .flat_map(|t| t.targets.iter().map(|x| (x.start.get(), x.end.get())))
            .collect();
        assert_eq!(targets.len(), 350, "{label} plan: number of targets");
        for p in site_positions() {
            let covering = targets.iter().filter(|&&(s, e)| s <= p && p <= e).count();
            assert_eq!(covering, 1, "{label} plan: targets covering site {p}");
        }
        assert!(
            targets.iter().all(|&(s, e)| s == e),
            "{label} plan: a target is not one base"
        );
    }
}

#[test]
fn par_pileup_sites_aligned_depth_equals_a_naive_depth_at_every_site() {
    // The fixture's records are all mapped (flags 0 or REVERSE_COMPLEMENTED, MAPQ 60, `M` and
    // `D` operations only), `RecordFilter::all()` keeps all of them, `max_depth` is unlimited
    // and `min_base_quality` is 0, so `aligned_depth` is the naive per-base count of `M/=/X`.
    let cfg = PileupConfig::default()
        .with_max_depth(usize::MAX)
        .with_min_base_quality(0)
        .with_skip_empty(true);
    let naive = &big().depth;
    for (label, plan_config) in plans() {
        let par = reader(plan_config);
        let per_task = par
            .par_pileup_sites(&site_regions(), cfg, Vec::new, |acc, col| {
                acc.push((col.pos(), col.aligned_depth()));
                Ok(())
            })
            .unwrap();
        let mut got: Vec<(usize, usize)> = per_task.into_iter().flatten().collect();
        got.sort_unstable();
        let expected: Vec<(usize, usize)> = site_positions()
            .into_iter()
            .map(|p| (p, naive[p - 1] as usize))
            .filter(|&(_, d)| d > 0)
            .collect();
        // Sites at depth 0 emit no column (`skip_empty`); every other site exactly once.
        assert!(!expected.is_empty());
        assert_eq!(got, expected, "{label} plan");
    }
}
