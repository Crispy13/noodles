//! Site planning keeps a task local: `par_pileup_sites` never puts two sites more than one
//! index leaf apart into one task. Region planning (`plan_regions`, `par_fetch_regions`) never
//! puts a region shorter than a leaf into a task that does not reach the index leaf the region
//! starts in, unless the region touches the task's last region.
//!
//! The index query of a site also returns chunks of the coarser bins, which reach far ahead in
//! the file. Sites 20 kb apart therefore looked adjacent in compressed bytes and were joined,
//! and the task then streamed every block between its first and its last site.
//!
//! Fixture: the cycle 8 batch A BAM (one 3 Mbp contig `chr1`, reads of 100 bp starting in
//! `1..=1_500_000`, BAI). Sites: 70 clusters of 5 one-base sites 100 bp apart (350 sites), one
//! cluster every 20_000 bp from position 1, the last cluster starting at 1_380_001.

use super::cycle8_query::{oracle, source_bytes, stock_records};
use super::*;
use crate::{
    ParallelReaderBuilder, PileupConfig, RecordFilter, RegionTask,
    tests::cycle8_batch_a::{Big, big},
};

/// A BAI leaf (linear index window) is `2^14` bp (SAM spec, section 5.1).
pub(super) const BAI_LEAF_BP: usize = 1 << 14;
pub(super) const CLUSTERS: usize = 70;
pub(super) const SITES_PER_CLUSTER: usize = 5;
pub(super) const CLUSTER_STRIDE_BP: usize = 20_000;
pub(super) const SITE_STRIDE_BP: usize = 100;

/// 1-based positions of the 350 sites, in genomic order.
pub(super) fn site_positions() -> Vec<usize> {
    (0..CLUSTERS)
        .flat_map(|c| {
            (0..SITES_PER_CLUSTER).map(move |j| 1 + c * CLUSTER_STRIDE_BP + j * SITE_STRIDE_BP)
        })
        .collect()
}

pub(super) fn site_regions() -> Vec<Region> {
    site_positions()
        .into_iter()
        .map(|p| format!("chr1:{p}-{p}").parse().unwrap())
        .collect()
}

pub(super) fn reader(plan: PlanConfig) -> ParallelReader {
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
pub(super) fn plans() -> [(&'static str, PlanConfig); 2] {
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
pub(super) fn chained_site_regions() -> Vec<Region> {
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

// ---------------------------------------------------------------------------------------------
// Region planning
// ---------------------------------------------------------------------------------------------

/// Region lists like the benchmark's batches: a 2000 bp region at the start of every site cluster
/// (clusters 20 kb apart), `chained_site_regions` widened to 2000 bp (8 kb apart, so each region
/// starts in the leaf the previous one reaches into), and a few regions longer than a leaf.
fn region_lists() -> Vec<(&'static str, Vec<Region>)> {
    let region = |s: usize, e: usize| -> Region { format!("chr1:{s}-{e}").parse().unwrap() };
    let sparse: Vec<Region> = (0..CLUSTERS)
        .map(|c| region(1 + c * CLUSTER_STRIDE_BP, c * CLUSTER_STRIDE_BP + 2_000))
        .collect();
    let chained: Vec<Region> = (0..150usize)
        .map(|c| region(1 + c * 8_000, c * 8_000 + 2_000))
        .collect();
    let mut with_long = sparse.clone();
    with_long.extend([
        region(500_001, 540_000),
        region(700_001, 700_050),
        region(900_001, 960_000),
        region(1_200_001, 1_201_000),
    ]);
    vec![
        ("sparse 2 kb", sparse),
        ("chained 2 kb", chained),
        ("2 kb and long", with_long),
    ]
}

#[test]
fn region_tasks_never_take_a_short_region_that_starts_in_a_leaf_the_task_does_not_reach_or_touch() {
    // A region of at least a leaf may join a task by bytes only, so it is exempt.
    let leaf = |p: usize| (p - 1) / BAI_LEAF_BP;
    let mut violations: Vec<String> = Vec::new();
    for (list, regions) in region_lists() {
        for (label, plan_config) in plans() {
            for task in reader(plan_config).plan_regions(&regions).unwrap() {
                let mut max_end = 0usize;
                for (i, t) in task.targets.iter().enumerate() {
                    let touches = t.start.get() <= max_end + 1;
                    let short = t.end.get() - t.start.get() + 1 < BAI_LEAF_BP;
                    if i > 0 && short && leaf(t.start.get()) > leaf(max_end) && !touches {
                        violations.push(format!(
                            "{list}, {label} plan, task {}: target {}..={} starts in leaf {} and \
                             does not touch the task, which reaches leaf {}",
                            task.task_index,
                            t.start,
                            t.end,
                            leaf(t.start.get()),
                            leaf(max_end)
                        ));
                    }
                    max_end = max_end.max(t.end.get());
                }
            }
        }
    }
    assert!(
        violations.is_empty(),
        "{} regions were joined to a task that does not reach their leaf, e.g. {:#?}",
        violations.len(),
        &violations[..violations.len().min(4)],
    );
}

#[test]
fn par_fetch_regions_returns_exactly_the_records_of_each_region() {
    // Names of the fixture are unique (`r{i}`), the filter is `RecordFilter::all()`. Order inside
    // a region is not compared: its hits can come from several tasks.
    let (header, all) = stock_records(&source_bytes(&big().source));
    for (list, regions) in region_lists() {
        for (label, plan_config) in plans() {
            let per_task = reader(plan_config)
                .par_fetch_regions(&regions, |_task, stream| {
                    let mut hits: Vec<(usize, String)> = Vec::new();
                    stream.for_each_record(|region_index, rec| {
                        let name = rec.name().map(|n| n.to_string()).unwrap_or_default();
                        hits.push((region_index, name));
                        Ok(())
                    })?;
                    Ok(hits)
                })
                .unwrap();
            let mut got: Vec<(usize, String)> = per_task.into_iter().flatten().collect();
            got.sort_unstable();
            let mut want: Vec<(usize, String)> = regions
                .iter()
                .enumerate()
                .flat_map(|(i, r)| {
                    oracle(&header, &all, r)
                        .into_iter()
                        .map(move |rec| (i, rec.name().map(|n| n.to_string()).unwrap_or_default()))
                })
                .collect();
            want.sort_unstable();
            assert!(!want.is_empty(), "{list}: the oracle found no record");
            assert_eq!(
                got.len(),
                want.len(),
                "{list}, {label} plan: number of hits"
            );
            assert_eq!(got, want, "{list}, {label} plan");
        }
    }
}

#[test]
fn touching_regions_across_leaf_boundaries_share_a_task() {
    // 1024 bp tiles laid end to end over 200 kb: 16 tiles fill one leaf exactly, so the next
    // tile starts right after the task's last base, in the next leaf. With no byte limit
    // (huge target and gap) and one thread (no split for parallelism), nothing but a leaf rule
    // could cut them, and touching tiles stream nothing extra, so they are one task.
    let tiles: Vec<Region> = (0..200usize)
        .map(|i| {
            format!("chr1:{}-{}", 1 + i * 1_024, (i + 1) * 1_024)
                .parse()
                .unwrap()
        })
        .collect();
    let plan_config = PlanConfig::default()
        .with_merge_gap_bytes(1 << 40)
        .with_target_chunk_bytes(1 << 40);
    let big: &Big = big();
    let par = ParallelReaderBuilder::from_source(Arc::clone(&big.source))
        .index(Arc::clone(&big.bai))
        .threads(1)
        .plan_config(plan_config)
        .filter(RecordFilter::all())
        .build()
        .unwrap();
    let tasks = par.plan_regions(&tiles).unwrap();
    let starts: Vec<Vec<usize>> = tasks
        .iter()
        .map(|t| t.targets.iter().map(|x| x.start.get()).collect())
        .collect();
    assert_eq!(
        tasks.len(),
        1,
        "touching tiles were cut into {} tasks, first starts per task: {:?}",
        tasks.len(),
        starts.iter().map(|s| s[0]).collect::<Vec<_>>()
    );
}

#[test]
fn long_regions_with_gaps_of_a_few_leaves_are_still_grouped_by_bytes() {
    // 20 regions of 20 kb (longer than the 16 kb leaf), separated by gaps of 20, 30 and 40 kb,
    // so every region starts a few leaves after the end of the previous one. They lie inside the
    // covered span of the fixture (reads start in 1..=1_500_000; the last region ends near 1 Mbp).
    // With no byte limit (huge target and gap) and one thread, only the leaf rule could cut
    // them. The leaf rule is for regions shorter than a leaf, so they are one task.
    const REGION_BP: usize = 20_000;
    let mut start = 1usize;
    let mut regions: Vec<Region> = Vec::new();
    for i in 0..20usize {
        regions.push(
            format!("chr1:{}-{}", start, start + REGION_BP - 1)
                .parse()
                .unwrap(),
        );
        start += REGION_BP + 20_000 + (i % 3) * 10_000;
    }
    let plan_config = PlanConfig::default()
        .with_merge_gap_bytes(1 << 40)
        .with_target_chunk_bytes(1 << 40);
    let big: &Big = big();
    let par = ParallelReaderBuilder::from_source(Arc::clone(&big.source))
        .index(Arc::clone(&big.bai))
        .threads(1)
        .plan_config(plan_config)
        .filter(RecordFilter::all())
        .build()
        .unwrap();
    let tasks = par.plan_regions(&regions).unwrap();
    let first_starts: Vec<usize> = tasks.iter().map(|t| t.targets[0].start.get()).collect();
    assert_eq!(
        tasks.len(),
        1,
        "long regions were cut into {} tasks, first starts per task: {:?}",
        tasks.len(),
        first_starts
    );
}
