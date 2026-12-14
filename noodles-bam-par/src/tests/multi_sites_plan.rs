//! `MultiBamReader::par_pileup_sites` plans like `ParallelReader::par_pileup_sites`: a task holds
//! only sites of one index leaf. The index query of a site also returns the chunks of the coarser
//! bins, which reach far ahead in the file, so distant sites looked close in compressed bytes and
//! a task streamed every block between its first and its last site (the single reader had the
//! same bug, see `sites_plan`).
//!
//! Fixture and site lists are those of `sites_plan` (the cycle 8 batch A BAM with a BAI, 350
//! sites in clusters 20 kb apart, and clusters 8 kb apart). The multi reader holds two readers of
//! that one BAM.

use super::pileup_admission_windows::{ColSig, col_sig};
use super::sites_plan::{
    BAI_LEAF_BP, chained_site_regions, plans, reader, site_positions, site_regions,
};
use super::*;
use crate::PileupConfig;

fn multi_of_two(plan: PlanConfig) -> MultiBamReader {
    MultiBamReader::new(vec![reader(plan), reader(plan)]).unwrap()
}

#[test]
fn multi_site_tasks_never_join_sites_more_than_one_index_leaf_apart() {
    let mut too_far: Vec<String> = Vec::new();
    for (label, plan_config) in plans() {
        let tasks = multi_of_two(plan_config)
            .plan_sites_in_order(&site_regions(), false)
            .unwrap();
        for task in tasks {
            for pair in task.targets.windows(2) {
                let gap = pair[1].start.saturating_sub(pair[0].end);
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

#[test]
fn all_sites_of_a_multi_site_task_lie_in_one_index_leaf() {
    let mut crossing: Vec<String> = Vec::new();
    for (label, plan_config) in plans() {
        let tasks = multi_of_two(plan_config)
            .plan_sites_in_order(&chained_site_regions(), false)
            .unwrap();
        for task in tasks {
            let first = task.targets.iter().map(|t| t.start).min().unwrap();
            let last = task.targets.iter().map(|t| t.end).max().unwrap();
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
fn multi_par_pileup_sites_equals_the_single_reader_columns_of_each_sample() {
    let cfg = PileupConfig::default().with_max_depth(usize::MAX);
    for (label, plan_config) in plans() {
        let sites = site_regions();
        let single: Vec<ColSig> = {
            let per_task = reader(plan_config)
                .par_pileup_sites(&sites, cfg, Vec::new, |acc, col| {
                    acc.push(col_sig(&col));
                    Ok(())
                })
                .unwrap();
            let mut cols: Vec<ColSig> = per_task.into_iter().flatten().collect();
            cols.sort_unstable_by_key(|c| (c.tid, c.pos));
            cols
        };
        assert!(
            !single.is_empty(),
            "{label} plan: the single reader found no column"
        );
        let per_task = multi_of_two(plan_config)
            .par_pileup_sites(&sites, cfg, Vec::new, |acc, col| {
                acc.push([col_sig(&col.sample(0)), col_sig(&col.sample(1))]);
                Ok(())
            })
            .unwrap();
        let per_sample: Vec<[ColSig; 2]> = per_task.into_iter().flatten().collect();
        for sample in 0..2 {
            // A sample without reads at a site gets a zero-depth column; the single reader
            // emits none there.
            let mut got: Vec<ColSig> = per_sample
                .iter()
                .map(|cols| cols[sample])
                .filter(|c| c.depth > 0)
                .collect();
            got.sort_unstable_by_key(|c| (c.tid, c.pos));
            assert_eq!(got, single, "{label} plan, sample {sample}");
        }
        // Sanity against the fixture: every column lies on a requested site.
        let wanted = site_positions();
        assert!(
            single.iter().all(|c| wanted.contains(&(c.pos as usize))),
            "{label} plan: a column is not at a site"
        );
    }
}
