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
use crate::{
    ParallelReaderBuilder, PileupConfig, RecordFilter,
    multi::{MultiSiteTask, schedule_multi_site_tasks},
};
use noodles_bam::Index as BamIndex;
use noodles_sam::alignment::record::{
    Flags, MappingQuality,
    cigar::{Op, op::Kind},
};
use std::sync::OnceLock;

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

const MANY_CONTIGS: usize = 600;

/// A BAM of `MANY_CONTIGS` contigs (`c0`, `c1`, ...) of 10 kb, 4 reads of 100 bp on each, with a
/// BAI. The site tasks of one contig never join those of another, so one site on each contig
/// gives more than 256 tasks, which a one-contig fixture of this size cannot.
fn many_contigs() -> &'static (Arc<dyn ReadAt>, Arc<BamIndex>) {
    static FIXTURE: OnceLock<(Arc<dyn ReadAt>, Arc<BamIndex>)> = OnceLock::new();
    FIXTURE.get_or_init(|| {
        let mut header = sam::Header::builder();
        for c in 0..MANY_CONTIGS {
            header = header.add_reference_sequence(
                format!("c{c}"),
                Map::<ReferenceSequence>::new(NonZero::new(10_000).unwrap()),
            );
        }
        let header = header.build();
        let mut records = Vec::new();
        for c in 0..MANY_CONTIGS {
            for r in 0..4usize {
                records.push(
                    RecordBuf::builder()
                        .set_name(format!("c{c}r{r}"))
                        .set_flags(Flags::empty())
                        .set_reference_sequence_id(c)
                        .set_alignment_start(Position::try_from(1 + r * 50).unwrap())
                        .set_mapping_quality(MappingQuality::try_from(60).unwrap())
                        .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
                        .set_sequence(Sequence::from(vec![b'A'; 100]))
                        .set_quality_scores(QualityScores::from(vec![30u8; 100]))
                        .build(),
                );
            }
        }
        let fix = TempBamFixture::create(&header, &records, false).unwrap();
        let bytes = fs::read(&fix.bam_path).unwrap();
        drop(fix);
        let bai = build_bai_index(Cursor::new(&bytes)).unwrap();
        (Arc::new(bytes), Arc::new(BamIndex::Bai(bai)))
    })
}

fn many_contigs_multi(plan: PlanConfig) -> MultiBamReader {
    let (source, bai) = many_contigs();
    let one = || {
        ParallelReaderBuilder::from_source(Arc::clone(source))
            .index(Arc::clone(bai))
            .threads(12)
            .plan_config(plan)
            .filter(RecordFilter::all())
            .build()
            .unwrap()
    };
    MultiBamReader::new(vec![one(), one()]).unwrap()
}

/// One site on contigs `c0..` (6 sites on every 30th contig, 4 on every other 10th, 1 on the
/// rest), so the tasks differ in weight.
fn many_contigs_sites() -> Vec<Region> {
    (0..MANY_CONTIGS)
        .flat_map(|c| {
            let n = match c {
                c if c % 30 == 0 => 6,
                c if c % 10 == 0 => 4,
                _ => 1,
            };
            (0..n).map(move |j| {
                let p = 1 + j * 100;
                format!("c{c}:{p}-{p}").parse::<Region>().unwrap()
            })
        })
        .collect()
}

#[test]
fn multi_site_tasks_run_heavy_first_then_light_ones_in_file_order() {
    // A target of 16 KiB makes tasks of one site light (4096 + a few hundred bytes < 8 KiB) and
    // tasks of four or six sites heavy.
    let plan_config = PlanConfig::default().with_target_chunk_bytes(16 * 1024);
    let (mut tasks, target) = many_contigs_multi(plan_config)
        .plan_sites_with_target(&many_contigs_sites(), false)
        .unwrap();
    assert!(
        tasks.len() > 256,
        "fixture must give more than 256 tasks, got {}",
        tasks.len()
    );
    let weight = |t: &MultiSiteTask| t.estimated_comp_bytes + 4096 * t.targets.len() as u64;
    let heavy_from = (target / 2).max(1);

    // Expected order, worked out from the rule alone: heavy tasks first by weight descending then
    // file order, the others by file order.
    let mut by_file: Vec<(usize, u64)> = tasks.iter().map(|t| (t.task_index, weight(t))).collect();
    by_file.sort_by_key(|&(idx, _)| idx);
    let mut expected: Vec<(usize, u64)> = by_file
        .iter()
        .copied()
        .filter(|&(_, w)| w >= heavy_from)
        .collect();
    expected.sort_by(|a, b| b.1.cmp(&a.1).then(a.0.cmp(&b.0)));
    let heavy = expected.len();
    expected.extend(by_file.iter().copied().filter(|&(_, w)| w < heavy_from));
    assert!(
        heavy > 0 && heavy < tasks.len(),
        "fixture must hold heavy and light tasks, got {heavy} heavy of {}",
        tasks.len()
    );

    let prefix = schedule_multi_site_tasks(&mut tasks, target);

    let got: Vec<(usize, u64)> = tasks.iter().map(|t| (t.task_index, weight(t))).collect();
    if let Some(k) = (0..got.len()).find(|&k| got[k] != expected[k]) {
        panic!(
            "position {k} of {}: got task {} (weight {}), expected task {} (weight {}); heavy \
             threshold {heavy_from}, {heavy} heavy tasks; got neighbours {:?}",
            got.len(),
            got[k].0,
            got[k].1,
            expected[k].0,
            expected[k].1,
            &got[k.saturating_sub(1)..(k + 2).min(got.len())],
        );
    }
    assert_eq!(prefix, heavy, "the one-at-a-time prefix is the heavy tasks");
}

#[test]
fn multi_par_pileup_sites_of_many_tasks_returns_the_naive_depths_in_task_order() {
    // More than 512 tasks of light sites: the workers claim them in slices of four.
    let plan_config = PlanConfig::default().with_target_chunk_bytes(16 * 1024);
    let multi = many_contigs_multi(plan_config);
    let sites = many_contigs_sites();
    let (tasks, _) = multi.plan_sites_with_target(&sites, false).unwrap();
    assert!(tasks.len() > 512, "got {} tasks", tasks.len());

    let per_task = multi
        .par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |acc, col| {
            acc.push(col_sig(&col.sample(0)));
            Ok(())
        })
        .unwrap();

    assert_eq!(per_task.len(), tasks.len(), "one part per task");
    let got: Vec<(u32, u32, u32)> = per_task
        .iter()
        .flatten()
        .filter(|c| c.depth > 0)
        .map(|c| (c.tid, c.pos, c.depth))
        .collect();
    // The reads of a contig are 100 bp long and start at 1, 51, 101 and 151.
    let mut expected: Vec<(u32, u32, u32)> = Vec::new();
    for c in 0..MANY_CONTIGS {
        let n_sites = match c {
            c if c % 30 == 0 => 6,
            c if c % 10 == 0 => 4,
            _ => 1,
        };
        for j in 0..n_sites {
            let p = 1 + j * 100;
            let depth = (0..4usize)
                .filter(|r| (1 + r * 50..1 + r * 50 + 100).contains(&p))
                .count() as u32;
            if depth > 0 {
                expected.push((c as u32, p as u32, depth));
            }
        }
    }
    assert_eq!(got, expected);
}
