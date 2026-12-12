//! Cycle 8, batch A: the chunk target adapts to the size of the input when one region (or a few
//! large ones) is split, so a default-config multi-thread reader no longer cuts a mid-size region
//! into one or two 4 MiB tasks. Results must not change, only the number of parts.
//!
//! The fixture is one synthetic ~6 MiB BAM (random bases and qualities, so it does not compress
//! away) built once per test process and kept in memory.

use super::*;
use crate::{
    ParallelReaderBuilder, PileupConfig,
    planner::{
        MIN_ADAPTIVE_TARGET_BYTES, adaptive_target_bytes, plan_regions, plan_regions_for_sites,
        plan_windows,
    },
};
use noodles_bam::Index as BamIndex;
use std::{collections::BTreeMap, sync::OnceLock};

const MIB: u64 = 1024 * 1024;
const CONTIG_LEN: usize = 3_000_000;
/// Reads start in `1..=READ_SPAN`.
const READ_SPAN: usize = 1_500_000;
const READ_LEN: usize = 100;
const N_READS: usize = 40_000;

fn region(start: usize, end: usize) -> Region {
    format!("chr1:{start}-{end}").parse().unwrap()
}

// ---------------------------------------------------------------------------------------------
// Fixture
// ---------------------------------------------------------------------------------------------

/// One record as seen by a stock-noodles linear scan of the file bytes.
#[derive(Clone, Debug, Eq, PartialEq)]
struct Scanned {
    name: String,
    start: usize,
    end: usize,
}

pub(super) struct Big {
    records: Vec<RecordBuf>,
    pub(super) source: Arc<dyn ReadAt>,
    pub(super) bai: Arc<BamIndex>,
    pub(super) csi: Arc<BamIndex>,
    file_len: u64,
    /// Stock `noodles-bam` linear scan of the whole file, in file order.
    scan: Vec<Scanned>,
    /// Naive per-base depth (`M`, `=`, `X` only) of every record, index `pos - 1`.
    pub(super) depth: Vec<u32>,
}

fn make_big_records(rng: &mut TestRng) -> Vec<RecordBuf> {
    const BASES: [u8; 4] = *b"ACGT";
    let mut starts: Vec<usize> = (0..N_READS).map(|_| rng.gen_range(READ_SPAN) + 1).collect();
    starts.sort_unstable();
    starts
        .into_iter()
        .enumerate()
        .map(|(i, start)| {
            let seq: Vec<u8> = (0..READ_LEN).map(|_| BASES[rng.gen_range(4)]).collect();
            let qual: Vec<u8> = (0..READ_LEN).map(|_| 2 + rng.gen_range(40) as u8).collect();
            let cigar = if i % 7 == 0 {
                vec![
                    Op::new(Kind::Match, 40),
                    Op::new(Kind::Deletion, 2),
                    Op::new(Kind::Match, 60),
                ]
            } else {
                vec![Op::new(Kind::Match, READ_LEN)]
            };
            RecordBuf::builder()
                .set_name(format!("r{i}"))
                .set_flags(if i % 3 == 0 {
                    Flags::REVERSE_COMPLEMENTED
                } else {
                    Flags::empty()
                })
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start).unwrap())
                .set_mapping_quality(MappingQuality::try_from(60).unwrap())
                .set_cigar(cigar.into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build()
        })
        .collect()
}

fn build_big() -> io::Result<Big> {
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(CONTIG_LEN).unwrap()),
        )
        .build();
    let records = make_big_records(&mut TestRng::new(0xC8A0_0001));

    let (fix, csi_path) = TempBamFixture::create_with_csi(&header, &records)?;
    let bytes = fs::read(&fix.bam_path)?;
    let csi = csi::fs::read(&csi_path)?;
    drop(fix);
    let bai = build_bai_index(Cursor::new(&bytes))?;

    // Stock linear scan: the independent truth for every query result.
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(&bytes));
    reader.read_header()?;
    let mut scan = Vec::with_capacity(records.len());
    let mut depth = vec![0u32; CONTIG_LEN];
    let mut rec = Record::default();
    while reader.read_record(&mut rec)? != 0 {
        let start = usize::from(rec.alignment_start().transpose()?.unwrap());
        let end = usize::from(rec.alignment_end().transpose()?.unwrap());
        let mut pos = start;
        for op in rec.cigar().iter() {
            let op = op?;
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for d in &mut depth[pos - 1..pos - 1 + op.len()] {
                        *d += 1;
                    }
                    pos += op.len();
                }
                Kind::Deletion | Kind::Skip => pos += op.len(),
                _ => {}
            }
        }
        scan.push(Scanned {
            name: String::from_utf8_lossy(rec.name().unwrap().as_ref()).into_owned(),
            start,
            end,
        });
    }

    Ok(Big {
        records,
        file_len: bytes.len() as u64,
        source: Arc::new(bytes),
        bai: Arc::new(BamIndex::Bai(bai)),
        csi: Arc::new(BamIndex::Csi(csi)),
        scan,
        depth,
    })
}

pub(super) fn big() -> &'static Big {
    static BIG: OnceLock<Big> = OnceLock::new();
    BIG.get_or_init(|| build_big().expect("build the cycle 8 batch A fixture"))
}

#[derive(Clone, Copy, Debug)]
enum Idx {
    Bai,
    Csi,
}

fn reader(idx: Idx, threads: usize, plan: PlanConfig) -> ParallelReader {
    let big = big();
    ParallelReaderBuilder::from_source(Arc::clone(&big.source))
        .index(Arc::clone(match idx {
            Idx::Bai => &big.bai,
            Idx::Csi => &big.csi,
        }))
        .threads(threads)
        .plan_config(plan)
        .build()
        .unwrap()
}

/// What a correct query of `r` returns: the linear scan filtered by overlap, in file order.
fn expected_query(r: &Region) -> Vec<Scanned> {
    let (s, e) = bounds(r);
    big()
        .scan
        .iter()
        .filter(|x| x.start <= e && x.end >= s)
        .cloned()
        .collect()
}

fn bounds(r: &Region) -> (usize, usize) {
    let iv = r.interval();
    (
        iv.start().map_or(1, usize::from),
        iv.end().map_or(CONTIG_LEN, usize::from).min(CONTIG_LEN),
    )
}

/// Region sets that are random but fixed by the seed.
fn random_regions(seed: u64, n: usize) -> Vec<Region> {
    let mut rng = TestRng::new(seed);
    (0..n)
        .map(|_| {
            let start = rng.gen_range(READ_SPAN + 50_000) + 1;
            let max_len = [2_000, 60_000, 400_000, 1_200_000][rng.gen_range(4)];
            let len = 1 + rng.gen_range(max_len);
            region(start, (start + len).min(CONTIG_LEN))
        })
        .collect()
}

fn query_records(par: &ParallelReader, r: &Region) -> io::Result<Vec<Scanned>> {
    let parts = par.par_query_fold(r, Vec::new, |acc: &mut Vec<Scanned>, rec| {
        let start = usize::from(rec.alignment_start().transpose()?.unwrap());
        let end = usize::from(rec.alignment_end().transpose()?.unwrap());
        acc.push(Scanned {
            name: rec.name().map(|n| n.to_string()).unwrap_or_default(),
            start,
            end,
        });
        Ok(())
    })?;
    Ok(parts.into_iter().flatten().collect())
}

// ---------------------------------------------------------------------------------------------
// The helper
// ---------------------------------------------------------------------------------------------

fn default_target() -> u64 {
    PlanConfig::default().target_chunk_bytes
}

#[test]
fn adaptive_target_is_the_configured_target_for_one_thread() {
    let cfg = PlanConfig::default();
    assert_eq!(adaptive_target_bytes(&cfg, MIB, None, 256 * 1024), 4 * MIB);
    assert_eq!(
        adaptive_target_bytes(&cfg, MIB, Some(1), 256 * 1024),
        4 * MIB
    );
}

#[test]
fn adaptive_target_is_unchanged_when_there_are_no_bytes() {
    let cfg = PlanConfig::default();
    assert_eq!(
        adaptive_target_bytes(&cfg, 0, Some(24), 256 * 1024),
        4 * MIB
    );
}

#[test]
fn adaptive_target_is_the_full_target_from_min_tasks_times_target_up() {
    let cfg = PlanConfig::default();
    let min_tasks = 24u64;
    let full = min_tasks * 4 * MIB;
    assert_eq!(
        adaptive_target_bytes(&cfg, full + 1, Some(24), 256 * 1024),
        4 * MIB
    );
    assert_eq!(
        adaptive_target_bytes(&cfg, full, Some(24), 256 * 1024),
        4 * MIB
    );
    // One byte less than the point where the target is 4 MiB: 4 MiB - 1.
    assert_eq!(
        adaptive_target_bytes(&cfg, full - 1, Some(24), 256 * 1024),
        4 * MIB - 1
    );
    assert_eq!(
        adaptive_target_bytes(&cfg, full / 2, Some(24), 256 * 1024),
        2 * MIB
    );
}

#[test]
fn adaptive_target_never_goes_below_the_floor() {
    let cfg = PlanConfig::default();
    let floor = MIN_ADAPTIVE_TARGET_BYTES;
    assert_eq!(floor, 256 * 1024);
    // total / min_tasks == floor - 1 and == floor.
    assert_eq!(
        adaptive_target_bytes(&cfg, 24 * floor - 1, Some(24), floor),
        floor
    );
    assert_eq!(
        adaptive_target_bytes(&cfg, 24 * floor, Some(24), floor),
        floor
    );
    assert_eq!(
        adaptive_target_bytes(&cfg, 24 * floor + 24, Some(24), floor),
        floor + 1
    );
    assert_eq!(adaptive_target_bytes(&cfg, 1, Some(24), floor), floor);
}

#[test]
fn adaptive_target_leaves_an_explicit_target_alone() {
    for explicit in [1, 4096, MIB, 4 * MIB + 1, 64 * MIB] {
        assert_ne!(explicit, default_target());
        let cfg = PlanConfig::default().with_target_chunk_bytes(explicit);
        assert_eq!(
            adaptive_target_bytes(&cfg, 3 * MIB, Some(24), 256 * 1024),
            explicit,
            "explicit target {explicit}"
        );
    }
}

// ---------------------------------------------------------------------------------------------
// The fix is observable: default multi-thread readers split a mid-size region
// ---------------------------------------------------------------------------------------------

/// The fixture is mid-size: bigger than one default tile, far below `2 * threads` default tiles.
#[test]
fn fixture_is_mid_size() {
    let len = big().file_len;
    assert!(len > 4 * MIB && len < 8 * MIB, "fixture is {len} bytes");
}

#[test]
fn default_config_splits_one_region_into_enough_tasks_for_the_threads() {
    let r = region(1, READ_SPAN);
    for (idx, threads) in [(Idx::Bai, 4), (Idx::Bai, 12), (Idx::Csi, 4), (Idx::Csi, 12)] {
        let par = reader(idx, threads, PlanConfig::default());
        let tasks = par.plan_regions(std::slice::from_ref(&r)).unwrap();
        assert!(
            tasks.len() >= threads,
            "{idx:?} {threads} threads: {} region tasks",
            tasks.len()
        );
    }
}

#[test]
fn default_config_splits_one_region_into_enough_windows_for_the_threads() {
    let r = region(1, READ_SPAN);
    for (idx, threads) in [(Idx::Bai, 4), (Idx::Bai, 12), (Idx::Csi, 4), (Idx::Csi, 12)] {
        let par = reader(idx, threads, PlanConfig::default());
        let windows = par.plan_windows(Some(std::slice::from_ref(&r))).unwrap();
        assert!(
            windows.len() >= threads,
            "{idx:?} {threads} threads: {} windows",
            windows.len()
        );
    }
}

#[test]
fn default_config_splits_a_site_span_into_enough_tasks_for_the_threads() {
    let r = region(1, READ_SPAN);
    for threads in [4, 12] {
        let par = reader(Idx::Bai, threads, PlanConfig::default());
        let tasks = par.plan_sites(std::slice::from_ref(&r)).unwrap();
        assert!(
            tasks.len() >= threads,
            "{threads} threads: {} site tasks",
            tasks.len()
        );
    }
}

#[test]
fn par_calls_return_one_part_per_planned_task() {
    let r = region(1, READ_SPAN);
    let par = reader(Idx::Bai, 4, PlanConfig::default());
    let planned_regions = par.plan_regions(std::slice::from_ref(&r)).unwrap().len();
    let planned_windows = par
        .plan_windows(Some(std::slice::from_ref(&r)))
        .unwrap()
        .len();
    assert!(planned_regions > 1 && planned_windows > 1);

    let query_parts = par
        .par_query_fold(
            &r,
            || 0usize,
            |n, _| {
                *n += 1;
                Ok(())
            },
        )
        .unwrap();
    assert_eq!(query_parts.len(), planned_regions);

    let window_parts = par
        .par_windows(Some(std::slice::from_ref(&r)), |_, _| Ok(()))
        .unwrap();
    assert_eq!(window_parts.len(), planned_windows);

    let depth_parts = par
        .par_depth_windows(Some(std::slice::from_ref(&r)), |_, _| Ok(()))
        .unwrap();
    assert_eq!(depth_parts.len(), planned_windows);
}

#[test]
fn one_thread_plans_equal_the_free_planners() {
    let r = [region(1, READ_SPAN)];
    let cfg = PlanConfig::default();
    let par = reader(Idx::Bai, 1, cfg);
    let idx = par.index().unwrap();
    assert_eq!(
        par.plan_regions(&r).unwrap(),
        plan_regions(par.header(), idx, &r, cfg).unwrap()
    );
    assert_eq!(
        par.plan_windows(Some(&r)).unwrap(),
        plan_windows(par.header(), idx, Some(&r), cfg).unwrap()
    );
    assert_eq!(
        par.plan_sites(&r).unwrap(),
        plan_regions_for_sites(par.header(), idx, &r, cfg).unwrap()
    );
}

#[test]
fn free_planners_keep_one_tile_for_a_region_below_the_default_target() {
    // The free functions have no thread count: they plan with the configured target only.
    let par = reader(Idx::Bai, 1, PlanConfig::default());
    let idx = par.index().unwrap();
    let r = [region(1, 700_000)];
    let cfg = PlanConfig::default();
    let strict = PlanConfig::default().with_target_chunk_bytes(default_target() + 1);
    assert_eq!(
        plan_regions(par.header(), idx, &r, cfg).unwrap().len(),
        plan_regions(par.header(), idx, &r, strict).unwrap().len()
    );
    assert_eq!(
        plan_windows(par.header(), idx, Some(&r), cfg)
            .unwrap()
            .len(),
        plan_windows(par.header(), idx, Some(&r), strict)
            .unwrap()
            .len()
    );
}

#[test]
fn explicit_target_is_used_as_is_by_multi_thread_readers() {
    let r = [region(1, READ_SPAN)];
    for explicit in [default_target() + 1, 1024 * 1024, 64 * 1024] {
        let cfg = PlanConfig::default().with_target_chunk_bytes(explicit);
        let par = reader(Idx::Bai, 12, cfg);
        let idx = par.index().unwrap();
        assert_eq!(
            par.plan_regions(&r).unwrap(),
            plan_regions(par.header(), idx, &r, cfg).unwrap(),
            "regions, explicit {explicit}"
        );
        assert_eq!(
            par.plan_windows(Some(&r)).unwrap(),
            plan_windows(par.header(), idx, Some(&r), cfg).unwrap(),
            "windows, explicit {explicit}"
        );
    }
}

#[test]
fn tasks_still_cover_the_region_exactly_once() {
    let r = region(100_001, 1_300_000);
    let par = reader(Idx::Bai, 12, PlanConfig::default());
    let tasks = par.plan_regions(std::slice::from_ref(&r)).unwrap();
    let mut spans: Vec<(usize, usize)> = tasks
        .iter()
        .flat_map(|t| t.targets.iter().map(|x| (x.start.get(), x.end.get())))
        .collect();
    spans.sort_unstable();
    assert_eq!(spans.first().unwrap().0, 100_001);
    assert_eq!(spans.last().unwrap().1, 1_300_000);
    for w in spans.windows(2) {
        assert_eq!(w[0].1 + 1, w[1].0, "gap or overlap between target pieces");
    }

    let windows = par.plan_windows(Some(std::slice::from_ref(&r))).unwrap();
    let mut emits: Vec<(usize, usize)> = windows.iter().map(|w| w.emit_range()).collect();
    emits.sort_unstable();
    assert_eq!(emits.first().unwrap().0, 100_001);
    assert_eq!(emits.last().unwrap().1, 1_300_000);
    for w in emits.windows(2) {
        assert_eq!(w[0].1 + 1, w[1].0, "gap or overlap between windows");
    }
}

#[test]
fn many_small_regions_are_not_split_further() {
    // 300 regions of 1 kbp sit in one index leaf each: nothing to split, same plan as before.
    let regions: Vec<Region> = (0..300)
        .map(|i| region(1 + i * 4_000, 1 + i * 4_000 + 999))
        .collect();
    let par = reader(Idx::Bai, 12, PlanConfig::default());
    let single = reader(Idx::Bai, 1, PlanConfig::default());
    let tasks = par.plan_regions(&regions).unwrap();
    // Every region still lands in some task exactly once.
    let covered: usize = tasks.iter().map(|t| t.targets.len()).sum();
    assert_eq!(covered, regions.len());
    assert!(tasks.len() >= single.plan_regions(&regions).unwrap().len());
}

// ---------------------------------------------------------------------------------------------
// Multi-BAM
// ---------------------------------------------------------------------------------------------

fn multi(threads: usize, plan: PlanConfig) -> MultiBamReader {
    MultiBamReader::new(vec![
        reader(Idx::Bai, threads, plan),
        reader(Idx::Csi, threads, plan),
    ])
    .unwrap()
}

#[test]
fn multi_default_config_splits_one_region_into_enough_windows() {
    let r = region(1, READ_SPAN);
    let m4 = multi(4, PlanConfig::default());
    let windows = m4
        .plan_windows_in_order(Some(std::slice::from_ref(&r)))
        .unwrap();
    assert!(windows.len() >= 4, "{} multi windows", windows.len());
    let m1 = multi(1, PlanConfig::default());
    let single = m1
        .plan_windows_in_order(Some(std::slice::from_ref(&r)))
        .unwrap();
    assert!(windows.len() > single.len());
}

#[test]
fn multi_explicit_target_is_used_as_is() {
    let r = region(1, READ_SPAN);
    let cfg = PlanConfig::default().with_target_chunk_bytes(default_target() + 1);
    let a = multi(1, cfg)
        .plan_windows_in_order(Some(std::slice::from_ref(&r)))
        .unwrap();
    let b = multi(12, cfg)
        .plan_windows_in_order(Some(std::slice::from_ref(&r)))
        .unwrap();
    assert_eq!(a, b);
}

#[test]
fn multi_default_config_splits_a_site_span_into_enough_tasks() {
    let r = region(1, READ_SPAN);
    let count = |threads: usize| {
        multi(threads, PlanConfig::default())
            .par_pileup_sites(
                std::slice::from_ref(&r),
                PileupConfig::default(),
                || 0usize,
                |n, _col| {
                    *n += 1;
                    Ok(())
                },
            )
            .unwrap()
    };
    let (p1, p4) = (count(1), count(4));
    assert!(p4.len() >= 4, "{} multi site tasks", p4.len());
    assert!(p4.len() > p1.len());
    // The columns visited do not depend on the cuts.
    assert_eq!(p1.iter().sum::<usize>(), p4.iter().sum::<usize>());
}

#[test]
fn multi_windows_pileup_is_independent_of_the_thread_count() {
    let r = region(500_001, 1_000_000);
    let cfg = PileupConfig::default().with_max_depth(4);
    let run = |threads: usize| {
        multi(threads, PlanConfig::default())
            .par_pileup_windows(
                Some(std::slice::from_ref(&r)),
                cfg,
                Vec::new,
                |acc, _, col| {
                    acc.push((
                        col.pos(),
                        (0..col.len())
                            .map(|i| collect_col_segments(&col.sample(i)))
                            .collect::<Vec<_>>(),
                    ));
                    Ok(())
                },
            )
            .unwrap()
            .into_iter()
            .flatten()
            .collect::<Vec<_>>()
    };
    let base = run(1);
    assert!(!base.is_empty());
    for threads in [2, 4, 12] {
        assert!(run(threads) == base, "{threads} threads differ from 1");
    }
}

// ---------------------------------------------------------------------------------------------
// Results do not change
// ---------------------------------------------------------------------------------------------

#[test]
fn query_records_equal_a_stock_linear_scan_for_random_regions_and_thread_counts() {
    let regions = random_regions(0xC8A0_0002, 10);
    for idx in [Idx::Bai, Idx::Csi] {
        for threads in [1, 2, 4, 12] {
            let par = reader(idx, threads, PlanConfig::default());
            for r in &regions {
                let got = query_records(&par, r).unwrap();
                let want = expected_query(r);
                assert!(
                    got == want,
                    "{idx:?} {threads} threads {r}: {} records, expected {}",
                    got.len(),
                    want.len()
                );
            }
        }
    }
}

#[test]
fn region_list_records_equal_a_stock_linear_scan_per_region() {
    // Overlapping and nested regions, one record list per input region.
    let regions = vec![
        region(1, 1_500_000),
        region(300_000, 900_000),
        region(310_000, 320_000),
        region(1_400_000, 1_700_000),
        region(2_900_000, 3_000_000),
    ];
    for idx in [Idx::Bai, Idx::Csi] {
        for threads in [1, 4, 12] {
            let par = reader(idx, threads, PlanConfig::default());
            let parts = par
                .par_fetch_regions(&regions, |_task, stream| {
                    let mut hits = Vec::new();
                    stream.for_each_record(|orig, rec| {
                        let start = usize::from(rec.alignment_start().transpose()?.unwrap());
                        let end = usize::from(rec.alignment_end().transpose()?.unwrap());
                        hits.push((
                            orig,
                            Scanned {
                                name: rec.name().map(|n| n.to_string()).unwrap_or_default(),
                                start,
                                end,
                            },
                        ));
                        Ok(())
                    })?;
                    Ok(hits)
                })
                .unwrap();
            let mut got: BTreeMap<usize, Vec<Scanned>> = BTreeMap::new();
            for (orig, rec) in parts.into_iter().flatten() {
                got.entry(orig).or_default().push(rec);
            }
            for (i, r) in regions.iter().enumerate() {
                let mut have = got.remove(&i).unwrap_or_default();
                have.sort_by_key(|x| (x.start, x.name.clone()));
                let mut want = expected_query(r);
                want.sort_by_key(|x| (x.start, x.name.clone()));
                assert!(
                    have == want,
                    "{idx:?} {threads} threads region {i} {r}: {} vs {}",
                    have.len(),
                    want.len()
                );
            }
        }
    }
}

#[test]
fn depth_equals_the_naive_oracle_for_random_regions_and_thread_counts() {
    let regions = random_regions(0xC8A0_0003, 8);
    let big = big();
    for idx in [Idx::Bai, Idx::Csi] {
        for threads in [1, 2, 4, 12] {
            let par = reader(idx, threads, PlanConfig::default());
            for r in &regions {
                let (s, e) = bounds(r);
                let got = par.par_depth(r).unwrap();
                assert!(
                    got == big.depth[s - 1..e],
                    "{idx:?} {threads} threads {r}: depth differs"
                );
            }
        }
    }
}

/// Columns of `par` over `r`, all of their segments (so the kept reads, bases and qualities).
fn pileup_columns(
    par: &ParallelReader,
    r: &Region,
    cfg: PileupConfig,
) -> Vec<(usize, Vec<OracleSegment>)> {
    par.pileup(r)
        .config(cfg)
        .map(|col| Ok((col.pos(), collect_col_segments(&col))))
        .unwrap()
}

#[test]
fn pileup_columns_are_equal_across_thread_counts_index_kinds_and_an_explicit_small_target() {
    let r = region(600_001, 800_000);
    // `max_depth` 3 bites often at this depth (~2.7x): admission must not depend on window cuts.
    for max_depth in [3, usize::MAX] {
        let cfg = PileupConfig::default().with_max_depth(max_depth);
        let base = pileup_columns(&reader(Idx::Bai, 1, PlanConfig::default()), &r, cfg);
        assert!(base.len() > 100_000);
        for (idx, threads, plan, label) in [
            (Idx::Bai, 2, PlanConfig::default(), "2 threads"),
            (Idx::Bai, 4, PlanConfig::default(), "4 threads"),
            (Idx::Bai, 12, PlanConfig::default(), "12 threads"),
            (Idx::Csi, 4, PlanConfig::default(), "CSI 4 threads"),
            (
                Idx::Bai,
                4,
                PlanConfig::default().with_target_chunk_bytes(64 * 1024),
                "explicit 64 KiB target",
            ),
        ] {
            let got = pileup_columns(&reader(idx, threads, plan), &r, cfg);
            assert!(
                got == base,
                "max_depth {max_depth}, {label}: columns differ"
            );
        }
    }
}

#[test]
fn pileup_windows_equal_the_htslib_admission_oracle_with_a_small_max_depth() {
    let r = region(600_001, 800_000);
    let cfg = PileupConfig::default().with_max_depth(3);
    let par = reader(Idx::Bai, 12, PlanConfig::default());
    let wins = par
        .par_pileup_windows(
            Some(std::slice::from_ref(&r)),
            cfg,
            || (usize::MAX, 0usize, Vec::<OracleWindowCol>::new()),
            |(ws, we, cols), task, col| {
                let (s, e) = task.emit_range();
                *ws = s;
                *we = e;
                cols.push(OracleWindowCol {
                    pos: col.pos(),
                    segments: collect_col_segments(&col),
                });
                Ok(())
            },
        )
        .unwrap();
    assert!(wins.len() > 1, "{} windows", wins.len());
    let records = &big().records;
    for (ws, we, got) in &wins {
        let exp: Vec<OracleWindowCol> = oracle_pileup_window(records, *ws, *we, cfg)
            .into_iter()
            .map(|(pos, segments)| OracleWindowCol { pos, segments })
            .collect();
        assert!(
            got == &exp,
            "window {ws}..={we}: columns differ from the oracle"
        );
    }
}
