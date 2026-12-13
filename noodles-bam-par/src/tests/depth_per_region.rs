//! `max_depth` admission per fetched region, as rust-htslib `fetch(region)` + `pileup()` does it.
//!
//! The expected columns come from a per-region oracle: the regions a caller passes are merged
//! when they overlap (identical regions included; regions that only touch, such as `1-1000` and
//! `1001-2000`, stay separate), and every merged region is one fresh `bam_plp` iterator over the
//! reads htslib's `fetch` returns for it. Those are the mapped reads that pass the reader's
//! `RecordFilter` and the htslib overlap test
//! `start0 < region_end0_exclusive && max(end0, start0 + 1) > region_start0`, in file order. The
//! iterator is the literal port `htslib_kept_of` (`admission_suite`), so the tid 0 / pos 0 quirk
//! applies to every fetch on contig 0. Columns are reported only inside the region, and are
//! compared as `ColSig` (depth plus a hash of name, query position, base, quality, flags and
//! indel of every segment), the same strictness as the whole-contig suites
//! (`pileup_admission_windows`, `pileup_admission_sites`, `pileup_admission_multi`).
//!
//! The suites `pileup_admission_windows`, `pileup_admission_sites` and `pileup_admission_multi`
//! and `test_oracle_par_pileup_sites_parity` take their expected values from here:
//! `Scn::expected_fetches` (one BAM), `fetch_columns` (any sample of a fixture), `merge_fetches`
//! and `fetched_records`. A sanity test checks the oracle against the whole-contig one
//! (`Scn::expected`) for regions that are whole contigs.
//!
//! Scenario of the regression tests (contig `c0`, 0-based starts, `end0` exclusive):
//!
//! ```text
//! pile   9000 reads at 10_000, 60 bp   -> end0 10_060   (above the default cap of 8000)
//! reads   300 reads at 10_040, 200 bp  -> end0 10_240   covers the site 10_151 (1-based)
//! ```
//!
//! The pile ends before the site, so it is not part of the site's fetch, and the 300 reads at
//! the site are all kept (300 by hand). Admission over the whole contig lets the pile count
//! against them (`end0 10_060 >= 10_040`), keeps only the first read at 10_040 and reports 1.

use super::admission_suite::htslib_kept_of;
use super::pileup_admission_windows::{
    Cfg, ColSig, Contrib, FNV, Fx, LENS, Scn, Spec, col_sig, deep_reads, filter_of, fold, header,
    m, plan_of, push, to_record,
};
use super::*;
use crate::planner::{leaf_floor, leaf_min_shift, plan_windows_for_pileup_segs};

// ---------------------------------------------------------------------------------------------
// Per-region oracle
// ---------------------------------------------------------------------------------------------

/// Reference span of the effective CIGAR (`M`, `D`, `N`, `=`, `X`); the fixtures have no `CG` tag.
fn ref_span(rec: &RecordBuf) -> usize {
    rec.cigar()
        .as_ref()
        .iter()
        .filter(|op| {
            matches!(
                op.kind(),
                Kind::Match
                    | Kind::Deletion
                    | Kind::Skip
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch
            )
        })
        .map(|op| op.len())
        .sum()
}

/// htslib's overlap test of `fetch` for the 1-based inclusive region `spec`, from the 0-based
/// start and the exclusive end of a read.
fn span_overlaps(start0: usize, end0: usize, spec: &Spec) -> bool {
    let (region_start0, region_end0_exclusive) = (spec.start - 1, spec.end);
    start0 < region_end0_exclusive && end0.max(start0 + 1) > region_start0
}

/// Whether `rec`, a read on its header's contig `tid`, is returned by a fetch of `spec`.
pub(super) fn overlaps(rec: &RecordBuf, tid: usize, spec: &Spec) -> bool {
    let (Some(rec_tid), Some(start)) = (rec.reference_sequence_id(), rec.alignment_start()) else {
        return false;
    };
    let start0 = usize::from(start) - 1;
    rec_tid == tid && span_overlaps(start0, start0 + ref_span(rec), spec)
}

/// The mapped reads of `records` (file order) that a fetch of `spec` returns, as the
/// `RecordBuf`s of one contig that `oracle_pileup_window` takes.
pub(super) fn fetched_records(records: &[RecordBuf], spec: &Spec) -> Vec<RecordBuf> {
    records
        .iter()
        .filter(|r| r.flags().bits() & 4 == 0 && overlaps(r, spec.tid, spec))
        .cloned()
        .collect()
}

/// Overlapping or identical regions are one fetch (the union); touching ones are separate.
/// Sorted by `(tid, start)`.
pub(super) fn merge_fetches(specs: &[Spec]) -> Vec<Spec> {
    let mut sorted = specs.to_vec();
    sorted.sort_by_key(|s| (s.tid, s.start, s.end));
    let mut out: Vec<Spec> = Vec::new();
    for s in sorted {
        match out.last_mut() {
            Some(last) if last.tid == s.tid && s.start <= last.end => {
                last.end = last.end.max(s.end);
            }
            _ => out.push(s),
        }
    }
    out
}

/// Whether two fetches of `specs` only touch (`1-1000` and `1001-2000`).
pub(super) fn has_touching_fetches(specs: &[Spec]) -> bool {
    merge_fetches(specs)
        .windows(2)
        .any(|w| w[0].tid == w[1].tid && w[0].end + 1 == w[1].start)
}

/// `(tid, start0, end0)` of the reads a fetch can return at all: mapped, placed and passing
/// `filter`, `None` for the others.
fn eligible_reads(recs: &[RecordBuf], filter: &RecordFilter) -> Vec<Option<(usize, usize, usize)>> {
    recs.iter()
        .map(|r| {
            let passes = r.flags().bits() & 4 == 0
                && filter.matches_decoded(
                    r.flags(),
                    r.mapping_quality(),
                    r.reference_sequence_id(),
                    r.sequence().as_ref().len(),
                    r.template_length(),
                );
            let start0 = usize::from(r.alignment_start()?) - 1;
            passes.then_some((r.reference_sequence_id()?, start0, start0 + ref_span(r)))
        })
        .collect()
}

/// One BAM of a fixture, as the per-region oracle sees it.
pub(super) struct Sample<'a> {
    /// Reads in file order, sorted by `(tid, start)`.
    pub(super) recs: &'a [RecordBuf],
    /// `Scn::contribs` of `recs`.
    pub(super) contribs: &'a [Vec<Contrib>],
    /// This BAM's tid of a contig number of `Spec` (`None`: its header lacks the contig).
    pub(super) tid_of: &'a dyn Fn(usize) -> Option<usize>,
}

/// Expected columns of `specs` for one BAM: one fresh `bam_plp` iterator (`htslib_kept_of`, the
/// literal port) per merged region, over the mapped reads that pass `filter` and that htslib's
/// `fetch` returns for it, in file order. Columns only inside the region, `(spec.tid, pos)`
/// order; empty columns only with `skip_empty == false` (or when `min_bq` removes every base).
pub(super) fn fetch_columns(
    sample: &Sample<'_>,
    filter: &RecordFilter,
    max_depth: usize,
    min_bq: u8,
    specs: &[Spec],
    skip_empty: bool,
) -> Vec<ColSig> {
    let recs = sample.recs;
    let eligible = eligible_reads(recs, filter);
    let mut out = Vec::new();
    for spec in merge_fetches(specs) {
        let mut acc = vec![(0u32, FNV); spec.end - spec.start + 1];
        if let Some(tid) = (sample.tid_of)(spec.tid) {
            let idxs: Vec<usize> = (0..recs.len())
                .filter(|&i| {
                    eligible[i].is_some_and(|(t, s, e)| t == tid && span_overlaps(s, e, &spec))
                })
                .collect();
            let kept = htslib_kept_of(recs, &idxs, max_depth);
            for &i in idxs.iter().filter(|&&i| kept[i]) {
                let contribs = &sample.contribs[i];
                let lo = contribs.partition_point(|c| (c.pos as usize) < spec.start);
                for c in contribs[lo..]
                    .iter()
                    .take_while(|c| c.pos as usize <= spec.end)
                {
                    if min_bq > 0 && !c.del_or_skip && c.qual.is_none_or(|q| q < min_bq) {
                        continue;
                    }
                    let e = &mut acc[c.pos as usize - spec.start];
                    e.0 += 1;
                    e.1 = fold(e.1, c.hash);
                }
            }
        }
        for (off, &(depth, hash)) in acc.iter().enumerate() {
            if depth > 0 || !skip_empty {
                out.push(ColSig {
                    tid: spec.tid as u32,
                    pos: (spec.start + off) as u32,
                    depth,
                    hash,
                });
            }
        }
    }
    out
}

impl Scn {
    /// Expected columns of `specs` when every merged region is one htslib `fetch` + `pileup`
    /// (see the module docs), the per-region counterpart of `Scn::expected`.
    pub(super) fn expected_fetches(
        &self,
        filter_id: u8,
        max_depth: usize,
        min_bq: u8,
        specs: &[Spec],
        skip_empty: bool,
    ) -> Vec<ColSig> {
        let sample = Sample {
            recs: &self.recs,
            contribs: self.contribs(),
            tid_of: &|c| Some(c),
        };
        fetch_columns(
            &sample,
            &filter_of(filter_id),
            max_depth,
            min_bq,
            specs,
            skip_empty,
        )
    }
}

/// The windows of the pileup plan of `cfg` over `specs`, and how many of them must restart.
///
/// A window `W` whose index query starts at leaf `Yq` that lies after the leaf of its first
/// fetch region's start sees a file-order suffix of that fetch. A read of the fetch that starts
/// at or before `Yq` (its start is not *complete*: reads before it are missing) and covers the
/// first column of `W` makes that column uncertain whatever `max_depth` is, so `W` restarts at
/// least once. Other windows may restart as well (a complete read can depend on an incomplete
/// one that ends before the window), so this is a lower bound.
pub(super) fn plan_and_forced_restarts(scn: &Scn, cfg: &Cfg, specs: &[Spec]) -> (usize, usize) {
    let filter = filter_of(cfg.filter);
    let eligible = eligible_reads(&scn.recs, &filter);
    let regions: Vec<Region> = specs.iter().map(Spec::region).collect();
    let index = &scn.idx[cfg.idx];
    let shift = leaf_min_shift(index);
    let (windows, _, segs) = plan_windows_for_pileup_segs(
        &header(),
        index,
        Some(&regions),
        plan_of(cfg),
        !cfg.skip_empty,
        filter.exclude_flags & Flags::UNMAPPED.bits() != 0,
        None,
    )
    .unwrap();
    let mut forced = 0;
    for w in &windows {
        let Some(first) = segs[w.window_index].first() else {
            continue;
        };
        let first_column = first.start.max(w.emit_range().0);
        let query_leaf = leaf_floor((w.fetch_range().0 - 1) as u64, shift) as usize;
        if query_leaf <= leaf_floor((first.start - 1) as u64, shift) as usize {
            continue; // the query leaf holds every read of the first fetch
        }
        let fetch = Spec {
            tid: w.reference_sequence_id,
            start: first.start,
            end: first.end,
        };
        forced += eligible.iter().any(|r| {
            r.is_some_and(|(tid, start0, end0)| {
                tid == fetch.tid
                    && span_overlaps(start0, end0, &fetch)
                    && start0 <= query_leaf
                    && end0 > first_column - 1
            })
        }) as usize;
    }
    (windows.len(), forced)
}

// ---------------------------------------------------------------------------------------------
// Sanity tests of the oracle
// ---------------------------------------------------------------------------------------------

fn spec(start: usize, end: usize) -> Spec {
    Spec::new(0, start, end)
}

#[test]
fn oracle_merges_overlapping_and_identical_regions_but_not_touching_ones() {
    let merged = merge_fetches(&[
        spec(1, 1000),
        spec(1001, 2000),
        spec(2000, 2500),
        spec(5000, 5000),
        spec(5000, 5000),
        Spec::new(1, 1, 10),
    ]);
    let got: Vec<(usize, usize, usize)> = merged.iter().map(|s| (s.tid, s.start, s.end)).collect();
    assert_eq!(
        got,
        vec![(0, 1, 1000), (0, 1001, 2500), (0, 5000, 5000), (1, 1, 10)]
    );
}

#[test]
fn oracle_overlap_test_is_htslibs_for_a_read_ending_at_the_region_start() {
    // A 60 bp read at 0-based 10_000 covers 1-based 10_001..=10_060.
    let mut rng = TestRng::new(1);
    let recs: Vec<RecordBuf> = [Fx {
        tid: Some(0),
        pos0: 10_000,
        flag: 0,
        cigar: m(60),
    }]
    .iter()
    .enumerate()
    .map(|(i, f)| to_record(i, f, &mut rng))
    .collect();
    let hits = |s: usize, e: usize| overlaps(&recs[0], 0, &spec(s, e));
    assert!(hits(10_060, 10_070), "last covered base");
    assert!(!hits(10_061, 10_070), "first base past the read");
    assert!(hits(9_990, 10_001), "first covered base");
    assert!(!hits(9_990, 10_000), "last base before the read");
}

/// For regions that are whole contigs the per-region oracle is the whole-contig oracle of the
/// existing suites (`Scn::expected`), for several caps and both filters.
#[test]
fn per_region_oracle_of_whole_contigs_equals_the_whole_contig_oracle() {
    let mut rng = TestRng::new(0x0DE9_7001);
    let scn = Scn::build(deep_reads(&mut rng), 0x0DE9_7002);
    let whole: Vec<Spec> = (0..LENS.len()).map(|t| Spec::new(t, 1, LENS[t])).collect();
    for filter_id in [0u8, 1] {
        for max_depth in [1usize, 5, 50, 8000] {
            for min_bq in [0u8, 20] {
                let expected = scn.expected(filter_id, max_depth, min_bq);
                let got = scn.expected_fetches(filter_id, max_depth, min_bq, &whole, true);
                let what = format!("filter {filter_id}, max_depth {max_depth}, min_bq {min_bq}");
                assert!(!got.is_empty());
                assert_eq!(got.len(), expected.len(), "column count, {what}");
                let first_diff = got.iter().zip(expected.iter()).position(|(a, b)| a != b);
                assert_eq!(
                    first_diff,
                    None,
                    "{what}: first difference got {:?} expected {:?}",
                    first_diff.map(|i| got[i]),
                    first_diff.map(|i| expected[i]),
                );
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// Scenario fixture
// ---------------------------------------------------------------------------------------------

const PILE_START0: usize = 10_000;
const PILE_LEN: usize = 60;
const PILE_END1: usize = PILE_START0 + PILE_LEN; // last 1-based base of the pile
const PILE_READS: usize = 9_000;
const P0: usize = 10_040;
const P_LEN: usize = 200;
const P_READS: usize = 300;
/// 1-based site covered by the 300 reads at `P0` only.
const SITE: usize = 10_151;

/// Background reads (20 bp apart, 100 bp) clear of the scenario, so the index has real content.
fn background(v: &mut Vec<Fx>, lo: usize, hi: usize) {
    for pos0 in (lo..hi).step_by(20) {
        push(v, 0, pos0, 0, m(100));
    }
}

fn pile_reads() -> Vec<Fx> {
    let mut v = Vec::new();
    background(&mut v, 2_000, 8_000);
    for _ in 0..PILE_READS {
        push(&mut v, 0, PILE_START0, 0, m(PILE_LEN));
    }
    for _ in 0..P_READS {
        push(&mut v, 0, P0, 0, m(P_LEN));
    }
    background(&mut v, 14_000, 24_000);
    v
}

fn pile_scn() -> Scn {
    Scn::build(pile_reads(), 0x0DE9_7003)
}

fn reader_of(scn: &Scn, progress: Option<Arc<Progress>>) -> io::Result<ParallelReader> {
    let mut b = ParallelReader::builder(&scn.fix.bam_path)
        .index(scn.idx[0].clone())
        .filter(RecordFilter::all())
        .pileup_config(PileupConfig::default())
        .threads(2);
    if let Some(p) = progress {
        b = b.progress(p);
    }
    b.build()
}

fn sites_of(reader: &ParallelReader, specs: &[Spec]) -> io::Result<Vec<ColSig>> {
    let regions: Vec<Region> = specs.iter().map(Spec::region).collect();
    let parts = reader.par_pileup_sites(
        &regions,
        PileupConfig::default(),
        Vec::new,
        |acc: &mut Vec<ColSig>, col| {
            acc.push(col_sig(&col));
            Ok(())
        },
    )?;
    Ok(parts.into_iter().flatten().collect())
}

fn assert_columns(got: &[ColSig], expected: &[ColSig], what: &str) {
    let n = got.len().min(expected.len());
    let first_diff = (0..n).find(|&i| got[i] != expected[i]);
    if first_diff.is_none() && got.len() == expected.len() {
        return;
    }
    let i = first_diff.unwrap_or(n);
    panic!(
        "{what}: columns got {} expected {}; first difference at index {i}:\n  got      {:?}\n  expected {:?}",
        got.len(),
        expected.len(),
        got.get(i),
        expected.get(i),
    );
}

// ---------------------------------------------------------------------------------------------
// Regression tests
// ---------------------------------------------------------------------------------------------

/// The oracle of the site, with the by-hand depth: only the 300 reads at `P0` are in the fetch.
fn site_oracle(scn: &Scn) -> Vec<ColSig> {
    let expected = scn.expected_fetches(0, 8000, 0, &[Spec::new(0, SITE, SITE)], true);
    assert_eq!(expected.len(), 1);
    assert_eq!(expected[0].pos as usize, SITE);
    assert_eq!(expected[0].depth as usize, P_READS, "oracle depth by hand");
    expected
}

#[test]
fn a_pile_that_ends_before_a_site_does_not_drop_reads_at_the_site_in_par_pileup_sites()
-> io::Result<()> {
    let scn = pile_scn();
    let expected = site_oracle(&scn);
    let got = sites_of(&reader_of(&scn, None)?, &[Spec::new(0, SITE, SITE)])?;
    assert_columns(&got, &expected, "par_pileup_sites, one site");
    Ok(())
}

#[test]
fn a_pile_that_ends_before_a_site_does_not_drop_reads_at_the_site_in_pileup_regions()
-> io::Result<()> {
    let scn = pile_scn();
    let expected = site_oracle(&scn);
    let region = Spec::new(0, SITE, SITE).region();
    let got = reader_of(&scn, None)?
        .pileup_regions(std::slice::from_ref(&region))
        .map(|col| Ok(col_sig(&col)))?;
    assert_columns(&got, &expected, "pileup_regions, one single-base region");
    Ok(())
}

/// Sample 1 of the multi test: 40 reads covering the site, nothing deep.
fn plain_scn() -> Scn {
    let mut v = Vec::new();
    background(&mut v, 2_000, 8_000);
    for i in 0..40 {
        push(&mut v, 0, 10_100 + i, 0, m(100));
    }
    background(&mut v, 14_000, 24_000);
    Scn::build(v, 0x0DE9_7004)
}

#[test]
fn a_pile_that_ends_before_a_site_does_not_drop_reads_at_the_site_in_multi_par_pileup_sites()
-> io::Result<()> {
    let scns = [pile_scn(), plain_scn()];
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap(),
    );
    let mut readers = Vec::new();
    for s in &scns {
        readers.push(
            ParallelReader::builder(&s.fix.bam_path)
                .index(s.idx[0].clone())
                .filter(RecordFilter::all())
                .thread_pool(pool.clone())
                .build()?,
        );
    }
    let multi = MultiBamReader::new(readers)?;
    let site = Spec::new(0, SITE, SITE);
    let regions = [site.region()];
    let parts = multi.par_pileup_sites(
        &regions,
        PileupConfig::default(),
        Vec::new,
        |acc: &mut Vec<(usize, Vec<(u32, u64)>)>, col| {
            let per = (0..col.len())
                .map(|i| {
                    let s = col_sig(&col.sample(i));
                    (s.depth, s.hash)
                })
                .collect();
            acc.push((col.pos(), per));
            Ok(())
        },
    )?;
    let got: Vec<(usize, Vec<(u32, u64)>)> = parts.into_iter().flatten().collect();

    let per_sample: Vec<Vec<ColSig>> = scns
        .iter()
        .map(|s| s.expected_fetches(0, 8000, 0, &[site], true))
        .collect();
    assert_eq!(per_sample[0][0].depth as usize, P_READS, "oracle by hand");
    assert_eq!(per_sample[1][0].depth, 40, "oracle by hand");
    let expected = vec![(
        SITE,
        per_sample
            .iter()
            .map(|cols| (cols[0].depth, cols[0].hash))
            .collect::<Vec<_>>(),
    )];
    assert_eq!(
        got, expected,
        "multi par_pileup_sites: (pos, (depth, hash) per sample)"
    );
    Ok(())
}

#[test]
fn touching_regions_count_as_separate_fetches() -> io::Result<()> {
    let scn = pile_scn();
    // A holds the whole pile and `P0`; B starts right after the pile ends and holds the site.
    let a = spec(PILE_START0 + 1, PILE_END1);
    let b = spec(PILE_END1 + 1, SITE + 49);
    let exp_b = scn.expected_fetches(0, 8000, 0, &[b], true);
    let exp_a = scn.expected_fetches(0, 8000, 0, &[a], true);
    // By hand: the pile is not in B's fetch, the 300 reads at `P0` are all kept.
    assert!(exp_b.iter().all(|c| c.depth as usize == P_READS));

    let regions = [a.region(), b.region()];
    let got = reader_of(&scn, None)?
        .pileup_regions(&regions)
        .map(|col| Ok(col_sig(&col)))?;
    let (got_a, got_b): (Vec<ColSig>, Vec<ColSig>) =
        got.into_iter().partition(|c| c.pos as usize <= a.end);
    assert_columns(&got_b, &exp_b, "region B (touching, after the pile)");
    assert_columns(&got_a, &exp_a, "region A (the pile)");
    Ok(())
}

#[test]
fn touching_sites_count_as_separate_fetches() -> io::Result<()> {
    let scn = pile_scn();
    // The last base of the pile (also covered by the reads at `P0`) and the next one.
    let last = spec(PILE_END1, PILE_END1);
    let next = spec(PILE_END1 + 1, PILE_END1 + 1);
    let expected = scn.expected_fetches(0, 8000, 0, &[last, next], true);
    assert_eq!(expected.len(), 2);
    assert_eq!(expected[1].depth as usize, P_READS, "second site by hand");

    let got = sites_of(&reader_of(&scn, None)?, &[last, next])?;
    assert_columns(&got, &expected, "two touching sites");
    Ok(())
}

const LEAF_PILE_START0: usize = 20_000;
const P1_0: usize = 20_040;
const SITE_1: usize = 20_151;
const P2_0: usize = 20_950;
const SITE_2: usize = 21_001;

/// Two sites 850 bp apart in the BAI leaf `[16_384, 32_768)`; a deep pile ends before site 1.
fn two_site_scn() -> Scn {
    let mut v = Vec::new();
    background(&mut v, 2_000, 8_000);
    for _ in 0..PILE_READS {
        push(&mut v, 0, LEAF_PILE_START0, 0, m(PILE_LEN));
    }
    for _ in 0..100 {
        push(&mut v, 0, P1_0, 0, m(P_LEN));
    }
    for _ in 0..50 {
        push(&mut v, 0, P2_0, 0, m(100));
    }
    background(&mut v, 26_000, 30_000);
    Scn::build(v, 0x0DE9_7005)
}

#[test]
fn a_pile_at_one_site_does_not_affect_another_site_in_the_same_task() -> io::Result<()> {
    let scn = two_site_scn();
    let sites = [Spec::new(0, SITE_1, SITE_1), Spec::new(0, SITE_2, SITE_2)];
    let reader = reader_of(&scn, None)?;
    let tasks = reader.plan_sites(&sites.iter().map(Spec::region).collect::<Vec<_>>())?;
    assert_eq!(
        tasks.iter().map(|t| t.targets.len()).collect::<Vec<_>>(),
        vec![2],
        "the fixture must put both sites into one task"
    );

    let expected = scn.expected_fetches(0, 8000, 0, &sites, true);
    assert_eq!(
        expected.iter().map(|c| c.depth).collect::<Vec<_>>(),
        vec![100, 50],
        "oracle depths by hand"
    );
    let got = sites_of(&reader, &sites)?;
    assert_columns(&got, &expected, "two sites of one task");
    Ok(())
}

/// 33x of 100 bp reads (one every 3 bp) on `c0` from 15_000 to 70_000, far below the cap.
fn thirty_x_scn() -> Scn {
    let mut v = Vec::new();
    for pos0 in (15_000..70_000).step_by(3) {
        push(&mut v, 0, pos0, 0, m(100));
    }
    Scn::build(v, 0x0DE9_7006)
}

#[test]
fn sparse_sites_never_restart_at_the_default_cap() -> io::Result<()> {
    let scn = thirty_x_scn();
    // 0-based leaf starts 2^14 * {2, 3, 4}; each site is 5 bases into its leaf, so reads that
    // start in the previous leaf cover it.
    let sites: Vec<Spec> = [2usize, 3, 4]
        .iter()
        .map(|k| Spec::new(0, (k << 14) + 6, (k << 14) + 6))
        .collect();
    let expected = scn.expected_fetches(0, 8000, 0, &sites, true);
    assert_eq!(expected.len(), sites.len());
    assert!(expected.iter().all(|c| c.depth >= 30), "30x by hand");

    // Index flavours: BAI (2^14 leaves), CSI min_shift 14, CSI min_shift 12.
    for (idx, label) in ["BAI", "CSI14", "CSI12"].iter().enumerate() {
        let progress = Progress::new();
        let reader = ParallelReader::builder(&scn.fix.bam_path)
            .index(scn.idx[idx].clone())
            .filter(RecordFilter::all())
            .pileup_config(PileupConfig::default())
            .progress(progress.clone())
            .threads(2)
            .build()?;
        let got = sites_of(&reader, &sites)?;
        assert_columns(&got, &expected, &format!("{label} index"));
        assert_eq!(
            progress.pileup_restarts(),
            0,
            "{label} index: restarts at max_depth 8000 on 33x reads"
        );
    }
    Ok(())
}
