//! `Admission::begin_fetch`: admission of one fetch whose stream holds only the reads that
//! overlap the region, started with the region's first base.
//!
//! While the reads start at or before that base, every kept read still counts, so the end queues
//! skip pruning (see `EndQueue` in `admission.rs`). The verdicts must stay exactly htslib's.
//! Expected values come from `run_sim`, the literal port of htslib's `bam_plp` iterator in
//! `admission_suite`, run as a fresh iterator over the reads htslib's `fetch` returns for the
//! region: the mapped reads of its contig with `start0 < region_end0_exclusive &&
//! max(end0, start0 + 1) > region_start0`, in file order.
//!
//! Streams come from `admission_suite::gen_stream` (piles, zero-span reads, `tid 0 / pos 0`,
//! small and large `maxcnt`) and from `deep_stream` below, which piles more reads on a few
//! hundred bases than a `maxcnt` above 1,024, so the vector mode of the end queue drops reads.

use super::admission_suite::{Rng, SimRead, gen_stream, run_sim};
use crate::admission::{Admission, Complete, Verdict};

const SEED: u64 = 0x5EED_F17C_4000_0001;

fn cases() -> u64 {
    if cfg!(debug_assertions) { 300 } else { 3_000 }
}

/// htslib's `fetch` overlap test for the 0-based region `[lo0, hi0)` of contig `tid`.
fn fetched_by(r: &SimRead, tid: i32, lo0: i64, hi0: i64) -> bool {
    r.mapped() && r.tid == tid && r.pos < hi0 && (r.pos + r.rlen()).max(r.pos + 1) > lo0
}

/// `maxcnt` above the vector-mode threshold (1,024) and more reads than that over a few hundred
/// bases: piles at shared starts, zero-span reads, short and long spans.
fn deep_stream(rng: &mut Rng) -> (Vec<SimRead>, usize) {
    let maxcnt = rng.pick(&[1_025usize, 1_100, 1_500, 2_000]);
    let n = maxcnt + rng.range(0, 2_000) as usize;
    let tid = rng.pick(&[0, 1]);
    let mut pos = rng.range(0, 3) as i64;
    let mut reads = Vec::with_capacity(n);
    for id in 0..n {
        if rng.chance(3) {
            pos += rng.range(1, 4) as i64;
        }
        let cigar = if rng.chance(4) {
            // zero reference span: insertion or soft clip only
            vec![(rng.pick(&[1u8, 4]), rng.range(1, 20) as u32)]
        } else if rng.chance(10) {
            vec![
                (0, rng.range(1, 40) as u32),
                (2, rng.range(1, 30) as u32),
                (0, 20),
            ]
        } else {
            vec![(0, rng.range(1, 300) as u32)]
        };
        reads.push(SimRead {
            id: id as u32,
            tid,
            pos,
            flag: 0,
            cigar,
        });
    }
    (reads, maxcnt)
}

/// Picks a region of `len` bases on a contig of `reads` that some read covers.
fn region_of(rng: &mut Rng, reads: &[SimRead], len: i64) -> Option<(i32, i64, i64)> {
    let mapped: Vec<&SimRead> = reads.iter().filter(|r| r.mapped()).collect();
    if mapped.is_empty() {
        return None;
    }
    let anchor = mapped[rng.range(0, mapped.len() as u64 - 1) as usize];
    let lo0 = anchor.pos + rng.range(0, anchor.rlen().max(1) as u64 - 1) as i64;
    Some((anchor.tid, lo0, lo0 + len))
}

struct Outcome {
    got: Vec<u32>,
    expected: Vec<u32>,
    dropped: bool,
    past_floor: bool,
}

fn admit_fetch(reads: &[SimRead], maxcnt: usize, tid: i32, lo0: i64, hi0: i64) -> Outcome {
    let fetched: Vec<SimRead> = reads
        .iter()
        .filter(|r| fetched_by(r, tid, lo0, hi0))
        .cloned()
        .collect();
    let sim = run_sim(&fetched, maxcnt);
    assert!(!sim.errored, "oracle input must be sorted");

    let mut adm = Admission::new(maxcnt);
    adm.begin_fetch(tid as usize, Complete::All, lo0 as u64);
    let mut got = Vec::new();
    let mut dropped = false;
    for r in &fetched {
        let (s, e) = (r.pos as u64, (r.pos + r.rlen()) as u64);
        match adm.admit(s, e) {
            Verdict::Keep => got.push(r.id),
            Verdict::Drop => dropped = true,
            Verdict::NotKept => {}
            Verdict::Unknown => panic!("a complete stream has no unknown verdict"),
        }
    }
    Outcome {
        got,
        expected: sim.kept,
        dropped,
        past_floor: fetched.iter().any(|r| r.pos > lo0),
    }
}

/// Runs generated and deep streams over regions of `len()` bases; returns how many cases
/// dropped reads with `maxcnt` above 1,024, and how many of those had reads past the floor.
fn check_regions(len: impl Fn(&mut Rng) -> i64) -> (usize, usize) {
    let (mut deep_drops, mut deep_drops_past_floor) = (0, 0);
    for case in 0..cases() {
        let seed = SEED ^ case;
        let mut rng = Rng::new(seed);
        let (reads, maxcnt) = if case % 4 == 3 {
            deep_stream(&mut rng)
        } else {
            let (reads, maxcnt, _) = gen_stream(&mut rng);
            (reads, maxcnt)
        };
        let n = len(&mut rng);
        let Some((tid, lo0, hi0)) = region_of(&mut rng, &reads, n) else {
            continue;
        };
        let out = admit_fetch(&reads, maxcnt, tid, lo0, hi0);
        assert_eq!(
            out.got,
            out.expected,
            "seed {seed:#x}: maxcnt {maxcnt}, region tid {tid} [{lo0}, {hi0}), {} reads",
            reads.len()
        );
        if maxcnt > 1_024 && maxcnt < i32::MAX as usize && out.dropped {
            deep_drops += 1;
            deep_drops_past_floor += usize::from(out.past_floor);
        }
    }
    (deep_drops, deep_drops_past_floor)
}

#[test]
fn fetch_admission_of_a_one_base_region_matches_htslib() {
    let (deep_drops, _) = check_regions(|_| 1);
    assert!(
        deep_drops > 0,
        "no case dropped reads with maxcnt above 1,024"
    );
}

#[test]
fn fetch_admission_of_a_longer_region_matches_htslib() {
    let (deep_drops, past_floor) = check_regions(|rng| rng.range(2, 2_000) as i64);
    assert!(
        past_floor > 0,
        "no case dropped reads with maxcnt above 1,024 and had reads past the region start \
         ({deep_drops} dropped)"
    );
}

#[test]
fn a_one_base_fetch_keeps_its_end_queue_out_of_the_heap() {
    // 12,000 reads over one site at the default cap: every read starts at or before the site.
    let mut adm = Admission::new(8_000);
    adm.begin_fetch(1, Complete::All, 10_150);
    let mut kept = 0usize;
    for i in 0..12_000u64 {
        let start0 = 10_001 + i / 100;
        if adm.admit(start0, start0 + 150) == Verdict::Keep {
            kept += 1;
        }
    }
    // By hand: 120 starts of 100 reads. Starts 0..=79 keep all 8,000 reads; from start 80 on
    // only the first read at each start is kept (40 more).
    assert_eq!(kept, 8_040);
    assert!(!adm.known_uses_heap());
}
