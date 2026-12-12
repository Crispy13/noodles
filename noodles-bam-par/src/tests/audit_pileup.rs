//! Audit round on pileup and depth (2026-12-12): contract fixes.
//!
//! * A1: `par_depth` with a token cancelled before the call returns one zero per base of the
//!   region (as a cancel during the run does) and still checks the region.
//! * A2: `plan_windows` shows the plan `par_windows` runs, whatever the reader's
//!   `PileupConfig::skip_empty`.
//!
//! The fixture is the cycle 8 batch A BAM: one 3 Mbp contig `chr1` whose reads start in
//! `1..=1_500_000`, so the second half of the contig has no reads.

use super::*;
use crate::{CancelToken, ParallelReaderBuilder, PileupConfig, tests::cycle8_batch_a::big};

fn region(s: &str) -> Region {
    s.parse().unwrap()
}

fn cancelled_reader() -> ParallelReader {
    let big = big();
    let token = CancelToken::new();
    token.cancel();
    ParallelReaderBuilder::from_source(Arc::clone(&big.source))
        .index(Arc::clone(&big.bai))
        .threads(4)
        .cancel_token(token)
        .build()
        .unwrap()
}

#[test]
fn par_depth_with_a_token_cancelled_before_the_call_gives_one_zero_per_region_base() {
    let par = cancelled_reader();
    let depth = par.par_depth(&region("chr1:1001-2000")).unwrap();
    // Spec of `par_depth`: one value per base of the region (1000 bases); windows not computed
    // because of a cancel are zero.
    assert_eq!(depth.len(), 1000);
    assert!(depth.iter().all(|&d| d == 0));
}

#[test]
fn par_depth_with_a_token_cancelled_before_the_call_clamps_the_region_to_the_contig() {
    let par = cancelled_reader();
    // The contig length comes from the header (stock noodles parse).
    let contig_len = par.header().reference_sequences()[0].length().get();
    let start = contig_len - 999;
    let depth = par
        .par_depth(&region(&format!("chr1:{start}-{}", contig_len + 500)))
        .unwrap();
    assert_eq!(depth.len(), 1000);
    assert!(depth.iter().all(|&d| d == 0));
}

#[test]
fn par_depth_with_a_token_cancelled_before_the_call_still_rejects_an_unknown_contig() {
    let par = cancelled_reader();
    let err = par.par_depth(&region("chrNope:1-100")).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
}

#[test]
fn plan_windows_lists_the_windows_par_windows_runs_when_the_reader_keeps_empty_columns() {
    // Reads on chr1 only: chr2 has no index data at all.
    let header = make_coord_sorted_header();
    let records: Vec<RecordBuf> = make_synthetic_records(false)
        .into_iter()
        .filter(|r| r.reference_sequence_id() == Some(0))
        .collect();
    let fix = TempBamFixture::create(&header, &records, true).unwrap();
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .pileup_config(PileupConfig::default().with_skip_empty(false))
        .build()
        .unwrap();
    let r = [region("chr1:1-100000"), region("chr2:1-100000")];

    let planned = par.plan_windows(Some(&r)).unwrap().len();
    // `plan_windows` documents that it shows how `par_windows` plans: the reference is the
    // number of windows `par_windows` runs.
    let run = par.par_windows(Some(&r), |_, _| Ok(())).unwrap().len();
    assert_eq!(planned, run);
}
