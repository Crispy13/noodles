//! Unindexed reading syncs to record starts inside BGZF blocks; it must find every record.
//!
//! The fuzz input describes a BAM file, not its bytes: the records (fields, aux tags, read
//! lengths up to 150 kb), the BGZF block sizes and the compression level. Records past the end
//! of the input come from a generator seeded by it. The file is built with
//! stock `noodles-bam` and `noodles-bgzf`, so its CRCs are valid and the reader gets past the
//! first block. The expected records come from the spec framing of the uncompressed bytes
//! (`block_size`, then the record) and, for `par_records()`, from stock `noodles-bam`, both
//! without this crate. The file is read unindexed, with a
//! small chunk target so that most chunk starts are synced:
//!
//! - `raw_records()` and `par_records()` must give exactly the expected records, in file order;
//! - `par_filter_map_records` must give the same records, in any order.
//!
//! A `B:C` aux array holds raw fuzz bytes, so a mismatch can also be a record-like byte run
//! inside a record that the sync takes for a record start.

#![no_main]

#[path = "common.rs"]
mod common;

use std::fs;

use libfuzzer_sys::{
    arbitrary::{Result, Unstructured},
    fuzz_target,
};
use noodles_bam::{Record, RecordRef};
use noodles_bam_par::{IoMode, ParallelReader, PlanConfig, rayon::iter::ParallelIterator};
use noodles_core::Position;

/// Bases of sequence (and quality) per input, so one run stays fast; two 150 kb reads still fit,
/// which the long-chain rule of the sync needs.
const MAX_BASES: usize = 320 * 1024;
/// The most chunk cuts per file. Each cut is synced by its own forward scan, and cuts inside one
/// long record repeat the same scan (`TODO.md`), so hundreds of cuts made single runs take
/// seconds to minutes under the fuzzer's instrumentation.
const MAX_CUTS: usize = 64;

/// Every field of a record, as stock `noodles-bam` reads it, to compare records in any order.
type Key = (
    Option<Vec<u8>>,
    u16,
    Option<usize>,
    Option<usize>,
    Option<u8>,
    [Vec<u8>; 4],
    (Option<usize>, Option<usize>, i32),
);

fn key(rec: &RecordRef<'_>) -> Key {
    let id = |r: Option<std::io::Result<usize>>| r.and_then(|r| r.ok());
    let pos = |r: Option<std::io::Result<Position>>| r.and_then(|r| r.ok()).map(usize::from);
    (
        rec.name().map(|n| n.to_vec()),
        rec.flags().bits(),
        id(rec.reference_sequence_id()),
        pos(rec.alignment_start()),
        rec.mapping_quality().map(u8::from),
        [
            rec.cigar().as_ref().to_vec(),
            rec.sequence().as_ref().to_vec(),
            rec.quality_scores().as_ref().to_vec(),
            rec.data().as_ref().to_vec(),
        ],
        (
            id(rec.mate_reference_sequence_id()),
            pos(rec.mate_alignment_start()),
            rec.template_length(),
        ),
    )
}

fn run(data: &[u8]) -> Result<()> {
    let mut u = Unstructured::new(data);
    let (sizes, level) = common::block_plan(&mut u)?;
    let threads = u.int_in_range(1..=3)?;
    let target = u.int_in_range(64..=4_096)?;
    let seed = u.arbitrary::<u64>()? | 1;
    let mut rng = common::Rng(seed);

    let header = common::header(false);
    let shape = common::Shape {
        sorted: false,
        long_reads: u.ratio(1, 4)?,
        max_bases: MAX_BASES,
    };
    let records = common::records(&mut u, &mut rng, 200, shape)?;
    // Stock noodles refuses some combinations (as a SAM writer would); skip those inputs.
    let Some(raw) = common::encode(&header, &records) else {
        return Ok(());
    };
    let want = common::spec_payloads(&raw);
    assert_eq!(
        want.len(),
        records.len(),
        "the spec framing finds every written record"
    );

    let path = std::env::temp_dir().join(format!(
        "noodles_bam_par_fuzz_sync_{}.bam",
        std::process::id()
    ));
    let bgzf = common::bgzf_blocks(&raw, &sizes, level);
    let target = target.max(bgzf.len().div_ceil(MAX_CUTS));
    fs::write(&path, bgzf).expect("write the BAM");

    // The records of `par_records()` are those of stock.
    let mut stock = noodles_bam::io::Reader::from(&raw[..]);
    stock.read_header().expect("the header");
    let want_records: Vec<Record> = stock
        .records()
        .collect::<std::io::Result<_>>()
        .expect("stock reads the records");

    let mut want_keys: Vec<Key> = want
        .iter()
        .map(|p| key(&RecordRef::new(p).expect("a record has 32 bytes")))
        .collect();
    want_keys.sort();

    for mode in [IoMode::Pread, IoMode::Mmap] {
        let reader = ParallelReader::builder(&path)
            .allow_unindexed(true)
            .io_mode(mode)
            .threads(threads)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(target as u64))
            .build()
            .unwrap_or_else(|e| panic!("{mode:?}: opening a valid BAM failed: {e}"));

        let got: Vec<Vec<u8>> = reader
            .raw_records()
            .unwrap_or_else(|e| panic!("{mode:?}: planning failed: {e}"))
            .map(|r| {
                r.unwrap_or_else(|e| panic!("{mode:?}: reading failed: {e}"))
                    .as_bytes()
                    .to_vec()
            })
            .collect();
        let got: Vec<&[u8]> = got.iter().map(Vec::as_slice).collect();
        if let Some(i) = common::first_difference(&got, &want) {
            panic!(
                "{mode:?}, {threads} threads, target {target}: raw_records() gave {} records, \
                 want {}; first difference at record {i}",
                got.len(),
                want.len()
            );
        }

        let got: Vec<Record> = reader
            .par_records()
            .map(|r| r.unwrap_or_else(|e| panic!("{mode:?}: par_records() failed: {e}")))
            .collect();
        if let Some(i) = common::first_difference(&got, &want_records) {
            panic!(
                "{mode:?}, {threads} threads, target {target}: par_records() gave {} records, \
                 want {}; first difference at record {i}",
                got.len(),
                want_records.len()
            );
        }

        let mut got_keys = reader
            .par_filter_map_records(|rec| Ok(Some(key(&rec))))
            .unwrap_or_else(|e| panic!("{mode:?}: par_filter_map_records failed: {e}"));
        got_keys.sort();
        if let Some(i) = common::first_difference(&got_keys, &want_keys) {
            panic!(
                "{mode:?}, {threads} threads, target {target}: par_filter_map_records gave {} \
                 records, want {}; first difference at sorted record {i}",
                got_keys.len(),
                want_keys.len()
            );
        }
    }
    Ok(())
}

fuzz_target!(|data: &[u8]| {
    // Inputs too short to describe a file end early (`Unstructured` errors); nothing to check.
    let _ = run(data);
});
