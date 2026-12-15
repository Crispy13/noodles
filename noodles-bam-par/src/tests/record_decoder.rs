//! `BamRecordDecoder` reads the payload in place (no copy of its own).
//!
//! The decoder's feeder points at the caller's slice only while one decode runs. These tests
//! check that a decode reads exactly the slice it was given, and that a failed decode leaves
//! nothing behind for the next one. Expected values come from stock noodles: the stock reader run
//! over the framed payload (`cycle7_perf::legacy_raw_bytes_into_bam_record`), on payloads that
//! stock noodles read from a written BAM (`cycle7_perf::stock_payloads`). Run under ASan
//! (`scripts/verify_strict.sh --sanitizers`) or Miri (`cargo +nightly miri test --lib
//! tests::record_decoder`, with `MIRIFLAGS=-Zmiri-disable-isolation`), a read of an earlier,
//! freed slice also fails here; Miri also checks the feeder's raw pointer against the borrow it
//! came from.

use std::io;

use noodles_bam::Record;

use super::cycle7_perf::{legacy_raw_bytes_into_bam_record, stock_payloads};
use super::{
    TempBamFixture, make_coord_sorted_header, make_synthetic_records,
    make_synthetic_records_with_long_len,
};
use crate::raw_record::{BamRecordDecoder, RawRecord};

/// Payloads of the synthetic fixture (with its long read), as stock noodles reads them.
///
/// Miri cannot run libdeflate (C), so under Miri the records are encoded in memory with the same
/// encoder, without the round trip through a BAM file. Miri is also slow, so it gets the first 40
/// records (every CIGAR, flag and tag variant of the fixture) and a 4 kb long read.
fn payloads() -> io::Result<Vec<Vec<u8>>> {
    let header = make_coord_sorted_header();
    if cfg!(miri) {
        let records = make_synthetic_records_with_long_len(true, 4096);
        let long = records
            .iter()
            .filter(|r| r.name().is_some_and(|n| n == "long_multi_block_read"));
        return records
            .iter()
            .take(40)
            .chain(long)
            .map(|r| RawRecord::from_alignment_record(&header, r).map(RawRecord::into_vec))
            .collect();
    }
    let records = make_synthetic_records(true);
    let fix = TempBamFixture::create(&header, &records, false)?;
    stock_payloads(&fix.bam_path)
}

fn stock(raw: &[u8]) -> io::Result<Record> {
    let mut want = Record::default();
    legacy_raw_bytes_into_bam_record(raw, &mut want)?;
    Ok(want)
}

#[test]
fn a_decode_reads_only_the_slice_it_was_given() -> io::Result<()> {
    let payloads = payloads()?;
    assert!(payloads.len() > 3, "the fixture must have several records");
    let mut dec = BamRecordDecoder::default();
    let mut dst = Record::default();
    // Every payload lives in its own buffer, which is freed right after its decode; the next
    // decode (into the same record, and an owned one) must equal stock on its own bytes only.
    for (i, raw) in payloads.iter().enumerate() {
        let own: Vec<u8> = raw.clone();
        dec.decode_into(&own, &mut dst)?;
        drop(own);
        assert!(dst == stock(raw)?, "decode_into differs at record {i}");
        let own: Vec<u8> = raw.clone();
        let owned = dec.decode_owned(&own)?;
        drop(own);
        assert!(owned == stock(raw)?, "decode_owned differs at record {i}");
    }
    Ok(())
}

#[test]
fn a_failed_decode_leaves_the_next_decode_unaffected() -> io::Result<()> {
    let payloads = payloads()?;
    let good = &payloads[3];
    // Cut inside the read name: stock's validation rejects it (a cut of only the last byte can
    // still validate, so it would not test a failure).
    let truncated = good[..32].to_vec();
    let mut dec = BamRecordDecoder::default();
    let mut dst = Record::default();

    let got = dec
        .decode_into(&truncated, &mut dst)
        .expect_err("a truncated payload must fail");
    let want = legacy_raw_bytes_into_bam_record(&truncated, &mut Record::default())
        .expect_err("stock must fail on the truncated payload");
    assert_eq!(got.kind(), want.kind(), "{got} vs {want}");
    assert_eq!(got.to_string(), want.to_string());

    dec.decode_into(good, &mut dst)?;
    assert!(dst == stock(good)?, "the decode after the failure differs");
    Ok(())
}
