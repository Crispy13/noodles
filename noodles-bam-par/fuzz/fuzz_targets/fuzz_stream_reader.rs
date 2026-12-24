//! `StreamReader`, `io::Reader` and `ParallelReader::records` give the records stock
//! `noodles_bam::io::Reader` gives, also on damaged files.
//!
//! The fuzz input describes a BAM file (records, BGZF block sizes, compression level, sorted or
//! not), one kind of damage (to the BGZF file, or to one record inside its blocks), and the
//! `StreamReader` settings (threads, batch size, read-ahead).
//! The stock reader gives the header, the records up to its first error, and that error. Then:
//!
//! - `StreamReader` must open when stock reads the header, with an equal header, give the same
//!   records through `read_record` (the in-place decoder) and, as raw bytes equal to the spec
//!   framing of the file, through `read_raw_record`, and fail where stock fails. It does not
//!   promise stock's error kinds, so only that an error happens is compared.
//! - `io::Reader` is a drop-in for the stock reader: the same header, records and error kinds,
//!   with the default `bgzf::Reader` and with one of fuzz-chosen threads and read-ahead.
//! - `ParallelReader::records`, without an index and in small chunks, so that most of them start
//!   at a record start that it had to find, gives the same records, and fails where stock fails
//!   (`common::check_sequential`).
//!
//! The three documented differences of this crate's BGZF reading are allowed: where the file ends
//! inside a block header, stock reports a clean end and both readers here an error
//! (`UnexpectedEof` for `io::Reader`); bytes without the BGZF magic whose size field runs past
//! the end are `UnexpectedEof` for stock and `InvalidData` for `io::Reader`; a block that
//! inflates to fewer bytes than its size field says always fails here, but not in stock
//! (`common::for_stock`).

#![no_main]

#[path = "common.rs"]
mod common;

use std::{
    io::{self, Cursor},
    sync::Arc,
};

use libfuzzer_sys::{
    arbitrary::{Result, Unstructured},
    fuzz_target,
};
use noodles_bam::{self as bam, Record};
use noodles_bam_par::{ParallelReaderBuilder, PlanConfig, RawRecord, StreamReader, bgzf as pbgzf};
use noodles_sam as sam;

/// What a reader gave: the header (or the error kind of reading it), the records, and the error
/// kind that ended the records, if any.
#[derive(Debug)]
struct Read {
    header: std::result::Result<sam::Header, io::ErrorKind>,
    records: Vec<Record>,
    end: Option<io::ErrorKind>,
}

/// Reads the records until the end or the first error.
fn drain(
    header: io::Result<sam::Header>,
    mut next: impl FnMut(&mut Record) -> io::Result<usize>,
) -> Read {
    let header = match header {
        Ok(h) => h,
        Err(e) => {
            return Read {
                header: Err(e.kind()),
                records: Vec::new(),
                end: None,
            };
        }
    };
    let mut records = Vec::new();
    loop {
        let mut record = Record::default();
        match next(&mut record) {
            Ok(0) => {
                return Read {
                    header: Ok(header),
                    records,
                    end: None,
                };
            }
            Ok(_) => records.push(record),
            Err(e) => {
                return Read {
                    header: Ok(header),
                    records,
                    end: Some(e.kind()),
                };
            }
        }
    }
}

fn run(data: &[u8]) -> Result<()> {
    let mut u = Unstructured::new(data);
    let (sizes, level) = common::block_plan(&mut u)?;
    let threads = u.int_in_range(1..=3)?;
    let batch_blocks = u.int_in_range(1..=64)?;
    let read_ahead = u.int_in_range(1..=8)?;
    let mut rng = common::Rng(u.arbitrary::<u64>()? | 1);
    let shape = common::Shape {
        sorted: u.ratio(1, 2)?,
        long_reads: u.ratio(1, 8)?,
        max_bases: 320 * 1024,
    };
    let header = common::header(shape.sorted);
    let records = common::records(&mut u, &mut rng, 200, shape)?;
    let Some(mut raw) = common::encode(&header, &records) else {
        return Ok(());
    };
    let filler = rng.filler(256);
    if u.is_empty() {
        u = Unstructured::new(&filler);
    }
    // One kind of damage: a broken record in a quarter of the files, else maybe a broken block.
    let broken = if u.ratio(1, 4)? {
        common::break_record(&mut u, &mut raw, true)?
    } else {
        None
    };
    let target = u.int_in_range(1..=16_384)?;
    let payloads = common::spec_payloads(&raw);
    let mut bytes = common::bgzf_blocks(&raw, &sizes, level);
    let damage = match broken {
        Some(broken) => broken.what,
        None => common::damage(&mut u, &mut bytes)?,
    };
    let ctx = format!(
        "damage {damage}, {threads} threads, batch_blocks {batch_blocks}, read-ahead \
         {read_ahead}, target {target}"
    );

    let (want, stock_pos) = {
        let mut r = bam::io::Reader::new(Cursor::new(common::for_stock(&bytes, damage)));
        let header = r.read_header();
        let want = drain(header, |rec| r.read_record(rec));
        (want, r.get_ref().position())
    };
    // The documented differences of this crate's BGZF reading from stock: where stock's BGZF
    // stream ended cleanly at a cut block header, this crate fails with `UnexpectedEof`
    // (`common::cut_header_at`); inside the BAM header, stock's header parser then fails with a
    // kind of its own. Where stock failed with `UnexpectedEof` at bytes without the BGZF magic,
    // this crate fails with `InvalidData` (`common::bad_header_past_end`).
    let cut = common::cut_header_at(bytes.len(), stock_pos);
    let bad = |kind: io::ErrorKind| {
        if kind == io::ErrorKind::UnexpectedEof && common::bad_header_past_end(&bytes, stock_pos) {
            io::ErrorKind::InvalidData
        } else {
            kind
        }
    };
    let want_header = match &want.header {
        Err(_) if cut => Err(io::ErrorKind::UnexpectedEof),
        other => other.as_ref().map_err(|&k| bad(k)),
    };
    let cut_end = want.header.is_ok() && want.end.is_none() && cut;
    let want_end = if cut_end {
        Some(io::ErrorKind::UnexpectedEof)
    } else {
        want.end.map(bad)
    };
    if damage == "none" {
        assert!(
            want.header.is_ok() && want.end.is_none() && want.records.len() == records.len(),
            "stock reads the whole undamaged file: {want:?}"
        );
    }

    // `io::Reader`, with the default `bgzf::Reader` and with one of fuzz-chosen threads and
    // read-ahead: the same header, records and error kinds as stock.
    for custom in [false, true] {
        let got = {
            let mut r = if custom {
                noodles_bam_par::io::Reader::from(
                    pbgzf::Builder::default()
                        .threads(threads)
                        .read_ahead_batches(read_ahead)
                        .build_from_reader(Cursor::new(&bytes))
                        .expect("build the reader"),
                )
            } else {
                noodles_bam_par::io::Reader::new(Cursor::new(&bytes))
            };
            let header = r.read_header();
            drain(header, |rec| r.read_record(rec))
        };
        assert_eq!(
            got.header.as_ref().map_err(|&k| k),
            want_header,
            "io::Reader (custom {custom}) header, {ctx}"
        );
        if let Some(i) = common::first_difference(&got.records, &want.records) {
            panic!(
                "io::Reader (custom {custom}) gave {} records, stock {}; first difference at \
                 {i}, {ctx}",
                got.records.len(),
                want.records.len()
            );
        }
        assert_eq!(got.end, want_end, "io::Reader (custom {custom}) end, {ctx}");
    }

    // `ParallelReader::records`, unindexed: the same records; an error where stock has one.
    let opened = ParallelReaderBuilder::from_source(Arc::new(bytes.clone()))
        .threads(threads)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(target))
        .build();
    assert_eq!(
        opened.is_ok(),
        want.header.is_ok(),
        "ParallelReader opens when stock reads the header, {ctx}: {:?}",
        opened.as_ref().err()
    );
    if let Ok(parallel) = opened {
        let mut iter = parallel.records();
        let got = drain(Ok(parallel.header().clone()), |rec| iter.read_record(rec));
        common::check_sequential(
            "ParallelReader::records",
            &(got.records, got.end),
            &(want.records.clone(), want.end),
            cut,
            damage == "block_size",
            &ctx,
        );
    }

    let build = || {
        StreamReader::builder()
            .threads(threads)
            .batch_blocks(batch_blocks)
            .read_ahead_batches(read_ahead)
            .build(Cursor::new(&bytes))
    };

    // `StreamReader::read_record`: the same records; an error where stock has one.
    let opened = build();
    assert_eq!(
        opened.is_ok(),
        want.header.is_ok(),
        "StreamReader opens when stock reads the header, {ctx}: {:?}",
        opened.as_ref().err()
    );
    let Ok(mut sr) = opened else {
        return Ok(());
    };
    assert_eq!(
        Ok(sr.header()),
        want.header.as_ref(),
        "StreamReader header, {ctx}"
    );
    let got = drain(Ok(sr.header().clone()), |rec| sr.read_record(rec));
    if let Some(i) = common::first_difference(&got.records, &want.records) {
        panic!(
            "StreamReader::read_record gave {} records, stock {}; first difference at {i}, {ctx}",
            got.records.len(),
            want.records.len()
        );
    }
    assert_eq!(
        got.end.is_some(),
        want_end.is_some(),
        "StreamReader::read_record ends with an error where stock does, {ctx}: {:?} {:?}",
        got.end,
        want_end
    );

    // `StreamReader::read_raw_record`: the bytes of the same records, as the spec frames them.
    let mut sr = build().expect("it opened before");
    let mut raw_records = Vec::new();
    let mut raw_end = None;
    loop {
        let mut record = RawRecord::default();
        match sr.read_raw_record(&mut record) {
            Ok(0) => break,
            Ok(_) => raw_records.push(record.as_bytes().to_vec()),
            Err(e) => {
                raw_end = Some(e.kind());
                break;
            }
        }
    }
    let want_raw: Vec<&[u8]> = payloads[..want.records.len()].to_vec();
    let got_raw: Vec<&[u8]> = raw_records.iter().map(Vec::as_slice).collect();
    if let Some(i) = common::first_difference(&got_raw, &want_raw) {
        panic!(
            "StreamReader::read_raw_record gave {} records, stock {}; first difference at {i}, \
             {ctx}",
            got_raw.len(),
            want_raw.len()
        );
    }
    assert_eq!(
        raw_end.is_some(),
        want_end.is_some(),
        "StreamReader::read_raw_record ends with an error where stock does, {ctx}: {raw_end:?} \
         {:?}",
        want_end
    );
    Ok(())
}

fuzz_target!(|data: &[u8]| {
    // Inputs too short to describe a file end early (`Unstructured` errors); nothing to check.
    let _ = run(data);
});
