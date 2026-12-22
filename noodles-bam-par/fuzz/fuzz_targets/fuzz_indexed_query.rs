//! Region queries of `io::IndexedReader` and `io::Reader` give what stock
//! `noodles_bam::io::IndexedReader` gives.
//!
//! The fuzz input describes a coordinate-sorted BAM file (records, BGZF block sizes,
//! compression level), indexed by the stock BAI indexer, then possibly damaged in one way. It
//! also gives 1-8 regions: whole contigs, open and closed intervals, ones past a contig's end
//! and unknown contigs. Each reader is opened once and queried for every region in turn, so the
//! range hints of the read-ahead are replaced while blocks of the last query are still in
//! flight. For each region, the query must fail with the same error kind as stock's, or give the
//! same records followed by the same error (if any). `query_unmapped` is checked last. The three
//! documented differences of this crate's BGZF reading are allowed: where the file ends inside a
//! block header, stock reports a clean end and ours `UnexpectedEof` (`common::cut_header_at`);
//! bytes without the BGZF magic whose size field runs past the end are `UnexpectedEof` for stock
//! and `InvalidData` for ours (`common::bad_header_past_end`); a block that inflates to fewer
//! bytes than its size field says always fails in ours, but not in stock (`common::for_stock`).
//!
//! `io::IndexedReader` reads the byte ranges of this crate's planner, which can end before
//! stock's and start before them (`IndexedReader::query` docs). So on a damaged file it may meet
//! damage that stock does not read, or the other way round. Where it differs from stock there,
//! its records must be a prefix of what stock gives on the undamaged file, and it may end
//! cleanly only with all of them.

#![no_main]

#[path = "common.rs"]
mod common;

use std::io::{self, Cursor};

use libfuzzer_sys::{
    arbitrary::{Result, Unstructured},
    fuzz_target,
};
use noodles_bam::{self as bam, Record};
use noodles_bam_par::bgzf as pbgzf;
use noodles_core::{Position, Region};
use noodles_sam as sam;

/// What a query gave: the error kind of starting it, or its records and the error kind that
/// ended them, if any.
type Outcome = std::result::Result<(Vec<Record>, Option<io::ErrorKind>), io::ErrorKind>;

fn outcome(query: io::Result<impl Iterator<Item = io::Result<Record>>>) -> Outcome {
    let query = query.map_err(|e| e.kind())?;
    let mut records = Vec::new();
    for result in query {
        match result {
            Ok(record) => records.push(record),
            Err(e) => return Ok((records, Some(e.kind()))),
        }
    }
    Ok((records, None))
}

fn position(u: &mut Unstructured<'_>, max: usize) -> Result<Position> {
    Ok(Position::new(u.int_in_range(1..=max)?).expect("pos >= 1"))
}

/// A region on a contig of the header (or, rarely, an unknown one), with positions mostly
/// where the records are, sometimes past the contig's end.
fn region(u: &mut Unstructured<'_>) -> Result<Region> {
    let (name, len) = match u.int_in_range(0..=15)? {
        15 => ("chr3", 1_000),
        11..=14 => common::CONTIGS[1],
        _ => common::CONTIGS[0],
    };
    let max = if u.ratio(7, 8)? {
        len.min(common::POSITIONS + 1_000)
    } else {
        len + 10_000
    };
    Ok(match u.int_in_range(0..=4)? {
        0 => Region::new(name, ..),
        1 => Region::new(name, position(u, max)?..),
        2 => Region::new(name, ..=position(u, max)?),
        _ => {
            let start = position(u, max)?;
            let end = if u.ratio(1, 8)? {
                position(u, max)?
            } else {
                let span = u.int_in_range(0..=20_000)?;
                start.checked_add(span).unwrap_or(start)
            };
            Region::new(name, start..=end)
        }
    })
}

fn run(data: &[u8]) -> Result<()> {
    let mut u = Unstructured::new(data);
    let (sizes, level) = common::block_plan(&mut u)?;
    let threads = u.int_in_range(1..=3)?;
    let read_ahead = u.int_in_range(1..=8)?;
    let mut rng = common::Rng(u.arbitrary::<u64>()? | 1);
    let shape = common::Shape {
        sorted: true,
        long_reads: u.ratio(1, 8)?,
        max_bases: 320 * 1024,
    };
    let header = common::header(true);
    let records = common::records(&mut u, &mut rng, 300, shape)?;
    let Some(raw) = common::encode(&header, &records) else {
        return Ok(());
    };
    let mut bytes = common::bgzf_blocks(&raw, &sizes, level);
    let Some(index) = common::bai_index(&bytes, &header) else {
        return Ok(());
    };
    let filler = rng.filler(256);
    if u.is_empty() {
        u = Unstructured::new(&filler);
    }
    let mut undamaged = bam::io::IndexedReader::new(Cursor::new(bytes.clone()), index.clone());
    undamaged
        .read_header()
        .expect("stock reads the undamaged header");
    // Damage only a quarter of the files, so most queries run on whole files.
    let damage = if u.ratio(1, 4)? {
        common::damage(&mut u, &mut bytes)?
    } else {
        "none"
    };
    let n_regions = u.int_in_range(1..=8)?;
    let regions = (0..n_regions)
        .map(|_| region(&mut u))
        .collect::<Result<Vec<_>>>()?;
    let ctx = format!("damage {damage}, {threads} threads, read-ahead {read_ahead}");
    let len = bytes.len();
    let file = bytes.clone();

    let mut stock = bam::io::IndexedReader::new(
        Cursor::new(common::for_stock(&bytes, damage)),
        index.clone(),
    );
    // A BAI, so `io::IndexedReader` takes its fast path (the chunk planner and range hints).
    let mut indexed =
        noodles_bam_par::io::IndexedReader::new(Cursor::new(bytes.clone()), index.clone());
    let mut plain = noodles_bam_par::io::Reader::new(Cursor::new(bytes.clone()));
    let decoder = |bytes| {
        pbgzf::Builder::default()
            .threads(threads)
            .read_ahead_batches(read_ahead)
            .build_from_reader(Cursor::new(bytes))
            .expect("build the reader")
    };
    let mut hinted = noodles_bam_par::io::Reader::from_bgzf(decoder(bytes.clone()));
    let mut custom = noodles_bam_par::io::Reader::from(decoder(bytes));

    let want_header = stock.read_header().map_err(|e| e.kind());
    let pos = stock.get_ref().position();
    let want_header = match want_header {
        // A cut block header inside the BAM header (`common::cut_header_at`): stock's header
        // parser fails with a kind of its own, this crate with `UnexpectedEof`.
        Err(_) if common::cut_header_at(len, pos) => Err(io::ErrorKind::UnexpectedEof),
        Err(io::ErrorKind::UnexpectedEof) if common::bad_header_past_end(&file, pos) => {
            Err(io::ErrorKind::InvalidData)
        }
        other => other,
    };
    let headers = [
        (
            "io::IndexedReader",
            indexed.read_header().map_err(|e| e.kind()),
        ),
        ("io::Reader::new", plain.read_header().map_err(|e| e.kind())),
        (
            "io::Reader::from_bgzf",
            hinted.read_header().map_err(|e| e.kind()),
        ),
        (
            "io::Reader::from",
            custom.read_header().map_err(|e| e.kind()),
        ),
    ];
    for (name, got) in headers {
        assert_eq!(got, want_header, "{name} header, {ctx}");
    }
    let Ok(_) = want_header else {
        return Ok(());
    };
    let header: &sam::Header = &header;

    for (i, region) in regions.iter().enumerate() {
        let want = outcome(stock.query(header, region).map(|q| q.records()));
        let pos = stock.get_ref().position();
        let (cut, bad) = (
            common::cut_header_at(len, pos),
            common::bad_header_past_end(&file, pos),
        );
        let got = [
            (
                "io::IndexedReader",
                outcome(indexed.query(header, region).map(|q| q.records())),
            ),
            (
                "io::Reader::new",
                outcome(plain.query(header, &index, region).map(|q| q.records())),
            ),
            (
                "io::Reader::from_bgzf",
                outcome(hinted.query(header, &index, region).map(|q| q.records())),
            ),
            (
                "io::Reader::from",
                outcome(custom.query(header, &index, region).map(|q| q.records())),
            ),
        ];
        let all = if damage == "none" {
            None
        } else {
            let all = undamaged.query(header, region).map(|q| q.records());
            outcome(all).ok().map(|(records, _)| records)
        };
        for (name, got) in got {
            if name == "io::IndexedReader"
                && let Some(all) = &all
                && complete_or_failed(&got, all)
            {
                continue;
            }
            check(
                name,
                &got,
                &want,
                cut,
                bad,
                &format!("region {i} ({region}), {ctx}"),
            );
        }
    }

    let want = outcome(stock.query_unmapped());
    let pos = stock.get_ref().position();
    let (cut, bad) = (
        common::cut_header_at(len, pos),
        common::bad_header_past_end(&file, pos),
    );
    let got = [
        ("io::IndexedReader", outcome(indexed.query_unmapped())),
        ("io::Reader::new", outcome(plain.query_unmapped(&index))),
        (
            "io::Reader::from_bgzf",
            outcome(hinted.query_unmapped(&index)),
        ),
        ("io::Reader::from", outcome(custom.query_unmapped(&index))),
    ];
    for (name, got) in got {
        check(name, &got, &want, cut, bad, &format!("unmapped, {ctx}"));
    }
    Ok(())
}

/// Whether `got` is the documented difference from `want` (`common::cut_header_at`): stock
/// stopped at a cut block header and ended cleanly (or, seeking to an offset in the empty block
/// there, failed with `InvalidInput`), where ours fails with `UnexpectedEof`.
fn cut_header_difference(got: &Outcome, want: &Outcome, cut: bool) -> bool {
    use io::ErrorKind::{InvalidInput, UnexpectedEof};
    cut && match (got, want) {
        (Ok((got, Some(UnexpectedEof))), Ok((want, None))) => got == want,
        (Err(UnexpectedEof), Ok((want, None))) => want.is_empty(),
        (Err(UnexpectedEof), Err(InvalidInput)) => true,
        _ => false,
    }
}

/// Whether a query of a damaged file gave all the records of the region, or a prefix of them and
/// then an error. A clean end with records missing is right only if stock does the same (a file
/// cut exactly between two records), which `check` compares.
fn complete_or_failed(got: &Outcome, all: &[Record]) -> bool {
    use io::ErrorKind::{InvalidData, InvalidInput, UnexpectedEof};
    match got {
        Ok((records, None)) => records == all,
        // `InvalidInput`: a seek to an offset past the data of a block, at the cut.
        Ok((records, Some(InvalidData | InvalidInput | UnexpectedEof))) => all.starts_with(records),
        _ => false,
    }
}

/// `want` with stock's `UnexpectedEof` as `InvalidData`, if stock failed at bytes without the BGZF
/// magic whose size field runs past the end (`common::bad_header_past_end`).
fn bad_header_kind(want: &Outcome, bad: bool) -> Outcome {
    use io::ErrorKind::{InvalidData, UnexpectedEof};
    match want {
        Err(UnexpectedEof) if bad => Err(InvalidData),
        Ok((records, Some(UnexpectedEof))) if bad => Ok((records.clone(), Some(InvalidData))),
        other => other.clone(),
    }
}

fn check(name: &str, got: &Outcome, want: &Outcome, cut: bool, bad: bool, ctx: &str) {
    if cut_header_difference(got, want, cut) {
        return;
    }
    let want = &bad_header_kind(want, bad);
    match (got, want) {
        (Ok((got, got_end)), Ok((want, want_end))) => {
            if let Some(i) = common::first_difference(got, want) {
                panic!(
                    "{name} gave {} records, stock {}; first difference at {i}, {ctx}",
                    got.len(),
                    want.len()
                );
            }
            assert_eq!(got_end, want_end, "{name} end of the query, {ctx}");
        }
        _ => assert_eq!(
            got.as_ref().map(|(r, e)| (r.len(), *e)),
            want.as_ref().map(|(r, e)| (r.len(), *e)),
            "{name} query, {ctx}"
        ),
    }
}

fuzz_target!(|data: &[u8]| {
    // Inputs too short to describe a file end early (`Unstructured` errors); nothing to check.
    let _ = run(data);
});
