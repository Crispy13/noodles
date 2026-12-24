//! Region queries of `io::IndexedReader`, `io::Reader` and `ParallelReader`, and the reads at the
//! end of the file, give what stock `noodles_bam::io::IndexedReader` gives.
//!
//! The fuzz input describes a coordinate-sorted BAM file (records, BGZF block sizes,
//! compression level), indexed by the stock BAI indexer, then possibly damaged in one way: the
//! BGZF file, or one record inside its blocks. It also gives 1-8 regions: whole contigs, open and closed intervals, ones past a contig's end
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
//! `io::IndexedReader` and `ParallelReader` read the byte ranges of this crate's planner, which
//! can end before stock's and start before them (`IndexedReader::query` docs). So on a damaged
//! file they may meet damage that stock does not read, or the other way round. Where one differs
//! from stock there, its records must be a prefix of what stock gives on the undamaged file, and
//! it may end cleanly only with all of them. With one broken record (`common::break_record`),
//! the records around it are still known, so what these two give is checked against the
//! undamaged file (`Broken::check`): the other records of the region must be there, unless an
//! error says that they are not.
//!
//! `ParallelReader::query_unmapped`, `par_unmapped` and `records` read from the same position to
//! the end as a stock reader does, so they must give the same records, and an error where stock
//! has one (`common::check_sequential`). Two documented differences are allowed: a start past the
//! end of a cut file is `UnexpectedEof`, also where stock gives no records and no error, and a
//! broken record that the call leaves out by its flag or contig is not checked.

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
use noodles_bam_par::{ParallelReaderBuilder, PlanConfig, RawRecord, bgzf as pbgzf};
use noodles_bgzf::{VirtualPosition, io::writer::CompressionLevel};
use noodles_core::{Position, Region};
use noodles_csi::{BinningIndex, binning_index::ReferenceSequence as _};
use noodles_sam::{self as sam, alignment::Record as _};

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

/// An outcome where it does not matter whether the query or its first record failed.
fn flat(outcome: Outcome) -> common::Records {
    outcome.unwrap_or_else(|kind| (Vec::new(), Some(kind)))
}

/// The records from `start` (the first record if `None`) to the end of the file, by stock.
fn stock_tail(bytes: &[u8], start: Option<VirtualPosition>) -> (common::Records, u64) {
    let mut reader = bam::io::Reader::new(Cursor::new(bytes));
    reader.read_header().expect("stock read this header before");
    let sought = match start {
        Some(start) => reader.get_mut().seek(start).map(drop),
        None => Ok(()),
    };
    let records = flat(outcome(sought.map(|()| reader.records())));
    (records, reader.get_ref().position())
}

/// The contig, start and end of a record, as stock reads them.
type Place = (Option<usize>, Option<Position>, Option<Position>);

fn place(record: &Record) -> io::Result<Place> {
    Ok((
        record.reference_sequence_id().transpose()?,
        record.alignment_start().transpose()?,
        record.alignment_end().transpose()?,
    ))
}

/// Where a record belongs in a sorted file.
fn sort_key((id, start, _): &Place) -> (usize, usize) {
    (id.unwrap_or(usize::MAX), start.map_or(0, usize::from))
}

/// A file with one record that `common::break_record` changed.
struct Broken {
    how: common::BrokenRecord,
    /// All the records of the undamaged file.
    all: Vec<Record>,
    /// The changed record, or `None` if stock refuses to read it.
    record: Option<Record>,
    /// Its place, if stock can tell it.
    place: Option<Place>,
    /// Its flags and contig number as stored, if its `block_size` still says where it ends.
    head: Option<(u16, i32)>,
}

impl Broken {
    /// `raw` is the uncompressed stream of the undamaged file, `broken` that of the damaged one.
    fn new(how: common::BrokenRecord, raw: &[u8], broken: &[u8]) -> Self {
        let mut reader = bam::io::Reader::from(raw);
        reader.read_header().expect("an undamaged header");
        let (all, _) = outcome(Ok(reader.records())).expect("it started");
        let payload = &broken[common::record_ranges(raw)[how.at].clone()];
        let head = (how.what != "block_size").then(|| {
            (
                u16::from_le_bytes([payload[14], payload[15]]),
                i32::from_le_bytes([payload[0], payload[1], payload[2], payload[3]]),
            )
        });
        let start = common::record_ranges(raw)[how.at].start - 4;
        let mut record = Record::default();
        let record = bam::io::Reader::from(&broken[start..])
            .read_record(&mut record)
            .is_ok()
            .then_some(record);
        let place = record.as_ref().and_then(|r| place(r).ok());
        Self {
            how,
            all,
            record,
            place,
            head,
        }
    }

    /// Whether stock refuses the changed record, and a call that leaves out records by their
    /// flags and contig number (`leaves_out`) never looks at the rest of it.
    fn is_passed_over(&self, leaves_out: impl Fn(u16, i32) -> bool) -> bool {
        self.record.is_none() && self.head.is_some_and(|(flags, id)| leaves_out(flags, id))
    }

    /// Checks a query of the damaged file against `clean`, the records of the region in the
    /// undamaged file. `sorted` is for a reader that, like htslib, relies on the order of the
    /// file and on its header: it may end at a record that sorts after the region, and it fails
    /// at a contig number that is not in the header, where stock leaves out the record.
    fn check(&self, name: &str, got: &Outcome, clean: &[Record], sorted: bool, ctx: &str) {
        use io::ErrorKind::{InvalidData, UnexpectedEof};
        let at = self.how.at;
        let Ok((got, end)) = got else {
            panic!("{name}: the query did not start: {got:?}, {ctx}");
        };
        assert!(
            matches!(end, None | Some(InvalidData | UnexpectedEof)),
            "{name}: {end:?}, {ctx}"
        );

        // `clean` without the changed record, in the parts before and after it. Equal records
        // have the same place, so all of them are in `clean` or none is.
        let mut clean = clean.iter().peekable();
        let (mut before, mut after, mut had) = (Vec::new(), Vec::new(), false);
        for (i, record) in self.all.iter().enumerate() {
            if clean.next_if_eq(&record).is_some() {
                match i.cmp(&at) {
                    std::cmp::Ordering::Less => before.push(record),
                    std::cmp::Ordering::Equal => had = true,
                    std::cmp::Ordering::Greater => after.push(record),
                }
            }
        }
        assert!(clean.next().is_none(), "the records are in file order");

        let got: Vec<&Record> = got.iter().collect();
        assert!(
            got.starts_with(&before),
            "{name}: records before the broken one are missing: {} of {}, {ctx}",
            got.len(),
            before.len()
        );
        let rest = &got[before.len()..];

        let known_contig = |place: &Place| place.0.is_none_or(|id| id < common::CONTIGS.len());
        let readable = self
            .place
            .as_ref()
            .is_some_and(|place| !sorted || known_contig(place));
        let same_place =
            readable && self.place == Some(place(&self.all[at]).expect("an undamaged record"));
        // It sorts after its neighbour now, so what follows it can be out of a reader's sight.
        let sorts_later = sorted
            && readable
            && self.all.get(at + 1).is_some_and(|next| {
                let next = place(next).expect("an undamaged record");
                self.place
                    .is_some_and(|place| sort_key(&place) > sort_key(&next))
            });

        let fits = |rest: &[&Record]| {
            if sorts_later {
                is_subsequence(rest, &after)
            } else if end.is_some() {
                after.starts_with(rest)
            } else {
                rest == after
            }
        };
        let without = fits(rest);
        // With the changed record: first, or anywhere if its place changed.
        let with = (0..rest.len())
            .take(if same_place { 1 } else { usize::MAX })
            .filter(|&i| Some(rest[i]) == self.record.as_ref())
            .any(|i| fits(&[&rest[..i], &rest[i + 1..]].concat()));

        let ok = if same_place {
            // Nothing that a query looks at changed.
            end.is_none() && if had { with } else { without }
        } else if readable {
            end.is_none() && (with || without)
        } else if had && end.is_none() {
            // A record of the region that can't be read must not be left out silently.
            with
        } else {
            with || without
        };
        assert!(
            ok,
            "{name} gave {} records and then {end:?}; the undamaged file has {} before and {} \
             after the broken one (in the region: {had}); {:?}, {:?}, {ctx}",
            got.len(),
            before.len(),
            after.len(),
            self.how,
            self.place,
        );
    }
}

/// Whether `part` is `all` without some of its elements.
fn is_subsequence(part: &[&Record], all: &[&Record]) -> bool {
    let mut all = all.iter();
    part.iter().all(|p| all.any(|a| a == p))
}

/// What `ParallelReader::query` promises for `region` where that is not what stock gives: a
/// reversed interval is an error, and a region that starts past the end of its contig is empty.
fn documented(region: &Region) -> Option<Outcome> {
    let (_, len) = *common::CONTIGS.iter().find(|(n, _)| *region.name() == *n)?;
    let start = region.interval().start().map_or(1, usize::from);
    let end = region.interval().end().map_or(usize::MAX, usize::from);
    if start > end {
        Some(Err(io::ErrorKind::InvalidInput))
    } else if start > len {
        Some(Ok((Vec::new(), None)))
    } else {
        None
    }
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
    let filler = rng.filler(256);
    if u.is_empty() {
        u = Unstructured::new(&filler);
    }
    // Break one record in a quarter of the files, and damage the blocks of another quarter, so
    // most queries run on whole files.
    let mut broken_raw = raw.clone();
    let broken = if u.ratio(1, 4)? {
        common::break_record(&mut u, &mut broken_raw, false)?
    } else {
        None
    };
    // Stored blocks have the same sizes with the broken record, so the index stays right.
    let level = match broken {
        Some(_) => CompressionLevel::NONE,
        None => level,
    };
    let mut bytes = common::bgzf_blocks(&raw, &sizes, level);
    let Some(index) = common::bai_index(&bytes, &header) else {
        return Ok(());
    };
    let mut undamaged = bam::io::IndexedReader::new(Cursor::new(bytes.clone()), index.clone());
    undamaged
        .read_header()
        .expect("stock reads the undamaged header");
    let damage = if let Some(broken) = broken {
        let whole = bytes.len();
        bytes = common::bgzf_blocks(&broken_raw, &sizes, level);
        assert_eq!(bytes.len(), whole, "the blocks keep their sizes");
        broken.what
    } else if u.ratio(1, 4)? {
        common::damage(&mut u, &mut bytes)?
    } else {
        "none"
    };
    let broken = broken.map(|how| Broken::new(how, &raw, &broken_raw));
    let target = u.int_in_range(1..=16_384)?;
    let n_regions = u.int_in_range(1..=8)?;
    let regions = (0..n_regions)
        .map(|_| region(&mut u))
        .collect::<Result<Vec<_>>>()?;
    let ctx =
        format!("damage {damage}, {threads} threads, read-ahead {read_ahead}, target {target}");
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

    // Small tasks, so that a region is read by several of them.
    let parallel = ParallelReaderBuilder::from_source(Arc::new(file.clone()))
        .index(Arc::new(bam::Index::Bai(index.clone())))
        .threads(threads)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(target))
        .build();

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
    assert_eq!(
        parallel.is_ok(),
        want_header.is_ok(),
        "ParallelReader opens when stock reads the header, {ctx}: {:?}",
        parallel.as_ref().err()
    );
    let (Ok(_), Ok(parallel)) = (want_header, parallel) else {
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
        let clean = if damage == "none" {
            None
        } else {
            let clean = undamaged.query(header, region).map(|q| q.records());
            outcome(clean).ok().map(|(records, _)| records)
        };
        let ctx = format!("region {i} ({region}), {ctx}");
        // Whether a reader with byte ranges of its own gave an allowed answer on a damaged file.
        let checked = |name: &str, got: &Outcome, sorted: bool| match (&broken, &clean) {
            (Some(broken), Some(clean)) => {
                broken.check(name, got, clean, sorted, &ctx);
                true
            }
            (None, Some(clean)) => complete_or_failed(got, clean),
            _ => false,
        };
        for (name, got) in got {
            if name == "io::IndexedReader" && checked(name, &got, false) {
                continue;
            }
            check(name, &got, &want, cut, bad, &ctx);
        }

        let name = "ParallelReader";
        let got = outcome(parallel.query(region).map(|q| q.records()));
        if let Some(want) = documented(region) {
            assert_eq!(got, want, "{name}, {ctx}");
        } else if !checked(name, &got, true) {
            check(name, &got, &want, cut, bad, &ctx);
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

    // The calls of `ParallelReader` that read on to the end of the file.
    let resized = damage == "block_size";
    let whole = common::bgzf_blocks(&raw, &sizes, level);
    let for_stock = common::for_stock(&file, damage);
    let end = VirtualPosition::new(len as u64, 0).expect("a small file");
    // What a call must give that starts at `start` and keeps the records that `keep` accepts.
    // `leaves_out` tells the others by their flags and contig number.
    let expected = |start: Option<VirtualPosition>,
                    keep: &dyn Fn(&Record) -> bool,
                    leaves_out: &dyn Fn(u16, i32) -> bool| {
        if start.is_some_and(|start| start > end) {
            return ((Vec::new(), Some(io::ErrorKind::UnexpectedEof)), false);
        }
        let ((mut records, failed), pos) = stock_tail(&for_stock, start);
        let mut want_end = failed;
        if failed.is_some()
            && broken
                .as_ref()
                .is_some_and(|b| b.is_passed_over(leaves_out))
        {
            (records, want_end) = stock_tail(&whole, start).0;
        }
        records.retain(keep);
        ((records, want_end), common::cut_header_at(len, pos))
    };

    let (want, cut) = expected(None, &|_| true, &|_, _| false);
    let got = flat(outcome(Ok(parallel.records())));
    common::check_sequential("ParallelReader::records", &got, &want, cut, resized, &ctx);

    let (want, cut) = expected(
        index.last_first_record_start_position(),
        &|r| r.flags().is_unmapped(),
        &|flags, _| flags & 0x4 == 0,
    );
    let got = flat(outcome(parallel.query_unmapped()));
    let name = "ParallelReader::query_unmapped";
    common::check_sequential(name, &got, &want, cut, resized, &ctx);

    let start = index
        .reference_sequences()
        .iter()
        .filter_map(|rs| rs.metadata().map(|m| m.end_position()))
        .max()
        .or_else(|| index.last_first_record_start_position());
    let ((mut want, want_end), cut) =
        expected(start, &|r| r.reference_sequence_id().is_none(), &|_, id| {
            id != -1
        });
    let got = parallel.par_unmapped(|_, stream| {
        let mut records = Vec::new();
        stream.for_each_raw_record(|raw, _| {
            records.push(RawRecord::from_raw_bytes(raw)?.to_bam_record()?);
            Ok(())
        })?;
        Ok(records)
    });
    let got = match got {
        Ok(chunks) => (chunks.into_iter().flatten().collect(), None),
        Err(e) => {
            // It gives all the records or none.
            want.clear();
            (Vec::new(), Some(e.kind()))
        }
    };
    let name = "ParallelReader::par_unmapped";
    common::check_sequential(name, &got, &(want, want_end), cut, resized, &ctx);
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
