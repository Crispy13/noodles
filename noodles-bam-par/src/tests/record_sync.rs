//! Round 14: speculative record sync finds the block after every guess, and checks each complete
//! record of a pending chain once.
//!
//! `CutSyncer::sync` moves a cut guess to the first record start at or after the first BGZF block
//! found from the guess, proven by a chain of plausible records (`chain_status`). A candidate
//! whose chain needs more data waits while blocks are added to the lookahead. The expected cuts
//! below come from stock `noodles-bam`'s linear scan of the same bytes, written by stock
//! `noodles-bam` at the default compression level and uncompressed (level 0); the expected chain
//! statuses from `chain_status` run from the start on each prefix of the data.

use std::{cell::Cell, io::Read};

use noodles_bgzf::VirtualPosition;

use super::*;
use crate::{
    block_stream::BlockSource,
    sync::{
        CHAIN_STATUS_CALLS, ChainProgress, ChainStatus, CutSyncer, FULL_RECORD_CHECKS, SyncScratch,
        chain_status, chain_status_from, next_start_candidate, quality_scores_in_range,
    },
};

const SEED: u64 = 0x5EC0_14AA_0000_0001;
const CONTIG_LEN: usize = 1_000_000;

/// A BGZF block of the fixture: its compressed offset and the uncompressed bytes before it.
#[derive(Clone, Copy, Debug)]
struct Block {
    coffset: u64,
    ustart: u64,
}

pub(super) struct Fixture {
    header: sam::Header,
    pub(super) bytes: Vec<u8>,
    /// Every BGZF block, in file order (the empty EOF block last).
    blocks: Vec<Block>,
    /// Record starts from stock `noodles-bam`'s linear scan, as linear uncompressed offsets.
    starts: Vec<u64>,
    /// The same starts as stock reports them.
    start_vpos: Vec<VirtualPosition>,
    /// Whether each record is long (one record spans several BGZF blocks).
    long: Vec<bool>,
}

fn header() -> sam::Header {
    sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(CONTIG_LEN).unwrap()),
        )
        .build()
}

/// An unaligned long read: random bases, random qualities, an `RG`, a `qs` and an `ML` array.
fn long_read(rng: &mut TestRng, i: usize) -> RecordBuf {
    let len = 150_000 + rng.gen_range(150_000);
    let seq: Vec<u8> = (0..len).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
    let qual: Vec<u8> = (0..len).map(|_| rng.gen_range(60) as u8).collect();
    let ml: Vec<u8> = (0..len / 50).map(|_| rng.gen_range(256) as u8).collect();
    let mut data = Data::default();
    data.insert(Tag::READ_GROUP, Value::from("rg1"));
    data.insert(Tag::from(*b"qs"), Value::Int32(rng.gen_range(40) as i32));
    data.insert(Tag::from(*b"ML"), Value::from(ml));
    RecordBuf::builder()
        .set_name(format!("long_{i:03}"))
        .set_flags(Flags::UNMAPPED)
        .set_sequence(Sequence::from(seq))
        .set_quality_scores(QualityScores::from(qual))
        .set_data(data)
        .build()
}

/// A mapped short read with a CIGAR and an `NM` tag.
fn short_read(rng: &mut TestRng, i: usize) -> RecordBuf {
    let len = 100 + rng.gen_range(51);
    let seq: Vec<u8> = (0..len).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
    let qual: Vec<u8> = (0..len).map(|_| rng.gen_range(42) as u8).collect();
    let mut data = Data::default();
    data.insert(Tag::EDIT_DISTANCE, Value::Int32(rng.gen_range(6) as i32));
    RecordBuf::builder()
        .set_name(format!("short_{i:03}"))
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(1 + rng.gen_range(CONTIG_LEN - 200)).unwrap())
        .set_mapping_quality(MappingQuality::new(60).unwrap())
        .set_cigar([Op::new(Kind::Match, len)].into_iter().collect())
        .set_sequence(Sequence::from(seq))
        .set_quality_scores(QualityScores::from(qual))
        .set_data(data)
        .build()
}

/// The BGZF blocks of `bytes` (each `BSIZE` from the `BC` extra subfield, `ISIZE` from the trailer).
fn bgzf_blocks(bytes: &[u8]) -> Vec<Block> {
    let mut blocks = Vec::new();
    let (mut pos, mut ustart) = (0usize, 0u64);
    while pos < bytes.len() {
        assert_eq!(
            &bytes[pos..pos + 4],
            &[31, 139, 8, 4],
            "BGZF magic at {pos}"
        );
        assert_eq!(
            u16::from_le_bytes([bytes[pos + 10], bytes[pos + 11]]),
            6,
            "XLEN at {pos}"
        );
        assert_eq!(&bytes[pos + 12..pos + 14], b"BC", "BC subfield at {pos}");
        let bsize = usize::from(u16::from_le_bytes([bytes[pos + 16], bytes[pos + 17]])) + 1;
        let isize = u32::from_le_bytes(bytes[pos + bsize - 4..pos + bsize].try_into().unwrap());
        blocks.push(Block {
            coffset: pos as u64,
            ustart,
        });
        pos += bsize;
        ustart += u64::from(isize);
    }
    assert_eq!(pos, bytes.len());
    blocks
}

fn linear(blocks: &[Block], v: VirtualPosition) -> u64 {
    let b = blocks
        .iter()
        .find(|b| b.coffset == v.compressed())
        .unwrap_or_else(|| panic!("{v:?} is not at a block start"));
    b.ustart + u64::from(v.uncompressed())
}

/// The fixture written at the default compression level.
pub(super) fn fixture() -> &'static Fixture {
    static FIX: std::sync::OnceLock<Fixture> = std::sync::OnceLock::new();
    FIX.get_or_init(|| build_fixture(None))
}

/// The same records written without compression (BGZF level 0: blocks of almost 64 KiB).
pub(super) fn fixture_level0() -> &'static Fixture {
    static FIX: std::sync::OnceLock<Fixture> = std::sync::OnceLock::new();
    FIX.get_or_init(|| build_fixture(Some(bgzf::io::writer::CompressionLevel::NONE)))
}

/// Short reads, then long reads with a few short reads between them, then short reads.
fn build_fixture(level: Option<bgzf::io::writer::CompressionLevel>) -> Fixture {
    {
        let header = header();
        let mut rng = TestRng::new(SEED);
        let mut records = Vec::new();
        let mut long = Vec::new();
        for i in 0..40 {
            records.push(short_read(&mut rng, i));
            long.push(false);
        }
        for i in 0..14 {
            records.push(long_read(&mut rng, i));
            long.push(true);
            if i % 4 == 3 {
                for j in 0..3 {
                    records.push(short_read(&mut rng, 100 + 10 * i + j));
                    long.push(false);
                }
            }
        }
        for i in 0..40 {
            records.push(short_read(&mut rng, 200 + i));
            long.push(false);
        }

        let mut builder = bgzf::io::writer::Builder::default();
        if let Some(level) = level {
            builder = builder.set_compression_level(level);
        }
        let mut writer = noodles_bam::io::Writer::from(builder.build_from_writer(Vec::new()));
        writer.write_header(&header).unwrap();
        for rec in &records {
            writer.write_alignment_record(&header, rec).unwrap();
        }
        let bytes = writer.into_inner().finish().unwrap();
        let blocks = bgzf_blocks(&bytes);

        let mut reader = noodles_bam::io::Reader::new(Cursor::new(&bytes));
        reader.read_header().unwrap();
        let mut start_vpos = Vec::new();
        let mut rec = Record::default();
        loop {
            let v = reader.get_ref().virtual_position();
            if reader.read_record(&mut rec).unwrap() == 0 {
                break;
            }
            start_vpos.push(v);
        }
        assert_eq!(start_vpos.len(), records.len());
        let starts = start_vpos.iter().map(|&v| linear(&blocks, v)).collect();
        Fixture {
            header,
            bytes,
            blocks,
            starts,
            start_vpos,
            long,
        }
    }
}

fn eof_vpos(file_len: u64) -> VirtualPosition {
    VirtualPosition::new(file_len, 0).unwrap()
}

/// The cut stock implies for `guess`: the first record start at or after the first block that
/// starts at or after `guess`, as an index into the records.
fn expected_record(fix: &Fixture, guess: u64) -> Option<usize> {
    let block = fix.blocks.iter().find(|b| b.coffset >= guess)?;
    fix.starts.iter().position(|&s| s >= block.ustart)
}

#[test]
fn the_fixture_has_long_records_over_several_bgzf_blocks() {
    let fix = fixture();
    let max_blocks = (0..fix.starts.len() - 1)
        .filter(|&i| fix.long[i])
        .map(|i| {
            fix.blocks
                .iter()
                .filter(|b| b.ustart > fix.starts[i] && b.ustart < fix.starts[i + 1])
                .count()
        })
        .min()
        .unwrap();
    assert!(
        max_blocks >= 2,
        "a long record spans only {max_blocks} block starts"
    );
}

/// Syncs guesses spread over the records of `fix` and returns `(checked, wrong)`, each wrong one
/// as `(guess, expected record start, what the sync returned)`.
fn check_cuts(fix: &Fixture, n_guesses: u64) -> (usize, Vec<(u64, u64, Option<u64>)>) {
    let source = BlockSource::from_custom(Arc::new(fix.bytes.clone()));
    let syncer = CutSyncer::new(&fix.header, &source, None);
    let mut scratch = SyncScratch::new();
    let file_len = fix.bytes.len() as u64;
    let first = fix.start_vpos[0].compressed() + 1;
    let step = ((file_len - first) / n_guesses).max(1) | 1;
    let n = fix.starts.len();
    let (mut checked, mut wrong) = (0, Vec::new());
    let mut guess = first;
    while guess < file_len {
        // Leave out the tail: there the chain rules for the end of the data apply.
        if let Some(want) = expected_record(fix, guess).filter(|&i| i + 3 < n) {
            let got = syncer
                .sync(&mut scratch, guess, file_len, eof_vpos(file_len))
                .unwrap()
                .map(|v| linear(&fix.blocks, v));
            if got != Some(fix.starts[want]) {
                wrong.push((guess, fix.starts[want], got));
            }
            checked += 1;
        }
        guess += step;
    }
    (checked, wrong)
}

#[test]
fn every_cut_is_the_first_record_start_stock_finds_after_the_guessed_block() {
    let (checked, wrong) = check_cuts(fixture(), 300);
    assert!(checked > 200, "only {checked} guesses checked");
    assert!(
        wrong.is_empty(),
        "{} of {checked} wrong: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(5)]
    );
}

#[test]
fn every_cut_in_an_uncompressed_bgzf_file_is_the_first_record_start_stock_finds() {
    let fix = fixture_level0();
    let (checked, wrong) = check_cuts(fix, 150);
    assert!(checked > 100, "only {checked} guesses checked");
    assert!(
        wrong.is_empty(),
        "{} of {checked} wrong: {:?}",
        wrong.len(),
        &wrong[..wrong.len().min(5)]
    );
}

#[test]
fn guesses_just_past_a_block_start_in_an_uncompressed_bgzf_file_get_their_cuts() {
    // With blocks of almost 64 KiB, a guess just past a block start is nearly a block before the
    // next block, whose own block and the header after it must still be read.
    let fix = fixture_level0();
    let source = BlockSource::from_custom(Arc::new(fix.bytes.clone()));
    let syncer = CutSyncer::new(&fix.header, &source, None);
    let mut scratch = SyncScratch::new();
    let file_len = fix.bytes.len() as u64;
    let n = fix.starts.len();
    let mut checked = 0;
    for b in fix.blocks.iter().take(fix.blocks.len() - 1) {
        for k in [1, 2, 8, 17, 18, 19, 25, 26, 27, 64, 100] {
            let guess = b.coffset + k;
            let Some(want) = expected_record(fix, guess).filter(|&i| i + 3 < n) else {
                continue;
            };
            let got = syncer
                .sync(&mut scratch, guess, file_len, eof_vpos(file_len))
                .unwrap()
                .map(|v| linear(&fix.blocks, v));
            assert_eq!(
                got,
                Some(fix.starts[want]),
                "guess {guess} ({k} past a block start)"
            );
            checked += 1;
        }
        if checked >= 120 {
            break;
        }
    }
    assert!(checked >= 100, "only {checked} guesses checked");
}

#[test]
fn a_guess_whose_next_two_blocks_end_past_the_read_window_gets_its_cut() {
    // The block search reads 2 x 64 KiB from the guess. Take a guess so far before a large block
    // that the block after it ends past that window.
    let fix = fixture();
    let (bi, guess) = (0..fix.blocks.len() - 3)
        .filter(|&bi| fix.blocks[bi].coffset > fix.start_vpos[0].compressed())
        .find_map(|bi| {
            let guess = fix.blocks[bi].coffset + 1;
            (fix.blocks[bi + 3].coffset - guess > 2 * 65_536).then_some((bi, guess))
        })
        .expect("a block followed by two large ones");
    let want = expected_record(fix, guess).unwrap();
    assert!(want + 3 < fix.starts.len());

    let source = BlockSource::from_custom(Arc::new(fix.bytes.clone()));
    let syncer = CutSyncer::new(&fix.header, &source, None);
    let file_len = fix.bytes.len() as u64;
    let got = syncer
        .sync(&mut SyncScratch::new(), guess, file_len, eof_vpos(file_len))
        .unwrap()
        .map(|v| linear(&fix.blocks, v));
    assert_eq!(got, Some(fix.starts[want]), "guess {guess} in block {bi}");
}

#[test]
fn a_sync_inside_a_long_record_checks_each_record_of_the_chain_once() {
    let fix = fixture();
    let source = BlockSource::from_custom(Arc::new(fix.bytes.clone()));
    let syncer = CutSyncer::new(&fix.header, &source, None);
    let file_len = fix.bytes.len() as u64;
    // A long record followed by two more long records: the chain that proves the cut is two long
    // records, the second of which arrives one block at a time.
    let i = (0..fix.starts.len() - 2)
        .find(|&i| fix.long[i] && fix.long[i + 1] && fix.long[i + 2])
        .expect("three long records in a row");
    let guess = fix.start_vpos[i].compressed() + 1;
    assert_eq!(expected_record(fix, guess), Some(i + 1));

    let mut scratch = SyncScratch::new();
    let before = FULL_RECORD_CHECKS.with(Cell::get);
    let got = syncer
        .sync(&mut scratch, guess, file_len, eof_vpos(file_len))
        .unwrap()
        .map(|v| linear(&fix.blocks, v));
    let checks = FULL_RECORD_CHECKS.with(Cell::get) - before;
    assert_eq!(got, Some(fix.starts[i + 1]));
    assert!(
        checks <= 3,
        "{checks} complete records checked for a chain of 2 records"
    );
}

#[test]
fn a_sync_inside_a_long_record_checks_only_offsets_whose_block_size_can_be_in_range() {
    // Inside a long record, only the record heads and a few payload bytes are 0 or 1, the fourth
    // byte of any `block_size` up to 16 MiB; the chain check runs at those offsets only.
    let fix = fixture();
    let source = BlockSource::from_custom(Arc::new(fix.bytes.clone()));
    let syncer = CutSyncer::new(&fix.header, &source, None);
    let file_len = fix.bytes.len() as u64;
    let i = (0..fix.starts.len() - 2)
        .find(|&i| fix.long[i] && fix.long[i + 1] && fix.long[i + 2])
        .expect("three long records in a row");
    let guess = fix.start_vpos[i].compressed() + 1;
    let first_block = fix.blocks.iter().position(|b| b.coffset >= guess).unwrap();
    let scanned = fix.starts[i + 1] - fix.blocks[first_block].ustart;
    assert!(
        scanned > 100_000,
        "the cut is only {scanned} bytes after the guessed block"
    );

    let mut scratch = SyncScratch::new();
    let before = CHAIN_STATUS_CALLS.with(Cell::get);
    let got = syncer
        .sync(&mut scratch, guess, file_len, eof_vpos(file_len))
        .unwrap()
        .map(|v| linear(&fix.blocks, v));
    let calls = CHAIN_STATUS_CALLS.with(Cell::get) - before;
    assert_eq!(got, Some(fix.starts[i + 1]));

    // Naive count of the offsets up to the cut whose fourth byte is 0 or 1 (the fixture's
    // qualities go down to 0, so a few percent of the payload), plus a few calls for chains
    // resumed as blocks arrive.
    let buf = inflated(fix);
    let from = fix.blocks[first_block].ustart as usize;
    let to = fix.starts[i + 1] as usize;
    let candidates = (from..=to).filter(|&u| buf[u + 3] <= 1).count();
    assert!(
        calls <= candidates + 100,
        "{calls} chain checks to scan {scanned} bytes to the cut, {candidates} offsets with a \
         plausible fourth byte"
    );
}

/// The fixture's uncompressed BGZF payload (header and records), inflated by stock `noodles-bgzf`.
fn inflated(fix: &Fixture) -> Vec<u8> {
    let mut out = Vec::new();
    bgzf::io::Reader::new(Cursor::new(&fix.bytes))
        .read_to_end(&mut out)
        .unwrap();
    out
}

/// Feeds `buf` to [`chain_status_from`] in prefixes growing by `step` from `start`, keeping the
/// progress, and checks each status against [`chain_status`] from the start on the same prefix;
/// the last prefix is the whole buffer, given once with `reached_end` false and once true.
fn assert_resumes_like_from_scratch(buf: &[u8], start: usize, step: usize, contigs: &[usize]) {
    let mut progress = ChainProgress::new(start);
    let mut len = start;
    loop {
        len = (len + step).min(buf.len());
        let at_end = len == buf.len();
        for reached_end in [false, true] {
            if reached_end && !at_end {
                continue;
            }
            let mut p = progress;
            let got = chain_status_from(&buf[..len], &mut p, contigs, reached_end);
            let want = chain_status(&buf[..len], start, contigs, reached_end);
            assert_eq!(
                got, want,
                "start {start}, prefix {len}, step {step}, reached_end {reached_end}"
            );
            if !reached_end {
                progress = p;
            }
        }
        let status = chain_status(&buf[..len], start, contigs, false);
        if at_end || status != ChainStatus::NeedMore {
            break;
        }
    }
}

#[test]
fn a_resumed_chain_check_gives_what_a_check_from_the_start_gives() {
    let fix = fixture();
    let buf = inflated(fix);
    let contigs = [CONTIG_LEN];
    let steps = [65_280, 30_011, 9_973, 997];
    let mut rng = TestRng::new(SEED ^ 0x0BAD_5EED);

    // True record starts (every short one, every other long one).
    let mut n_true = 0;
    for (i, &s) in fix.starts.iter().enumerate() {
        if fix.long[i] && i % 2 == 1 {
            continue;
        }
        let step = steps[i % steps.len()];
        assert_resumes_like_from_scratch(&buf, s as usize, step, &contigs);
        n_true += 1;
    }
    // Random offsets inside the records.
    for k in 0..300 {
        let off = fix.starts[0] as usize + rng.gen_range(buf.len() - fix.starts[0] as usize);
        assert_resumes_like_from_scratch(&buf, off, steps[k % steps.len()], &contigs);
    }
    // Random bytes with a plausible block size and head copied from a real record at a few spots.
    let mut garbage: Vec<u8> = (0..200_000).map(|_| rng.gen_range(256) as u8).collect();
    let head = &buf[fix.starts[0] as usize..fix.starts[0] as usize + 64];
    for k in 0..8 {
        let at = 20_000 * k + rng.gen_range(1_000);
        garbage[at..at + 64].copy_from_slice(head);
        for step in steps {
            assert_resumes_like_from_scratch(&garbage, at, step, &contigs);
        }
    }
    for k in 0..100 {
        let off = rng.gen_range(garbage.len());
        assert_resumes_like_from_scratch(&garbage, off, steps[k % steps.len()], &contigs);
    }
    assert!(n_true > 90, "only {n_true} true starts checked");
}

/// Walks `buf[from..end]` as the scan of `sync_bam_record_at` does and checks every offset
/// against [`chain_status`] from that offset: each skipped offset is `Invalid` for both values of
/// `reached_end`, so every offset the chain check does not reject is visited. Returns the number
/// of offsets visited.
fn assert_skips_only_rejected_offsets(
    buf: &[u8],
    from: usize,
    end: usize,
    contigs: &[usize],
) -> usize {
    let mut visited = 0;
    let mut u = from;
    loop {
        let next = next_start_candidate(buf, u, end);
        assert!(
            next >= u && next <= end,
            "candidate {next} outside {u}..={end}"
        );
        for s in u..next {
            for reached_end in [false, true] {
                assert_eq!(
                    chain_status(buf, s, contigs, reached_end),
                    ChainStatus::Invalid,
                    "skipped offset {s} (from {from}, buffer {}, reached_end {reached_end})",
                    buf.len()
                );
            }
        }
        if next >= end {
            return visited;
        }
        visited += 1;
        u = next + 1;
    }
}

#[test]
fn the_record_start_scan_skips_only_offsets_a_chain_check_rejects() {
    let fix = fixture();
    let buf = inflated(fix);
    let contigs = [CONTIG_LEN];
    let mut rng = TestRng::new(SEED ^ 0x5CA0_0015);

    // The fixture's records: the short-read part, record heads, long-read payload, the end.
    let first = fix.starts[0] as usize;
    let long_i = fix.long.iter().position(|&l| l).unwrap();
    let long = fix.starts[long_i] as usize;
    let mut checked = 0;
    for (from, len) in [
        (0, 70_000),
        (first, 70_000),
        (long - 1_000, 70_000),
        (long + 100_000, 70_000),
        (buf.len() - 70_000, 70_000),
    ] {
        let end = (from + len).min(buf.len());
        checked += assert_skips_only_rejected_offsets(&buf, from, end, &contigs);
        // The same range in a buffer cut just after it, so the last offsets lack their
        // `block_size` bytes.
        for cut in 0..5 {
            let short = &buf[..(end + cut).min(buf.len())];
            assert_skips_only_rejected_offsets(short, from, end.min(short.len()), &contigs);
        }
    }
    // Random bytes, with zeros and ones as frequent as in record heads.
    for _ in 0..20 {
        let n = 1 + rng.gen_range(5_000);
        let junk: Vec<u8> = (0..n)
            .map(|_| match rng.gen_range(4) {
                0 => 0,
                1 => 1,
                _ => rng.gen_range(256) as u8,
            })
            .collect();
        let from = rng.gen_range(n);
        assert_skips_only_rejected_offsets(&junk, from, n, &contigs);
    }
    assert!(checked > 1_000, "only {checked} candidates visited");
}

#[test]
fn the_quality_check_by_chunks_gives_what_a_byte_loop_gives() {
    let naive = |q: &[u8]| q.iter().all(|&b| b <= 93);
    let mut rng = TestRng::new(SEED ^ 0x9A11_0093);
    assert!(quality_scores_in_range(&[]));
    for len in [1, 2, 31, 32, 33, 4095, 4096, 4097, 8192, 8193, 20_000] {
        let good: Vec<u8> = (0..len).map(|_| rng.gen_range(94) as u8).collect();
        assert!(quality_scores_in_range(&good), "len {len}");
        // One bad byte at the edges of the slice and of each 4 KiB chunk, and at random places.
        let mut spots = vec![0, len - 1, len / 2];
        for edge in (4096..len).step_by(4096) {
            spots.extend([edge - 1, edge, edge + 1]);
        }
        spots.extend((0..8).map(|_| rng.gen_range(len)));
        for &at in spots.iter().filter(|&&at| at < len) {
            for bad in [94u8, 0x7f, 0xff] {
                let mut q = good.clone();
                q[at] = bad;
                assert_eq!(
                    quality_scores_in_range(&q),
                    naive(&q),
                    "len {len}, {bad} at {at}"
                );
                assert!(!quality_scores_in_range(&q));
            }
        }
    }
    for _ in 0..200 {
        let len = rng.gen_range(10_000);
        let q: Vec<u8> = (0..len)
            .map(|_| {
                if rng.gen_range(500) == 0 {
                    rng.gen_range(256) as u8
                } else {
                    rng.gen_range(94) as u8
                }
            })
            .collect();
        assert_eq!(quality_scores_in_range(&q), naive(&q), "len {len}");
    }
}
