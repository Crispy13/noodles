//! Input builders shared by the fuzz targets that need valid BGZF or BAM input.
//!
//! Random bytes almost never form a BGZF block whose CRC32 matches, so a target that reads the
//! fuzz input as a BGZF file stops at the first block. These helpers build real files from the
//! fuzz input instead, with stock `noodles-bam` and `noodles-bgzf`: BAM records with fuzz-chosen
//! fields (the rest drawn from a generator seeded by the input), BGZF blocks of fuzz-chosen
//! sizes, a BAI from the stock indexer, and one fuzz-chosen kind of damage: to the BGZF file
//! ([`damage`]), or to one BAM record before it is compressed ([`break_record`]).

// Each target includes this file with `#[path]` and uses only some of it.
#![allow(dead_code)]

use std::{
    io::{self, Cursor, Write},
    num::NonZero,
    ops::Range,
};

use libdeflater::Decompressor;
use libfuzzer_sys::arbitrary::{Result, Unstructured};
use noodles_bam::{
    self as bam, bai,
    index::{Format as IndexFormat, Indexer},
};
use noodles_bgzf::io::writer::{Builder, CompressionLevel};
use noodles_core::Position;
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles_sam::{
    self as sam,
    alignment::{
        Record as _,
        io::Write as _,
        record::{
            Flags, MappingQuality,
            cigar::{Op, op::Kind},
            data::field::Tag,
        },
        record_buf::{
            Cigar, Data, QualityScores, RecordBuf, Sequence,
            data::field::{Value, value::Array},
        },
    },
    header::record::value::{
        Map,
        map::{
            ReferenceSequence,
            header::{Header as HeaderRecord, sort_order::COORDINATE, tag::SORT_ORDER},
        },
    },
};

/// The most uncompressed bytes in one BGZF block (what stock writers put in one).
pub const MAX_BLOCK_DATA: usize = 65_280;
/// The most blocks in one file. Unindexed planning syncs each chunk start by scanning forward
/// block by block, so tens of thousands of 1-byte blocks around one long record made a single
/// run take over 30 s under the fuzzer's instrumentation (0.5 s without it).
pub const MAX_BLOCKS: usize = 1_024;

/// The contigs of the header: one long, one short (alignments may run past its end).
pub const CONTIGS: [(&str, usize); 2] = [("chr1", 1_000_000), ("chr2", 5_000)];
/// Alignments start in the first 100 kb of a contig, so that region queries find records.
pub const POSITIONS: usize = 100_000;

/// Reads up to 8 block sizes (1..=[`MAX_BLOCK_DATA`]) and a compression level from `u`.
pub fn block_plan(u: &mut Unstructured<'_>) -> Result<(Vec<usize>, CompressionLevel)> {
    let n = u.int_in_range(1..=8)?;
    let mut sizes = Vec::with_capacity(n);
    for _ in 0..n {
        // Mostly small blocks, so that records cross block edges often.
        let size = if u.ratio(1, 4)? {
            u.int_in_range(1..=MAX_BLOCK_DATA)?
        } else {
            u.int_in_range(1..=2_048)?
        };
        sizes.push(size);
    }
    let level = match u.int_in_range(0..=2)? {
        0 => CompressionLevel::NONE,
        1 => CompressionLevel::FAST,
        _ => CompressionLevel::default(),
    };
    Ok((sizes, level))
}

/// Compresses `data` into BGZF blocks holding `sizes[0]`, `sizes[1]`, ... bytes (cycling
/// through `sizes`, each raised to at least `data.len() / MAX_BLOCKS`), then the EOF marker.
pub fn bgzf_blocks(data: &[u8], sizes: &[usize], level: CompressionLevel) -> Vec<u8> {
    let mut writer = Builder::default()
        .set_compression_level(level)
        .build_from_writer(Vec::new());
    let min_size = data.len().div_ceil(MAX_BLOCKS).max(1);
    let mut rest = data;
    for &size in sizes.iter().cycle() {
        if rest.is_empty() {
            break;
        }
        let size = size.clamp(min_size, MAX_BLOCK_DATA);
        let (block, tail) = rest.split_at(size.min(rest.len()));
        // A block is at most `MAX_BLOCK_DATA` bytes and starts empty, so it is written whole
        // and `flush` ends it.
        writer.write_all(block).expect("write to a Vec");
        writer.flush().expect("write to a Vec");
        rest = tail;
    }
    writer.finish().expect("write to a Vec")
}

/// The `(start, end)` byte ranges of the BGZF blocks of `bgzf`, read from their `BSIZE`.
pub fn block_ranges(bgzf: &[u8]) -> Vec<(usize, usize)> {
    let mut ranges = Vec::new();
    let mut start = 0;
    while start + 18 <= bgzf.len() {
        let bsize = usize::from(u16::from_le_bytes([bgzf[start + 16], bgzf[start + 17]])) + 1;
        let end = start + bsize;
        if end > bgzf.len() {
            break;
        }
        ranges.push((start, end));
        start = end;
    }
    ranges
}

/// The length of the BGZF EOF marker block.
const EOF_BLOCK_LEN: usize = 28;

/// Damages `bgzf` in one fuzz-chosen way (at least half the inputs are left whole) and names it.
pub fn damage(u: &mut Unstructured<'_>, bgzf: &mut Vec<u8>) -> Result<&'static str> {
    if bgzf.is_empty() {
        return Ok("none");
    }
    let ranges = block_ranges(bgzf);
    Ok(match u.int_in_range(0..=9)? {
        5 => {
            let at = u.int_in_range(0..=bgzf.len() - 1)?;
            bgzf.truncate(at);
            "truncated"
        }
        6 if !ranges.is_empty() => {
            // CRC32 is the 8th to 5th byte from a block's end.
            let (_, end) = ranges[u.choose_index(ranges.len())?];
            bgzf[end - 8] ^= 1 << u.int_in_range(0..=7)?;
            "crc flipped"
        }
        7 if !ranges.is_empty() => {
            let (start, end) = ranges[u.choose_index(ranges.len())?];
            let (lo, hi) = (start + 18, end - 8);
            if lo >= hi {
                return Ok("none");
            }
            let at = u.int_in_range(lo..=hi - 1)?;
            bgzf[at] ^= u.int_in_range(1..=255)?;
            "deflate data corrupted"
        }
        8 if bgzf.len() >= EOF_BLOCK_LEN => {
            bgzf.truncate(bgzf.len() - EOF_BLOCK_LEN);
            "eof marker dropped"
        }
        9 => {
            let n = u.int_in_range(1..=64)?;
            let tail = u.bytes(n.min(u.len()))?.to_vec();
            bgzf.extend_from_slice(&tail);
            "garbage appended"
        }
        _ => "none",
    })
}

/// A header with [`CONTIGS`], sorted by coordinate if `sorted`.
pub fn header(sorted: bool) -> sam::Header {
    let mut builder = sam::Header::builder();
    if sorted {
        let map = Map::<HeaderRecord>::builder()
            .insert(SORT_ORDER, COORDINATE)
            .build()
            .expect("a valid header record");
        builder = builder.set_header(map);
    }
    for (name, len) in CONTIGS {
        builder = builder.add_reference_sequence(
            name,
            Map::<ReferenceSequence>::new(NonZero::new(len).expect("non-zero length")),
        );
    }
    builder.build()
}

/// A small xorshift generator for bulk bytes (bases, qualities, names), seeded by the fuzzer.
pub struct Rng(pub u64);

impl Rng {
    pub fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    pub fn pick(&mut self, set: &[u8]) -> u8 {
        set[(self.next() % set.len() as u64) as usize]
    }

    pub fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }

    /// `n` bytes to draw from once the fuzz input is used up. An empty `Unstructured` gives the
    /// lowest value of every range (no damage, 0 records, the first choice), so what is drawn
    /// after the records would hardly ever vary.
    pub fn filler(&mut self, n: usize) -> Vec<u8> {
        (0..n).map(|_| self.next() as u8).collect()
    }
}

/// A CIGAR whose query length is `len`: query-consuming ops with reference-only ops between
/// them, and soft clips at the ends.
fn cigar(u: &mut Unstructured<'_>, rng: &mut Rng, len: usize) -> Result<Cigar> {
    let mut ops = Vec::new();
    let mut rest = len;
    if rest > 1 && u.ratio(1, 4)? {
        let clip = 1 + rng.below(rest - 1);
        ops.push(Op::new(Kind::SoftClip, clip));
        rest -= clip;
    }
    let n_ops = u.int_in_range(1..=6)?;
    for i in 0..n_ops {
        if rest == 0 {
            break;
        }
        let n = if i + 1 == n_ops {
            rest
        } else {
            1 + rng.below(rest)
        };
        let kind = [
            Kind::Match,
            Kind::Insertion,
            Kind::SequenceMatch,
            Kind::SequenceMismatch,
        ][rng.below(4)];
        ops.push(Op::new(kind, n));
        rest -= n;
        if rest > 0 && u.ratio(1, 3)? {
            let kind = [Kind::Deletion, Kind::Skip][rng.below(2)];
            ops.push(Op::new(kind, 1 + rng.below(500)));
        }
    }
    if rest > 0 {
        ops.push(Op::new(Kind::SoftClip, rest));
    }
    Ok(ops.into_iter().collect())
}

/// What kind of file [`records`] makes.
#[derive(Clone, Copy)]
pub struct Shape {
    /// Coordinate-sorted: every placed record has a sequence and a CIGAR, so it has an end.
    pub sorted: bool,
    /// Half the reads are long (20-150 kb) instead of one in 16.
    pub long_reads: bool,
    /// The most bases of sequence in the file.
    pub max_bases: usize,
}

fn record(
    u: &mut Unstructured<'_>,
    rng: &mut Rng,
    budget: &mut usize,
    shape: Shape,
) -> Result<RecordBuf> {
    let mut builder = RecordBuf::builder().set_flags(Flags::from_bits_retain(u.arbitrary()?));

    if u.ratio(7, 8)? {
        let len = u.int_in_range(1..=40)?;
        let name: Vec<u8> = (0..len)
            .map(|_| rng.pick(b"ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789_:"))
            .collect();
        builder = builder.set_name(name);
    }

    // In a long-read file, half the reads are long: the sync accepts a chain of 2 or 3 records
    // once it covers 256 KiB, which needs 2 long reads in a row.
    let long = if shape.long_reads {
        u.ratio(1, 2)?
    } else {
        u.ratio(1, 16)?
    };
    let len = if long {
        u.int_in_range(20_000..=150_000)?
    } else {
        u.int_in_range(0..=400)?
    };
    let placed = u.int_in_range(0..=4)?;
    let len = if shape.sorted && placed > 0 {
        len.max(1)
    } else {
        len
    };
    let len = len.min(*budget);
    *budget -= len;

    if placed > 0 {
        let id = usize::from(placed == 4);
        let pos = u.int_in_range(1..=CONTIGS[id].1.min(POSITIONS))?;
        builder = builder
            .set_reference_sequence_id(id)
            .set_alignment_start(Position::new(pos).expect("pos >= 1"));
        if len > 0 && (shape.sorted || u.ratio(3, 4)?) {
            builder = builder.set_cigar(cigar(u, rng, len)?);
        }
    }

    if let Some(mapq) = MappingQuality::new(u.arbitrary()?) {
        builder = builder.set_mapping_quality(mapq);
    }

    if u.ratio(1, 2)? {
        let id = usize::from(u.arbitrary::<bool>()?);
        let pos = u.int_in_range(1..=CONTIGS[id].1)?;
        builder = builder
            .set_mate_reference_sequence_id(id)
            .set_mate_alignment_start(Position::new(pos).expect("pos >= 1"))
            .set_template_length(u.arbitrary()?);
    }

    let bases: Vec<u8> = (0..len).map(|_| rng.pick(b"ACGTN")).collect();
    builder = builder.set_sequence(Sequence::from(bases));
    if len > 0 && u.ratio(3, 4)? {
        let quals: Vec<u8> = (0..len).map(|_| rng.below(61) as u8).collect();
        builder = builder.set_quality_scores(QualityScores::from(quals));
    }

    let mut fields = Vec::new();
    if u.ratio(1, 2)? {
        fields.push((Tag::new(b'N', b'M'), Value::Int32(u.arbitrary()?)));
    }
    if u.ratio(1, 2)? {
        let len = u.int_in_range(0..=12)?;
        let s: Vec<u8> = (0..len)
            .map(|_| rng.pick(b"abcdefghij0123456789"))
            .collect();
        fields.push((Tag::new(b'R', b'G'), Value::String(s.into())));
    }
    if u.ratio(1, 3)? {
        // Raw fuzz bytes: the fuzzer can shape them into record-like runs.
        let n = u.int_in_range(0..=u.len().min(1_024))?;
        let bytes = u.bytes(n)?.to_vec();
        fields.push((Tag::new(b'X', b'B'), Value::Array(Array::UInt8(bytes))));
    }
    builder = builder.set_data(fields.into_iter().collect::<Data>());

    Ok(builder.build())
}

/// Up to `max_records` records. The count and the records past the end of `u` are drawn from
/// `rng`, so that a short input still gives a file of many records (up to 40 if the count is
/// drawn from `rng`: most corpus inputs are that short, and each run replays the corpus).
/// Sorted files are in coordinate order, with the unplaced records last.
pub fn records(
    u: &mut Unstructured<'_>,
    rng: &mut Rng,
    max_records: usize,
    shape: Shape,
) -> Result<Vec<RecordBuf>> {
    let n_records = if u.is_empty() {
        rng.below(max_records.min(40) + 1)
    } else {
        u.int_in_range(0..=max_records)?
    };
    let mut budget = shape.max_bases;
    let mut records = Vec::with_capacity(n_records);
    for _ in 0..n_records {
        let record = if u.is_empty() {
            let filler = rng.filler(128);
            record(&mut Unstructured::new(&filler), rng, &mut budget, shape)?
        } else {
            record(u, rng, &mut budget, shape)?
        };
        records.push(record);
    }
    if shape.sorted {
        records.sort_by_key(|r| {
            (
                r.reference_sequence_id().unwrap_or(usize::MAX),
                r.alignment_start().map(usize::from).unwrap_or(0),
            )
        });
    }
    Ok(records)
}

/// The uncompressed BAM stream of `header` and `records`, or `None` if stock noodles refuses a
/// record (as a SAM writer would).
pub fn encode(header: &sam::Header, records: &[RecordBuf]) -> Option<Vec<u8>> {
    let mut writer = bam::io::Writer::from(Vec::new());
    writer.write_header(header).ok()?;
    for record in records {
        writer.write_alignment_record(header, record).ok()?;
    }
    Some(writer.into_inner())
}

/// Where the record payloads (the bytes after each `block_size`) of an uncompressed BAM stream
/// are, by the spec's framing of the header and records. Ends at a record that the stream does
/// not hold whole (after [`break_record`] changed a `block_size`).
pub fn record_ranges(bam: &[u8]) -> Vec<Range<usize>> {
    let u32_at = |i: usize| u32::from_le_bytes(bam[i..i + 4].try_into().expect("4 bytes")) as usize;
    assert_eq!(&bam[..4], b"BAM\x01", "BAM magic");
    let mut i = 8 + u32_at(4); // magic, l_text, text
    let n_ref = u32_at(i);
    i += 4;
    for _ in 0..n_ref {
        i += 4 + u32_at(i) + 4; // l_name, name, l_ref
    }
    let mut ranges = Vec::new();
    while i + 4 <= bam.len() {
        let (start, end) = (i + 4, i + 4 + u32_at(i));
        if end > bam.len() {
            break;
        }
        ranges.push(start..end);
        i = end;
    }
    ranges
}

/// The record payloads of an uncompressed BAM stream ([`record_ranges`]).
pub fn spec_payloads(bam: &[u8]) -> Vec<&[u8]> {
    record_ranges(bam).into_iter().map(|r| &bam[r]).collect()
}

/// A record that [`break_record`] changed.
#[derive(Clone, Copy, Debug)]
pub struct BrokenRecord {
    /// Which of its fields.
    pub what: &'static str,
    /// Its index in the file.
    pub at: usize,
}

/// The largest `block_size` that the fuzz targets give stock to read: it allocates what the field
/// says (up to 4 GiB) before it reads the record. More than any file here has.
const MAX_BLOCK_SIZE: usize = 1 << 22;

/// Changes one field of one record of the uncompressed BAM stream `bam` in place, mostly to a
/// value that is wrong or just past a limit. `None` if the stream has no records.
///
/// The length of the stream stays the same, so with stored blocks (`CompressionLevel::NONE`) an
/// index of the unchanged file is still right.
///
/// With `reframe`, a wrong `block_size` can also be one that a reader accepts, so that it takes
/// the bytes after the record for the wrong fields. That is only for readers of the whole
/// stream: a query goes on in its next chunk instead, where the sizes that stock would read
/// (and allocate) can't be told here.
pub fn break_record(
    u: &mut Unstructured<'_>,
    bam: &mut [u8],
    reframe: bool,
) -> Result<Option<BrokenRecord>> {
    // Offsets in a payload (SAM spec, section 4.2).
    const REF_ID: usize = 0;
    const POS: usize = 4;
    const L_READ_NAME: usize = 8;
    const N_CIGAR_OP: usize = 12;
    const L_SEQ: usize = 16;
    const READ_NAME: usize = 32;

    let ranges = record_ranges(bam);
    if ranges.is_empty() {
        return Ok(None);
    }
    let at = u.choose_index(ranges.len())?;
    let (start, len) = (ranges[at].start, ranges[at].len());
    let small = u.int_in_range(-4..=4)?;
    let n_ref = CONTIGS.len() as i32;
    let near = |old: i32| old.wrapping_add(small);
    let i32_at = |i: usize| i32::from_le_bytes(bam[i..i + 4].try_into().expect("4 bytes"));

    // Only a wrong `block_size` can hide whole records, so half of the changes are to that field
    // where it may be any size.
    let field = if reframe && u.ratio(1, 2)? {
        0
    } else {
        u.int_in_range(0..=7)?
    };
    let what = match field {
        0 => {
            let mut size = *u.choose(&[0, 31, MAX_BLOCK_SIZE as i32])?;
            if reframe && u.ratio(2, 3)? {
                // Up to the contig number of a later record, which is no possible `block_size`
                // for a placed one: the reads in between become part of this record.
                let later = u.int_in_range(at..=ranges.len() - 1)?;
                let swallow = (ranges[later].start - start) as i32;
                size = *u.choose(&[32, 33, near(len as i32).max(0), swallow])?;
            }
            bam[start - 4..start].copy_from_slice(&size.to_le_bytes());
            if !sizes_are_small(bam, start - 4) {
                bam[start - 4..start].fill(0);
            }
            "block_size"
        }
        1 => {
            bam[start + L_READ_NAME] = u.arbitrary()?;
            "l_read_name"
        }
        2 => {
            let old = u16::from_le_bytes([bam[start + N_CIGAR_OP], bam[start + N_CIGAR_OP + 1]]);
            let n = *u.choose(&[0, old.wrapping_add_signed(small as i16), u16::MAX])?;
            bam[start + N_CIGAR_OP..][..2].copy_from_slice(&n.to_le_bytes());
            "n_cigar_op"
        }
        3 => {
            let old = i32_at(start + L_SEQ);
            let n = *u.choose(&[0, near(old), -1, i32::MIN, i32::MAX])?;
            bam[start + L_SEQ..][..4].copy_from_slice(&n.to_le_bytes());
            "l_seq"
        }
        4 => {
            let id = *u.choose(&[n_ref, n_ref + 5, i32::MAX, -2, i32::MIN, -1, 0, n_ref - 1])?;
            bam[start + REF_ID..][..4].copy_from_slice(&id.to_le_bytes());
            "ref_id"
        }
        5 => {
            let old = i32_at(start + POS);
            let any = u.int_in_range(0..=POSITIONS as i32)?;
            let pos = *u.choose(&[near(old), any, -1, -2, i32::MIN, i32::MAX])?;
            bam[start + POS..][..4].copy_from_slice(&pos.to_le_bytes());
            "pos"
        }
        6 => {
            let ops = usize::from(bam[start + N_CIGAR_OP])
                + 256 * usize::from(bam[start + N_CIGAR_OP + 1]);
            if ops == 0 {
                return Ok(None);
            }
            let op = start + READ_NAME + usize::from(bam[start + L_READ_NAME]);
            // The operation's kind and the low bits of its length.
            bam[op + 4 * u.choose_index(ops)?] = u.arbitrary()?;
            "CIGAR operation"
        }
        _ => {
            bam[start + u.choose_index(len)?] ^= u.int_in_range(1..=255)?;
            "one byte"
        }
    };
    Ok(Some(BrokenRecord { what, at }))
}

/// Whether a reader that goes on from the `block_size` at `i` meets none above
/// [`MAX_BLOCK_SIZE`] before one that it refuses.
fn sizes_are_small(bam: &[u8], mut i: usize) -> bool {
    while let Some(size) = bam.get(i..i + 4) {
        let size = u32::from_le_bytes(size.try_into().expect("4 bytes")) as usize;
        if size < 32 {
            return true;
        }
        if size > MAX_BLOCK_SIZE {
            return false;
        }
        i += 4 + size;
    }
    true
}

/// The BAI of a sorted BAM file, from the stock indexer, or `None` if it refuses the file.
pub fn bai_index(bgzf: &[u8], header: &sam::Header) -> Option<bai::Index> {
    let mut reader = bam::io::Reader::new(Cursor::new(bgzf));
    reader.read_header().ok()?;
    let mut indexer = Indexer::builder()
        .set_format(IndexFormat::Bai)
        .build()
        .ok()?;
    let mut start = reader.get_ref().virtual_position();
    let mut record = bam::Record::default();
    loop {
        match reader.read_record(&mut record) {
            Ok(0) => break,
            Ok(_) => {
                let end = reader.get_ref().virtual_position();
                let ctx = match (
                    record.reference_sequence_id().transpose(),
                    record.alignment_start().transpose(),
                    record.alignment_end().transpose(),
                ) {
                    (Ok(Some(id)), Ok(Some(s)), Ok(Some(e))) => {
                        Some((id, s, e, !record.flags().is_unmapped()))
                    }
                    _ => None,
                };
                indexer.add_record(ctx, Chunk::new(start, end)).ok()?;
                start = end;
            }
            Err(_) => return None,
        }
    }
    match indexer.build(header.reference_sequences().len()) {
        bam::Index::Bai(index) => Some(index),
        _ => None,
    }
}

/// The index of the first element where `got` and `want` differ, if any.
pub fn first_difference<T: PartialEq>(got: &[T], want: &[T]) -> Option<usize> {
    (0..got.len().max(want.len())).find(|&i| got.get(i) != want.get(i))
}

/// The records that a read gave, and the kind of the error that ended it, if any.
pub type Records = (Vec<bam::Record>, Option<io::ErrorKind>);

/// Checks `got`, what `ParallelReader` gave for the whole file or its end, against `want`, what a
/// stock reader gave from the same position of the same bytes: the same records, and an error
/// where stock has one. The kind can differ, as in the documented differences below, and a
/// record too short for its fields is `InvalidData` here and `UnexpectedEof` in stock.
///
/// `cut` is [`cut_header_at`] of the stock reader. With `resized` (a changed `block_size`),
/// stock can go on after the record, taking the wrong bytes for records, where `ParallelReader`
/// stops at the end of the chunk.
pub fn check_sequential(
    name: &str,
    got: &Records,
    want: &Records,
    cut: bool,
    resized: bool,
    ctx: &str,
) {
    use io::ErrorKind::{InvalidData, UnexpectedEof};
    assert!(
        matches!(got.1, None | Some(InvalidData | UnexpectedEof)),
        "{name}: {:?}, {ctx}",
        got.1
    );
    if resized && got.1.is_some() && want.0.starts_with(&got.0) {
        return;
    }
    if let Some(i) = first_difference(&got.0, &want.0) {
        panic!(
            "{name} gave {} records and then {:?}, stock {} and then {:?}; first difference at \
             {i}, {ctx}",
            got.0.len(),
            got.1,
            want.0.len(),
            want.1
        );
    }
    assert_eq!(
        got.1.is_some(),
        want.1.is_some() || cut,
        "{name} ends with an error where stock does, {ctx}: {:?} {:?}",
        got.1,
        want.1
    );
}

/// The first documented difference of this crate's BGZF reading from stock (`bgzf::Reader` docs,
/// Errors; pinned by `a_cut_inside_a_block_header_delivers_the_blocks_before_it_then_fails`):
/// where the source ends 1 to 17 bytes into a block header, stock reports a clean end and this
/// crate `UnexpectedEof`. True if a stock reader whose compressed position is `pos` stopped at
/// such a cut header of a `len`-byte source.
pub fn cut_header_at(len: usize, pos: u64) -> bool {
    (1..=17).contains(&(len as u64).saturating_sub(pos))
}

/// The second documented difference (`bgzf::Reader` docs, Errors; pinned by
/// `a_seek_into_a_block_fails_with_invalid_data_where_stock_reports_unexpected_eof`): bytes that
/// do not start with the BGZF magic (gzip ID, deflate, FEXTRA) are `InvalidData` in this crate,
/// where stock reads their size field first and reports `UnexpectedEof` if it runs past the end
/// of the file. True if a stock reader that failed at compressed position `pos` failed there.
pub fn bad_header_past_end(bgzf: &[u8], pos: u64) -> bool {
    let Ok(p) = usize::try_from(pos) else {
        return false;
    };
    let Some(header) = bgzf.get(p..p + 18) else {
        return false;
    };
    let block_size = usize::from(u16::from_le_bytes([header[16], header[17]])) + 1;
    header[..4] != [0x1f, 0x8b, 0x08, 0x04] && block_size >= 26 && p + block_size > bgzf.len()
}

/// The third documented difference (`bgzf::Reader` docs, Errors; pinned by
/// `a_block_that_inflates_to_less_than_its_size_fails_where_stock_can_accept_it`): stock does not
/// check that a block inflates to the `ISIZE` bytes its trailer promises. It computes the CRC32
/// over the bytes that its buffer held before too, and accepts the block if they happen to be
/// the right ones, where this crate fails with `InvalidData`. Returns the file for the stock
/// reader: `bgzf` with the CRC32 of such blocks changed, so that stock fails there as well.
pub fn for_stock(bgzf: &[u8], damage: &str) -> Vec<u8> {
    let mut file = bgzf.to_vec();
    // No other damage changes the deflate data.
    if damage != "deflate data corrupted" {
        return file;
    }
    let mut decompressor = Decompressor::new();
    let mut out = vec![0; 1 << 16];
    for (start, end) in block_ranges(bgzf) {
        let size = u32::from_le_bytes(bgzf[end - 4..end].try_into().expect("4 bytes")) as usize;
        let inflated = decompressor.deflate_decompress(&bgzf[start + 18..end - 8], &mut out);
        if inflated.is_ok_and(|n| n < size) {
            file[end - 8] ^= 1;
        }
    }
    file
}
