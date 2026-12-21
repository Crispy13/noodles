//! Unindexed reading syncs to record starts inside BGZF blocks; it must find every record.
//!
//! The fuzz input describes a BAM file, not its bytes: the records (fields, aux tags, read
//! lengths up to 150 kb), the BGZF block sizes and the compression level. Records past the end
//! of the input come from a generator seeded by it. The file is built with
//! stock `noodles-bam` and `noodles-bgzf`, so its CRCs are valid and the reader gets past the
//! first block. The expected records come from the spec framing of the uncompressed bytes
//! (`block_size`, then the record), without this crate. The file is read unindexed, with a
//! small chunk target so that most chunk starts are synced:
//!
//! - `raw_records()` must give exactly the expected records, in file order;
//! - `par_filter_map_records` must give the same records, in any order.
//!
//! A `B:C` aux array holds raw fuzz bytes, so a mismatch can also be a record-like byte run
//! inside a record that the sync takes for a record start.

#![no_main]

#[path = "common.rs"]
mod common;

use std::{fs, num::NonZero};

use libfuzzer_sys::{
    arbitrary::{Result, Unstructured},
    fuzz_target,
};
use noodles_bam::{self as bam, RecordRef};
use noodles_bam_par::{IoMode, ParallelReader, PlanConfig};
use noodles_core::Position;
use noodles_sam::{
    self as sam,
    alignment::{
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
    header::record::value::{Map, map::ReferenceSequence},
};

/// The contigs of the header: one long, one short (alignments may run past its end).
const CONTIGS: [(&str, usize); 2] = [("chr1", 1_000_000), ("chr2", 5_000)];
/// Bases of sequence (and quality) per input, so one run stays fast; two 150 kb reads still fit,
/// which the long-chain rule of the sync needs.
const MAX_BASES: usize = 320 * 1024;
/// The most chunk cuts per file. Each cut is synced by its own forward scan, and cuts inside one
/// long record repeat the same scan (`TODO.md`), so hundreds of cuts made single runs take
/// seconds to minutes under the fuzzer's instrumentation.
const MAX_CUTS: usize = 64;

fn header() -> sam::Header {
    let mut builder = sam::Header::builder();
    for (name, len) in CONTIGS {
        builder = builder.add_reference_sequence(
            name,
            Map::<ReferenceSequence>::new(NonZero::new(len).expect("non-zero length")),
        );
    }
    builder.build()
}

/// A small xorshift generator for bulk bytes (bases, qualities, names), seeded by the fuzzer.
struct Rng(u64);

impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }

    fn pick(&mut self, set: &[u8]) -> u8 {
        set[(self.next() % set.len() as u64) as usize]
    }

    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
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

fn record(
    u: &mut Unstructured<'_>,
    rng: &mut Rng,
    budget: &mut usize,
    long_reads: bool,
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
    let long = if long_reads {
        u.ratio(1, 2)?
    } else {
        u.ratio(1, 16)?
    };
    let len = if long {
        u.int_in_range(20_000..=150_000)?
    } else {
        u.int_in_range(0..=400)?
    };
    let len = len.min(*budget);
    *budget -= len;

    let placed = u.int_in_range(0..=4)?;
    if placed > 0 {
        let id = usize::from(placed == 4);
        let pos = u.int_in_range(1..=CONTIGS[id].1)?;
        builder = builder
            .set_reference_sequence_id(id)
            .set_alignment_start(Position::new(pos).expect("pos >= 1"));
        if len > 0 && u.ratio(3, 4)? {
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

/// The record payloads (the bytes after each `block_size`) of an uncompressed BAM stream, by
/// the spec's framing of the header and records.
fn spec_payloads(bam: &[u8]) -> Vec<&[u8]> {
    let u32_at = |i: usize| u32::from_le_bytes(bam[i..i + 4].try_into().expect("4 bytes")) as usize;
    assert_eq!(&bam[..4], b"BAM\x01", "BAM magic");
    let mut i = 8 + u32_at(4); // magic, l_text, text
    let n_ref = u32_at(i);
    i += 4;
    for _ in 0..n_ref {
        i += 4 + u32_at(i) + 4; // l_name, name, l_ref
    }
    let mut payloads = Vec::new();
    while i < bam.len() {
        let block_size = u32_at(i);
        payloads.push(&bam[i + 4..i + 4 + block_size]);
        i += 4 + block_size;
    }
    payloads
}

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

fn first_difference<T: PartialEq>(got: &[T], want: &[T]) -> Option<usize> {
    (0..got.len().max(want.len())).find(|&i| got.get(i) != want.get(i))
}

fn run(data: &[u8]) -> Result<()> {
    let mut u = Unstructured::new(data);
    let (sizes, level) = common::block_plan(&mut u)?;
    let threads = u.int_in_range(1..=3)?;
    let target = u.int_in_range(64..=4_096)?;
    let seed = u.arbitrary::<u64>()? | 1;
    let mut rng = Rng(seed);

    let header = header();
    let long_reads = u.ratio(1, 4)?;
    let n_records = u.int_in_range(0..=200)?;
    let mut budget = MAX_BASES;
    let mut records = Vec::with_capacity(n_records);
    for _ in 0..n_records {
        let record = if u.is_empty() {
            // The input is used up: draw the rest from the seeded generator, so that a short
            // input still gives a file of many records (a sync needs a chain of them).
            let filler: Vec<u8> = (0..128).map(|_| rng.next() as u8).collect();
            record(
                &mut Unstructured::new(&filler),
                &mut rng,
                &mut budget,
                long_reads,
            )?
        } else {
            record(&mut u, &mut rng, &mut budget, long_reads)?
        };
        records.push(record);
    }

    let mut writer = bam::io::Writer::from(Vec::new());
    writer.write_header(&header).expect("write the header");
    for record in &records {
        // Stock noodles refuses some combinations (as a SAM writer would); skip those inputs.
        if writer.write_alignment_record(&header, record).is_err() {
            return Ok(());
        }
    }
    let raw = writer.into_inner();
    let want = spec_payloads(&raw);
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
        if let Some(i) = first_difference(&got, &want) {
            panic!(
                "{mode:?}, {threads} threads, target {target}: raw_records() gave {} records, \
                 want {}; first difference at record {i}",
                got.len(),
                want.len()
            );
        }

        let mut got_keys = reader
            .par_filter_map_records(|rec| Ok(Some(key(&rec))))
            .unwrap_or_else(|e| panic!("{mode:?}: par_filter_map_records failed: {e}"));
        got_keys.sort();
        if let Some(i) = first_difference(&got_keys, &want_keys) {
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
