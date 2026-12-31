//! Round 36: the chunks of the ordered whole-file calls don't grow with the file.
//!
//! These calls keep the results of `max_in_flight` chunks in memory, so a chunk of a large file
//! without an index must not be a 512th of it. The calls that keep one result per chunk until the
//! end still cut such a file into at most 512 chunks.
//!
//! The files take no space: they repeat the records of a small one ([`Repeated`]).

use std::collections::HashSet;

use noodles_bam::{self as bam, Index as BamIndex};
use noodles_bgzf::VirtualPosition;

use super::unindexed_jobs::{KIB, LARGE, MIB, Repeated, short_reads};
use super::*;
use crate::{ByteChunk, sync::ChunkResults};

/// How much a chunk of short reads can differ from its planned size: both ends move to the first
/// record that starts in the next block, or in the one after it.
const SLACK: u64 = 128 * KIB;

/// The chunks that `par_chunks_ordered` hands out, in the order in which their results arrive.
fn ordered_chunks(reader: &ParallelReader) -> Vec<ByteChunk> {
    let mut chunks = Vec::new();
    reader
        .par_chunks_ordered(
            4,
            || (),
            |_, stream| Ok(stream.chunk()),
            |i, chunk| {
                assert_eq!(chunks.len(), i);
                chunks.push(chunk);
                Ok(())
            },
        )
        .unwrap();
    chunks
}

fn largest(chunks: &[ByteChunk]) -> u64 {
    chunks.iter().map(|c| c.estimated_comp_bytes).max().unwrap()
}

/// A reader of `file` with chunks of `target` bytes.
fn reader_with_target(file: &Arc<Repeated>, target: u64) -> ParallelReader {
    file.builder(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(target))
        .build()
        .unwrap()
}

#[test]
fn ordered_chunks_of_a_large_file_without_an_index_are_of_8_mib() {
    let file = Repeated::new(short_reads(), LARGE);
    let largest = largest(&ordered_chunks(&file.reader(4)));
    assert!(
        largest <= 8 * MIB + SLACK,
        "a chunk has {largest} bytes of a file of {}",
        file.len()
    );
}

/// The index covers the first copy of the records only, as if the reads after it were unmapped.
#[test]
fn ordered_chunks_of_a_large_part_that_the_index_does_not_cover_are_of_8_mib() {
    let file = Repeated::new(short_reads(), LARGE);
    let one_copy = [&file.header[..], &file.records, &crate::writer::BGZF_EOF].concat();
    let index = BamIndex::Bai(build_bai_index(&one_copy[..]).unwrap());
    let reader = file.builder(4).index(Arc::new(index)).build().unwrap();
    let largest = largest(&ordered_chunks(&reader));
    assert!(
        largest <= 8 * MIB + SLACK,
        "a chunk has {largest} bytes of a file of {}",
        file.len()
    );
}

#[test]
fn par_map_chunks_cuts_a_large_file_into_512_chunks() {
    let file = Repeated::new(short_reads(), LARGE);
    let results = file.reader(4).par_map_chunks(|_, _| Ok(())).unwrap();
    assert_eq!(results.len(), 512);
}

/// The record starts come from stock's reader on one copy of the records.
#[test]
fn ordered_chunks_of_a_large_file_start_at_records() {
    let file = Repeated::new(short_reads(), LARGE);
    let mut reader = bam::io::Reader::new(&file.records[..]);
    let mut starts = HashSet::new();
    let mut record = Record::default();
    loop {
        let start = reader.get_ref().virtual_position();
        if reader.read_record(&mut record).unwrap() == 0 {
            break;
        }
        starts.insert((start.compressed(), start.uncompressed()));
    }

    for chunk in ordered_chunks(&file.reader(4)) {
        let at = chunk.start.compressed() - file.header.len() as u64;
        let in_copy = at % file.records.len() as u64;
        assert!(
            starts.contains(&(in_copy, chunk.start.uncompressed())),
            "no record starts at {:?}",
            chunk.start
        );
    }
}

#[test]
fn ordered_chunks_of_a_large_file_cover_it_without_gaps() {
    let file = Repeated::new(short_reads(), LARGE);
    let mut at = VirtualPosition::new(file.header.len() as u64, 0).unwrap();
    for chunk in ordered_chunks(&file.reader(4)) {
        assert_eq!(chunk.start, at);
        assert!(chunk.start < chunk.end, "{chunk:?} is empty");
        at = chunk.end;
    }
    assert_eq!(at, VirtualPosition::new(file.len(), 0).unwrap());
}

#[test]
fn a_target_above_8_mib_is_the_size_of_ordered_chunks() {
    let file = Repeated::new(short_reads(), LARGE);
    let chunks = ordered_chunks(&reader_with_target(&file, 16 * MIB));
    assert_eq!(chunks.len() as u64, file.span().div_ceil(16 * MIB));
}

#[test]
fn a_small_target_is_raised_to_a_512th_of_a_file_of_300_mb() {
    let file = Repeated::new(short_reads(), 300_000_000);
    let chunks = ordered_chunks(&reader_with_target(&file, 64 * KIB));
    assert_eq!(chunks.len(), 512);
}

#[test]
fn a_small_target_is_raised_to_8_mib_in_a_large_file() {
    let file = Repeated::new(short_reads(), LARGE);
    let chunks = ordered_chunks(&reader_with_target(&file, 64 * KIB));
    assert_eq!(chunks.len() as u64, file.span().div_ceil(8 * MIB));
}

#[test]
fn ordered_chunks_are_of_8_mib_up_to_512_gib_of_data() {
    let bytes = ChunkResults::Ordered.chunk_bytes(512 * 1024 * MIB, 4 * MIB);
    assert_eq!(bytes, 8 * MIB);
}

#[test]
fn there_are_65536_ordered_chunks_in_1_tib_of_data() {
    let span = 1024 * 1024 * MIB;
    let bytes = ChunkResults::Ordered.chunk_bytes(span, 4 * MIB);
    assert_eq!(span.div_ceil(bytes), 65_536);
}
