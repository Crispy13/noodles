//! Round 17: how far `bgzf::Reader` reads ahead when `read_ahead_batches` is not set.
//!
//! Documented (`bgzf::Builder::read_ahead_batches`, `bgzf::Reader`): 256 KiB of compressed data
//! in flight per pool thread, as stock `MultithreadedReader` keeps (`2 x workers` batches of
//! 128 KiB), in batches of up to 512 KiB plus at most one block: `pool threads / 2` batches, at
//! least 2 and at most 256. A known range (a region query) splits its span into
//! `2 x batches in flight` batches of 32 KiB to 512 KiB. The expected values below come from that
//! rule. The bytes, virtual positions, seeks and errors are covered by `cycle8_bgzf`, which sets
//! `read_ahead_batches` both ways.

use super::*;
use crate::bgzf as pbgzf;
use csi::binning_index::index::reference_sequence::bin::Chunk;
use std::io::{Read, Write};

/// The most compressed bytes in one batch, as documented.
const BATCH: usize = 512 * 1024;
/// The largest BGZF frame: a batch can run past its size by up to one frame.
const MAX_FRAME: usize = 65_536;

fn reader(builder: pbgzf::Builder) -> pbgzf::Reader<Cursor<Vec<u8>>> {
    builder.build_from_reader(Cursor::new(Vec::new())).unwrap()
}

fn reader_of(bytes: Vec<u8>) -> pbgzf::Reader<Cursor<Vec<u8>>> {
    pbgzf::Builder::default()
        .threads(12)
        .build_from_reader(Cursor::new(bytes))
        .unwrap()
}

fn shape(builder: pbgzf::Builder) -> (usize, usize) {
    reader(builder).read_ahead_shape()
}

fn pool(threads: usize) -> rayon::ThreadPool {
    rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .build()
        .unwrap()
}

#[test]
fn default_read_ahead_is_one_512_kib_batch_per_two_pool_threads_at_least_two() {
    for (threads, batches) in [
        (1usize, 2usize),
        (2, 2),
        (4, 2),
        (5, 2),
        (6, 3),
        (12, 6),
        (64, 32),
    ] {
        assert_eq!(
            shape(pbgzf::Builder::default().threads(threads)),
            (batches, BATCH),
            "pool of {threads} threads"
        );
    }
}

#[test]
fn default_read_ahead_is_at_most_256_batches() {
    // 512 pool threads is the first count that reaches the cap; no pool that large is built here.
    for (threads, batches) in [
        (511usize, 255usize),
        (512, 256),
        (513, 256),
        (10_000, 256),
        (usize::MAX, 256),
    ] {
        assert_eq!(
            pbgzf::default_read_ahead_batches(threads),
            batches,
            "pool of {threads} threads"
        );
    }
}

#[test]
fn default_read_ahead_follows_the_current_pool_without_threads_set() {
    let shape = pool(12).install(|| shape(pbgzf::Builder::default()));
    assert_eq!(shape, (6, BATCH));
}

#[test]
fn reader_new_has_the_default_read_ahead_of_the_current_pool() {
    // `io::Reader::new` and `io::IndexedReader` build their BGZF reader with `Reader::new`.
    let shape = pool(12).install(|| pbgzf::Reader::new(Cursor::new(Vec::new())).read_ahead_shape());
    assert_eq!(shape, (6, BATCH));
}

#[test]
fn explicit_read_ahead_batches_is_kept() {
    assert_eq!(
        shape(pbgzf::Builder::default().read_ahead_batches(5).threads(12)),
        (5, BATCH)
    );
}

/// The batch size a reader with 4 batches in flight picks for a known range of `span` bytes.
fn known_range_batch(span: u64) -> usize {
    reader(pbgzf::Builder::default().threads(2).read_ahead_batches(4)).known_range_batch_bytes(span)
}

#[test]
fn known_range_batch_splits_the_span_into_twice_the_batches_in_flight() {
    // 8 batches of 40 KiB.
    assert_eq!(known_range_batch(8 * 40 * 1024), 40 * 1024);
}

#[test]
fn known_range_batch_is_at_least_32_kib() {
    // 200 KiB over 8 batches would be 25 KiB.
    assert_eq!(known_range_batch(200 * 1024), 32 * 1024);
}

#[test]
fn known_range_batch_is_at_most_the_batch_size() {
    assert_eq!(known_range_batch(1 << 30), BATCH);
}

/// About 24 MiB of incompressible data, stored (deflate level 0) by the stock writer, so the
/// compressed size is about the data size.
fn stored_bgzf(seed: u64) -> (Vec<u8>, Vec<u8>) {
    let mut rng = TestRng::new(seed);
    let data: Vec<u8> = (0..24 << 20).map(|_| rng.gen_range(256) as u8).collect();
    let mut writer = bgzf::io::writer::Builder::default()
        .set_compression_level(bgzf::io::writer::CompressionLevel::NONE)
        .build_from_writer(Vec::new());
    writer.write_all(&data).unwrap();
    (writer.finish().unwrap(), data)
}

#[test]
fn compressed_bytes_in_flight_stay_within_256_kib_per_pool_thread_by_default() {
    let seed = 0xB6F1_7001;
    let (bytes, data) = stored_bgzf(seed);
    let mut reader = pbgzf::Builder::default()
        .threads(12)
        .build_from_reader(Cursor::new(bytes))
        .unwrap();
    let mut out = Vec::new();
    reader.read_to_end(&mut out).unwrap();
    assert!(out == data, "seed {seed:#x}: the bytes read differ");

    // 6 batches of 512 KiB (12 threads x 256 KiB), each up to one frame longer.
    let budget = 6 * (BATCH + MAX_FRAME) as u64;
    let peak = reader.peak_inflight_bytes();
    assert!(
        peak <= budget,
        "seed {seed:#x}: {peak} compressed bytes in flight at once, more than {budget}"
    );
}

/// The most data, compressed and inflated, that is kept for the next query, as documented
/// (`bgzf::Reader`).
const KEPT: usize = 4 * 1024 * 1024;

/// The compressed offsets of the blocks, from their `BSIZE` fields.
fn block_offsets(bytes: &[u8]) -> Vec<u64> {
    let mut offsets = Vec::new();
    let mut at = 0;
    while at < bytes.len() {
        offsets.push(at as u64);
        at += usize::from(u16::from_le_bytes([bytes[at + 16], bytes[at + 17]])) + 1;
    }
    offsets
}

#[test]
fn blocks_kept_for_the_next_query_stay_within_4_mib() {
    // Blocks of 64 KiB that compress to about 8 KiB.
    let mut rng = TestRng::new(0x2400_0004);
    let mut writer = bgzf::io::Writer::new(Vec::new());
    for _ in 0..130 {
        let random: Vec<u8> = (0..8 << 10).map(|_| rng.gen_range(256) as u8).collect();
        writer.write_all(&random).unwrap();
        writer.write_all(&[0; 56 << 10]).unwrap();
    }
    let bytes = writer.finish().unwrap();
    let offsets = block_offsets(&bytes);
    let mut reader = reader_of(bytes);

    // One query with 3 chunks of 40 blocks: short ranges with about 8.5 MiB of data together.
    let at = |i: usize| bgzf::VirtualPosition::try_from((offsets[i], 0)).unwrap();
    let chunks: Vec<_> = [0, 41, 82]
        .map(|i| Chunk::new(at(i), at(i + 40)))
        .into_iter()
        .collect();
    reader.hints().set(chunks.clone());
    let mut buf = vec![0; 1 << 16];
    for chunk in chunks {
        reader.seek(chunk.start()).unwrap();
        while reader.virtual_position() < chunk.end() {
            assert!(reader.read(&mut buf).unwrap() > 0);
        }
    }
    let kept = reader.kept_bytes();
    assert!(kept > KEPT / 2, "only {kept} bytes kept");
    assert!(kept <= KEPT, "{kept} bytes kept, more than {KEPT}");
}

#[test]
fn sequential_reading_keeps_no_blocks() {
    let (bytes, _) = stored_bgzf(0x2400_0005);
    let mut reader = reader_of(bytes);
    reader.read_to_end(&mut Vec::new()).unwrap();
    assert_eq!(reader.kept_bytes(), 0);
}
