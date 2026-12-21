//! BGZF framing shared by the fuzz targets that need valid compressed input.
//!
//! Random bytes almost never form a BGZF block whose CRC32 matches, so a target that reads the
//! fuzz input as a BGZF file stops at the first block. These helpers compress fuzz-made bytes
//! into real BGZF blocks with stock `noodles-bgzf`, at block sizes the fuzzer chooses.

// Each target includes this file with `#[path]` and uses only some of it.
#![allow(dead_code)]

use std::io::Write;

use libfuzzer_sys::arbitrary::{Result, Unstructured};
use noodles_bgzf::io::writer::{Builder, CompressionLevel};

/// The most uncompressed bytes in one BGZF block (what stock writers put in one).
pub const MAX_BLOCK_DATA: usize = 65_280;
/// The most blocks in one file. Unindexed planning syncs each chunk start by scanning forward
/// block by block, so tens of thousands of 1-byte blocks around one long record made a single
/// run take over 30 s under the fuzzer's instrumentation (0.5 s without it).
pub const MAX_BLOCKS: usize = 1_024;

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
