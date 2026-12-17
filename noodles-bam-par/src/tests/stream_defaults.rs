//! Round 11: the batch shape `StreamReader` picks when `batch_blocks` and `read_ahead_batches`
//! are not set.
//!
//! Documented (`StreamReader`, `StreamReaderBuilder::batch_blocks`,
//! `StreamReaderBuilder::read_ahead_batches`): batches of 4 BGZF blocks, `2 x pool threads`
//! batches in flight (at most 256), each batch inflated on one pool thread when at least as many
//! batches as pool threads are in flight and split across the pool otherwise. The expected
//! values below come from that formula. Records, errors and order are covered by the other
//! `StreamReader` suites, which set both values explicitly or use the defaults.

use super::*;
use crate::StreamReaderBuilder;

/// A BAM with an empty header and no records.
fn empty_bam() -> Vec<u8> {
    let header = sam::Header::default();
    let mut writer = ParallelWriter::new(Vec::new());
    writer.write_header(&header).unwrap();
    writer.finish().unwrap()
}

fn shape(builder: StreamReaderBuilder) -> (usize, usize, bool) {
    builder
        .build(Cursor::new(empty_bam()))
        .unwrap()
        .batch_shape()
}

#[test]
fn default_shape_is_four_block_batches_two_per_pool_thread_each_on_one_thread() {
    for threads in [1usize, 2, 12, 64] {
        assert_eq!(
            shape(StreamReader::builder().threads(threads)),
            (4, 2 * threads, true),
            "pool of {threads} threads"
        );
    }
}

#[test]
fn default_read_ahead_stops_at_256_batches() {
    // 2 x 129 = 258 batches would be asked for; 256 still covers every thread of the pool.
    assert_eq!(shape(StreamReader::builder().threads(129)), (4, 256, true));
}

#[test]
fn default_shape_on_the_global_pool_follows_its_thread_count() {
    let threads = rayon::current_num_threads();
    assert_eq!(
        shape(StreamReader::builder()),
        (4, (2 * threads).min(256), true)
    );
}

#[test]
fn explicit_read_ahead_below_the_pool_size_splits_each_batch_across_the_pool() {
    assert_eq!(
        shape(StreamReader::builder().threads(12).read_ahead_batches(3)),
        (4, 3, false)
    );
}

#[test]
fn explicit_read_ahead_of_one_batch_per_pool_thread_inflates_each_on_one_thread() {
    assert_eq!(
        shape(StreamReader::builder().threads(12).read_ahead_batches(12)),
        (4, 12, true)
    );
}

#[test]
fn explicit_batch_blocks_keeps_the_default_read_ahead() {
    assert_eq!(
        shape(StreamReader::builder().threads(12).batch_blocks(48)),
        (48, 24, true)
    );
}
