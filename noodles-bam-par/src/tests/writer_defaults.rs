//! Round 16: the batch shape `ParallelWriter` picks for its compression jobs.
//!
//! Documented (`ParallelWriterBuilder::batch_blocks`): batches of 4 BGZF blocks by default; up to
//! `max(ceil(max(8 x pool threads, 64) / batch_blocks), 4)` batches in flight; each batch
//! compressed on one pool thread when at least as many batches as pool threads can be in flight,
//! and split across the pool otherwise. The expected values below come from that formula. Output
//! bytes, order and errors are covered by the other writer suites, which set `batch_blocks`
//! explicitly or use the default.

use super::*;
use crate::ParallelWriterBuilder;

fn shape(builder: ParallelWriterBuilder) -> (usize, usize, bool) {
    builder.build(Vec::new()).unwrap().batch_shape()
}

#[test]
fn default_shape_is_four_block_batches_each_compressed_on_one_pool_thread() {
    // threads -> max(8 x threads, 64) blocks in flight -> / 4 blocks per batch.
    for (threads, window) in [(1usize, 16usize), (2, 16), (12, 24), (64, 128)] {
        assert_eq!(
            shape(ParallelWriter::builder().threads(threads)),
            (4, window, true),
            "pool of {threads} threads"
        );
    }
}

#[test]
fn default_shape_on_the_global_pool_follows_its_thread_count() {
    let threads = rayon::current_num_threads();
    let window = (8 * threads).max(64).div_ceil(4);
    assert_eq!(
        shape(ParallelWriter::builder()),
        (4, window, window >= threads)
    );
}

#[test]
fn explicit_large_batches_keep_four_in_flight_and_split_each_across_the_pool() {
    // 96 blocks / 32 = 3 batches, raised to the minimum of 4; fewer than 12 threads.
    assert_eq!(
        shape(ParallelWriter::builder().threads(12).batch_blocks(32)),
        (32, 4, false)
    );
    // The default before round 16: the same 4 batches of 24 blocks, split.
    assert_eq!(
        shape(ParallelWriter::builder().threads(12).batch_blocks(24)),
        (24, 4, false)
    );
}

#[test]
fn explicit_one_block_batches_are_each_compressed_on_one_pool_thread() {
    assert_eq!(
        shape(ParallelWriter::builder().threads(12).batch_blocks(1)),
        (1, 96, true)
    );
}

#[test]
fn one_thread_per_batch_needs_at_least_as_many_batches_in_flight_as_pool_threads() {
    // ceil(96 / 8) = 12 batches for 12 threads: one thread each.
    assert_eq!(
        shape(ParallelWriter::builder().threads(12).batch_blocks(8)),
        (8, 12, true)
    );
    // ceil(96 / 9) = 11 batches for 12 threads: split.
    assert_eq!(
        shape(ParallelWriter::builder().threads(12).batch_blocks(9)),
        (9, 11, false)
    );
}
