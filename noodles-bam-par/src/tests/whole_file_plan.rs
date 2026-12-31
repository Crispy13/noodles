//! Round 13: whole-file planning with an index syncs the cut guesses of all its oversized
//! chunks in one parallel pass.
//!
//! `plan_whole_file_with_tail_sync` groups the index offsets into chunks of about the target
//! size and splits every chunk over twice the target at record starts found by speculative
//! record sync. The oracle below builds that plan the simple way: each oversized chunk planned
//! on its own by `plan_unindexed_range`, then all chunks ordered by start, numbered, and ordered
//! largest first (ties in file order), as the planner's documentation states. Whatever the
//! number of parallel passes, the plan must equal it chunk for chunk, and it must cover
//! `[header_end, eof)` without gaps or overlaps.

use std::cell::Cell;

use noodles_bam::Index as BamIndex;
use noodles_bgzf::VirtualPosition;

use super::*;
use crate::{
    ParallelReaderBuilder,
    block_stream::BlockSource,
    planner::{ByteChunk, plan_whole_file, plan_whole_file_with_tail_sync},
    sync::{ChunkResults, SYNC_PASSES, plan_unindexed_range},
};

const TARGETS: [u64; 3] = [4 * 1024, 8 * 1024, 16 * 1024];

/// A fixture BAM with its BAI and CSI.
struct Fixture {
    name: &'static str,
    source: Arc<dyn ReadAt>,
    bai: Arc<BamIndex>,
    csi: Arc<BamIndex>,
}

fn fixtures() -> [Fixture; 2] {
    let small = super::cycle8_query::small();
    let big = super::cycle8_batch_a::big();
    [
        Fixture {
            name: "cycle8_query::small",
            source: Arc::clone(&small.source),
            bai: Arc::clone(&small.bai),
            csi: Arc::clone(&small.csi),
        },
        Fixture {
            name: "cycle8_batch_a::big",
            source: Arc::clone(&big.source),
            bai: Arc::clone(&big.bai),
            csi: Arc::clone(&big.csi),
        },
    ]
}

fn config(target: u64) -> PlanConfig {
    PlanConfig {
        target_chunk_bytes: target,
        ..PlanConfig::default()
    }
}

fn reader(fix: &Fixture, index: &Arc<BamIndex>, threads: usize, target: u64) -> ParallelReader {
    ParallelReaderBuilder::from_source(Arc::clone(&fix.source))
        .index(Arc::clone(index))
        .threads(threads)
        .plan_config(config(target))
        .build()
        .unwrap()
}

fn eof_vpos(file_len: u64) -> VirtualPosition {
    VirtualPosition::new(file_len.min((1u64 << 48) - 1), 0).unwrap()
}

/// Chunks of the index plan over twice the target: the ones split by record sync.
fn oversized(par: &ParallelReader, file_len: u64, index: &BamIndex, target: u64) -> usize {
    plan_whole_file(par.header_end(), file_len, index, config(target))
        .iter()
        .filter(|c| c.estimated_comp_bytes > 2 * target)
        .count()
}

/// The plan built one oversized chunk at a time.
fn oracle(
    par: &ParallelReader,
    source: &BlockSource,
    index: &BamIndex,
    target: u64,
    cancel: Option<&CancelToken>,
) -> Vec<ByteChunk> {
    let cfg = config(target);
    let mut ordered = Vec::new();
    for chunk in plan_whole_file(par.header_end(), source.file_len(), index, cfg) {
        if chunk.estimated_comp_bytes > 2 * target {
            ordered.extend(
                plan_unindexed_range(
                    par.header(),
                    chunk.start,
                    chunk.end,
                    source,
                    true,
                    cfg,
                    ChunkResults::Kept,
                    cancel,
                )
                .unwrap(),
            );
        } else {
            ordered.push(chunk);
        }
    }
    ordered.sort_by_key(|c| c.start);
    for (idx, chunk) in ordered.iter_mut().enumerate() {
        chunk.chunk_index = idx;
    }
    ordered.sort_by(|a, b| {
        b.estimated_comp_bytes
            .cmp(&a.estimated_comp_bytes)
            .then_with(|| a.chunk_index.cmp(&b.chunk_index))
    });
    ordered
}

/// Asserts that `chunks`, ordered by start, cover `[header_end, eof)` end to end.
fn assert_tiles(
    chunks: &[ByteChunk],
    header_end: VirtualPosition,
    eof: VirtualPosition,
    ctx: &str,
) {
    let mut by_start = chunks.to_vec();
    by_start.sort_by_key(|c| c.start);
    let mut at = header_end;
    for c in &by_start {
        assert_eq!(c.start, at, "{ctx}: gap or overlap before {c:?}");
        assert!(c.start < c.end, "{ctx}: empty chunk {c:?}");
        at = c.end;
    }
    assert_eq!(at, eof, "{ctx}: the plan stops before the end of the file");
}

#[test]
fn the_whole_file_plan_equals_the_plan_built_one_oversized_chunk_at_a_time() {
    let mut checked_split = 0;
    for fix in fixtures() {
        for (index_name, index) in [("BAI", &fix.bai), ("CSI", &fix.csi)] {
            for target in TARGETS {
                for threads in [1usize, 4] {
                    let ctx = format!(
                        "{} {index_name}, target {target} B, {threads} threads",
                        fix.name
                    );
                    let par = reader(&fix, index, threads, target);
                    let source = BlockSource::from_custom(Arc::clone(&fix.source));
                    let expected = oracle(&par, &source, index, target, None);
                    let got = par.plan_whole_file_chunks(&CancelToken::new()).unwrap();
                    assert_eq!(got, expected, "{ctx}");
                    assert_tiles(&got, par.header_end(), eof_vpos(fix.source.len()), &ctx);
                    if oversized(&par, fix.source.len(), index, target) >= 2 {
                        checked_split += 1;
                    }
                }
            }
        }
    }
    assert!(
        checked_split > 0,
        "no case had two or more oversized chunks; pick smaller targets"
    );
}

#[test]
fn oversized_chunks_are_synced_in_one_parallel_pass() {
    let big = &fixtures()[1];
    let target = TARGETS[0];
    let par = reader(big, &big.bai, 4, target);
    let n_oversized = oversized(&par, big.source.len(), &big.bai, target);
    assert!(
        n_oversized >= 3,
        "the fixture has {n_oversized} oversized chunks at {target} B"
    );

    let source = BlockSource::from_custom(Arc::clone(&big.source));
    let before = SYNC_PASSES.with(Cell::get);
    let plan = plan_whole_file_with_tail_sync(
        par.header(),
        par.header_end(),
        &source,
        &big.bai,
        true,
        config(target),
        ChunkResults::Kept,
        None,
    )
    .unwrap();
    let passes = SYNC_PASSES.with(Cell::get) - before;
    assert_eq!(
        passes,
        1,
        "{n_oversized} oversized chunks planned into {} chunks",
        plan.len()
    );
}

#[test]
fn an_index_plan_with_no_oversized_chunk_makes_no_sync_pass() {
    let big = &fixtures()[1];
    let target = 64 * 1024 * 1024;
    let par = reader(big, &big.bai, 4, target);
    assert_eq!(oversized(&par, big.source.len(), &big.bai, target), 0);

    let source = BlockSource::from_custom(Arc::clone(&big.source));
    let before = SYNC_PASSES.with(Cell::get);
    let plan = plan_whole_file_with_tail_sync(
        par.header(),
        par.header_end(),
        &source,
        &big.bai,
        true,
        config(target),
        ChunkResults::Kept,
        None,
    )
    .unwrap();
    assert_eq!(SYNC_PASSES.with(Cell::get) - before, 0);
    assert_eq!(
        plan,
        plan_whole_file(par.header_end(), big.source.len(), &big.bai, config(target))
    );
}

#[test]
fn a_cancelled_whole_file_plan_equals_the_cancelled_plan_built_one_chunk_at_a_time() {
    let cancel = CancelToken::new();
    cancel.cancel();
    for fix in fixtures() {
        for (index_name, index) in [("BAI", &fix.bai), ("CSI", &fix.csi)] {
            let target = TARGETS[0];
            let par = reader(&fix, index, 4, target);
            let source = BlockSource::from_custom(Arc::clone(&fix.source));
            let expected = oracle(&par, &source, index, target, Some(&cancel));
            let got = plan_whole_file_with_tail_sync(
                par.header(),
                par.header_end(),
                &source,
                index,
                true,
                config(target),
                ChunkResults::Kept,
                Some(&cancel),
            )
            .unwrap();
            assert_eq!(got, expected, "{} {index_name}", fix.name);
        }
    }
}
