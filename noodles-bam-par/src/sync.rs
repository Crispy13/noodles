//! Unindexed / unsorted BAM and unmapped-tail parallel BGZF + record-boundary synchronization.

use std::{io, ops::Range};

use bstr::ByteSlice;
use libdeflater::Decompressor;
use noodles_bgzf::VirtualPosition;
use noodles_sam as sam;
use rayon::prelude::*;

use crate::{
    aux::{AuxValueRef, find_aux_raw},
    block_stream::{
        BlockSource, InflatedBlock, InflatedBlocks, MAX_BGZF_BLOCK_SIZE, inflate_bgzf_slice,
        parse_bgzf_header, peek_bgzf_block_total, trailer_crc,
    },
    planner::{ByteChunk, PlanConfig},
    progress::CancelToken,
    unindexed_jobs::range_bytes,
};

/// Initial capacity of the per-thread lookahead buffer, in BGZF blocks.
const LOOKAHEAD_BLOCKS: usize = 4;
/// A chain of this many consecutive plausible records proves a record boundary (short reads).
const SYNC_CHAIN_RECORDS: usize = 4;
/// Fewer records suffice (but at least [`SYNC_LONG_CHAIN_MIN_RECORDS`]) once the fully validated
/// chain covers this many uncompressed bytes: long-read records are validated over their whole
/// `SEQ`/`QUAL`/aux payload, so two of them are stronger evidence than four short records.
const SYNC_LONG_CHAIN_MIN_BYTES: usize = 256 * 1024;
const SYNC_LONG_CHAIN_MIN_RECORDS: usize = 2;
/// Upper bound on the uncompressed bytes kept after a candidate's block to verify its chain.
const MAX_SYNC_LOOKAHEAD_BYTES: usize = 4 * 1024 * 1024;
/// How far past the guess (in compressed bytes) record starts are searched before giving up.
const MAX_SYNC_SCAN_COMP_BYTES: u64 = 4 * 1024 * 1024;
/// Candidate blocks are dropped from the front of the lookahead buffer once this much is stale.
const SYNC_COMPACT_BYTES: usize = 1024 * 1024;
/// Largest `block_size` a record start may have. It is below 2^25, so the fourth byte of a
/// plausible `block_size` is 0 or 1, which [`next_start_candidate`] relies on.
const MAX_SYNC_RECORD_SIZE: usize = 16 * 1024 * 1024;
const _: () = assert!(MAX_SYNC_RECORD_SIZE < 1 << 25);
const QUERY_CONSUMING_MASK: u32 = (1 << 0) | (1 << 1) | (1 << 4) | (1 << 7) | (1 << 8); // M, I, S, =, X
pub(crate) const MAX_UNINDEXED_CHUNKS: usize = 512;

#[inline]
pub(crate) fn effective_unindexed_target(span: u64, target: u64) -> u64 {
    let target = target.max(1);
    target.max(span.div_ceil(MAX_UNINDEXED_CHUNKS as u64))
}

/// Largest compressed size of an ordered chunk that is due to the length of the file, up to
/// [`MAX_ORDERED_CHUNKS`] of them. With 4 MiB, a 5 GB file of 280-300 kb reads took 8-16% longer:
/// the search for a start inflates about 700 KB (compressed) there, and the chunk again.
const MAX_ORDERED_CHUNK_BYTES: u64 = 8 * 1024 * 1024;

/// Most chunks of an ordered read (512 GiB in chunks of 8 MiB); beyond it the chunks get larger.
const MAX_ORDERED_CHUNKS: u64 = 1 << 16;

/// What a call does with the results of its chunks. It decides how large the chunks of a long
/// range are that is cut without the help of an index.
#[derive(Clone, Copy, Debug)]
pub(crate) enum ChunkResults {
    /// All of them are kept until the end, so there are at most [`MAX_UNINDEXED_CHUNKS`], and
    /// the chunks grow with the range. The pull iterators use it too: they split large chunks
    /// themselves.
    Kept,
    /// They are consumed in order, and only a few are in memory at a time. A result can be as large
    /// as its chunk, so the chunks stay small.
    Ordered,
}

impl ChunkResults {
    /// The compressed size of the chunks of a range of `span` bytes, for a configured `target`.
    pub(crate) fn chunk_bytes(self, span: u64, target: u64) -> u64 {
        match self {
            Self::Kept => effective_unindexed_target(span, target),
            Self::Ordered => range_bytes(span, target.max(1), MAX_ORDERED_CHUNK_BYTES)
                .max(span.div_ceil(MAX_ORDERED_CHUNKS)),
        }
    }
}

/// Splits an unindexed or unsorted BAM file over `[header_end, eof)` into compressed-byte-balanced chunks.
///
/// # Examples
///
/// ```no_run
/// use std::{fs::File, sync::Arc};
/// use noodles_bam_par::{IoMode, ParallelReader, PlanConfig, plan_unindexed_file};
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let file = Arc::new(File::open("sample.bam")?);
/// let file_len = file.metadata()?.len();
///
/// let chunks = plan_unindexed_file(
///     reader.header(),
///     reader.header_end(),
///     file,
///     file_len,
///     IoMode::Pread,
///     true, // verify the CRC32 of each block
///     PlanConfig::default(),
/// )?;
/// println!("{} chunks", chunks.len());
/// # Ok::<_, std::io::Error>(())
/// ```
pub fn plan_unindexed_file(
    header: &sam::Header,
    header_end: VirtualPosition,
    file: std::sync::Arc<std::fs::File>,
    file_len: u64,
    io_mode: crate::IoMode,
    verify_crc: bool,
    cfg: PlanConfig,
) -> io::Result<Vec<ByteChunk>> {
    let source = BlockSource::open(file, file_len, io_mode)?;
    let eof_c = file_len.min((1u64 << 48) - 1);
    let eof_vpos = VirtualPosition::new(eof_c, 0).unwrap_or(VirtualPosition::MAX);
    plan_unindexed_range(
        header,
        header_end,
        eof_vpos,
        &source,
        verify_crc,
        cfg,
        ChunkResults::Kept,
        None,
    )
}

/// Splits `[start_vpos, end_vpos)` into compressed-byte-balanced BAM chunks without a `.bai`/`.csi` index.
#[allow(clippy::too_many_arguments)]
pub(crate) fn plan_unindexed_range(
    header: &sam::Header,
    start_vpos: VirtualPosition,
    end_vpos: VirtualPosition,
    source: &BlockSource,
    _verify_crc: bool,
    cfg: PlanConfig,
    results: ChunkResults,
    cancel: Option<&CancelToken>,
) -> io::Result<Vec<ByteChunk>> {
    let file_len = source.file_len();
    let range = match range_plan(start_vpos, end_vpos, file_len, cfg, results, cancel) {
        RangePlan::Done(chunks) => return Ok(chunks),
        RangePlan::Guesses(range) => range,
    };
    let syncer = CutSyncer::new(header, source, cancel);
    note_sync_pass();
    let synced_cuts: Vec<Option<VirtualPosition>> = range
        .guesses
        .par_iter()
        .map_init(SyncScratch::new, |scratch, &guess_c| {
            syncer.sync(scratch, guess_c, range.end_c, range.end)
        })
        .collect::<io::Result<Vec<_>>>()?;
    let mut chunks = range.chunks_from_cuts(synced_cuts);
    sort_largest_first(&mut chunks);
    Ok(chunks)
}

/// What planning one range needs: nothing more (`Done`, with zero or one chunk), or cut
/// guesses to sync to record starts (`Guesses`).
pub(crate) enum RangePlan {
    Done(Vec<ByteChunk>),
    Guesses(RangeGuesses),
}

/// The cut guesses of one range: compressed offsets every `target` bytes, each to be moved to the
/// next record start by [`CutSyncer::sync`].
pub(crate) struct RangeGuesses {
    start: VirtualPosition,
    end: VirtualPosition,
    end_c: u64,
    pub(crate) guesses: Vec<u64>,
}

/// The first steps of [`plan_unindexed_range`]: an empty or cancelled range gives no chunk, a
/// range of at most one target one chunk, and a longer one its cut guesses.
pub(crate) fn range_plan(
    start_vpos: VirtualPosition,
    end_vpos: VirtualPosition,
    file_len: u64,
    cfg: PlanConfig,
    results: ChunkResults,
    cancel: Option<&CancelToken>,
) -> RangePlan {
    if start_vpos >= end_vpos {
        return RangePlan::Done(Vec::new());
    }
    if cancel.is_some_and(CancelToken::is_cancelled) {
        return RangePlan::Done(Vec::new());
    }

    let span = end_vpos
        .compressed()
        .saturating_sub(start_vpos.compressed());
    let target = results.chunk_bytes(span, cfg.target_chunk_bytes);
    if span <= target {
        return RangePlan::Done(vec![ByteChunk {
            chunk_index: 0,
            start: start_vpos,
            end: end_vpos,
            estimated_comp_bytes: span.max(1),
        }]);
    }

    let num_parts = span.div_ceil(target).max(1) as usize;
    let start_c = start_vpos.compressed();
    let end_c = end_vpos.compressed().min(file_len);
    let guesses: Vec<u64> = (1..num_parts)
        .filter_map(|k| {
            let g = start_c.saturating_add((k as u64).saturating_mul(target));
            (g > start_c && g < end_c).then_some(g)
        })
        .collect();
    RangePlan::Guesses(RangeGuesses {
        start: start_vpos,
        end: end_vpos,
        end_c,
        guesses,
    })
}

impl RangeGuesses {
    /// The chunks between the range's start, its synced cuts (`cuts[i]` for `guesses[i]`; `None`
    /// where no record start was found) and its end, in file order.
    pub(crate) fn chunks_from_cuts(&self, cuts: Vec<Option<VirtualPosition>>) -> Vec<ByteChunk> {
        let mut boundaries = Vec::with_capacity(cuts.len() + 2);
        boundaries.push(self.start);
        for v in cuts.into_iter().flatten() {
            if v > self.start && v < self.end {
                boundaries.push(v);
            }
        }
        boundaries.push(self.end);
        boundaries.sort_unstable();
        boundaries.dedup();

        let mut chunks = Vec::with_capacity(boundaries.len().saturating_sub(1));
        for (idx, w) in boundaries.windows(2).enumerate() {
            let est = w[1].compressed().saturating_sub(w[0].compressed()).max(1);
            chunks.push(ByteChunk {
                chunk_index: idx,
                start: w[0],
                end: w[1],
                estimated_comp_bytes: est,
            });
        }
        chunks
    }

    /// The range's end.
    pub(crate) fn end(&self) -> VirtualPosition {
        self.end
    }

    /// The compressed offset past which no cut is searched.
    pub(crate) fn end_c(&self) -> u64 {
        self.end_c
    }
}

/// Orders chunks largest first (LPT scheduling), ties in file order.
pub(crate) fn sort_largest_first(chunks: &mut [ByteChunk]) {
    chunks.sort_by(|a, b| {
        b.estimated_comp_bytes
            .cmp(&a.estimated_comp_bytes)
            .then_with(|| a.chunk_index.cmp(&b.chunk_index))
    });
}

/// Scratch buffers of one worker that syncs cut guesses.
pub(crate) struct SyncScratch {
    decomp: Decompressor,
    comp: Vec<u8>,
    /// The compressed offsets of the file that `comp` holds (not used for a mapped file).
    window: Range<u64>,
    uncomp: Vec<u8>,
    /// The blocks that the last search inflated, from the one with the record start (or one
    /// before it) on.
    pub(crate) lookahead: InflatedBlocks,
}

impl SyncScratch {
    pub(crate) fn new() -> Self {
        Self {
            decomp: Decompressor::new(),
            comp: vec![0u8; 2 * MAX_BGZF_BLOCK_SIZE],
            window: 0..0,
            uncomp: vec![0u8; MAX_BGZF_BLOCK_SIZE],
            lookahead: InflatedBlocks {
                data: Vec::with_capacity(LOOKAHEAD_BLOCKS * MAX_BGZF_BLOCK_SIZE),
                blocks: Vec::new(),
            },
        }
    }
}

/// The lengths of the contigs in `header`, which the record checks of a search need.
pub(crate) fn contig_lens(header: &sam::Header) -> Vec<usize> {
    header
        .reference_sequences()
        .values()
        .map(|rs| rs.length().get())
        .collect()
}

/// The first record start at or after the first BGZF block that starts in `search` (compressed
/// offsets), or `None` if there is no such block, if no start before `end` is found after it, or
/// if `cancelled` says so. `scratch` keeps the blocks that were inflated.
pub(crate) fn find_record_start(
    source: &BlockSource,
    contig_lens: &[usize],
    cancelled: &dyn Fn() -> bool,
    search: Range<u64>,
    end: VirtualPosition,
    scratch: &mut SyncScratch,
) -> io::Result<Option<VirtualPosition>> {
    scratch.lookahead.clear();
    if cancelled() {
        return Ok(None);
    }
    let file_len = source.file_len();
    let Some(block) =
        find_next_bgzf_block(source, file_len, search.start, search.end, true, scratch)?
    else {
        return Ok(None);
    };
    sync_bam_record_at(
        source,
        file_len,
        block,
        end,
        contig_lens,
        true,
        cancelled,
        scratch,
    )
}

/// The compressed offsets where the block after the cut guess `guess_c` is searched: up to one
/// block past the guess, and not past `end_c`.
pub(crate) fn search_range(guess_c: u64, end_c: u64) -> Range<u64> {
    guess_c..(guess_c + MAX_BGZF_BLOCK_SIZE as u64 + 64).min(end_c)
}

/// Moves cut guesses to the next record start (shared by the workers of one planning pass).
pub(crate) struct CutSyncer<'a> {
    source: &'a BlockSource,
    contig_lens: Vec<usize>,
    cancel: Option<&'a CancelToken>,
}

impl<'a> CutSyncer<'a> {
    pub(crate) fn new(
        header: &sam::Header,
        source: &'a BlockSource,
        cancel: Option<&'a CancelToken>,
    ) -> Self {
        Self {
            source,
            contig_lens: contig_lens(header),
            cancel,
        }
    }

    /// The first record start at or after the first BGZF block found from `guess_c` on (searched
    /// up to one block past it, and not past `end_c`), or `None` if there is none before
    /// `end_vpos` or the planning was cancelled.
    pub(crate) fn sync(
        &self,
        scratch: &mut SyncScratch,
        guess_c: u64,
        end_c: u64,
        end_vpos: VirtualPosition,
    ) -> io::Result<Option<VirtualPosition>> {
        find_record_start(
            self.source,
            &self.contig_lens,
            &|| self.cancel.is_some_and(CancelToken::is_cancelled),
            search_range(guess_c, end_c),
            end_vpos,
            scratch,
        )
    }
}

#[cfg(test)]
thread_local! {
    /// Parallel passes that synced cut guesses, started from this thread.
    pub(crate) static SYNC_PASSES: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Counts one parallel pass of cut syncing (for the tests).
#[inline]
pub(crate) fn note_sync_pass() {
    #[cfg(test)]
    SYNC_PASSES.with(|n| n.set(n.get() + 1));
}

/// Finds record-aligned cut points inside one large chunk on demand (the pull iterators split
/// oversized planned chunks lazily, one piece per dispatch). Owns the scratch buffers.
pub(crate) struct PieceSplitter {
    contig_lens: Vec<usize>,
    scratch: SyncScratch,
}

impl PieceSplitter {
    pub(crate) fn new(header: &sam::Header) -> Self {
        Self {
            contig_lens: contig_lens(header),
            scratch: SyncScratch::new(),
        }
    }

    /// Returns a record boundary `v` with `start < v < end` at roughly `piece` compressed bytes
    /// past `start` (a few farther guesses are tried if no boundary can be proven near the first),
    /// or `None` if the range should not be split. Reads about one BGZF block plus a short
    /// lookahead, independent of the range size.
    pub(crate) fn cut(
        &mut self,
        source: &BlockSource,
        start: VirtualPosition,
        end: VirtualPosition,
        piece: u64,
    ) -> io::Result<Option<VirtualPosition>> {
        const ATTEMPTS: u64 = 4;
        let end_c = end.compressed().min(source.file_len());
        for k in 1..=ATTEMPTS {
            let guess_c = start
                .compressed()
                .saturating_add(piece.max(1).saturating_mul(k));
            if guess_c >= end_c {
                break;
            }
            let cut = find_record_start(
                source,
                &self.contig_lens,
                &|| false,
                search_range(guess_c, end_c),
                end,
                &mut self.scratch,
            )?;
            if let Some(v) = cut
                && v > start
                && v < end
            {
                return Ok(Some(v));
            }
        }
        Ok(None)
    }
}

/// Finds the first BGZF block that starts in `[search_start, search_end)` and inflates it into
/// `scratch.uncomp`, skipping empty blocks.
/// A candidate is accepted when its header parses, the header of the block after it parses (or
/// the candidate ends the file) and the candidate inflates with a matching CRC32. The block after
/// it only needs its header inside the window read from `search_start`, which covers the search
/// range, one block of the largest size and that header.
fn find_next_bgzf_block(
    source: &BlockSource,
    file_len: u64,
    search_start: u64,
    search_end: u64,
    verify_crc: bool,
    scratch: &mut SyncScratch,
) -> io::Result<Option<InflatedBlock>> {
    let SyncScratch {
        decomp,
        comp: comp_scratch,
        window,
        uncomp: uncomp_scratch,
        ..
    } = scratch;
    if search_start >= search_end || search_start >= file_len {
        return Ok(None);
    }

    // The window holds every candidate start of the search range, the candidate's whole block and
    // the header of the block after it (`peek_bgzf_block_total` reads 8 bytes past a header with
    // the `BC` subfield).
    const NEXT_HEADER_BYTES: u64 = 18 + 8;
    let win_len = (file_len - search_start)
        .min((search_end - search_start) + MAX_BGZF_BLOCK_SIZE as u64 + NEXT_HEADER_BYTES)
        as usize;
    let slice: &[u8] = match source {
        #[cfg(unix)]
        BlockSource::Mmap { mapped, .. } => {
            let full = mapped.as_slice();
            let end_idx = (search_start as usize)
                .saturating_add(win_len)
                .min(full.len());
            full.get(search_start as usize..end_idx).unwrap_or(&[])
        }
        BlockSource::File { .. } | BlockSource::Custom { .. } => {
            if comp_scratch.len() < win_len {
                comp_scratch.resize(win_len, 0);
            }
            *window = 0..0;
            let got = source.read_window(search_start, &mut comp_scratch[..win_len])?;
            *window = search_start..search_start + got as u64;
            &comp_scratch[..got]
        }
    };

    let scan_limit = ((search_end - search_start) as usize).min(slice.len().saturating_sub(18));
    if scan_limit == 0 {
        return Ok(None);
    }
    let search_end_off = (scan_limit + 3).min(slice.len());
    let mut off = 0usize;
    let found = |block: &[u8], coffset: u64, total: usize, isize: usize| {
        Ok(Some(InflatedBlock {
            coffset,
            next_coffset: coffset + total as u64,
            crc: trailer_crc(block, total),
            ustart: 0,
            ulen: isize,
            whole: true,
        }))
    };

    while off < scan_limit {
        let Some(rel) = slice[off..search_end_off].find(b"\x1f\x8b\x08\x04") else {
            break;
        };
        off += rel;
        let cand_c = search_start + off as u64;
        let Ok((block_total, _, _, _, _)) = parse_bgzf_header(&slice[off..], cand_c) else {
            off += 1;
            continue;
        };

        let next_off = off + block_total;
        let next_c = cand_c + block_total as u64;
        if next_c != file_len {
            if next_off + 18 > slice.len() {
                off += 1;
                continue;
            }
            // Only the next block's header: the block itself may end past the window.
            if peek_bgzf_block_total(&slice[next_off..]).is_none() {
                off += 1;
                continue;
            }
        }

        if let Ok((_, isize)) =
            inflate_bgzf_slice(&slice[off..], cand_c, decomp, uncomp_scratch, verify_crc)
        {
            if isize > 0 {
                return found(&slice[off..], cand_c, block_total, isize);
            }
            let mut cur_c = next_c;
            while cur_c < search_end && cur_c < file_len {
                let rel_blk = (cur_c - search_start) as usize;
                let blk_slice: &[u8] = if rel_blk + 26 <= slice.len() {
                    &slice[rel_blk..]
                } else {
                    break;
                };
                match inflate_bgzf_slice(blk_slice, cur_c, decomp, uncomp_scratch, verify_crc) {
                    Ok((bt, sz)) if sz > 0 => return found(blk_slice, cur_c, bt, sz),
                    Ok((bt, _)) => cur_c += bt as u64,
                    Err(_) => break,
                }
            }
        }
        off += 1;
    }

    Ok(None)
}

/// Mutable state of one record-boundary search (reused buffers plus the block cursor).
struct SyncCursor<'a> {
    source: &'a BlockSource,
    file_len: u64,
    end_vpos: VirtualPosition,
    verify_crc: bool,
    cancelled: &'a dyn Fn() -> bool,
    decomp: &'a mut Decompressor,
    comp_scratch: &'a mut [u8],
    window: &'a mut Range<u64>,
    uncomp_scratch: &'a mut [u8],
    /// The blocks from the one being searched (or some before it) on.
    lookahead: &'a mut InflatedBlocks,
    cur_c: u64,
    reached_end: bool,
}

impl SyncCursor<'_> {
    /// Inflates and appends the next block. Returns `Ok(false)` on cancellation or when the next
    /// block cannot be inflated (the search then gives up).
    fn extend(&mut self) -> io::Result<bool> {
        let Some(block) = extend_sync_lookahead(
            self.source,
            self.file_len,
            self.end_vpos,
            self.verify_crc,
            self.cancelled,
            self.decomp,
            self.comp_scratch,
            self.window,
            self.uncomp_scratch,
            &mut self.lookahead.data,
            &mut self.cur_c,
            &mut self.reached_end,
        )?
        else {
            return Ok(false);
        };
        self.lookahead.blocks.push(block);
        Ok(true)
    }

    /// Drops fully scanned leading blocks once enough stale bytes accumulated. Returns the new
    /// index of the block that was at `first_live`.
    fn compact(&mut self, first_live: usize) -> usize {
        let InflatedBlocks { data, blocks } = &mut *self.lookahead;
        let stale = blocks[first_live].ustart;
        if stale < SYNC_COMPACT_BYTES {
            return first_live;
        }
        data.drain(..stale);
        blocks.drain(..first_live);
        for b in blocks {
            b.ustart -= stale;
        }
        0
    }
}

/// Finds the first BAM record boundary at or after the BGZF block `blk0` (whose inflated bytes
/// are in `scratch.uncomp`).
///
/// Record starts are searched in `blk0` first and then in the following blocks, up to
/// [`MAX_SYNC_SCAN_COMP_BYTES`] of compressed data past `blk0`: with long reads (records of
/// hundreds of KiB) most blocks contain no record start at all. A start is accepted when it
/// begins a chain of [`SYNC_CHAIN_RECORDS`] plausible records, or of at least
/// [`SYNC_LONG_CHAIN_MIN_RECORDS`] records covering [`SYNC_LONG_CHAIN_MIN_BYTES`]. Offsets whose
/// `block_size` cannot be in range are skipped without a check ([`next_start_candidate`]). A
/// candidate whose chain needs more data waits while blocks are added; its chain resumes after the
/// records already checked, so each complete record of it is checked once.
#[allow(clippy::too_many_arguments)]
fn sync_bam_record_at(
    source: &BlockSource,
    file_len: u64,
    blk0: InflatedBlock,
    end_vpos: VirtualPosition,
    contig_lens: &[usize],
    verify_crc: bool,
    cancelled: &dyn Fn() -> bool,
    scratch: &mut SyncScratch,
) -> io::Result<Option<VirtualPosition>> {
    let SyncScratch {
        decomp,
        comp: comp_scratch,
        window,
        uncomp: uncomp_scratch,
        lookahead,
    } = scratch;
    lookahead.clear();
    let ends_in_blk0 = blk0.coffset == end_vpos.compressed() && end_vpos.uncompressed() > 0;
    let blk0_scan_len = if ends_in_blk0 {
        blk0.ulen.min(usize::from(end_vpos.uncompressed()))
    } else {
        blk0.ulen
    };
    lookahead
        .data
        .extend_from_slice(&uncomp_scratch[..blk0_scan_len]);
    lookahead.blocks.push(InflatedBlock {
        ulen: blk0_scan_len,
        whole: blk0_scan_len == blk0.ulen,
        ..blk0
    });

    let cur_c = blk0.next_coffset;
    let reached_end = cur_c >= file_len
        || ends_in_blk0
        || VirtualPosition::new(cur_c, 0).unwrap_or(VirtualPosition::MAX) >= end_vpos;

    if comp_scratch.len() < 2 * MAX_BGZF_BLOCK_SIZE {
        comp_scratch.resize(2 * MAX_BGZF_BLOCK_SIZE, 0);
    }

    let mut cur = SyncCursor {
        source,
        file_len,
        end_vpos,
        verify_crc,
        cancelled,
        decomp,
        comp_scratch,
        window,
        uncomp_scratch,
        lookahead,
        cur_c,
        reached_end,
    };

    let scan_comp_limit = blk0.coffset.saturating_add(MAX_SYNC_SCAN_COMP_BYTES);
    // Candidates whose chain needs more data, each with how far its chain has been checked.
    let mut pending: Vec<(usize, ChainProgress)> = Vec::new();
    let mut j = 0usize;
    loop {
        if cancelled() {
            return Ok(None);
        }
        // Keep one block of context ahead of the block being scanned (cheap prefetch that
        // resolves nearly every short-read candidate without a second pass).
        while cur.lookahead.blocks.len() <= j + 1 && !cur.reached_end {
            if !cur.extend()? {
                return Ok(None);
            }
        }
        let blk = cur.lookahead.blocks[j];

        pending.clear();
        let block_end = blk.ustart + blk.ulen;
        let mut u = blk.ustart;
        loop {
            // The offsets skipped here are ones the chain check rejects at once.
            u = next_start_candidate(&cur.lookahead.data, u, block_end);
            if u >= block_end || (cur.lookahead.data.len() < u + 36 && cur.reached_end) {
                break;
            }
            let mut progress = ChainProgress::new(u);
            match chain_status_from(
                &cur.lookahead.data,
                &mut progress,
                contig_lens,
                cur.reached_end,
            ) {
                ChainStatus::Valid => return Ok(sync_vpos(blk, u, end_vpos)),
                ChainStatus::NeedMore => pending.push((u, progress)),
                ChainStatus::Invalid => {}
            }
            u += 1;
        }

        // Resolve candidates whose chain extends past the loaded blocks.
        while !pending.is_empty() {
            let can_grow = |c: &SyncCursor<'_>| {
                !c.reached_end && c.lookahead.data.len() - blk.ustart < MAX_SYNC_LOOKAHEAD_BYTES
            };
            if can_grow(&cur) && !cur.extend()? {
                return Ok(None);
            }
            // At the end of the data (or at the lookahead cap) nothing more can arrive, so a
            // chain that still needs data is invalid.
            let more_possible = can_grow(&cur);
            // The lookahead only grew since the last check, so each chain resumes where it
            // stopped (`compact` runs between blocks, when nothing is pending).
            let mut still = Vec::new();
            for &(u, mut progress) in &pending {
                match chain_status_from(
                    &cur.lookahead.data,
                    &mut progress,
                    contig_lens,
                    cur.reached_end,
                ) {
                    ChainStatus::Valid => return Ok(sync_vpos(blk, u, end_vpos)),
                    ChainStatus::NeedMore if more_possible => still.push((u, progress)),
                    ChainStatus::NeedMore | ChainStatus::Invalid => {}
                }
            }
            pending = still;
        }

        // No usable record start in this block: try the next one.
        j += 1;
        if cur.lookahead.blocks.len() <= j && (cur.reached_end || !cur.extend()?) {
            return Ok(None);
        }
        if cur.lookahead.blocks[j].coffset >= scan_comp_limit {
            return Ok(None);
        }
        j = cur.compact(j);
    }
}

/// The first offset in `from..end` at which a record can start by its `block_size`, or `end`.
///
/// A `block_size` of at most [`MAX_SYNC_RECORD_SIZE`] (below 2^25) has 0 or 1 as its fourth
/// byte, so an offset whose fourth byte is in `buf` and is 2 or more is skipped: there
/// [`chain_status_from`] would reject the start at its `block_size` check. The fourth bytes are
/// searched with `memchr2` (`bstr`'s `find_byteset`). An offset whose `block_size` is not
/// complete in `buf` is returned, for the chain check to decide.
#[inline]
pub(crate) fn next_start_candidate(buf: &[u8], from: usize, end: usize) -> usize {
    // Offsets below `buf.len() - 3` have all four `block_size` bytes in `buf`.
    let complete_end = end.min(buf.len().saturating_sub(3));
    if from >= complete_end {
        return from.min(end);
    }
    match buf[from + 3..complete_end + 3].find_byteset([0u8, 1]) {
        Some(i) => from + i,
        None => complete_end,
    }
}

#[inline]
fn sync_vpos(blk: InflatedBlock, u: usize, end_vpos: VirtualPosition) -> Option<VirtualPosition> {
    let u16_off = u16::try_from(u - blk.ustart).ok()?;
    let vpos = VirtualPosition::new(blk.coffset, u16_off)?;
    (vpos < end_vpos).then_some(vpos)
}

/// Inflates the block at `cur_c`, appends its bytes to `lookahead` and moves `cur_c` past it.
/// `None` on cancellation or when the block cannot be inflated.
#[allow(clippy::too_many_arguments)]
fn extend_sync_lookahead(
    source: &BlockSource,
    file_len: u64,
    end_vpos: VirtualPosition,
    verify_crc: bool,
    cancelled: &dyn Fn() -> bool,
    decomp: &mut Decompressor,
    comp_scratch: &mut [u8],
    window: &mut Range<u64>,
    uncomp_scratch: &mut [u8],
    lookahead: &mut Vec<u8>,
    cur_c: &mut u64,
    reached_end: &mut bool,
) -> io::Result<Option<InflatedBlock>> {
    if cancelled() {
        return Ok(None);
    }

    let c = *cur_c;
    let block: &[u8] = match source {
        #[cfg(unix)]
        BlockSource::Mmap { mapped, .. } => mapped.as_slice().get(c as usize..).unwrap_or(&[]),
        BlockSource::File { .. } | BlockSource::Custom { .. } => {
            let held = if window.contains(&c) {
                window.end - c
            } else {
                0
            };
            if held < MAX_BGZF_BLOCK_SIZE as u64 && (held == 0 || window.end < file_len) {
                // Keep what is held from `c` on, and read on after it.
                let held = held as usize;
                let len = (window.end - window.start) as usize;
                *window = 0..0;
                comp_scratch.copy_within(len - held..len, 0);
                let got = source.read_window(c + held as u64, &mut comp_scratch[held..])?;
                *window = c..c + (held + got) as u64;
            }
            let held = (c - window.start) as usize..(window.end - window.start) as usize;
            &comp_scratch[held]
        }
    };
    let Ok((bt, isize)) = inflate_bgzf_slice(block, c, decomp, uncomp_scratch, verify_crc) else {
        return Ok(None);
    };

    let at_mid_end = c == end_vpos.compressed() && end_vpos.uncompressed() > 0;
    let append_len = if at_mid_end {
        isize.min(usize::from(end_vpos.uncompressed()))
    } else {
        isize
    };
    let inflated = InflatedBlock {
        coffset: c,
        next_coffset: c + bt as u64,
        crc: trailer_crc(block, bt),
        ustart: lookahead.len(),
        ulen: append_len,
        whole: append_len == isize,
    };
    lookahead.extend_from_slice(&uncomp_scratch[..append_len]);
    *cur_c = inflated.next_coffset;
    if at_mid_end
        || *cur_c >= file_len
        || VirtualPosition::new(*cur_c, 0).unwrap_or(VirtualPosition::MAX) >= end_vpos
    {
        *reached_end = true;
    }
    Ok(Some(inflated))
}

#[inline(always)]
fn read_i32_le(buf: &[u8]) -> Option<i32> {
    let b: [u8; 4] = buf.try_into().ok()?;
    Some(i32::from_le_bytes(b))
}

#[inline(always)]
fn read_u32_le(buf: &[u8]) -> Option<u32> {
    let b: [u8; 4] = buf.try_into().ok()?;
    Some(u32::from_le_bytes(b))
}

#[cfg(test)]
thread_local! {
    /// Complete records checked by [`chain_status_from`] on this thread (for the tests).
    pub(crate) static FULL_RECORD_CHECKS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
    /// Calls of [`chain_status_from`] on this thread (for the tests).
    pub(crate) static CHAIN_STATUS_CALLS: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Outcome of validating the record chain starting at one candidate offset.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum ChainStatus {
    /// The chain is long enough and every record in it is plausible.
    Valid,
    /// Everything seen so far is plausible but more inflated bytes are needed to decide.
    NeedMore,
    /// The candidate is not a record start.
    Invalid,
}

/// How far the chain of records from one candidate offset has been checked: the next record's
/// offset in the buffer, and the records and bytes checked so far. Every complete record is
/// checked once: a candidate that waits for more data resumes from here (see
/// [`chain_status_from`]).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct ChainProgress {
    pos: usize,
    count: usize,
    covered: usize,
}

impl ChainProgress {
    /// Nothing checked yet of the chain that starts at `start`.
    pub(crate) fn new(start: usize) -> Self {
        Self {
            pos: start,
            count: 0,
            covered: 0,
        }
    }
}

/// The chain of records starting at `buf[start..]`, checked from its start in one go
/// ([`chain_status_from`] with a fresh progress; the tests' reference for resumed checks).
#[cfg(test)]
pub(crate) fn chain_status(
    buf: &[u8],
    start: usize,
    contig_lens: &[usize],
    reached_end: bool,
) -> ChainStatus {
    chain_status_from(
        buf,
        &mut ChainProgress::new(start),
        contig_lens,
        reached_end,
    )
}

/// Validates the chain of records that `progress` started, from where it stopped, and advances
/// `progress` past every record it accepts.
///
/// The chain is accepted after [`SYNC_CHAIN_RECORDS`] plausible records, or after at least
/// [`SYNC_LONG_CHAIN_MIN_RECORDS`] records covering [`SYNC_LONG_CHAIN_MIN_BYTES`]; running into
/// the end of the data (`reached_end`) after two records also accepts. Cheap fixed-field checks
/// run as soon as a record's head is available, so a random offset with a plausible `block_size`
/// is rejected without waiting for the (possibly huge) rest of the record.
///
/// `buf` must extend the buffer of the earlier calls with the same `progress` (the same bytes up
/// to their length, then more): a complete record's check depends on its own bytes only, so the
/// records already accepted are not checked again, and the result is what a check of the whole
/// chain from its start would give on `buf`.
pub(crate) fn chain_status_from(
    buf: &[u8],
    progress: &mut ChainProgress,
    contig_lens: &[usize],
    reached_end: bool,
) -> ChainStatus {
    #[cfg(test)]
    CHAIN_STATUS_CALLS.with(|n| n.set(n.get() + 1));
    let more = if reached_end {
        ChainStatus::Invalid
    } else {
        ChainStatus::NeedMore
    };

    loop {
        let ChainProgress {
            pos,
            count,
            covered,
        } = *progress;
        if count >= SYNC_CHAIN_RECORDS
            || (count >= SYNC_LONG_CHAIN_MIN_RECORDS && covered >= SYNC_LONG_CHAIN_MIN_BYTES)
        {
            return ChainStatus::Valid;
        }
        if pos == buf.len() {
            return if reached_end {
                if count >= 2 {
                    ChainStatus::Valid
                } else {
                    ChainStatus::Invalid
                }
            } else {
                ChainStatus::NeedMore
            };
        }
        let Some(bs_raw) = buf.get(pos..pos + 4).and_then(read_u32_le) else {
            return more;
        };
        let bs = bs_raw as usize;
        if !(32..=MAX_SYNC_RECORD_SIZE).contains(&bs) {
            return ChainStatus::Invalid;
        }
        let body = pos + 4;
        let avail = buf.len() - body;

        // Fixed fields and read name: `32 + l_read_name` (at most 287) bytes of the record.
        let head_need = bs.min(32 + usize::from(u8::MAX));
        if avail < head_need {
            return more;
        }
        let name_end = 32 + usize::from(buf[body + 8]);
        if name_end > bs {
            return ChainStatus::Invalid;
        }
        if avail < name_end {
            return more;
        }
        if !is_plausible_record_head(&buf[body..body + name_end], bs, contig_lens) {
            return ChainStatus::Invalid;
        }

        let Some(rec) = buf.get(body..body + bs) else {
            return more;
        };
        #[cfg(test)]
        FULL_RECORD_CHECKS.with(|n| n.set(n.get() + 1));
        if !is_plausible_bam_record(rec, contig_lens) {
            return ChainStatus::Invalid;
        }
        *progress = ChainProgress {
            pos: body + bs,
            count: count + 1,
            covered: covered + 4 + bs,
        };
    }
}

/// Checks the fixed header fields, the read name and the declared field layout of a record whose
/// full length is `rec_len`. `rec` only needs to hold the first `32 + l_read_name` bytes.
fn is_plausible_record_head(rec: &[u8], rec_len: usize, contig_lens: &[usize]) -> bool {
    if rec.len() < 32 || rec_len < 32 {
        return false;
    }

    let Some(ref_id) = read_i32_le(&rec[0..4]) else {
        return false;
    };
    let Some(rpos) = read_i32_le(&rec[4..8]) else {
        return false;
    };
    if ref_id == -1 {
        if rpos != -1 {
            return false;
        }
    } else if ref_id < 0
        || (ref_id as usize) >= contig_lens.len()
        || rpos < -1
        || (rpos >= 0 && (rpos as usize) >= contig_lens[ref_id as usize])
    {
        return false;
    }

    let l_read_name = usize::from(rec[8]);
    if l_read_name == 0 || 32 + l_read_name > rec.len() {
        return false;
    }
    let name_bytes = &rec[32..32 + l_read_name];
    if name_bytes.last().copied() != Some(0) {
        return false;
    }
    if !name_bytes[..l_read_name - 1]
        .iter()
        .all(|&b| (0x21..=0x7e).contains(&b))
    {
        return false;
    }

    let n_cigar_op = usize::from(u16::from_le_bytes([rec[12], rec[13]]));
    let Some(l_seq) = read_i32_le(&rec[16..20]) else {
        return false;
    };
    if !(0..=10_000_000).contains(&l_seq) {
        return false;
    }
    let l_seq_u = l_seq as usize;

    let Some(next_ref_id) = read_i32_le(&rec[20..24]) else {
        return false;
    };
    let Some(next_pos) = read_i32_le(&rec[24..28]) else {
        return false;
    };
    if next_ref_id == -1 {
        if next_pos != -1 {
            return false;
        }
    } else if next_ref_id < 0
        || (next_ref_id as usize) >= contig_lens.len()
        || next_pos < -1
        || (next_pos >= 0 && (next_pos as usize) >= contig_lens[next_ref_id as usize])
    {
        return false;
    }

    // The declared CIGAR / sequence / quality layout must fit inside the record.
    let cigar_off = 32 + l_read_name;
    let Some(cigar_bytes) = n_cigar_op.checked_mul(4) else {
        return false;
    };
    let Some(seq_off) = cigar_off.checked_add(cigar_bytes) else {
        return false;
    };
    let Some(qual_off) = seq_off.checked_add(l_seq_u.div_ceil(2)) else {
        return false;
    };
    let Some(aux_off) = qual_off.checked_add(l_seq_u) else {
        return false;
    };
    aux_off <= rec_len
}

pub(crate) fn is_plausible_bam_record(rec: &[u8], contig_lens: &[usize]) -> bool {
    if !is_plausible_record_head(rec, rec.len(), contig_lens) {
        return false;
    }

    // The head check guarantees these offsets are in bounds and do not overflow.
    let l_read_name = usize::from(rec[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([rec[12], rec[13]]));
    let l_seq_u = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]) as usize;
    let cigar_off = 32 + l_read_name;
    let seq_off = cigar_off + n_cigar_op * 4;
    let qual_off = seq_off + l_seq_u.div_ceil(2);
    let aux_off = qual_off + l_seq_u;

    // A `CG:B,I` long CIGAR replaces the stored one (htslib `bam_tag2cigar`), which is then only a
    // placeholder of any shape: its ops and query length are not checked.
    if n_cigar_op > 0 && !has_cg_cigar(rec, n_cigar_op, l_seq_u, cigar_off, aux_off) {
        let mut query_len = 0usize;
        let cigar_slice = &rec[cigar_off..seq_off];
        let (ops, []) = cigar_slice.as_chunks::<4>() else {
            return false;
        };
        for &raw in ops {
            let w = u32::from_le_bytes(raw);
            let op = w & 0x0F;
            let len = (w >> 4) as usize;
            // Zero-length ops are legal (and `0S mN` is the placeholder of an empty `SEQ`).
            if op > 8 {
                return false;
            }
            if ((QUERY_CONSUMING_MASK >> op) & 1) != 0 {
                let Some(next) = query_len.checked_add(len) else {
                    return false;
                };
                query_len = next;
            }
        }
        if l_seq_u > 0 && query_len != l_seq_u {
            return false;
        }
    }

    let qual_slice = &rec[qual_off..aux_off];
    if !qual_slice.is_empty() {
        let all_missing = qual_slice.iter().all(|&q| q == 0xFF);
        if !all_missing && !quality_scores_in_range(qual_slice) {
            return false;
        }
    }

    validate_aux_tags(&rec[aux_off..])
}

/// `true` if every quality score is at most 93 (`!` to `~` in SAM), as
/// `qual.iter().all(|&q| q <= 93)`. The maximum of each 4 KiB chunk is compared once: a loop LLVM
/// vectorizes, where the early exit of `all` keeps it to one byte at a time.
#[inline]
pub(crate) fn quality_scores_in_range(qual: &[u8]) -> bool {
    qual.chunks(4096)
        .all(|c| c.iter().fold(0u8, |m, &q| m.max(q)) <= 93)
}

/// `true` if the effective CIGAR of the record comes from its `CG` tag, by the `bam_tag2cigar`
/// rule (see [`effective_cigar`](crate::ext::effective_cigar)): the first stored op is
/// `l_seq S`, the record is placed, and the first `CG` tag is a `B,I` / `B,i` array of at least
/// `n_cigar_op` and fewer than `2^29` elements. A malformed aux block is "no".
fn has_cg_cigar(
    rec: &[u8],
    n_cigar_op: usize,
    l_seq: usize,
    cigar_off: usize,
    aux_off: usize,
) -> bool {
    let w0 = u32::from_le_bytes([
        rec[cigar_off],
        rec[cigar_off + 1],
        rec[cigar_off + 2],
        rec[cigar_off + 3],
    ]);
    let ref_id = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
    let pos = i32::from_le_bytes([rec[4], rec[5], rec[6], rec[7]]);
    // Cheap tests first (this runs for every record), like `effective_cigar`.
    if w0 != (4 | ((l_seq as u32) << 4)) || ref_id < 0 || pos < 0 {
        return false;
    }
    matches!(
        find_aux_raw(&rec[aux_off..], *b"CG"),
        Ok(Some(AuxValueRef::Array {
            subtype: b'I' | b'i',
            count,
            ..
        })) if count >= n_cigar_op && count < 1 << 29
    )
}

fn validate_aux_tags(aux: &[u8]) -> bool {
    let mut p = 0usize;
    while p < aux.len() {
        if p + 3 > aux.len() {
            return false;
        }
        let t0 = aux[p];
        let t1 = aux[p + 1];
        if !t0.is_ascii_alphabetic() || !t1.is_ascii_alphanumeric() {
            return false;
        }
        let ty = aux[p + 2];
        p += 3;
        match ty {
            b'A' | b'c' | b'C' => p += 1,
            b's' | b'S' => p += 2,
            b'i' | b'I' | b'f' => p += 4,
            b'Z' | b'H' => {
                let Some(nul_rel) = aux[p..].find_byte(0) else {
                    return false;
                };
                if !aux[p..p + nul_rel]
                    .iter()
                    .all(|&b| (0x20..=0x7e).contains(&b) || b == b'\t')
                {
                    return false;
                }
                p += nul_rel + 1;
            }
            b'B' => {
                let Some(cnt_slice) = aux.get(p + 1..p + 5) else {
                    return false;
                };
                let Some(cnt) = read_u32_le(cnt_slice).map(|v| v as usize) else {
                    return false;
                };
                let sub = aux[p];
                let elem_sz = match sub {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => return false,
                };
                let Some(arr_bytes) = cnt.checked_mul(elem_sz) else {
                    return false;
                };
                let Some(next) = p.checked_add(5).and_then(|v| v.checked_add(arr_bytes)) else {
                    return false;
                };
                p = next;
            }
            _ => return false,
        }
        if p > aux.len() {
            return false;
        }
    }
    p == aux.len()
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Framed (`block_size` + payload) unaligned record with `l_seq` bases of valid sequence and
    /// quality and no aux data.
    fn framed_record(name: &str, l_seq: usize) -> Vec<u8> {
        let l_read_name = name.len() + 1;
        let mut r = Vec::new();
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.push(l_read_name as u8);
        r.push(0);
        r.extend_from_slice(&4680u16.to_le_bytes());
        r.extend_from_slice(&0u16.to_le_bytes());
        r.extend_from_slice(&4u16.to_le_bytes());
        r.extend_from_slice(&(l_seq as u32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name.as_bytes());
        r.push(0);
        r.extend(std::iter::repeat_n(0x12u8, l_seq.div_ceil(2)));
        r.extend(std::iter::repeat_n(30u8, l_seq));
        let mut out = (r.len() as u32).to_le_bytes().to_vec();
        out.extend(r);
        out
    }

    fn chain(n: usize, l_seq: usize) -> Vec<u8> {
        (0..n)
            .flat_map(|i| framed_record(&format!("r{i}"), l_seq))
            .collect()
    }

    #[test]
    fn short_chains_need_four_records() {
        let contigs = [1_000usize];
        let three = chain(3, 100);
        assert_eq!(
            chain_status(&three, 0, &contigs, false),
            ChainStatus::NeedMore
        );
        // At the end of the data two records are enough (existing behaviour).
        assert_eq!(chain_status(&three, 0, &contigs, true), ChainStatus::Valid);
        let one = chain(1, 100);
        assert_eq!(chain_status(&one, 0, &contigs, true), ChainStatus::Invalid);
        let four = chain(4, 100);
        assert_eq!(chain_status(&four, 0, &contigs, false), ChainStatus::Valid);
    }

    #[test]
    fn two_long_records_are_a_valid_chain() {
        let contigs = [1_000usize];
        let mut two = chain(2, 100_000); // ~300 KB of record data
        two.extend_from_slice(&[0xAB; 7]); // trailing bytes are never inspected
        assert_eq!(chain_status(&two, 0, &contigs, false), ChainStatus::Valid);
        // One record alone (not at the end) needs more data, and is invalid at the end.
        let one = chain(1, 100_000);
        assert_eq!(
            chain_status(&one, 0, &contigs, false),
            ChainStatus::NeedMore
        );
        assert_eq!(chain_status(&one, 0, &contigs, true), ChainStatus::Invalid);
        // A truncated second record is undecided until more data arrives.
        let cut = chain(2, 100_000);
        let cut = &cut[..cut.len() - 10];
        assert_eq!(chain_status(cut, 0, &contigs, false), ChainStatus::NeedMore);
        // Two records below the 256 KiB threshold are not enough while more data may follow.
        let small = chain(2, 30_000);
        assert_eq!(
            chain_status(&small, 0, &contigs, false),
            ChainStatus::NeedMore
        );
    }

    #[test]
    fn long_chain_validation_is_not_weakened() {
        let contigs = [1_000usize];
        // A corrupt second record (bad quality byte) invalidates an otherwise long chain.
        let mut bad = chain(2, 100_000);
        let second = framed_record("r0", 100_000).len();
        let qual_at = second + 4 + 32 + 3 + 50_000 + 77;
        bad[qual_at] = 200;
        assert_eq!(chain_status(&bad, 0, &contigs, false), ChainStatus::Invalid);
        // Garbage with a plausible `block_size` is rejected from its head, without waiting for
        // the rest of the (huge) record.
        let mut garbage = vec![0u8; 400];
        garbage[..4].copy_from_slice(&5_000_000u32.to_le_bytes());
        garbage[4..8].copy_from_slice(&7i32.to_le_bytes()); // ref id outside the contigs
        assert_eq!(
            chain_status(&garbage, 0, &contigs, false),
            ChainStatus::Invalid
        );
        // Mid-record offsets of a valid chain are not record starts.
        let good = chain(4, 100_000);
        for off in [1usize, 4, 5, 40, 1_000, 12_345] {
            assert_ne!(
                chain_status(&good, off, &contigs, true),
                ChainStatus::Valid,
                "off {off}"
            );
        }
    }
}
