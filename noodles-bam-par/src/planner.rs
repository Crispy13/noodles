//! Unified `.bai` / `.csi` compressed-byte-weighted partition planning, BED coalescing,
//! and unmapped-tail subdivision.

use std::{io, ops::Bound};

use noodles_bam::{Index as BamIndex, bai};
use noodles_bgzf::VirtualPosition;
use noodles_core::{Position, Region, region::Interval};
use noodles_csi::{
    self as csi, BinningIndex, binning_index::index::reference_sequence::bin::Chunk,
};
use noodles_sam as sam;
use rayon::prelude::*;

use crate::{block_stream::BlockSource, progress::CancelToken, sync::plan_unindexed_range};

const BAI_LINEAR_SHIFT: usize = 14; // 16,384 bp per BAI linear index bin
const BAI_METADATA_BIN: usize = 37_450;

/// Tuning parameters for parallel BAM partitioning and BED region coalescing.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PlanConfig {
    /// Target compressed byte budget per Rayon task (default: 4 MiB).
    pub target_chunk_bytes: u64,
    /// Maximum compressed byte gap across which adjacent BED targets are grouped
    /// into a single sequential sweep (default: 512 KiB).
    pub merge_gap_bytes: u64,
    /// Optional flanking base pairs added on both sides of `WindowTask::fetch_interval`
    /// for pileup callers that need local context (default: 0).
    pub halo_bp: usize,
    /// Optional maximum genomic span (in bp) for any single emitted window (`plan_windows` / `MultiBamReader`).
    pub max_window_bp: Option<usize>,
}

impl Default for PlanConfig {
    fn default() -> Self {
        Self {
            target_chunk_bytes: 4 * 1024 * 1024,
            merge_gap_bytes: 512 * 1024,
            halo_bp: 0,
            max_window_bp: None,
        }
    }
}

impl PlanConfig {
    /// Returns a copy with `target_chunk_bytes` set (clamped to at least 1 byte).
    pub fn with_target_chunk_bytes(mut self, bytes: u64) -> Self {
        self.target_chunk_bytes = bytes.max(1);
        self
    }

    /// Returns a copy with `merge_gap_bytes` set.
    pub fn with_merge_gap_bytes(mut self, bytes: u64) -> Self {
        self.merge_gap_bytes = bytes;
        self
    }

    /// Returns a copy with `halo_bp` set.
    pub fn with_halo_bp(mut self, halo_bp: usize) -> Self {
        self.halo_bp = halo_bp;
        self
    }

    /// Caps the maximum genomic span (in base pairs) of any emitted pileup window (default: `None`).
    pub fn with_max_window_bp(mut self, max_bp: usize) -> Self {
        self.max_window_bp = Some(max_bp.max(1));
        self
    }
}

/// Contiguous whole-file virtual-offset partition aligned to BAM record boundaries.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct ByteChunk {
    /// Zero-based sequential order of this chunk in the planned range.
    pub chunk_index: usize,
    /// Inclusive start virtual position (guaranteed record-aligned).
    pub start: VirtualPosition,
    /// Exclusive end virtual position (guaranteed record-aligned or EOF).
    pub end: VirtualPosition,
    /// Estimated compressed span in bytes (`end.compressed() - start.compressed()`).
    pub estimated_comp_bytes: u64,
}

/// Single resolved region or split sub-tile inside a [`RegionTask`].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct TargetRegion {
    /// Original index of this region in the caller's `&[Region]` slice.
    pub original_index: usize,
    /// 1-based inclusive start coordinate.
    pub start: Position,
    /// 1-based inclusive end coordinate.
    pub end: Position,
    /// For hotspot-split non-first tiles, emit only reads with `alignment_start >= d`
    /// so boundary-spanning reads are never duplicated across tiles.
    pub dedup_start: Option<Position>,
}

/// Coalesced parallel region-fetch unit covering one or more targets on one reference sequence.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RegionTask {
    /// Deterministic sorted task ordinal (`0..N`).
    pub task_index: usize,
    /// Reference sequence ID (`tid`) in the BAM header.
    pub reference_sequence_id: usize,
    /// Targets sorted by `(start, end, original_index)`.
    pub targets: Vec<TargetRegion>,
    /// Maximum `end` coordinate across `targets` (enables early-exit while streaming).
    pub max_target_end: Position,
    /// Merged BGZF chunks covering `targets`.
    pub bgzf_chunks: Vec<Chunk>,
    /// Sum of compressed byte spans across `bgzf_chunks`.
    pub estimated_comp_bytes: u64,
}

/// Byte-balanced pileup/analysis window with disjoint `emit_interval` and padded `fetch_interval`.
///
/// Adjacent windows partition coordinates disjointly (`emit_interval`), while `fetch_interval`
/// streams overlapping reads. Extract 1-based `usize` bounds via
/// `task.emit_interval.start().map(|p| p.get()).unwrap_or(1)` and clip read updates to
/// `start..=end` (`buf[pos - start]`) so boundary-crossing reads are never double-counted. Use
/// [`PlanConfig::with_max_window_bp`] to cap buffer length in sparse regions.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct WindowTask {
    /// Deterministic genomic order ordinal (`0..N`).
    pub window_index: usize,
    /// Reference sequence ID (`tid`) in the BAM header.
    pub reference_sequence_id: usize,
    /// Strictly disjoint 1-based inclusive interval owned by this window (`Option<Position>` -> `usize` via `.get()`).
    pub emit_interval: Interval,
    /// Fetch interval (expanded around `emit_interval` by `±`[`PlanConfig::halo_bp`], clamped to `[1, contig_len]`).
    pub fetch_interval: Interval,
    /// Merged BGZF chunks covering `fetch_interval`.
    pub bgzf_chunks: Vec<Chunk>,
    /// Sum of compressed byte spans across `bgzf_chunks`.
    pub estimated_comp_bytes: u64,
}

impl WindowTask {
    /// Returns the 1-based inclusive `(start, end)` bounds of [`Self::emit_interval`].
    #[inline]
    pub fn emit_range(&self) -> (usize, usize) {
        let start = self.emit_interval.start().map(usize::from).unwrap_or(1);
        let end = self.emit_interval.end().map(usize::from).unwrap_or(start);
        (start, end)
    }

    /// Returns the number of bases covered by [`Self::emit_interval`] (`end - start + 1`).
    #[inline]
    pub fn emit_len(&self) -> usize {
        let (start, end) = self.emit_range();
        end.saturating_sub(start) + 1
    }

    /// Returns the 1-based inclusive `(start, end)` bounds of [`Self::fetch_interval`].
    #[inline]
    pub fn fetch_range(&self) -> (usize, usize) {
        let start = self.fetch_interval.start().map(usize::from).unwrap_or(1);
        let end = self.fetch_interval.end().map(usize::from).unwrap_or(start);
        (start, end)
    }
}

#[inline]
pub(crate) fn pos_or_err(raw: usize) -> io::Result<Position> {
    Position::try_from(raw).map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid position {raw}: {e}"),
        )
    })
}

#[inline]
pub(crate) fn index_shift(index: &BamIndex) -> usize {
    match index {
        BamIndex::Bai(_) => BAI_LINEAR_SHIFT,
        BamIndex::Csi(csi_idx) => usize::from(csi_idx.min_shift()).min(28),
    }
}

/// Plans balanced whole-file chunks (`[header_end, eof)`), preserving trailing unmapped reads.
///
/// Accepts either `.bai` or `.csi` (`noodles_bam::Index`). Returned tasks are ordered descending by
/// `estimated_comp_bytes` (LPT scheduling) and carry their sequential `chunk_index`.
pub fn plan_whole_file(
    header_end: VirtualPosition,
    file_len: u64,
    index: &BamIndex,
    cfg: PlanConfig,
) -> Vec<ByteChunk> {
    let eof_c = file_len.min((1u64 << 48) - 1);
    let eof_vpos = VirtualPosition::new(eof_c, 0).unwrap_or(VirtualPosition::MAX);
    if header_end >= eof_vpos {
        return Vec::new();
    }

    let mut offsets = Vec::with_capacity(8192);
    offsets.push(header_end);
    offsets.push(eof_vpos);

    match index {
        BamIndex::Bai(bai_idx) => collect_bai_offsets(bai_idx, header_end, eof_vpos, &mut offsets),
        BamIndex::Csi(csi_idx) => collect_csi_offsets(csi_idx, header_end, eof_vpos, &mut offsets),
    }

    offsets.sort_unstable();
    offsets.dedup();

    let target_bytes = cfg.target_chunk_bytes.max(1);
    let mut chunks = Vec::new();
    let mut group_start = offsets[0];

    for (idx, &v) in offsets.iter().enumerate().skip(1) {
        let comp_span = v.compressed().saturating_sub(group_start.compressed());
        let is_last = idx + 1 == offsets.len();
        if (comp_span >= target_bytes || is_last) && v > group_start {
            chunks.push(ByteChunk {
                chunk_index: chunks.len(),
                start: group_start,
                end: v,
                estimated_comp_bytes: comp_span.max(1),
            });
            group_start = v;
        }
    }

    chunks.sort_by(|a, b| {
        b.estimated_comp_bytes
            .cmp(&a.estimated_comp_bytes)
            .then_with(|| a.chunk_index.cmp(&b.chunk_index))
    });

    chunks
}

fn collect_bai_offsets(
    bai_idx: &bai::Index,
    header_end: VirtualPosition,
    eof_vpos: VirtualPosition,
    offsets: &mut Vec<VirtualPosition>,
) {
    for rs in bai_idx.reference_sequences() {
        for (&bin_id, bin) in rs.bins() {
            if bin_id == BAI_METADATA_BIN {
                continue;
            }
            for chunk in bin.chunks() {
                for v in [chunk.start(), chunk.end()] {
                    if v >= header_end && v <= eof_vpos {
                        offsets.push(v);
                    }
                }
            }
        }
        for &v in rs.index() {
            if v > VirtualPosition::MIN && v >= header_end && v <= eof_vpos {
                offsets.push(v);
            }
        }
    }
}

fn collect_csi_offsets(
    csi_idx: &csi::Index,
    header_end: VirtualPosition,
    eof_vpos: VirtualPosition,
    offsets: &mut Vec<VirtualPosition>,
) {
    let max_bin = csi_leaf_first_bin(csi_idx.depth())
        .and_then(|first| {
            let leafs = 1usize.checked_shl(u32::from(csi_idx.depth()) * 3)?;
            first.checked_add(leafs)
        })
        .unwrap_or(usize::MAX);

    for rs in csi_idx.reference_sequences() {
        for (&bin_id, bin) in rs.bins() {
            if bin_id >= max_bin {
                continue;
            }
            for chunk in bin.chunks() {
                for v in [chunk.start(), chunk.end()] {
                    if v >= header_end && v <= eof_vpos {
                        offsets.push(v);
                    }
                }
            }
        }
        for &v in rs.index().values() {
            if v > VirtualPosition::MIN && v >= header_end && v <= eof_vpos {
                offsets.push(v);
            }
        }
    }
}

/// Returns the best lower-bound virtual position where unplaced unmapped (`tid == -1`) records begin.
pub(crate) fn find_unmapped_start_vpos(
    header_end: VirtualPosition,
    index: &BamIndex,
) -> VirtualPosition {
    let mut best_end: Option<VirtualPosition> = None;
    for rs in BinningIndex::reference_sequences(index) {
        if let Some(meta) = rs.metadata() {
            let end = meta.end_position();
            best_end = Some(match best_end {
                Some(prev) => prev.max(end),
                None => end,
            });
        }
    }
    if let Some(pos) = best_end {
        return pos.max(header_end);
    }
    index
        .last_first_record_start_position()
        .map(|p| p.max(header_end))
        .unwrap_or(header_end)
}

/// Plans whole-file chunks from `.bai`/`.csi`, automatically subdividing any oversized gaps or
/// trailing unmapped regions (`> 2 * target_chunk_bytes`) using speculative record sync.
pub(crate) fn plan_whole_file_with_tail_sync(
    header: &sam::Header,
    header_end: VirtualPosition,
    source: &BlockSource,
    index: &BamIndex,
    verify_crc: bool,
    cfg: PlanConfig,
    cancel: Option<&CancelToken>,
) -> io::Result<Vec<ByteChunk>> {
    let base = plan_whole_file(header_end, source.file_len(), index, cfg);
    let split_threshold = cfg.target_chunk_bytes.max(1).saturating_mul(2);
    if !base
        .iter()
        .any(|c| c.estimated_comp_bytes > split_threshold)
    {
        return Ok(base);
    }

    let mut ordered = Vec::with_capacity(base.len());
    for chunk in base {
        if chunk.estimated_comp_bytes > split_threshold {
            let sub = plan_unindexed_range(
                header,
                chunk.start,
                chunk.end,
                source,
                verify_crc,
                cfg,
                cancel,
            )?;
            ordered.extend(sub);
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

    Ok(ordered)
}

struct RawTile {
    ref_id: usize,
    start: Position,
    end: Position,
    original_index: usize,
    dedup_start: Option<Position>,
    bgzf_chunks: Vec<Chunk>,
    min_c: u64,
    max_c: u64,
    eff_end_c: u64,
}

#[inline]
pub(crate) fn effective_compressed_end(
    index: &BamIndex,
    ref_id: usize,
    end_pos: Position,
    min_c: u64,
    raw_max_c: u64,
) -> u64 {
    let raw_hi = raw_max_c.max(min_c);
    let BamIndex::Bai(bai_idx) = index else {
        return raw_hi;
    };
    let Some(rs) = bai_idx.reference_sequences().get(ref_id) else {
        return raw_hi;
    };
    let linear = rs.index();
    let next_bin = ((end_pos.get().saturating_sub(1)) >> BAI_LINEAR_SHIFT).saturating_add(1);
    let scan_end = next_bin.saturating_add(16).min(linear.len());
    for &vpos in linear.get(next_bin..scan_end).into_iter().flatten() {
        if vpos > VirtualPosition::MIN {
            let c = vpos.compressed();
            if c >= min_c {
                return c.min(raw_hi).max(min_c);
            }
        }
    }
    raw_hi
}

#[inline]
fn schedule_tasks_hybrid<T>(
    tasks: &mut [T],
    target_bytes: u64,
    est_bytes: impl Fn(&T) -> u64,
    seq_idx: impl Fn(&T) -> usize,
) {
    if tasks.len() <= 256 {
        tasks.sort_by(|a, b| {
            est_bytes(b)
                .cmp(&est_bytes(a))
                .then_with(|| seq_idx(a).cmp(&seq_idx(b)))
        });
        return;
    }
    let heavy_thresh = (target_bytes / 2).max(1);
    tasks.sort_by(|a, b| {
        let ah = est_bytes(a) >= heavy_thresh;
        let bh = est_bytes(b) >= heavy_thresh;
        match (ah, bh) {
            (true, false) => std::cmp::Ordering::Less,
            (false, true) => std::cmp::Ordering::Greater,
            (true, true) => est_bytes(b)
                .cmp(&est_bytes(a))
                .then_with(|| seq_idx(a).cmp(&seq_idx(b))),
            (false, false) => seq_idx(a).cmp(&seq_idx(b)),
        }
    });
}

fn push_interval_tile(
    index: &BamIndex,
    ref_id: usize,
    sub_start: Position,
    sub_end: Position,
    original_index: usize,
    dedup_start: Option<Position>,
    out: &mut Vec<RawTile>,
) -> io::Result<()> {
    let bgzf_chunks = index.query(ref_id, Interval::from(sub_start..=sub_end))?;
    if bgzf_chunks.is_empty() {
        return Ok(());
    }
    let min_c = bgzf_chunks
        .iter()
        .map(|c| c.start().compressed())
        .min()
        .unwrap_or(0);
    let max_c = bgzf_chunks
        .iter()
        .map(|c| c.end().compressed())
        .max()
        .unwrap_or(min_c);
    let eff_end_c = effective_compressed_end(index, ref_id, sub_end, min_c, max_c);
    out.push(RawTile {
        ref_id,
        start: sub_start,
        end: sub_end,
        original_index,
        dedup_start,
        bgzf_chunks,
        min_c,
        max_c,
        eff_end_c,
    });
    Ok(())
}

fn build_tiles_for_region(
    header: &sam::Header,
    index: &BamIndex,
    original_index: usize,
    region: &Region,
    target_bytes: u64,
) -> io::Result<Vec<RawTile>> {
    let (ref_id, start, end) = resolve_closed_region(header, region)?;
    let shift = index_shift(index);
    if ((start.get().saturating_sub(1)) >> shift) == ((end.get().saturating_sub(1)) >> shift) {
        let mut local = Vec::with_capacity(1);
        push_interval_tile(index, ref_id, start, end, original_index, None, &mut local)?;
        return Ok(local);
    }
    let sub_intervals =
        split_interval_by_index_bytes(index, ref_id, start, end, target_bytes, None)?;
    let mut local = Vec::with_capacity(sub_intervals.len());
    for (sub_idx, (sub_start, sub_end)) in sub_intervals.into_iter().enumerate() {
        push_interval_tile(
            index,
            ref_id,
            sub_start,
            sub_end,
            original_index,
            if sub_idx > 0 { Some(sub_start) } else { None },
            &mut local,
        )?;
    }
    Ok(local)
}

fn coalesce_raw_tiles(
    mut tiles: Vec<RawTile>,
    cfg: PlanConfig,
    target_bytes: u64,
) -> Vec<RegionTask> {
    tiles.sort_by(|a, b| {
        a.ref_id
            .cmp(&b.ref_id)
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
            .then_with(|| a.original_index.cmp(&b.original_index))
    });

    let mut tasks = Vec::new();
    let mut cur_tiles: Vec<TargetRegion> = Vec::new();
    let mut cur_chunks: Vec<Chunk> = Vec::new();
    let mut cur_ref: Option<usize> = None;
    let mut cur_min_c = 0u64;
    let mut cur_eff_end_c = 0u64;
    let mut cur_max_end = Position::MIN;

    let flush_task = |tasks: &mut Vec<RegionTask>,
                      ref_id: usize,
                      tiles_buf: &mut Vec<TargetRegion>,
                      chunks_buf: &mut Vec<Chunk>,
                      max_end: Position,
                      min_c: u64,
                      eff_end_c: u64| {
        if tiles_buf.is_empty() {
            return;
        }
        let mut sorted_targets = std::mem::take(tiles_buf);
        sorted_targets.sort_by(|a, b| {
            a.start
                .cmp(&b.start)
                .then_with(|| a.end.cmp(&b.end))
                .then_with(|| a.original_index.cmp(&b.original_index))
        });
        let raw_chunks = std::mem::take(chunks_buf);
        let merged = merge_bgzf_chunks(raw_chunks, 0);
        let raw_sum = sum_chunk_comp_bytes(&merged);
        let est_bytes = eff_end_c.saturating_sub(min_c).max(1).min(raw_sum);
        tasks.push(RegionTask {
            task_index: tasks.len(),
            reference_sequence_id: ref_id,
            targets: sorted_targets,
            max_target_end: max_end,
            bgzf_chunks: merged,
            estimated_comp_bytes: est_bytes,
        });
    };

    for tile in tiles {
        let can_merge = match cur_ref {
            Some(r) if r == tile.ref_id => {
                let close_in_file = tile.min_c <= cur_eff_end_c.saturating_add(cfg.merge_gap_bytes);
                let new_end_c = cur_eff_end_c.max(tile.eff_end_c);
                let combined_span = new_end_c.saturating_sub(cur_min_c);
                let adds_no_bytes = tile.min_c >= cur_min_c && tile.eff_end_c <= cur_eff_end_c;
                close_in_file && (adds_no_bytes || combined_span <= target_bytes)
            }
            _ => false,
        };

        if !can_merge {
            if let Some(r) = cur_ref {
                flush_task(
                    &mut tasks,
                    r,
                    &mut cur_tiles,
                    &mut cur_chunks,
                    cur_max_end,
                    cur_min_c,
                    cur_eff_end_c,
                );
            }
            cur_ref = Some(tile.ref_id);
            cur_min_c = tile.min_c;
            cur_eff_end_c = tile.eff_end_c.max(tile.max_c.min(tile.eff_end_c));
            cur_max_end = tile.end;
        } else {
            cur_min_c = cur_min_c.min(tile.min_c);
            cur_eff_end_c = cur_eff_end_c.max(tile.eff_end_c);
            cur_max_end = cur_max_end.max(tile.end);
        }

        cur_tiles.push(TargetRegion {
            original_index: tile.original_index,
            start: tile.start,
            end: tile.end,
            dedup_start: tile.dedup_start,
        });
        cur_chunks.extend(tile.bgzf_chunks);
    }

    if let Some(r) = cur_ref {
        flush_task(
            &mut tasks,
            r,
            &mut cur_tiles,
            &mut cur_chunks,
            cur_max_end,
            cur_min_c,
            cur_eff_end_c,
        );
    }

    schedule_tasks_hybrid(
        &mut tasks,
        target_bytes,
        |t| t.estimated_comp_bytes,
        |t| t.task_index,
    );
    tasks
}

/// Resolves, hotspot-splits, and BGZF-coalesces arbitrary BED/genomic regions into [`RegionTask`]s.
///
/// Works identically with `.bai` or `.csi` (`noodles_bam::Index`). Returned tasks are sorted
/// descending by `estimated_comp_bytes` (LPT scheduling).
pub fn plan_regions(
    header: &sam::Header,
    index: &BamIndex,
    regions: &[Region],
    cfg: PlanConfig,
) -> io::Result<Vec<RegionTask>> {
    if regions.is_empty() {
        return Ok(Vec::new());
    }

    let target_bytes = cfg.target_chunk_bytes.max(1);
    let tiles: Vec<RawTile> = if regions.len() >= 256 {
        let per_reg = regions
            .par_iter()
            .enumerate()
            .map(|(original_index, region)| {
                build_tiles_for_region(header, index, original_index, region, target_bytes)
            })
            .collect::<io::Result<Vec<_>>>()?;
        per_reg.into_iter().flatten().collect()
    } else {
        let mut v = Vec::with_capacity(regions.len());
        for (original_index, region) in regions.iter().enumerate() {
            v.extend(build_tiles_for_region(
                header,
                index,
                original_index,
                region,
                target_bytes,
            )?);
        }
        v
    };

    Ok(coalesce_raw_tiles(tiles, cfg, target_bytes))
}

/// Plans strictly disjoint site spans coalesced into byte-bounded [`RegionTask`]s for site-jumping pileup.
pub(crate) fn plan_regions_for_sites(
    header: &sam::Header,
    index: &BamIndex,
    sites: &[Region],
    cfg: PlanConfig,
) -> io::Result<Vec<RegionTask>> {
    if sites.is_empty() {
        return Ok(Vec::new());
    }
    let mut resolved: Vec<(usize, Position, Position)> = if sites.len() >= 256 {
        sites
            .par_iter()
            .map(|reg| resolve_closed_region(header, reg))
            .collect::<io::Result<Vec<_>>>()?
    } else {
        let mut v = Vec::with_capacity(sites.len());
        for reg in sites {
            v.push(resolve_closed_region(header, reg)?);
        }
        v
    };

    resolved.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });
    let mut merged: Vec<(usize, Position, Position)> = Vec::with_capacity(resolved.len());
    for (ref_id, start, end) in resolved {
        if let Some(last) = merged.last_mut()
            && last.0 == ref_id
            && start.get() <= last.2.get().saturating_add(1)
        {
            if end > last.2 {
                last.2 = end;
            }
            continue;
        }
        merged.push((ref_id, start, end));
    }

    let target_bytes = cfg.target_chunk_bytes.max(1);
    let shift = index_shift(index);
    let build_span = |ref_id: usize, start: Position, end: Position| -> io::Result<Vec<RawTile>> {
        if ((start.get().saturating_sub(1)) >> shift) == ((end.get().saturating_sub(1)) >> shift) {
            let mut local = Vec::with_capacity(1);
            push_interval_tile(index, ref_id, start, end, 0, None, &mut local)?;
            return Ok(local);
        }
        let subs = split_interval_by_index_bytes(index, ref_id, start, end, target_bytes, None)?;
        let mut local = Vec::with_capacity(subs.len());
        for (s, e) in subs {
            push_interval_tile(index, ref_id, s, e, 0, None, &mut local)?;
        }
        Ok(local)
    };

    let mut tiles: Vec<RawTile> = if merged.len() >= 64 {
        let per_span = merged
            .par_iter()
            .map(|&(ref_id, start, end)| build_span(ref_id, start, end))
            .collect::<io::Result<Vec<_>>>()?;
        per_span.into_iter().flatten().collect()
    } else {
        let mut v = Vec::with_capacity(merged.len());
        for (ref_id, start, end) in merged {
            v.extend(build_span(ref_id, start, end)?);
        }
        v
    };

    for (idx, tile) in tiles.iter_mut().enumerate() {
        tile.original_index = idx;
    }

    Ok(coalesce_raw_tiles(tiles, cfg, target_bytes))
}

/// Splits `regions` (or all contigs in `header` when `None`) into `.bai`/`.csi` byte-balanced
/// pileup/analysis windows with disjoint `emit_interval`s and optional `±halo_bp` padding.
///
/// Returned tasks are ordered descending by `estimated_comp_bytes` (LPT scheduling).
pub fn plan_windows(
    header: &sam::Header,
    index: &BamIndex,
    regions: Option<&[Region]>,
    cfg: PlanConfig,
) -> io::Result<Vec<WindowTask>> {
    plan_windows_all(header, index, regions, cfg, false)
}

pub(crate) fn plan_windows_all(
    header: &sam::Header,
    index: &BamIndex,
    regions: Option<&[Region]>,
    cfg: PlanConfig,
    include_empty: bool,
) -> io::Result<Vec<WindowTask>> {
    let mut resolved: Vec<(usize, Position, Position, usize)> = match regions {
        Some(regs) => {
            let resolve_one = |reg: &Region| {
                let (ref_id, start, end) = resolve_closed_region(header, reg)?;
                let contig_len = header
                    .reference_sequences()
                    .get_index(ref_id)
                    .map(|(_, rs)| rs.length().get())
                    .unwrap_or(end.get());
                Ok((ref_id, start, end, contig_len))
            };
            if regs.len() >= 256 {
                regs.par_iter()
                    .map(resolve_one)
                    .collect::<io::Result<Vec<_>>>()?
            } else {
                let mut v = Vec::with_capacity(regs.len());
                for reg in regs {
                    v.push(resolve_one(reg)?);
                }
                v
            }
        }
        None => {
            let mut v = Vec::with_capacity(header.reference_sequences().len());
            for (ref_id, (_, rs)) in header.reference_sequences().iter().enumerate() {
                let len = rs.length().get();
                let end = pos_or_err(len)?;
                v.push((ref_id, Position::MIN, end, len));
            }
            v
        }
    };

    if resolved.is_empty() {
        return Ok(Vec::new());
    }

    resolved.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });
    let mut merged_spans: Vec<(usize, Position, Position, usize)> =
        Vec::with_capacity(resolved.len());
    for (ref_id, start, end, contig_len) in resolved {
        if let Some(last) = merged_spans.last_mut()
            && last.0 == ref_id
            && start.get() <= last.2.get().saturating_add(1)
        {
            if end > last.2 {
                last.2 = end;
            }
            continue;
        }
        merged_spans.push((ref_id, start, end, contig_len));
    }

    let target_bytes = cfg.target_chunk_bytes.max(1);
    let build_span_windows = |(ref_id, span_start, span_end, contig_len): (
        usize,
        Position,
        Position,
        usize,
    )|
     -> io::Result<Vec<WindowTask>> {
        let mut local = Vec::new();
        for (emit_start, emit_end) in split_interval_by_index_bytes(
            index,
            ref_id,
            span_start,
            span_end,
            target_bytes,
            cfg.max_window_bp,
        )? {
            let fetch_start_bp = emit_start.get().saturating_sub(cfg.halo_bp).max(1);
            let fetch_end_bp = emit_end.get().saturating_add(cfg.halo_bp).min(contig_len);
            let fetch_start = pos_or_err(fetch_start_bp)?;
            let fetch_end = pos_or_err(fetch_end_bp)?;

            let emit_interval = Interval::from(emit_start..=emit_end);
            let fetch_interval = Interval::from(fetch_start..=fetch_end);

            let raw_chunks = index.query(ref_id, fetch_interval)?;
            let bgzf_chunks = merge_bgzf_chunks(raw_chunks, 0);
            if !include_empty && bgzf_chunks.is_empty() {
                continue;
            }
            let raw_sum = sum_chunk_comp_bytes(&bgzf_chunks);
            let est_bytes = if let Some(first) = bgzf_chunks.first() {
                let min_c = first.start().compressed();
                let raw_max_c = bgzf_chunks
                    .last()
                    .map(|c| c.end().compressed())
                    .unwrap_or(min_c);
                let eff_end = effective_compressed_end(index, ref_id, fetch_end, min_c, raw_max_c);
                eff_end.saturating_sub(min_c).max(1).min(raw_sum)
            } else {
                raw_sum
            };

            local.push(WindowTask {
                window_index: 0,
                reference_sequence_id: ref_id,
                emit_interval,
                fetch_interval,
                bgzf_chunks,
                estimated_comp_bytes: est_bytes,
            });
        }
        Ok(local)
    };

    let mut windows: Vec<WindowTask> = if merged_spans.len() >= 64 {
        let per_span = merged_spans
            .par_iter()
            .copied()
            .map(build_span_windows)
            .collect::<io::Result<Vec<_>>>()?;
        per_span.into_iter().flatten().collect()
    } else {
        let mut out = Vec::with_capacity(merged_spans.len());
        for span in merged_spans {
            out.extend(build_span_windows(span)?);
        }
        out
    };

    for (idx, w) in windows.iter_mut().enumerate() {
        w.window_index = idx;
    }

    schedule_tasks_hybrid(
        &mut windows,
        target_bytes,
        |w| w.estimated_comp_bytes,
        |w| w.window_index,
    );

    Ok(windows)
}

pub(crate) fn resolve_closed_region(
    header: &sam::Header,
    region: &Region,
) -> io::Result<(usize, Position, Position)> {
    let ref_sequences = header.reference_sequences();
    let ref_id = ref_sequences.get_index_of(region.name()).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("region reference sequence not found in BAM header: {region:?}"),
        )
    })?;
    let (_, ref_map) = ref_sequences.get_index(ref_id).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("missing reference sequence entry for index {ref_id}"),
        )
    })?;
    let contig_len = ref_map.length().get();
    let max_pos = pos_or_err(contig_len)?;

    let start = match region.start() {
        Bound::Included(p) => p,
        Bound::Excluded(p) => p
            .checked_add(1)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "region start overflow"))?,
        Bound::Unbounded => Position::MIN,
    };

    let end = match region.end() {
        Bound::Included(p) => p.min(max_pos),
        Bound::Excluded(p) => {
            if p.get() <= 1 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("empty or reversed region interval: {region:?}"),
                ));
            }
            pos_or_err((p.get() - 1).min(contig_len))?
        }
        Bound::Unbounded => max_pos,
    };

    if start > end {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("empty or reversed region interval: {region:?}"),
        ));
    }

    Ok((ref_id, start, end))
}

#[inline]
fn csi_leaf_first_bin(depth: u8) -> Option<usize> {
    let shift = u32::from(depth).checked_mul(3)?;
    let n = 1usize.checked_shl(shift)?;
    Some((n - 1) / 7)
}

pub(crate) fn collect_bin_compressed_points(
    index: &BamIndex,
    ref_id: usize,
    start_bp: usize,
    end_bp: usize,
) -> (usize, Vec<(usize, u64)>) {
    let shift = index_shift(index);
    let bin_start = (start_bp.saturating_sub(1)) >> shift;
    let bin_end = (end_bp.saturating_sub(1)) >> shift;
    let mut pts = Vec::new();

    match index {
        BamIndex::Bai(bai_idx) => {
            let Some(rs) = bai_idx.reference_sequences().get(ref_id) else {
                return (shift, pts);
            };
            let linear = rs.index();
            if bin_start < linear.len() {
                let hi = bin_end.min(linear.len() - 1);
                for (bin_idx, &vpos) in linear.iter().enumerate().take(hi + 1).skip(bin_start) {
                    if vpos > VirtualPosition::MIN {
                        pts.push((bin_idx, vpos.compressed()));
                    }
                }
            }
        }
        BamIndex::Csi(csi_idx) => {
            let Some(rs) = csi_idx.reference_sequences().get(ref_id) else {
                return (shift, pts);
            };
            let Some(first_leaf) = csi_leaf_first_bin(csi_idx.depth()) else {
                return (shift, pts);
            };
            let bin_lo = first_leaf.saturating_add(bin_start);
            let bin_hi = first_leaf.saturating_add(bin_end);

            for (&bin_id, &vpos) in rs.index() {
                if bin_id >= bin_lo && bin_id <= bin_hi && vpos > VirtualPosition::MIN {
                    pts.push((bin_id - first_leaf, vpos.compressed()));
                }
            }
            for (&bin_id, bin) in rs.bins() {
                if bin_id >= bin_lo
                    && bin_id <= bin_hi
                    && let Some(min_c) = bin.chunks().iter().map(|c| c.start().compressed()).min()
                {
                    pts.push((bin_id - first_leaf, min_c));
                }
            }
            pts.sort_unstable();
            pts.dedup_by_key(|x| x.0);
        }
    }

    (shift, pts)
}

#[inline]
pub(crate) fn push_capped_range(
    out: &mut Vec<(Position, Position)>,
    start_bp: usize,
    end_bp: usize,
    max_window_bp: Option<usize>,
) -> io::Result<()> {
    if start_bp > end_bp {
        return Ok(());
    }
    let Some(cap) = max_window_bp.map(|v| v.max(1)) else {
        out.push((pos_or_err(start_bp)?, pos_or_err(end_bp)?));
        return Ok(());
    };
    let mut s = start_bp;
    while s <= end_bp {
        let e = s.saturating_add(cap - 1).min(end_bp);
        out.push((pos_or_err(s)?, pos_or_err(e)?));
        s = e + 1;
    }
    Ok(())
}

fn split_interval_by_index_bytes(
    index: &BamIndex,
    ref_id: usize,
    start: Position,
    end: Position,
    target_bytes: u64,
    max_window_bp: Option<usize>,
) -> io::Result<Vec<(Position, Position)>> {
    let start_bp = start.get();
    let end_bp = end.get();
    let shift = index_shift(index);
    if max_window_bp.is_none()
        && (start_bp.saturating_sub(1) >> shift) == (end_bp.saturating_sub(1) >> shift)
    {
        return Ok(vec![(start, end)]);
    }

    let (_, pts) = collect_bin_compressed_points(index, ref_id, start_bp, end_bp);
    if pts.is_empty() {
        let mut out = Vec::new();
        push_capped_range(&mut out, start_bp, end_bp, max_window_bp)?;
        return Ok(out);
    }

    let window_size = 1usize << shift;
    let mut out = Vec::new();
    let mut cur_start = start_bp;
    let mut anchor_c: Option<u64> = None;

    for (bin_idx, c) in pts {
        match anchor_c {
            None => anchor_c = Some(c),
            Some(anchor) => {
                if c.saturating_sub(anchor) >= target_bytes {
                    let split_end = bin_idx.saturating_mul(window_size);
                    if split_end >= cur_start && split_end < end_bp {
                        push_capped_range(&mut out, cur_start, split_end, max_window_bp)?;
                        cur_start = split_end + 1;
                        anchor_c = Some(c);
                    }
                }
            }
        }
    }

    if cur_start <= end_bp {
        push_capped_range(&mut out, cur_start, end_bp, max_window_bp)?;
    }

    Ok(out)
}

/// Merges overlapping or nearby BGZF [`Chunk`]s sorted by start offset.
pub fn merge_bgzf_chunks(mut chunks: Vec<Chunk>, merge_gap_bytes: u64) -> Vec<Chunk> {
    if chunks.is_empty() {
        return chunks;
    }

    chunks.sort_by(|a, b| {
        a.start()
            .cmp(&b.start())
            .then_with(|| a.end().cmp(&b.end()))
    });

    let mut merged = Vec::with_capacity(chunks.len());
    let mut cur = chunks[0];

    for next in chunks.into_iter().skip(1) {
        if next.start().compressed() <= cur.end().compressed().saturating_add(merge_gap_bytes) {
            cur = Chunk::new(cur.start(), cur.end().max(next.end()));
        } else {
            merged.push(cur);
            cur = next;
        }
    }
    merged.push(cur);
    merged
}

#[inline]
pub(crate) fn sum_chunk_comp_bytes(chunks: &[Chunk]) -> u64 {
    chunks
        .iter()
        .map(|c| {
            c.end()
                .compressed()
                .saturating_sub(c.start().compressed())
                .max(1)
        })
        .sum::<u64>()
        .max(1)
}
