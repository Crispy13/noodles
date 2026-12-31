//! Unified `.bai` / `.csi` compressed-byte-weighted partition planning, BED coalescing,
//! and unmapped-tail subdivision.

use std::{
    io,
    ops::{Bound, Range},
};

use noodles_bam::{Index as BamIndex, bai};
use noodles_bgzf::VirtualPosition;
use noodles_core::{Position, Region, region::Interval};
use noodles_csi::{
    self as csi, BinningIndex,
    binning_index::{
        ReferenceSequence as _,
        index::reference_sequence::{Bin, Index as _, bin::Chunk},
    },
};
use noodles_sam as sam;
use rayon::prelude::*;

use crate::{
    admission::Seg,
    block_stream::BlockSource,
    progress::CancelToken,
    sync::{
        ChunkResults, CutSyncer, RangePlan, SyncScratch, note_sync_pass, range_plan,
        sort_largest_first,
    },
};

const BAI_LINEAR_SHIFT: usize = 14; // 16,384 bp per BAI linear index bin
const BAI_METADATA_BIN: usize = 37_450;
/// Upper bound on how many earlier CSI windows the placed-unmapped back-off inspects.
const CSI_UNMAPPED_BACKOFF_WINDOWS: usize = 4096;

/// Tuning parameters for parallel BAM partitioning and BED region coalescing.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::PlanConfig;
///
/// let config = PlanConfig::default()
///     .with_target_chunk_bytes(1 << 20) // about 1 MiB of compressed input per task
///     .with_max_window_bp(1_000_000);
/// assert_eq!(config.target_chunk_bytes, 1 << 20);
/// assert_eq!(config.max_window_bp, Some(1_000_000));
/// ```
///
/// Give it to [`ParallelReaderBuilder::plan_config`](crate::ParallelReaderBuilder::plan_config).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PlanConfig {
    /// Target compressed byte budget per Rayon task (default: 4 MiB). Region tasks also never
    /// take a region shorter than an index leaf (`2^min_shift` bp) that starts in a leaf the task
    /// does not reach, unless it touches the task's last region.
    ///
    /// Without an index, the calls that read a whole file in chunks raise a target below a 512th
    /// of the file, because they search the file for the start of every chunk before they read
    /// it. The calls that return one result per chunk
    /// ([`ParallelReader::par_map_chunks`](crate::ParallelReader::par_map_chunks) and those like it)
    /// raise it to that size, so a chunk of a 100 GB file has about 195 MB.
    /// [`ParallelReader::par_chunks_ordered`](crate::ParallelReader::par_chunks_ordered) and
    /// [`ParallelReader::par_filter_to_writer`](crate::ParallelReader::par_filter_to_writer), which
    /// keep some results in memory, raise it to 8 MiB at most (more only in files over 512 GiB).
    /// The same holds for a large part of a file that its index does not cover, such as the unmapped
    /// reads at the end.
    pub target_chunk_bytes: u64,
    /// Maximum compressed byte gap across which adjacent BED targets are grouped
    /// into a single sequential sweep (default: 512 KiB). Site planning
    /// ([`ParallelReader::par_pileup_sites`](crate::ParallelReader::par_pileup_sites),
    /// [`plan_regions_for_sites`]) also never groups sites of different index leaves
    /// (`2^min_shift` bp, 16 kb for a BAI), however close their bytes are; region tasks
    /// never take a region shorter than a leaf that starts in a leaf the task does not reach
    /// (unless it touches the task's last region).
    pub merge_gap_bytes: u64,
    /// Optional flanking base pairs added on both sides of `WindowTask::fetch_interval`
    /// for pileup callers that need local context (default: 0).
    pub halo_bp: usize,
    /// Optional maximum genomic span (in bp) for any single emitted window (`plan_windows` / `MultiBamReader`).
    pub max_window_bp: Option<usize>,
    /// Optional cap on the number of targets coalesced into any single [`RegionTask`] (default: `None`).
    pub max_targets_per_task: Option<usize>,
}

impl Default for PlanConfig {
    fn default() -> Self {
        Self {
            target_chunk_bytes: 4 * 1024 * 1024,
            merge_gap_bytes: 512 * 1024,
            halo_bp: 0,
            max_window_bp: None,
            max_targets_per_task: None,
        }
    }
}

impl PlanConfig {
    /// Returns a copy with `target_chunk_bytes` set (clamped to at least 1 byte).
    ///
    /// See the example on [`PlanConfig`].
    pub fn with_target_chunk_bytes(mut self, bytes: u64) -> Self {
        self.target_chunk_bytes = bytes.max(1);
        self
    }

    /// Returns a copy with `merge_gap_bytes` set.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::PlanConfig;
    ///
    /// // Group targets that are at most 64 KiB (compressed) apart into one sweep.
    /// let config = PlanConfig::default().with_merge_gap_bytes(64 * 1024);
    /// assert_eq!(config.merge_gap_bytes, 64 * 1024);
    /// ```
    pub fn with_merge_gap_bytes(mut self, bytes: u64) -> Self {
        self.merge_gap_bytes = bytes;
        self
    }

    /// Returns a copy with `halo_bp` set.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::PlanConfig;
    ///
    /// let config = PlanConfig::default().with_halo_bp(500);
    /// assert_eq!(config.halo_bp, 500);
    /// ```
    pub fn with_halo_bp(mut self, halo_bp: usize) -> Self {
        self.halo_bp = halo_bp;
        self
    }

    /// Caps the maximum genomic span (in base pairs) of any emitted pileup window (default: `None`).
    ///
    /// See the example on [`PlanConfig`].
    pub fn with_max_window_bp(mut self, max_bp: usize) -> Self {
        self.max_window_bp = Some(max_bp.max(1));
        self
    }

    /// Caps the maximum number of targets merged into a single [`RegionTask`] (default: `None`).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::PlanConfig;
    ///
    /// let config = PlanConfig::default().with_max_targets_per_task(100);
    /// assert_eq!(config.max_targets_per_task, Some(100));
    /// ```
    pub fn with_max_targets_per_task(mut self, max_targets: usize) -> Self {
        self.max_targets_per_task = Some(max_targets.max(1));
        self
    }
}

/// Summary statistics for planned [`RegionTask`] or [`WindowTask`] batches.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, PlanStats};
/// use noodles_core::Region;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let regions: Vec<Region> = vec!["chr20:1-1000000".parse()?];
///
/// let tasks = reader.plan_regions(&regions)?;
/// let stats = PlanStats::from_region_tasks(&tasks);
/// println!("{} tasks, at most {} compressed bytes each", stats.task_count, stats.max_task_comp_bytes);
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct PlanStats {
    /// Number of planned Rayon tasks.
    pub task_count: usize,
    /// Total target regions or windows across all tasks.
    pub target_count: usize,
    /// Total merged BGZF chunk spans across all tasks.
    pub bgzf_chunk_count: usize,
    /// Sum of `estimated_comp_bytes` across all tasks.
    pub total_estimated_comp_bytes: u64,
    /// Minimum per-task `estimated_comp_bytes` (`0` if empty).
    pub min_task_comp_bytes: u64,
    /// Median per-task `estimated_comp_bytes` (`0` if empty).
    pub median_task_comp_bytes: u64,
    /// Maximum per-task `estimated_comp_bytes` (`0` if empty).
    pub max_task_comp_bytes: u64,
    /// Maximum targets/windows packed into any single task (`0` if empty).
    pub max_targets_per_task: usize,
}

impl PlanStats {
    /// Summarizes a slice of planned [`RegionTask`]s.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::PlanStats;
    ///
    /// assert_eq!(PlanStats::from_region_tasks(&[]), PlanStats::default());
    /// ```
    ///
    /// See [`PlanStats`] for a plan of a real file.
    pub fn from_region_tasks(tasks: &[RegionTask]) -> Self {
        if tasks.is_empty() {
            return Self::default();
        }
        let mut target_count = 0usize;
        let mut bgzf_chunk_count = 0usize;
        let mut max_targets = 0usize;
        let mut bytes = Vec::with_capacity(tasks.len());
        for t in tasks {
            let nt = t.targets.len();
            target_count += nt;
            bgzf_chunk_count += t.bgzf_chunks.len();
            max_targets = max_targets.max(nt);
            bytes.push(t.estimated_comp_bytes);
        }
        Self::from_collected(
            tasks.len(),
            target_count,
            bgzf_chunk_count,
            max_targets,
            bytes,
        )
    }

    /// Summarizes a slice of planned [`WindowTask`]s.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PlanStats};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let windows = reader.plan_windows(None)?; // the whole genome
    /// let stats = PlanStats::from_window_tasks(&windows);
    /// println!("{} windows, {} chunks", stats.task_count, stats.bgzf_chunk_count);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_window_tasks(tasks: &[WindowTask]) -> Self {
        if tasks.is_empty() {
            return Self::default();
        }
        let mut bgzf_chunk_count = 0usize;
        let mut bytes = Vec::with_capacity(tasks.len());
        for w in tasks {
            bgzf_chunk_count += w.bgzf_chunks.len();
            bytes.push(w.estimated_comp_bytes);
        }
        Self::from_collected(tasks.len(), tasks.len(), bgzf_chunk_count, 1, bytes)
    }

    fn from_collected(
        task_count: usize,
        target_count: usize,
        bgzf_chunk_count: usize,
        max_targets_per_task: usize,
        mut bytes: Vec<u64>,
    ) -> Self {
        bytes.sort_unstable();
        let total_estimated_comp_bytes = bytes.iter().copied().fold(0u64, u64::saturating_add);
        let min_task_comp_bytes = bytes[0];
        let median_task_comp_bytes = bytes[bytes.len() / 2];
        let max_task_comp_bytes = bytes[bytes.len() - 1];
        Self {
            task_count,
            target_count,
            bgzf_chunk_count,
            total_estimated_comp_bytes,
            min_task_comp_bytes,
            median_task_comp_bytes,
            max_task_comp_bytes,
            max_targets_per_task,
        }
    }
}

/// Contiguous whole-file virtual-offset partition aligned to BAM record boundaries.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let chunks = reader.par_map_chunks(|_, stream| Ok(stream.chunk()))?; // in file order
/// for chunk in &chunks {
///     println!("chunk {}: {} compressed bytes", chunk.chunk_index, chunk.estimated_comp_bytes);
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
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
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
/// use noodles_core::Region;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let regions: Vec<Region> = vec!["chr20:100-200".parse()?, "chr20:150-300".parse()?];
///
/// for task in reader.plan_regions(&regions)? {
///     for target in &task.targets {
///         // `original_index` is the index of the region in `regions`.
///         println!("{} {}-{}", target.original_index, target.start, target.end);
///     }
/// }
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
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
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
/// use noodles_core::Region;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let regions: Vec<Region> = vec!["chr20:100-200".parse()?, "chr21:1-500".parse()?];
///
/// for task in reader.plan_regions(&regions)? {
///     println!(
///         "task {}: reference sequence {}, {} targets, {} compressed bytes",
///         task.task_index,
///         task.reference_sequence_id,
///         task.targets.len(),
///         task.estimated_comp_bytes,
///     );
/// }
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
///
/// The closure of [`ParallelReader::par_fetch_regions`](crate::ParallelReader::par_fetch_regions)
/// gets the task it works on.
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
///
/// The pileup APIs ([`ParallelReader::par_pileup_windows`](crate::ParallelReader::par_pileup_windows)
/// and friends) plan their windows with internal byte-balanced boundaries shifted `1024` bp into an
/// index leaf (`leaf start + 1024`); callbacks see those snapped intervals in the `&WindowTask`
/// they receive.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
///
/// for window in reader.plan_windows(None)? {
///     let (start, end) = window.emit_range(); // 1-based, inclusive, disjoint from other windows
///     println!("{}:{start}-{end}", window.reference_sequence_id);
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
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
    ///
    /// See the example on [`WindowTask`].
    #[inline]
    pub fn emit_range(&self) -> (usize, usize) {
        let start = self.emit_interval.start().map(usize::from).unwrap_or(1);
        let end = self.emit_interval.end().map(usize::from).unwrap_or(start);
        (start, end)
    }

    /// Returns the number of bases covered by [`Self::emit_interval`] (`end - start + 1`).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let bases: usize = reader.plan_windows(None)?.iter().map(|w| w.emit_len()).sum();
    /// # let _ = bases;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    #[inline]
    pub fn emit_len(&self) -> usize {
        let (start, end) = self.emit_range();
        end.saturating_sub(start) + 1
    }

    /// Returns the 1-based inclusive `(start, end)` bounds of [`Self::fetch_interval`].
    ///
    /// See the example on [`WindowTask`]; `fetch_range` is the interval that the records are read for
    /// (the emit interval plus [`PlanConfig::halo_bp`] on each side).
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

/// First 0-based coordinate of the index leaf (a `2^min_shift` window, the BAI linear-index /
/// CSI leaf-bin granule) that contains the 0-based coordinate `pos0`.
///
/// Coordinate convention: this and `leaf_end` are **0-based**, while [`query_index_fast`] takes
/// 1-based inclusive [`Position`]s. To query the leaf-widened interval of the 0-based inclusive
/// interval `[y0, e0]` use `Position(leaf_floor(y0) + 1)` and `Position(leaf_end(e0))`.
/// Leaf shift of `index` exactly as [`query_index_fast`] derives it.
#[inline]
pub(crate) fn leaf_min_shift(index: &BamIndex) -> u8 {
    match index {
        BamIndex::Bai(_) => BAI_LINEAR_SHIFT as u8,
        BamIndex::Csi(csi_idx) => csi_idx.min_shift(),
    }
}

#[inline]
pub(crate) fn leaf_floor(pos0: u64, min_shift: u8) -> u64 {
    (pos0 >> min_shift) << min_shift
}

/// Exclusive 0-based end of the index leaf containing `pos0`; equivalently the **1-based
/// inclusive** last position of that leaf, which is what [`query_index_fast`] expects as `end`.
#[inline]
#[cfg(test)]
pub(crate) fn leaf_end(pos0: u64, min_shift: u8) -> u64 {
    ((pos0 >> min_shift) + 1) << min_shift
}

/// Plans balanced whole-file chunks (`[header_end, eof)`), preserving trailing unmapped reads.
///
/// Accepts either `.bai` or `.csi` (`noodles_bam::Index`). Returned tasks are ordered descending by
/// `estimated_comp_bytes` (LPT scheduling) and carry their sequential `chunk_index`.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, PlanConfig, plan_whole_file};
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let file_len = std::fs::metadata("sample.bam")?.len();
/// let index = reader.index().expect("sample.bam has an index");
///
/// let chunks = plan_whole_file(reader.header_end(), file_len, index, PlanConfig::default());
/// println!("{} chunks", chunks.len());
/// # Ok::<_, std::io::Error>(())
/// ```
///
/// Without an index use [`plan_unindexed_file`](crate::plan_unindexed_file).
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
///
/// The cut guesses of all oversized chunks are synced in one parallel pass. The plan is the same
/// as planning each oversized chunk on its own with `plan_unindexed_range`: chunks are numbered
/// in file order and returned largest first (ties in file order).
#[allow(clippy::too_many_arguments)]
pub(crate) fn plan_whole_file_with_tail_sync(
    header: &sam::Header,
    header_end: VirtualPosition,
    source: &BlockSource,
    index: &BamIndex,
    _verify_crc: bool,
    cfg: PlanConfig,
    results: ChunkResults,
    cancel: Option<&CancelToken>,
) -> io::Result<Vec<ByteChunk>> {
    let file_len = source.file_len();
    let base = plan_whole_file(header_end, file_len, index, cfg);
    let split_threshold = cfg.target_chunk_bytes.max(1).saturating_mul(2);
    if !base
        .iter()
        .any(|c| c.estimated_comp_bytes > split_threshold)
    {
        return Ok(base);
    }

    let mut ordered = Vec::with_capacity(base.len());
    let mut ranges = Vec::new();
    for chunk in base {
        if chunk.estimated_comp_bytes > split_threshold {
            match range_plan(chunk.start, chunk.end, file_len, cfg, results, cancel) {
                RangePlan::Done(sub) => ordered.extend(sub),
                RangePlan::Guesses(range) => ranges.push(range),
            }
        } else {
            ordered.push(chunk);
        }
    }

    // Every guess of every range, synced in one pass; `cuts[i]` belongs to `jobs[i]`.
    let jobs: Vec<(usize, u64)> = ranges
        .iter()
        .enumerate()
        .flat_map(|(r, range)| range.guesses.iter().map(move |&g| (r, g)))
        .collect();
    let syncer = CutSyncer::new(header, source, cancel);
    note_sync_pass();
    let cuts: Vec<Option<VirtualPosition>> = jobs
        .par_iter()
        .map_init(SyncScratch::new, |scratch, &(r, guess_c)| {
            let range = &ranges[r];
            syncer.sync(scratch, guess_c, range.end_c(), range.end())
        })
        .collect::<io::Result<Vec<_>>>()?;

    let mut cuts = cuts.into_iter();
    for range in &ranges {
        let own: Vec<_> = cuts.by_ref().take(range.guesses.len()).collect();
        ordered.extend(range.chunks_from_cuts(own));
    }

    ordered.sort_by_key(|c| c.start);
    for (idx, chunk) in ordered.iter_mut().enumerate() {
        chunk.chunk_index = idx;
    }
    sort_largest_first(&mut ordered);

    Ok(ordered)
}

struct RawTile {
    ref_id: usize,
    start: Position,
    end: Position,
    targets: Vec<TargetRegion>,
    /// 1-based inclusive intervals whose index queries produced `bgzf_chunks` (`[start, end]`
    /// unless the tile shares the query of a wider group).
    queries: Vec<(Position, Position)>,
    bgzf_chunks: Vec<Chunk>,
    min_c: u64,
    eff_end_c: u64,
}

#[derive(Default)]
struct ContigCache<'a> {
    last: Option<(&'a [u8], usize, usize)>,
}

/// A borrowed BAI or CSI: what [`query_index_ref`] needs, without owning (or cloning) the index.
#[derive(Clone, Copy, Debug)]
pub(crate) enum IndexRef<'a> {
    Bai(&'a bai::Index),
    Csi(&'a csi::Index),
}

impl<'a> From<&'a BamIndex> for IndexRef<'a> {
    #[inline]
    fn from(index: &'a BamIndex) -> Self {
        match index {
            BamIndex::Bai(i) => Self::Bai(i),
            BamIndex::Csi(i) => Self::Csi(i),
        }
    }
}

impl IndexRef<'_> {
    /// The index's own `query` (what stock `noodles` runs).
    fn query(self, ref_id: usize, interval: Interval) -> io::Result<Vec<Chunk>> {
        match self {
            Self::Bai(i) => i.query(ref_id, interval),
            Self::Csi(i) => i.query(ref_id, interval),
        }
    }
}

#[inline]
pub(crate) fn query_index_fast(
    index: &BamIndex,
    ref_id: usize,
    start: Position,
    end: Position,
    exclude_unmapped: bool,
) -> io::Result<Vec<Chunk>> {
    query_index_ref(index.into(), ref_id, start, end, exclude_unmapped)
}

/// [`query_index_fast`] over a borrowed BAI or CSI.
pub(crate) fn query_index_ref(
    index: IndexRef<'_>,
    ref_id: usize,
    start: Position,
    end: Position,
    exclude_unmapped: bool,
) -> io::Result<Vec<Chunk>> {
    if start > end {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "empty or reversed region interval",
        ));
    }

    let (min_shift, depth) = match index {
        IndexRef::Bai(_) => (BAI_LINEAR_SHIFT as u8, 5u8),
        IndexRef::Csi(csi_idx) => (csi_idx.min_shift(), csi_idx.depth()),
    };

    let total_shift = u32::from(min_shift) + 3 * u32::from(depth);
    if usize::from(depth) >= 16 || total_shift >= usize::BITS {
        return index.query(ref_id, Interval::from(start..=end));
    }
    let max_pos = 1usize << total_shift;
    if end.get() > max_pos {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "invalid end bound",
        ));
    }

    let leaf_shift = u32::from(depth) * 3;
    let leaf_first = ((1usize << leaf_shift) - 1) / 7;
    let n_bins = leaf_first + (1usize << leaf_shift);

    // Precompute inclusive reg2bins `[lo, hi]` ranges on the stack across `0..=depth`.
    let beg0 = start.get() - 1;
    let end0 = end.get() - 1;
    let mut ranges = [(0usize, 0usize); 16];
    let n_levels = usize::from(depth) + 1;
    let mut total_candidates = 0usize;
    let mut t = 0usize;
    let mut s = total_shift;
    for (l, slot) in ranges.iter_mut().take(n_levels).enumerate() {
        let lo = t + (beg0 >> s);
        let hi = t + (end0 >> s);
        *slot = (lo, hi);
        total_candidates = total_candidates.saturating_add(hi - lo + 1);
        s = s.saturating_sub(3);
        t += 1usize << (l * 3);
    }

    #[inline]
    fn push_clamped_bin(
        bin: &Bin,
        min_off: VirtualPosition,
        max_off: VirtualPosition,
        out: &mut Vec<Chunk>,
    ) {
        for &c in bin.chunks() {
            if c.end() > min_off && c.start() < max_off {
                let u = c.start().max(min_off);
                let v = c.end().min(max_off);
                if u < v {
                    out.push(Chunk::new(u, v));
                }
            }
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn collect_clamped_bins<'a, B>(
        total_candidates: usize,
        bins_len: usize,
        ranges: &[(usize, usize)],
        n_bins: usize,
        min_off: VirtualPosition,
        max_off: VirtualPosition,
        get_bin: impl Fn(usize) -> Option<&'a Bin>,
        all_bins: B,
        out: &mut Vec<Chunk>,
    ) where
        B: IntoIterator<Item = (&'a usize, &'a Bin)>,
    {
        if total_candidates <= bins_len {
            for &(lo, hi) in ranges {
                for bin_id in lo..=hi {
                    if let Some(b) = get_bin(bin_id) {
                        push_clamped_bin(b, min_off, max_off, out);
                    }
                }
            }
        } else {
            for (&bin_id, b) in all_bins {
                if bin_id < n_bins && ranges.iter().any(|&(lo, hi)| bin_id >= lo && bin_id <= hi) {
                    push_clamped_bin(b, min_off, max_off, out);
                }
            }
        }
    }

    #[inline]
    fn compute_max_off<'a>(
        end_pos: Position,
        min_shift: u8,
        leaf_first: usize,
        n_bins: usize,
        mut get_bin: impl FnMut(usize) -> Option<&'a Bin>,
    ) -> VirtualPosition {
        let next_leaf = leaf_first + ((end_pos.get() - 1) >> min_shift) + 1;
        if next_leaf >= n_bins {
            return VirtualPosition::MAX;
        }
        let probe_end = next_leaf.saturating_add(8).min(n_bins);
        for leaf in next_leaf..probe_end {
            if let Some(b) = get_bin(leaf)
                && let Some(first_start) = b.chunks().iter().map(|c| c.start()).min()
            {
                return first_start;
            }
        }
        let mut bin = probe_end;
        if bin >= n_bins {
            return VirtualPosition::MAX;
        }
        loop {
            while bin > 0 && (bin % 8) == 1 {
                bin = (bin - 1) / 8;
            }
            if bin == 0 {
                return VirtualPosition::MAX;
            }
            if let Some(b) = get_bin(bin)
                && let Some(first_start) = b.chunks().iter().map(|c| c.start()).min()
            {
                return first_start;
            }
            bin += 1;
            if bin >= n_bins {
                return VirtualPosition::MAX;
            }
        }
    }

    let mut out = Vec::new();
    match index {
        IndexRef::Bai(bai_idx) => {
            let rs = bai_idx.reference_sequences().get(ref_id).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid reference sequence ID: {ref_id}"),
                )
            })?;
            let bins = rs.bins();
            if bins.is_empty() {
                return Ok(out);
            }
            let linear = rs.index();
            let rel_off = beg0 >> min_shift;
            let mut min_off = linear.get(rel_off).copied().unwrap_or(VirtualPosition::MIN);
            if !exclude_unmapped
                && rs.metadata().is_none_or(|m| m.unmapped_record_count() > 0)
                && min_off > VirtualPosition::MIN
            {
                let prefix_len = rel_off.min(linear.len());
                let backed = linear[..prefix_len]
                    .iter()
                    .rev()
                    .find(|&&v| v < min_off)
                    .copied()
                    .unwrap_or(VirtualPosition::MIN);
                min_off = backed;
            }
            let max_off = compute_max_off(end, min_shift, leaf_first, n_bins, |id| bins.get(&id));
            collect_clamped_bins(
                total_candidates,
                bins.len(),
                &ranges[..n_levels],
                n_bins,
                min_off,
                max_off,
                |id| bins.get(&id),
                bins,
                &mut out,
            );
        }
        IndexRef::Csi(csi_idx) => {
            let rs = csi_idx.reference_sequences().get(ref_id).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("invalid reference sequence ID: {ref_id}"),
                )
            })?;
            let bins = rs.bins();
            if bins.is_empty() {
                return Ok(out);
            }
            let linear = rs.index();
            let mut min_off = linear.min_offset(min_shift, depth, start);
            // `noodles-csi` stores for every bin the smallest chunk start of the records placed in
            // the bin's own subtree. The CSI spec (and htslib) store the first record that
            // OVERLAPS the bin's first window, which also covers a read that starts in an earlier
            // leaf and lives in an ancestor bin. With a noodles-style value such a read lies
            // before `min_off` and would be cut. `MIN` is always correct (the bin list already
            // restricts the chunks), so only trust `min_off` when the index shows it was built the
            // spec way.
            if min_off > VirtualPosition::MIN
                && !csi_offsets_cover_overlaps(rs, depth, beg0 >> min_shift)
            {
                min_off = VirtualPosition::MIN;
            }
            // htslib (and other writers) derive the per-bin linear offsets from MAPPED reads only,
            // so a placed-unmapped read that precedes the first mapped read of its window lies
            // before `min_off`. Like the BAI branch, back off to the nearest earlier window with a
            // smaller offset whenever unmapped records may exist.
            if !exclude_unmapped
                && rs.metadata().is_none_or(|m| m.unmapped_record_count() > 0)
                && min_off > VirtualPosition::MIN
            {
                let first_window = beg0 >> min_shift;
                let mut backed = VirtualPosition::MIN;
                for w in (0..first_window).rev().take(CSI_UNMAPPED_BACKOFF_WINDOWS) {
                    let Ok(pos) = Position::try_from((w << min_shift) + 1) else {
                        continue;
                    };
                    let v = linear.min_offset(min_shift, depth, pos);
                    if v < min_off {
                        backed = v;
                        break;
                    }
                }
                // Hitting the scan limit without a smaller offset keeps `MIN`: scanning more
                // never loses records, it only reads more.
                min_off = backed;
            }
            let max_off = compute_max_off(end, min_shift, leaf_first, n_bins, |id| bins.get(&id));
            collect_clamped_bins(
                total_candidates,
                bins.len(),
                &ranges[..n_levels],
                n_bins,
                min_off,
                max_off,
                |id| bins.get(&id),
                bins,
                &mut out,
            );
        }
    }

    Ok(merge_bgzf_chunks(out, 0))
}

/// Most leaves [`csi_offsets_cover_overlaps`] looks at near the query.
const CSI_LOFFSET_PROBE_LEAVES: usize = 64;
/// Most bins, and of them most leaves, [`csi_offsets_cover_overlaps`] looks at in the whole
/// contig when the leaves near the query show nothing.
const CSI_LOFFSET_SCAN_BINS: usize = 256;
const CSI_LOFFSET_SCAN_LEAVES: usize = 64;

/// Whether the per-bin `loffset`s of `rs` follow the CSI spec: the offset of the first record that
/// overlaps the bin's first window, not merely the first record placed in the bin's subtree.
///
/// Evidence is a leaf bin that is present with chunks and whose `loffset` is strictly smaller than
/// the smallest chunk start of that same leaf: a read from an earlier leaf reaches into it. htslib
/// indexes have this for any leaf entered from the left. `noodles-csi` never produces it, because
/// a leaf that is still present only holds its own records (`optimize` moves small bins into their
/// parents, never the other way round), so its `loffset` equals its smallest chunk start. A zero
/// `loffset` is no evidence (the noodles writer writes zero for a missing one).
///
/// Looks at no more than [`CSI_LOFFSET_PROBE_LEAVES`] leaves, `first_leaf` first and then
/// alternating outwards, and stops at the first evidence. Where there are no bins near the query
/// (a coverage gap) it then looks at the leaves among the first [`CSI_LOFFSET_SCAN_BINS`] bins of
/// the contig (at most [`CSI_LOFFSET_SCAN_LEAVES`] of them): one tool built the whole index, so
/// evidence anywhere is enough. `false` costs nothing but reading a few more blocks, see
/// `query_index_fast`.
pub(crate) fn csi_offsets_cover_overlaps(
    rs: &csi::binning_index::index::ReferenceSequence<
        csi::binning_index::index::reference_sequence::index::BinnedIndex,
    >,
    depth: u8,
    first_leaf: usize,
) -> bool {
    let (Some(leaf_base), Some(leaf_count)) = (
        csi_leaf_first_bin(depth),
        1usize.checked_shl(u32::from(depth) * 3),
    ) else {
        return false;
    };
    let bins = rs.bins();
    let index = rs.index();
    if bins.is_empty() || index.is_empty() {
        return false;
    }
    let first_leaf = first_leaf.min(leaf_count - 1);
    let shows_spec_offsets = |id: usize| {
        let (Some(bin), Some(&loffset)) = (bins.get(&id), index.get(&id)) else {
            return false;
        };
        loffset > VirtualPosition::MIN
            && bin
                .chunks()
                .iter()
                .map(|c| c.start())
                .min()
                .is_some_and(|s| loffset < s)
    };

    let mut probed = 0usize;
    let mut step = 0usize;
    while probed < CSI_LOFFSET_PROBE_LEAVES {
        let lo = first_leaf.checked_sub(step);
        let hi = first_leaf.checked_add(step).filter(|&h| h < leaf_count);
        if lo.is_none() && hi.is_none() {
            break;
        }
        for leaf in [hi, lo.filter(|_| step > 0)].into_iter().flatten() {
            if probed == CSI_LOFFSET_PROBE_LEAVES {
                break;
            }
            probed += 1;
            if shows_spec_offsets(leaf_base + leaf) {
                return true;
            }
        }
        step += 1;
    }
    bins.keys()
        .take(CSI_LOFFSET_SCAN_BINS)
        .filter(|&&id| id >= leaf_base && id - leaf_base < leaf_count)
        .take(CSI_LOFFSET_SCAN_LEAVES)
        .any(|&id| shows_spec_offsets(id))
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
pub(crate) fn region_task_sched_weight(t: &RegionTask) -> u64 {
    t.estimated_comp_bytes
        .saturating_add((t.targets.len() as u64).saturating_mul(4096))
}

#[inline]
pub(crate) fn schedule_tasks_hybrid<T>(
    tasks: &mut [T],
    target_bytes: u64,
    est_bytes: impl Fn(&T) -> u64,
    seq_idx: impl Fn(&T) -> usize,
) -> usize {
    if tasks.len() <= 256 {
        tasks.sort_by(|a, b| {
            est_bytes(b)
                .cmp(&est_bytes(a))
                .then_with(|| seq_idx(a).cmp(&seq_idx(b)))
        });
        return tasks.len();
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
    tasks
        .iter()
        .take_while(|t| est_bytes(t) >= heavy_thresh)
        .count()
}

/// Slack, in compressed bytes, that [`tile_compressed_span`] allows between the span of a CSI
/// tile's chunks and the bytes they hold.
const CSI_SPAN_SLACK_BYTES: u64 = 1 << 20;

/// Compressed `(min, effective end)` of a tile's chunks (sorted, non-empty), used to order and
/// merge tiles.
///
/// BAI chunks all start at or after the window's linear offset, so the span and the bytes of the
/// chunks agree. A CSI whose `loffset`s do not cover overlapping reads (every `noodles-csi` one,
/// see `csi_offsets_cover_overlaps`) is queried from `VirtualPosition::MIN`, and a chunk of a high
/// bin can then lie far before the region. Such a chunk is real work but says nothing about where
/// the tile sits, so the start is not allowed to be more than the chunk bytes plus a slack before
/// the end. Spans that already agree with the bytes (and every BAI) are unchanged.
pub(crate) fn tile_compressed_span(
    index: &BamIndex,
    ref_id: usize,
    end: Position,
    chunks: &[Chunk],
) -> Option<(u64, u64)> {
    let min_c = chunks.iter().map(|c| c.start().compressed()).min()?;
    let max_c = chunks
        .iter()
        .map(|c| c.end().compressed())
        .max()
        .unwrap_or(min_c);
    let eff_end_c = effective_compressed_end(index, ref_id, end, min_c, max_c);
    if matches!(index, BamIndex::Bai(_)) {
        return Some((min_c, eff_end_c));
    }
    let bytes = sum_chunk_comp_bytes(chunks);
    let min_c = min_c.max(eff_end_c.saturating_sub(bytes.saturating_add(CSI_SPAN_SLACK_BYTES)));
    Some((min_c, eff_end_c))
}

#[inline]
fn make_raw_tile_from_chunks(
    index: &BamIndex,
    ref_id: usize,
    start: Position,
    end: Position,
    targets: Vec<TargetRegion>,
    bgzf_chunks: Vec<Chunk>,
    include_empty: bool,
) -> Option<RawTile> {
    if bgzf_chunks.is_empty() {
        if include_empty {
            return Some(RawTile {
                ref_id,
                start,
                end,
                targets,
                queries: vec![(start, end)],
                bgzf_chunks: Vec::new(),
                min_c: 0,
                eff_end_c: 0,
            });
        }
        return None;
    }
    let (min_c, eff_end_c) = tile_compressed_span(index, ref_id, end, &bgzf_chunks)?;
    Some(RawTile {
        ref_id,
        start,
        end,
        targets,
        queries: vec![(start, end)],
        bgzf_chunks,
        min_c,
        eff_end_c,
    })
}

#[allow(clippy::too_many_arguments)]
fn build_tiles_for_single(
    index: &BamIndex,
    ref_id: usize,
    bounds: (Position, Position),
    original_index: usize,
    target_bytes: u64,
    pts: Option<BinPoints>,
    exclude_unmapped: bool,
    out: &mut Vec<RawTile>,
) -> io::Result<()> {
    let (start, end) = bounds;
    let shift = index_shift(index);
    if ((start.get().saturating_sub(1)) >> shift) == ((end.get().saturating_sub(1)) >> shift) {
        let chunks = query_index_fast(index, ref_id, start, end, exclude_unmapped)?;
        if let Some(tile) = make_raw_tile_from_chunks(
            index,
            ref_id,
            start,
            end,
            vec![TargetRegion {
                original_index,
                start,
                end,
                dedup_start: None,
            }],
            chunks,
            false,
        ) {
            out.push(tile);
        }
        return Ok(());
    }
    let sub_intervals =
        split_interval_by_index_bytes(index, ref_id, start, end, target_bytes, None, 0, pts)?;
    for (sub_idx, (sub_start, sub_end)) in sub_intervals.into_iter().enumerate() {
        let chunks = query_index_fast(index, ref_id, sub_start, sub_end, exclude_unmapped)?;
        let dedup_start = if sub_idx > 0 { Some(sub_start) } else { None };
        if let Some(tile) = make_raw_tile_from_chunks(
            index,
            ref_id,
            sub_start,
            sub_end,
            vec![TargetRegion {
                original_index,
                start: sub_start,
                end: sub_end,
                dedup_start,
            }],
            chunks,
            false,
        ) {
            out.push(tile);
        }
    }
    Ok(())
}

/// How far apart in the genome the targets of one task may lie, in index leaves of `leaf_bp` bp
/// (`2^min_shift`, 16 kb for a BAI). The index query of a target also returns chunks of the coarse
/// bins, which reach far ahead in the file, so targets far apart in the genome can look close in
/// compressed bytes and a task would stream everything between them.
#[derive(Clone, Copy)]
enum LeafRule {
    /// Sites: a task lies in one leaf. A site's stream starts at its index leaf anyway, so sites
    /// of one leaf share a task for free.
    Sites(u64),
    /// Regions: a region shorter than a leaf joins a task only if it starts in a leaf the task
    /// already reaches, or touches or overlaps the task's last base (it then streams nothing
    /// extra). A region of at least a leaf is not limited by this rule and is grouped by bytes only:
    /// its own stream already covers a leaf, and one task per long region only makes more partial
    /// output blocks. A region longer than a leaf is still one task.
    Regions(u64),
}

fn coalesce_raw_tiles(
    mut tiles: Vec<RawTile>,
    cfg: PlanConfig,
    split_target_bytes: u64,
    min_parallel_tasks: Option<usize>,
    leaf_rule: LeafRule,
) -> (Vec<RegionTask>, usize, SiteQueries) {
    tiles.sort_by(|a, b| {
        a.ref_id
            .cmp(&b.ref_id)
            .then_with(|| a.start.cmp(&b.start))
            .then_with(|| a.end.cmp(&b.end))
    });

    let mut total_est_bytes = 0u64;
    let mut span_ref: Option<usize> = None;
    let mut span_end_c = 0u64;
    for tile in &tiles {
        if tile.bgzf_chunks.is_empty() {
            continue;
        }
        let start_c = tile.min_c;
        let end_c = tile.eff_end_c.max(start_c);
        if span_ref == Some(tile.ref_id) {
            if start_c <= span_end_c.saturating_add(cfg.merge_gap_bytes) {
                if end_c > span_end_c {
                    total_est_bytes = total_est_bytes.saturating_add(end_c - span_end_c);
                    span_end_c = end_c;
                }
            } else {
                total_est_bytes = total_est_bytes.saturating_add(end_c - start_c);
                span_end_c = end_c;
            }
        } else {
            total_est_bytes = total_est_bytes.saturating_add(end_c - start_c);
            span_ref = Some(tile.ref_id);
            span_end_c = end_c;
        }
    }

    // Never merge past the target the tiles were split at, or the pieces of one split region
    // would be glued back together.
    let eff_target = adaptive_target_bytes(
        &cfg,
        total_est_bytes,
        min_parallel_tasks,
        MIN_COALESCE_TARGET_BYTES,
    )
    .min(split_target_bytes);

    let mut tasks = Vec::new();
    let mut task_queries: SiteQueries = Vec::new();
    let mut cur_tiles: Vec<TargetRegion> = Vec::new();
    let mut cur_queries: Vec<(Position, Position)> = Vec::new();
    let mut cur_chunks: Vec<Chunk> = Vec::new();
    let mut cur_ref: Option<usize> = None;
    let mut cur_empty = false;
    let mut cur_min_c = 0u64;
    let mut cur_eff_end_c = 0u64;
    let mut cur_max_end = Position::MIN;
    let mut cur_start = Position::MIN;

    let flush_task = |tasks: &mut Vec<RegionTask>,
                      task_queries: &mut SiteQueries,
                      ref_id: usize,
                      tiles_buf: &mut Vec<TargetRegion>,
                      queries_buf: &mut Vec<(Position, Position)>,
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
        let mut queries = std::mem::take(queries_buf);
        queries.sort_unstable();
        queries.dedup();
        task_queries.push(queries);
        let raw_chunks = std::mem::take(chunks_buf);
        let merged = merge_bgzf_chunks(raw_chunks, 0);
        let raw_sum = sum_chunk_comp_bytes(&merged);
        let est_bytes = if merged.is_empty() {
            1
        } else {
            eff_end_c.saturating_sub(min_c).max(1).min(raw_sum)
        };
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
        let tile_empty = tile.bgzf_chunks.is_empty();
        let under_target_cap = cfg
            .max_targets_per_task
            .is_none_or(|cap| cur_tiles.len().saturating_add(tile.targets.len()) <= cap);
        let can_merge = match cur_ref {
            Some(r) if r == tile.ref_id && cur_empty == tile_empty && under_target_cap => {
                if tile_empty {
                    true
                } else {
                    let close_in_file =
                        tile.min_c <= cur_eff_end_c.saturating_add(cfg.merge_gap_bytes);
                    let new_end_c = cur_eff_end_c.max(tile.eff_end_c);
                    let combined_span = new_end_c.saturating_sub(cur_min_c);
                    let adds_no_bytes = tile.min_c >= cur_min_c && tile.eff_end_c <= cur_eff_end_c;
                    let close_in_genome = match leaf_rule {
                        LeafRule::Sites(leaf_bp) => {
                            let leaf = |p: usize| (p - 1) / leaf_bp as usize;
                            leaf(tile.end.get().max(cur_max_end.get())) == leaf(cur_start.get())
                        }
                        LeafRule::Regions(leaf_bp) => {
                            let leaf = |p: usize| (p - 1) / leaf_bp as usize;
                            let tile_len = tile.end.get() - tile.start.get() + 1;
                            tile_len >= leaf_bp as usize
                                || leaf(tile.start.get()) <= leaf(cur_max_end.get())
                                || tile.start.get() <= cur_max_end.get() + 1
                        }
                    };
                    close_in_file
                        && close_in_genome
                        && (adds_no_bytes || combined_span <= eff_target)
                }
            }
            _ => false,
        };

        if !can_merge {
            if let Some(r) = cur_ref {
                flush_task(
                    &mut tasks,
                    &mut task_queries,
                    r,
                    &mut cur_tiles,
                    &mut cur_queries,
                    &mut cur_chunks,
                    cur_max_end,
                    cur_min_c,
                    cur_eff_end_c,
                );
            }
            cur_ref = Some(tile.ref_id);
            cur_empty = tile_empty;
            cur_min_c = tile.min_c;
            cur_eff_end_c = tile.eff_end_c;
            cur_max_end = tile.end;
            cur_start = tile.start;
        } else {
            cur_min_c = cur_min_c.min(tile.min_c);
            cur_eff_end_c = cur_eff_end_c.max(tile.eff_end_c);
            cur_max_end = cur_max_end.max(tile.end);
        }

        cur_tiles.extend(tile.targets);
        cur_queries.extend(tile.queries);
        cur_chunks.extend(tile.bgzf_chunks);
    }

    if let Some(r) = cur_ref {
        flush_task(
            &mut tasks,
            &mut task_queries,
            r,
            &mut cur_tiles,
            &mut cur_queries,
            &mut cur_chunks,
            cur_max_end,
            cur_min_c,
            cur_eff_end_c,
        );
    }

    let single_prefix =
        schedule_tasks_hybrid(&mut tasks, eff_target, region_task_sched_weight, |t| {
            t.task_index
        });
    (tasks, single_prefix, task_queries)
}

/// Resolves, hotspot-splits, and BGZF-coalesces arbitrary BED/genomic regions into [`RegionTask`]s.
///
/// Works identically with `.bai` or `.csi` (`noodles_bam::Index`). Returned tasks are ordered by
/// heavy site-density-weighted LPT first, then genomic order. A task takes a region only if it is
/// within [`PlanConfig::merge_gap_bytes`] in the file, the task stays within the byte target, and
/// a region shorter than an index leaf (`2^min_shift` bp, 16 kb for a BAI) starts in a leaf the
/// task already reaches or touches the task's last region, so a task does not stream the file
/// between distant short regions. Regions of at least a leaf are grouped by bytes only.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, PlanConfig, plan_regions};
/// use noodles_core::Region;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let index = reader.index().expect("sample.bam has an index");
/// let regions: Vec<Region> = vec!["chr20:100-200".parse()?];
///
/// let tasks = plan_regions(reader.header(), index, &regions, PlanConfig::default())?;
/// # let _ = tasks;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
///
/// [`ParallelReader::plan_regions`](crate::ParallelReader::plan_regions) does the same with the settings of the reader.
pub fn plan_regions(
    header: &sam::Header,
    index: &BamIndex,
    regions: &[Region],
    cfg: PlanConfig,
) -> io::Result<Vec<RegionTask>> {
    plan_regions_with_filter(header, index, regions, cfg, false, None).map(|(tasks, _)| tasks)
}

/// Plans strictly disjoint site spans coalesced into byte-bounded [`RegionTask`]s for site-jumping
/// pileup ([`ParallelReader::par_pileup_sites`](crate::ParallelReader::par_pileup_sites)).
///
/// Sites share a task only if they are within [`PlanConfig::merge_gap_bytes`] of each other in
/// the file, the task stays within the byte target, and the sites lie in one index leaf
/// (`2^min_shift` bp, 16 kb for a BAI), so a task reads only around its sites.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, PlanConfig, plan_regions_for_sites};
/// use noodles_core::Region;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let index = reader.index().expect("sample.bam has an index");
/// let sites: Vec<Region> = vec!["chr20:150-150".parse()?, "chr20:9000-9000".parse()?];
///
/// let tasks = plan_regions_for_sites(reader.header(), index, &sites, PlanConfig::default())?;
/// # let _ = tasks;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
///
/// [`ParallelReader::plan_sites`](crate::ParallelReader::plan_sites) does the same with the settings of the reader.
pub fn plan_regions_for_sites(
    header: &sam::Header,
    index: &BamIndex,
    sites: &[Region],
    cfg: PlanConfig,
) -> io::Result<Vec<RegionTask>> {
    plan_regions_for_sites_with_filter(header, index, sites, cfg, false, false, None)
        .map(|(tasks, _)| tasks)
}

enum TileWork {
    SingleBinGroup {
        ref_id: usize,
        min_start: Position,
        max_end: Position,
        targets: Vec<TargetRegion>,
    },
    MultiBin {
        ref_id: usize,
        start: Position,
        end: Position,
        original_index: usize,
        /// Leaf points of the interval, if [`plan_split_target`] already collected them.
        pts: Option<BinPoints>,
    },
}

/// Chooses the byte target at which the multi-leaf intervals of `work` are split (see
/// [`adaptive_target_bytes`]) and keeps the leaf points it had to read, so splitting does not
/// read them again. Without adaptive sizing (explicit target, one thread, no multi-leaf
/// interval) nothing is read and the configured target is returned.
fn plan_split_target(
    index: &BamIndex,
    cfg: &PlanConfig,
    work: &mut [TileWork],
    min_parallel_tasks: Option<usize>,
) -> u64 {
    if !adaptive_target_allowed(cfg, min_parallel_tasks) {
        return cfg.target_chunk_bytes.max(1);
    }
    let collect = |item: &mut TileWork| -> u64 {
        match item {
            TileWork::MultiBin {
                ref_id,
                start,
                end,
                pts,
                ..
            } => {
                let (_, p) = collect_bin_compressed_points(index, *ref_id, start.get(), end.get());
                let bytes = points_comp_bytes(&p);
                *pts = Some(p);
                bytes
            }
            TileWork::SingleBinGroup { .. } => 0,
        }
    };
    let total: u64 = if work.len() >= 64 {
        work.par_iter_mut().map(collect).sum()
    } else {
        work.iter_mut().map(collect).sum()
    };
    adaptive_target_bytes(cfg, total, min_parallel_tasks, MIN_ADAPTIVE_TARGET_BYTES)
}

fn build_tile_work_items(
    sorted_items: &[(usize, Position, Position, usize)],
    shift: usize,
) -> Vec<TileWork> {
    let mut work: Vec<TileWork> = Vec::with_capacity(sorted_items.len());
    let mut i = 0usize;
    while i < sorted_items.len() {
        let (ref_id, start, end, orig_idx) = sorted_items[i];
        let bin_s = (start.get().saturating_sub(1)) >> shift;
        let bin_e = (end.get().saturating_sub(1)) >> shift;
        if bin_s == bin_e {
            let mut min_start = start;
            let mut max_end = end;
            let mut targets = vec![TargetRegion {
                original_index: orig_idx,
                start,
                end,
                dedup_start: None,
            }];
            let mut j = i + 1;
            while j < sorted_items.len() {
                let (r2, s2, e2, o2) = sorted_items[j];
                if r2 != ref_id {
                    break;
                }
                let bs2 = (s2.get().saturating_sub(1)) >> shift;
                let be2 = (e2.get().saturating_sub(1)) >> shift;
                if bs2 == bin_s && be2 == bin_s {
                    if s2 < min_start {
                        min_start = s2;
                    }
                    if e2 > max_end {
                        max_end = e2;
                    }
                    targets.push(TargetRegion {
                        original_index: o2,
                        start: s2,
                        end: e2,
                        dedup_start: None,
                    });
                    j += 1;
                } else {
                    break;
                }
            }
            work.push(TileWork::SingleBinGroup {
                ref_id,
                min_start,
                max_end,
                targets,
            });
            i = j;
        } else {
            work.push(TileWork::MultiBin {
                ref_id,
                start,
                end,
                original_index: orig_idx,
                pts: None,
            });
            i += 1;
        }
    }
    work
}

/// Resolves every region against the header and maps it with `map_item(ref_id, start, end,
/// contig_len, original_index)`. A region that starts beyond its contig's end selects nothing
/// (as in stock `noodles-bam` `query` and `htslib` `fetch`) and is skipped; `original_index` keeps
/// pointing at the position in `regions`.
pub(crate) fn resolve_regions_parallel<T: Send>(
    header: &sam::Header,
    regions: &[Region],
    map_item: impl Fn(usize, Position, Position, usize, usize) -> T + Sync,
) -> io::Result<Vec<T>> {
    if regions.len() >= 256 {
        let per_chunk = regions
            .par_chunks(256)
            .enumerate()
            .map(|(chunk_idx, slice)| {
                let base = chunk_idx * 256;
                let mut cache = ContigCache::default();
                let mut local = Vec::with_capacity(slice.len());
                for (off, reg) in slice.iter().enumerate() {
                    if let Some((ref_id, s, e, contig_len)) =
                        resolve_closed_region_cached(header, reg, &mut cache)?
                    {
                        local.push(map_item(ref_id, s, e, contig_len, base + off));
                    }
                }
                Ok(local)
            })
            .collect::<io::Result<Vec<_>>>()?;
        Ok(per_chunk.into_iter().flatten().collect())
    } else {
        let mut cache = ContigCache::default();
        let mut v = Vec::with_capacity(regions.len());
        for (orig_idx, reg) in regions.iter().enumerate() {
            if let Some((ref_id, s, e, contig_len)) =
                resolve_closed_region_cached(header, reg, &mut cache)?
            {
                v.push(map_item(ref_id, s, e, contig_len, orig_idx));
            }
        }
        Ok(v)
    }
}

fn push_single_bin_tiles(
    index: &BamIndex,
    ref_id: usize,
    bounds: (Position, Position),
    targets: Vec<TargetRegion>,
    max_targets_per_task: Option<usize>,
    exclude_unmapped: bool,
    include_empty: bool,
) -> io::Result<Vec<RawTile>> {
    let (min_start, max_end) = bounds;
    let chunks = query_index_fast(index, ref_id, min_start, max_end, exclude_unmapped)?;
    if chunks.is_empty() && !include_empty {
        return Ok(Vec::new());
    }
    let Some(cap) = max_targets_per_task.filter(|&cap| targets.len() > cap) else {
        let mut local = Vec::with_capacity(1);
        if let Some(tile) = make_raw_tile_from_chunks(
            index,
            ref_id,
            min_start,
            max_end,
            targets,
            chunks,
            include_empty,
        ) {
            local.push(tile);
        }
        return Ok(local);
    };
    let n_tiles = targets.len().div_ceil(cap);
    let mut local = Vec::with_capacity(n_tiles);
    for slice in targets.chunks(cap) {
        let s = slice.first().map(|t| t.start).unwrap_or(min_start);
        let e = slice.iter().map(|t| t.end).max().unwrap_or(max_end);
        if let Some(mut tile) = make_raw_tile_from_chunks(
            index,
            ref_id,
            s,
            e,
            slice.to_vec(),
            chunks.clone(),
            include_empty,
        ) {
            // The chunks are the query of the whole group, not of this slice.
            tile.queries = vec![(min_start, max_end)];
            local.push(tile);
        }
    }
    Ok(local)
}

pub(crate) fn plan_regions_with_filter(
    header: &sam::Header,
    index: &BamIndex,
    regions: &[Region],
    cfg: PlanConfig,
    exclude_unmapped: bool,
    min_parallel_tasks: Option<usize>,
) -> io::Result<(Vec<RegionTask>, usize)> {
    if regions.is_empty() {
        return Ok((Vec::new(), 0));
    }

    let mut resolved: Vec<(usize, Position, Position, usize)> =
        resolve_regions_parallel(header, regions, |ref_id, s, e, _, orig_idx| {
            (ref_id, s, e, orig_idx)
        })?;

    resolved.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
            .then_with(|| a.3.cmp(&b.3))
    });

    let shift = index_shift(index);
    let mut work = build_tile_work_items(&resolved, shift);
    let target_bytes = plan_split_target(index, &cfg, &mut work, min_parallel_tasks);

    let run_item = |item: TileWork| -> io::Result<Vec<RawTile>> {
        match item {
            TileWork::SingleBinGroup {
                ref_id,
                min_start,
                max_end,
                targets,
            } => push_single_bin_tiles(
                index,
                ref_id,
                (min_start, max_end),
                targets,
                cfg.max_targets_per_task,
                exclude_unmapped,
                false,
            ),
            TileWork::MultiBin {
                ref_id,
                start,
                end,
                original_index,
                pts,
            } => {
                let mut local = Vec::new();
                build_tiles_for_single(
                    index,
                    ref_id,
                    (start, end),
                    original_index,
                    target_bytes,
                    pts,
                    exclude_unmapped,
                    &mut local,
                )?;
                Ok(local)
            }
        }
    };

    let tiles: Vec<RawTile> = if work.len() >= 64 {
        work.into_par_iter()
            .map(run_item)
            .collect::<io::Result<Vec<_>>>()?
            .into_iter()
            .flatten()
            .collect()
    } else {
        let mut out = Vec::with_capacity(work.len());
        for item in work {
            out.extend(run_item(item)?);
        }
        out
    };

    let (tasks, single_prefix, _) = coalesce_raw_tiles(
        tiles,
        cfg,
        target_bytes,
        min_parallel_tasks,
        LeafRule::Regions(1u64 << shift),
    );
    Ok((tasks, single_prefix))
}

/// Per task (indexed by [`RegionTask::task_index`]): the sorted, deduplicated 1-based inclusive
/// intervals whose index queries make up the task's `bgzf_chunks`.
pub(crate) type SiteQueries = Vec<Vec<(Position, Position)>>;

/// Plans strictly disjoint site spans coalesced into byte-bounded [`RegionTask`]s for site-jumping pileup.
pub(crate) fn plan_regions_for_sites_with_filter(
    header: &sam::Header,
    index: &BamIndex,
    sites: &[Region],
    cfg: PlanConfig,
    exclude_unmapped: bool,
    include_empty: bool,
    min_parallel_tasks: Option<usize>,
) -> io::Result<(Vec<RegionTask>, usize)> {
    plan_sites_impl(
        header,
        index,
        sites,
        cfg,
        exclude_unmapped,
        include_empty,
        min_parallel_tasks,
        0,
        false,
    )
    .map(|(tasks, single_prefix, _)| (tasks, single_prefix))
}

/// [`plan_regions_for_sites_with_filter`] for the site-mode pileup engines: internal byte-balanced
/// split points of multi-leaf sites are placed at `leaf_floor(pos) + PILEUP_SPLIT_OFFSET_BP`, and
/// the index-query intervals behind every task's chunks are returned next to the tasks (indexed
/// by [`RegionTask::task_index`]).
///
/// Every target is one `htslib` fetch (see `PileupConfig::max_depth`): sites that overlap or are
/// identical are merged into one target, sites that only touch stay separate targets. A long site
/// that is split into several targets marks every piece after the first with the start of the
/// whole site in [`TargetRegion::dedup_start`], so the engine knows the pieces belong to one fetch.
pub(crate) fn plan_sites_for_pileup(
    header: &sam::Header,
    index: &BamIndex,
    sites: &[Region],
    cfg: PlanConfig,
    exclude_unmapped: bool,
    include_empty: bool,
    min_parallel_tasks: Option<usize>,
) -> io::Result<(Vec<RegionTask>, usize, SiteQueries)> {
    plan_sites_impl(
        header,
        index,
        sites,
        cfg,
        exclude_unmapped,
        include_empty,
        min_parallel_tasks,
        PILEUP_SPLIT_OFFSET_BP,
        true,
    )
}

#[allow(clippy::too_many_arguments)]
fn plan_sites_impl(
    header: &sam::Header,
    index: &BamIndex,
    sites: &[Region],
    cfg: PlanConfig,
    exclude_unmapped: bool,
    include_empty: bool,
    min_parallel_tasks: Option<usize>,
    split_offset_bp: usize,
    for_pileup: bool,
) -> io::Result<(Vec<RegionTask>, usize, SiteQueries)> {
    if sites.is_empty() {
        return Ok((Vec::new(), 0, Vec::new()));
    }
    let mut resolved: Vec<(usize, Position, Position)> =
        resolve_regions_parallel(header, sites, |ref_id, s, e, _, _| (ref_id, s, e))?;

    resolved.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });
    let mut merged: Vec<(usize, Position, Position, usize)> = Vec::with_capacity(resolved.len());
    for (ref_id, start, end) in resolved {
        if let Some(last) = merged.last_mut()
            && last.0 == ref_id
            && start.get() <= last.2.get().saturating_add(usize::from(!for_pileup))
        {
            if end > last.2 {
                last.2 = end;
            }
            continue;
        }
        merged.push((ref_id, start, end, 0));
    }

    let shift = index_shift(index);
    let mut work = build_tile_work_items(&merged, shift);
    let target_bytes = plan_split_target(index, &cfg, &mut work, min_parallel_tasks);

    let run_item = |item: TileWork| -> io::Result<Vec<RawTile>> {
        match item {
            TileWork::SingleBinGroup {
                ref_id,
                min_start,
                max_end,
                targets,
            } => push_single_bin_tiles(
                index,
                ref_id,
                (min_start, max_end),
                targets,
                cfg.max_targets_per_task,
                exclude_unmapped,
                include_empty,
            ),
            TileWork::MultiBin {
                ref_id,
                start,
                end,
                pts,
                ..
            } => {
                let subs = split_interval_by_index_bytes(
                    index,
                    ref_id,
                    start,
                    end,
                    target_bytes,
                    None,
                    split_offset_bp,
                    pts,
                )?;
                let mut local = Vec::with_capacity(subs.len());
                for (piece_idx, (s, e)) in subs.into_iter().enumerate() {
                    let chunks = query_index_fast(index, ref_id, s, e, exclude_unmapped)?;
                    // A pileup piece after the first continues the fetch that began at `start`.
                    let dedup_start = (for_pileup && piece_idx > 0).then_some(start);
                    if let Some(tile) = make_raw_tile_from_chunks(
                        index,
                        ref_id,
                        s,
                        e,
                        vec![TargetRegion {
                            original_index: 0,
                            start: s,
                            end: e,
                            dedup_start,
                        }],
                        chunks,
                        include_empty,
                    ) {
                        local.push(tile);
                    }
                }
                Ok(local)
            }
        }
    };

    let tiles: Vec<RawTile> = if work.len() >= 64 {
        work.into_par_iter()
            .map(run_item)
            .collect::<io::Result<Vec<_>>>()?
            .into_iter()
            .flatten()
            .collect()
    } else {
        let mut out = Vec::with_capacity(work.len());
        for item in work {
            out.extend(run_item(item)?);
        }
        out
    };

    // Sites of different index leaves (`2^min_shift` bp) never share a task.
    Ok(coalesce_raw_tiles(
        tiles,
        cfg,
        target_bytes,
        min_parallel_tasks,
        LeafRule::Sites(1u64 << shift),
    ))
}

/// Splits `regions` (or all contigs in `header` when `None`) into `.bai`/`.csi` byte-balanced
/// pileup/analysis windows with disjoint `emit_interval`s and optional `±halo_bp` padding.
///
/// Returned tasks are ordered by heavy LPT first, then genomic order.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, PlanConfig, plan_windows};
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let index = reader.index().expect("sample.bam has an index");
///
/// let windows = plan_windows(reader.header(), index, None, PlanConfig::default())?;
/// # let _ = windows;
/// # Ok::<_, std::io::Error>(())
/// ```
///
/// [`ParallelReader::plan_windows`](crate::ParallelReader::plan_windows) does the same with the settings of the reader.
pub fn plan_windows(
    header: &sam::Header,
    index: &BamIndex,
    regions: Option<&[Region]>,
    cfg: PlanConfig,
) -> io::Result<Vec<WindowTask>> {
    plan_windows_all(header, index, regions, cfg, false, false, None).map(|(windows, _)| windows)
}

pub(crate) fn plan_windows_all(
    header: &sam::Header,
    index: &BamIndex,
    regions: Option<&[Region]>,
    cfg: PlanConfig,
    include_empty: bool,
    exclude_unmapped: bool,
    min_parallel_tasks: Option<usize>,
) -> io::Result<(Vec<WindowTask>, usize)> {
    plan_windows_all_snapped(
        header,
        index,
        regions,
        cfg,
        include_empty,
        exclude_unmapped,
        min_parallel_tasks,
        0,
        false,
    )
    .map(|(windows, single_prefix, _)| (windows, single_prefix))
}

/// One planning span, its split points and the range of fetch regions inside it.
type SpanInput = ((FetchRegion, Option<BinPoints>), Range<usize>);

/// A resolved fetch region: contig id, 1-based inclusive bounds and the contig length.
pub(crate) type FetchRegion = (usize, Position, Position, usize);

/// Merges the regions of `resolved` (sorted by contig, start, end) that overlap or are identical
/// into their union; regions that only touch stay apart. Each is one `htslib` fetch.
pub(crate) fn merge_fetch_regions(resolved: Vec<FetchRegion>) -> Vec<FetchRegion> {
    let mut fetches: Vec<FetchRegion> = Vec::with_capacity(resolved.len());
    for (ref_id, start, end, contig_len) in resolved {
        if let Some(last) = fetches.last_mut()
            && last.0 == ref_id
            && start <= last.2
        {
            if end > last.2 {
                last.2 = end;
            }
            continue;
        }
        fetches.push((ref_id, start, end, contig_len));
    }
    fetches
}

/// The fetch regions of `span_fetches` (sorted, disjoint, one contig) that intersect the window
/// `emit_start..=emit_end`, whole.
pub(crate) fn window_segs_of(
    span_fetches: &[FetchRegion],
    emit_start: Position,
    emit_end: Position,
) -> Vec<Seg> {
    let lo = span_fetches.partition_point(|f| f.2 < emit_start);
    let hi = span_fetches.partition_point(|f| f.1 <= emit_end);
    span_fetches[lo..hi.max(lo)]
        .iter()
        .map(|f| Seg {
            start: f.1.get(),
            end: f.2.get(),
        })
        .collect()
}

/// Per window (indexed by [`WindowTask::window_index`]): the fetch regions that intersect its
/// emit interval, sorted and disjoint (see [`plan_windows_for_pileup_segs`]).
pub(crate) type WindowSegs = Vec<Vec<Seg>>;

/// Offset (bp) past an index-leaf start at which the pileup planner places internal window splits.
///
/// A window starting at `leaf_floor(pos) + 1024` is queried from that leaf, so reads that start
/// before the leaf (whose `max_depth` admission cannot be decided from the stream) and are
/// shorter than this offset never reach the window's columns: no certificate restart is needed.
pub(crate) const PILEUP_SPLIT_OFFSET_BP: usize = 1024;

/// [`plan_windows_all`] for the pileup engines: internal byte-balanced split points are placed at
/// `leaf_floor(pos) + PILEUP_SPLIT_OFFSET_BP` instead of exactly on a leaf boundary. Region
/// starts and `max_window_bp` cuts are never moved.
#[cfg(test)]
pub(crate) fn plan_windows_for_pileup(
    header: &sam::Header,
    index: &BamIndex,
    regions: Option<&[Region]>,
    cfg: PlanConfig,
    include_empty: bool,
    exclude_unmapped: bool,
    min_parallel_tasks: Option<usize>,
) -> io::Result<(Vec<WindowTask>, usize)> {
    plan_windows_for_pileup_segs(
        header,
        index,
        regions,
        cfg,
        include_empty,
        exclude_unmapped,
        min_parallel_tasks,
    )
    .map(|(windows, single_prefix, _)| (windows, single_prefix))
}

/// `plan_windows_for_pileup` that also returns, per window, its fetch regions.
///
/// Every region the caller passes is one `htslib` fetch (see `PileupConfig::max_depth`):
/// overlapping or identical regions are merged into their union, regions that only touch stay
/// separate. For planning (I/O, window and task counts) touching regions still share one span,
/// so the windows are the same as without the distinction. The fetch regions of a window are the
/// merged regions that intersect its emit interval, whole (not clipped to it); because the span
/// has no gaps they tile the emit interval. [`WindowTask`] is public and does not carry them.
pub(crate) fn plan_windows_for_pileup_segs(
    header: &sam::Header,
    index: &BamIndex,
    regions: Option<&[Region]>,
    cfg: PlanConfig,
    include_empty: bool,
    exclude_unmapped: bool,
    min_parallel_tasks: Option<usize>,
) -> io::Result<(Vec<WindowTask>, usize, WindowSegs)> {
    plan_windows_all_snapped(
        header,
        index,
        regions,
        cfg,
        include_empty,
        exclude_unmapped,
        min_parallel_tasks,
        PILEUP_SPLIT_OFFSET_BP,
        true,
    )
}

#[allow(clippy::too_many_arguments)]
fn plan_windows_all_snapped(
    header: &sam::Header,
    index: &BamIndex,
    regions: Option<&[Region]>,
    cfg: PlanConfig,
    include_empty: bool,
    exclude_unmapped: bool,
    min_parallel_tasks: Option<usize>,
    split_offset_bp: usize,
    with_segs: bool,
) -> io::Result<(Vec<WindowTask>, usize, WindowSegs)> {
    let mut resolved: Vec<(usize, Position, Position, usize)> = match regions {
        Some(regs) => {
            resolve_regions_parallel(header, regs, |ref_id, s, e, clen, _| (ref_id, s, e, clen))?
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
        return Ok((Vec::new(), 0, Vec::new()));
    }

    resolved.sort_by(|a, b| {
        a.0.cmp(&b.0)
            .then_with(|| a.1.cmp(&b.1))
            .then_with(|| a.2.cmp(&b.2))
    });
    // Fetch regions: overlapping or identical regions merged, touching ones kept apart.
    let fetches = merge_fetch_regions(resolved);
    // Planning spans: touching fetch regions share a span, with the range of `fetches` inside.
    let mut merged_spans: Vec<(usize, Position, Position, usize)> =
        Vec::with_capacity(fetches.len());
    let mut span_fetches: Vec<Range<usize>> = Vec::with_capacity(fetches.len());
    for (i, &(ref_id, start, end, contig_len)) in fetches.iter().enumerate() {
        if let Some(last) = merged_spans.last_mut()
            && last.0 == ref_id
            && start.get() <= last.2.get().saturating_add(1)
        {
            if end > last.2 {
                last.2 = end;
            }
            if let Some(range) = span_fetches.last_mut() {
                range.end = i + 1;
            }
            continue;
        }
        merged_spans.push((ref_id, start, end, contig_len));
        span_fetches.push(i..i + 1);
    }

    let shift = index_shift(index);
    let one_window = |span_start: Position, span_end: Position| {
        cfg.max_window_bp.is_none()
            && ((span_start.get().saturating_sub(1)) >> shift)
                == ((span_end.get().saturating_sub(1)) >> shift)
    };
    // Leaf points of the spans that get split, read once for the byte estimate and the split.
    let mut span_points: Vec<Option<BinPoints>> = vec![None; merged_spans.len()];
    let target_bytes = if adaptive_target_allowed(&cfg, min_parallel_tasks) {
        let collect =
            |(span, slot): (&(usize, Position, Position, usize), &mut Option<BinPoints>)| {
                let &(ref_id, start, end, _) = span;
                if one_window(start, end) {
                    return 0;
                }
                let (_, pts) = collect_bin_compressed_points(index, ref_id, start.get(), end.get());
                let bytes = points_comp_bytes(&pts);
                *slot = Some(pts);
                bytes
            };
        let total: u64 = if merged_spans.len() >= 64 {
            merged_spans
                .par_iter()
                .zip(span_points.par_iter_mut())
                .map(collect)
                .sum()
        } else {
            merged_spans
                .iter()
                .zip(span_points.iter_mut())
                .map(collect)
                .sum()
        };
        adaptive_target_bytes(&cfg, total, min_parallel_tasks, MIN_ADAPTIVE_TARGET_BYTES)
    } else {
        cfg.target_chunk_bytes.max(1)
    };
    let build_one_window = |ref_id: usize,
                            emit_start: Position,
                            emit_end: Position,
                            contig_len: usize|
     -> io::Result<Option<WindowTask>> {
        let fetch_start_bp = emit_start.get().saturating_sub(cfg.halo_bp).max(1);
        let fetch_end_bp = emit_end.get().saturating_add(cfg.halo_bp).min(contig_len);
        let fetch_start = pos_or_err(fetch_start_bp)?;
        let fetch_end = pos_or_err(fetch_end_bp)?;

        let bgzf_chunks =
            query_index_fast(index, ref_id, fetch_start, fetch_end, exclude_unmapped)?;
        if !include_empty && bgzf_chunks.is_empty() {
            return Ok(None);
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

        Ok(Some(WindowTask {
            window_index: 0,
            reference_sequence_id: ref_id,
            emit_interval: Interval::from(emit_start..=emit_end),
            fetch_interval: Interval::from(fetch_start..=fetch_end),
            bgzf_chunks,
            estimated_comp_bytes: est_bytes,
        }))
    };

    let window_segs = |span_fetches: &[FetchRegion], emit_start: Position, emit_end: Position| {
        if with_segs {
            window_segs_of(span_fetches, emit_start, emit_end)
        } else {
            Vec::new()
        }
    };
    let build_span_windows =
        |(((ref_id, span_start, span_end, contig_len), pts), fetch_range): SpanInput|
         -> io::Result<Vec<(WindowTask, Vec<Seg>)>> {
            let span_fetches = &fetches[fetch_range];
            if one_window(span_start, span_end) {
                return match build_one_window(ref_id, span_start, span_end, contig_len)? {
                    Some(w) => Ok(vec![(w, window_segs(span_fetches, span_start, span_end))]),
                    None => Ok(Vec::new()),
                };
            }
            let mut local = Vec::new();
            for (emit_start, emit_end) in split_interval_by_index_bytes(
                index,
                ref_id,
                span_start,
                span_end,
                target_bytes,
                cfg.max_window_bp,
                split_offset_bp,
                pts,
            )? {
                if let Some(w) = build_one_window(ref_id, emit_start, emit_end, contig_len)? {
                    local.push((w, window_segs(span_fetches, emit_start, emit_end)));
                }
            }
            Ok(local)
        };

    let span_inputs = merged_spans.into_iter().zip(span_points).zip(span_fetches);
    let pairs: Vec<(WindowTask, Vec<Seg>)> = if span_inputs.len() >= 64 {
        let per_span = span_inputs
            .collect::<Vec<_>>()
            .into_par_iter()
            .map(build_span_windows)
            .collect::<io::Result<Vec<_>>>()?;
        per_span.into_iter().flatten().collect()
    } else {
        let mut out = Vec::with_capacity(span_inputs.len());
        for span in span_inputs {
            out.extend(build_span_windows(span)?);
        }
        out
    };
    let (mut windows, segs_table): (Vec<WindowTask>, WindowSegs) = pairs.into_iter().unzip();

    for (idx, w) in windows.iter_mut().enumerate() {
        w.window_index = idx;
    }

    let single_prefix = schedule_tasks_hybrid(
        &mut windows,
        target_bytes,
        |w| w.estimated_comp_bytes,
        |w| w.window_index,
    );

    Ok((windows, single_prefix, segs_table))
}

#[inline]
fn resolve_closed_region_cached<'a>(
    header: &sam::Header,
    region: &'a Region,
    cache: &mut ContigCache<'a>,
) -> io::Result<Option<(usize, Position, Position, usize)>> {
    let name_bytes = region.name().as_ref();
    let (ref_id, contig_len) = if let Some((cached_name, cid, clen)) = cache.last
        && cached_name == name_bytes
    {
        (cid, clen)
    } else {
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
        cache.last = Some((name_bytes, ref_id, contig_len));
        (ref_id, contig_len)
    };
    Ok(resolve_region_bounds(region, contig_len)?
        .map(|(start, end)| (ref_id, start, end, contig_len)))
}

/// The 1-based closed span of `region` on a contig of `contig_len` bases (an end past the contig
/// is clamped), or `None` if it starts beyond the contig's end. A reversed region is an error,
/// whether or not it lies inside the contig.
#[inline]
fn resolve_region_bounds(
    region: &Region,
    contig_len: usize,
) -> io::Result<Option<(Position, Position)>> {
    let max_pos = pos_or_err(contig_len)?;

    let start = match region.start() {
        Bound::Included(p) => p,
        Bound::Excluded(p) => p
            .checked_add(1)
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "region start overflow"))?,
        Bound::Unbounded => Position::MIN,
    };

    let end = match region.end() {
        Bound::Included(p) => p,
        Bound::Excluded(p) => {
            if p.get() <= 1 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidInput,
                    format!("empty or reversed region interval: {region:?}"),
                ));
            }
            pos_or_err(p.get() - 1)?
        }
        // `max(start)`: an open-ended region past the contig is empty, not reversed.
        Bound::Unbounded => max_pos.max(start),
    };

    if start > end {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("empty or reversed region interval: {region:?}"),
        ));
    }
    if start > max_pos {
        return Ok(None);
    }

    Ok(Some((start, end.min(max_pos))))
}

/// [`resolve_closed_region_cached`] for a single region (`None`: it starts beyond its contig).
pub(crate) fn resolve_closed_region(
    header: &sam::Header,
    region: &Region,
) -> io::Result<Option<(usize, Position, Position)>> {
    let mut cache = ContigCache::default();
    Ok(resolve_closed_region_cached(header, region, &mut cache)?
        .map(|(ref_id, start, end, _)| (ref_id, start, end)))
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

/// Per-leaf compressed offsets of an interval, as returned by [`collect_bin_compressed_points`].
pub(crate) type BinPoints = Vec<(usize, u64)>;

/// Smallest split target the adaptive rule may choose.
///
/// Below this a tile is dominated by per-task overhead (checking out a stream, one index query,
/// a BGZF seek and a cold decompression start), so more tasks stop paying off.
pub(crate) const MIN_ADAPTIVE_TARGET_BYTES: u64 = 256 * 1024;

/// Floor used when merging small tiles of region lists (see `coalesce_raw_tiles`): coarser than
/// [`MIN_ADAPTIVE_TARGET_BYTES`] because lists of many regions already offer parallelism.
pub(crate) const MIN_COALESCE_TARGET_BYTES: u64 = 512 * 1024;

/// Whether `cfg` and the thread-derived task count allow shrinking the chunk target. Only the
/// default target counts as "not set by the user", and a single thread has nothing to balance.
#[inline]
pub(crate) fn adaptive_target_allowed(cfg: &PlanConfig, min_parallel_tasks: Option<usize>) -> bool {
    min_parallel_tasks.is_some_and(|m| m > 1)
        && cfg.target_chunk_bytes == PlanConfig::default().target_chunk_bytes
}

/// The chunk target for splitting (and merging) `total_bytes` of compressed data so that about
/// `min_parallel_tasks` tasks exist: `target.min((total / min_tasks).max(floor))`. Unchanged
/// when [`adaptive_target_allowed`] is false or `total_bytes` is 0. Input of at least
/// `min_parallel_tasks * target` bytes keeps the configured target.
#[inline]
pub(crate) fn adaptive_target_bytes(
    cfg: &PlanConfig,
    total_bytes: u64,
    min_parallel_tasks: Option<usize>,
    floor_bytes: u64,
) -> u64 {
    let target = cfg.target_chunk_bytes.max(1);
    match min_parallel_tasks {
        Some(min_tasks) if adaptive_target_allowed(cfg, min_parallel_tasks) && total_bytes > 0 => {
            target.min((total_bytes / min_tasks as u64).max(floor_bytes))
        }
        _ => target,
    }
}

/// Compressed bytes spanned by an interval's leaf points.
#[inline]
pub(crate) fn points_comp_bytes(pts: &[(usize, u64)]) -> u64 {
    match (pts.first(), pts.last()) {
        (Some(&(_, first)), Some(&(_, last))) => last.saturating_sub(first),
        _ => 0,
    }
}

/// Splits `start..=end` into pieces of about `target_bytes` compressed bytes. `pts` are the
/// interval's [`collect_bin_compressed_points`] if the caller already has them.
#[allow(clippy::too_many_arguments)]
fn split_interval_by_index_bytes(
    index: &BamIndex,
    ref_id: usize,
    start: Position,
    end: Position,
    target_bytes: u64,
    max_window_bp: Option<usize>,
    split_offset_bp: usize,
    pts: Option<BinPoints>,
) -> io::Result<Vec<(Position, Position)>> {
    let start_bp = start.get();
    let end_bp = end.get();
    let shift = index_shift(index);
    if max_window_bp.is_none()
        && (start_bp.saturating_sub(1) >> shift) == (end_bp.saturating_sub(1) >> shift)
    {
        return Ok(vec![(start, end)]);
    }

    let pts = match pts {
        Some(pts) => pts,
        None => collect_bin_compressed_points(index, ref_id, start_bp, end_bp).1,
    };
    if pts.is_empty() {
        let mut out = Vec::new();
        push_capped_range(&mut out, start_bp, end_bp, max_window_bp)?;
        return Ok(out);
    }

    let window_size = 1usize << shift;
    // Splits land `offset` bp inside the leaf (`offset < window_size`; 0 = on the leaf boundary).
    let offset = split_offset_bp.min(window_size / 2);
    let mut out = Vec::new();
    let mut cur_start = start_bp;
    let mut anchor_c: Option<u64> = None;

    for (bin_idx, c) in pts {
        match anchor_c {
            None => anchor_c = Some(c),
            Some(anchor) => {
                if c.saturating_sub(anchor) >= target_bytes {
                    let split_end = bin_idx.saturating_mul(window_size).saturating_add(offset);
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
///
/// # Examples
///
/// ```
/// use noodles_bam_par::merge_bgzf_chunks;
/// use noodles_bgzf::VirtualPosition;
/// use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
///
/// let at = |compressed: u64| VirtualPosition::from(compressed << 16);
/// let chunks = vec![Chunk::new(at(0), at(100)), Chunk::new(at(150), at(200))];
///
/// assert_eq!(merge_bgzf_chunks(chunks.clone(), 0).len(), 2);
/// assert_eq!(merge_bgzf_chunks(chunks, 100).len(), 1); // a gap of 50 bytes is merged
/// ```
pub fn merge_bgzf_chunks(mut chunks: Vec<Chunk>, merge_gap_bytes: u64) -> Vec<Chunk> {
    if chunks.len() <= 1 {
        return chunks;
    }

    chunks.sort_unstable_by(|a, b| {
        a.start()
            .cmp(&b.start())
            .then_with(|| a.end().cmp(&b.end()))
    });

    let mut write = 0usize;
    for read in 1..chunks.len() {
        let next = chunks[read];
        let cur = chunks[write];
        if next.start().compressed() <= cur.end().compressed().saturating_add(merge_gap_bytes) {
            chunks[write] = Chunk::new(cur.start(), cur.end().max(next.end()));
        } else {
            write += 1;
            chunks[write] = next;
        }
    }
    chunks.truncate(write + 1);
    chunks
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
