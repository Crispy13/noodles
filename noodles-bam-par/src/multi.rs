//! Synchronized multi-BAM parallel window streaming (Tumor/Normal & cohort `mpileup`).

use std::{
    collections::HashMap,
    fmt, io,
    ops::{ControlFlow, Range},
    sync::atomic::{AtomicU64, AtomicUsize, Ordering},
};

use bstr::{BStr, BString};
use noodles_bam::RecordRef;
use noodles_core::{Position, Region, region::Interval};
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use rayon::prelude::*;

use crate::{
    PlanConfig, RawRecord,
    admission::{FetchAdmission, Seg},
    block_stream::BlockStream,
    ordered::run_ordered_bounded,
    pileup::{
        AdmitCtx, Piece, PileupColumn, PileupConfig, PileupEngine,
        checkout_local_pileup_engine_raw, read_ref_span, return_local_pileup_engine,
    },
    planner::{
        MIN_ADAPTIVE_TARGET_BYTES, MIN_COALESCE_TARGET_BYTES, PILEUP_SPLIT_OFFSET_BP, WindowSegs,
        adaptive_target_allowed, adaptive_target_bytes, collect_bin_compressed_points,
        effective_compressed_end, index_shift, leaf_floor, merge_bgzf_chunks, merge_fetch_regions,
        pos_or_err, push_capped_range, query_index_fast, resolve_regions_parallel,
        sum_chunk_comp_bytes, tile_compressed_span, window_segs_of,
    },
    progress::{CancelToken, CancelWatch},
    reader::{ParallelReader, chunk_readahead_hint, parse_raw_ref_and_pos},
};

/// Joint `(common_bin_idx, bam_i, coffset)` index events of an interval across all BAMs.
type Events = Vec<(usize, usize, u64)>;

/// A contig's per-BAM reference ids plus a 1-based inclusive interval to split.
type SplitItem<'a> = (&'a [Option<usize>], Position, Position);

/// One merged span of `plan_windows_in_order_impl`: contig id and name, bounds, contig length.
type MergedSpan = (usize, BString, Position, Position, usize);

/// One merged span of the window planner with its per-BAM contig ids, its index events and the
/// range of fetch regions inside it.
type SpanWork<'a> = (
    ((&'a MergedSpan, &'a Vec<Option<usize>>), Option<Events>),
    Range<usize>,
);

/// Compressed bytes spanned by `events`, summed over BAMs (events are sorted by bin, and offsets
/// grow with the bin within one BAM).
fn events_comp_bytes(events: &[(usize, usize, u64)]) -> u64 {
    let mut range: Vec<Option<(u64, u64)>> = Vec::new();
    for &(_, bam_i, coff) in events {
        if range.len() <= bam_i {
            range.resize(bam_i + 1, None);
        }
        let (lo, hi) = range[bam_i].get_or_insert((coff, coff));
        *lo = (*lo).min(coff);
        *hi = (*hi).max(coff);
    }
    range.iter().flatten().map(|&(lo, hi)| hi - lo).sum()
}

/// Per-BAM slice of chunks and resolved reference sequence ID for one [`MultiWindowTask`].
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{MultiBamReader, ParallelReader};
///
/// let multi = MultiBamReader::new(vec![
///     ParallelReader::open("tumor.bam")?,
///     ParallelReader::open("normal.bam")?,
/// ])?;
///
/// for window in multi.plan_windows_in_order(None)? {
///     for (sample, per_bam) in window.per_bam.iter().enumerate() {
///         // `None`: the sample has no such contig.
///         println!("sample {sample}: tid {:?}, {} chunks", per_bam.reference_sequence_id, per_bam.bgzf_chunks.len());
///     }
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PerBamWindow {
    /// Reference sequence ID in that BAM's header (`None` if contig is absent in that BAM).
    pub reference_sequence_id: Option<usize>,
    /// Merged BGZF chunks covering `fetch_interval` in that BAM.
    pub bgzf_chunks: Vec<Chunk>,
}

/// Synchronized genomic window shared across all BAMs in a [`MultiBamReader`],
/// load-balanced by joint compressed byte cost (`sum_i bytes_i`).
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{MultiBamReader, ParallelReader};
///
/// let multi = MultiBamReader::new(vec![
///     ParallelReader::open("tumor.bam")?,
///     ParallelReader::open("normal.bam")?,
/// ])?;
///
/// for window in multi.plan_windows_in_order(None)? {
///     let (start, end) = window.emit_range(); // 1-based, inclusive, disjoint from other windows
///     println!("{}:{start}-{end} ({} bases)", window.reference_name, window.emit_len());
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct MultiWindowTask {
    /// Deterministic genomic order ordinal (`0..N`).
    pub window_index: usize,
    /// Reference sequence name (e.g. `"chr20"`).
    pub reference_name: BString,
    /// Strictly disjoint 1-based inclusive emission interval shared across all BAMs (`Option<Position>` -> `usize` via `.get()`).
    pub emit_interval: Interval,
    /// Fetch interval (expanded around `emit_interval` by `±halo_bp`, clamped to `[1, contig_len]`).
    pub fetch_interval: Interval,
    /// Per-BAM chunk lists indexed identically to `readers[bam_idx]` (`0` = first BAM, `1` = second BAM, ...).
    pub per_bam: Vec<PerBamWindow>,
    /// Total estimated compressed bytes summed across all BAMs for this window.
    pub estimated_comp_bytes: u64,
}

impl MultiWindowTask {
    /// Returns the 1-based inclusive `(start, end)` bounds of [`Self::emit_interval`].
    ///
    /// See the example on [`MultiWindowTask`].
    #[inline]
    pub fn emit_range(&self) -> (usize, usize) {
        let start = self.emit_interval.start().map(usize::from).unwrap_or(1);
        let end = self.emit_interval.end().map(usize::from).unwrap_or(start);
        (start, end)
    }

    /// Returns the number of bases covered by [`Self::emit_interval`] (`end - start + 1`).
    ///
    /// See the example on [`MultiWindowTask`].
    #[inline]
    pub fn emit_len(&self) -> usize {
        let (start, end) = self.emit_range();
        end.saturating_sub(start) + 1
    }

    /// Returns the 1-based inclusive `(start, end)` bounds of [`Self::fetch_interval`].
    ///
    /// See the example on [`MultiWindowTask`]; this is the interval that the records are read for.
    #[inline]
    pub fn fetch_range(&self) -> (usize, usize) {
        let start = self.fetch_interval.start().map(usize::from).unwrap_or(1);
        let end = self.fetch_interval.end().map(usize::from).unwrap_or(start);
        (start, end)
    }
}

/// Synchronized per-worker BAM stream handles for a single [`MultiWindowTask`].
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{MultiBamReader, ParallelReader};
///
/// let multi = MultiBamReader::new(vec![
///     ParallelReader::open("tumor.bam")?,
///     ParallelReader::open("normal.bam")?,
/// ])?;
///
/// // Records per sample in each window.
/// let counts = multi.par_windows_with(None, || (), |_state, _task, streams| {
///     let mut counts = vec![0u64; streams.len()];
///     for sample in 0..streams.len() {
///         streams.for_each_record(sample, |_rec| {
///             counts[sample] += 1;
///             Ok(())
///         })?;
///     }
///     Ok(counts)
/// })?;
/// # let _ = counts;
/// # Ok::<_, std::io::Error>(())
/// ```
pub struct MultiWindowStreams<'a> {
    streams: &'a mut [BlockStream],
    task: &'a MultiWindowTask,
}

impl fmt::Debug for MultiWindowStreams<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("MultiWindowStreams")
            .field("streams", &self.streams.len())
            .field("task", &self.task)
            .finish()
    }
}

impl MultiWindowStreams<'_> {
    /// Number of BAM readers attached to this multi-BAM stream.
    ///
    /// See the example on [`MultiWindowStreams`].
    #[inline]
    pub fn len(&self) -> usize {
        self.streams.len()
    }

    /// Returns `true` if there are no BAM readers.
    ///
    /// See the example on [`MultiWindowStreams`].
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.streams.is_empty()
    }

    /// Streams every matching [`RecordRef`] from BAM `bam_idx` intersecting `task.fetch_interval`.
    ///
    /// See the example on [`MultiWindowStreams`].
    pub fn for_each_record<F>(&mut self, bam_idx: usize, mut f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record(bam_idx, |_, rec| f(rec))
    }

    /// Streams every matching record from BAM `bam_idx` passing both the raw binary bytes
    /// (for 1-copy [`RawRecord`]) and zero-copy [`RecordRef`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{MultiBamReader, ParallelReader};
    ///
    /// let multi = MultiBamReader::new(vec![ParallelReader::open("tumor.bam")?, ParallelReader::open("normal.bam")?])?;
    ///
    /// let bytes = multi.par_windows_with(None, || (), |_state, _task, streams| {
    ///     let mut bytes = 0usize;
    ///     streams.for_each_raw_record(1, |raw, _rec| {
    ///         bytes += raw.len(); // `raw` is the record; copy it with `RawRecord::from_raw_bytes`
    ///         Ok(())
    ///     })?;
    ///     Ok(bytes)
    /// })?;
    /// # let _ = bytes;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn for_each_raw_record<F>(&mut self, bam_idx: usize, f: F) -> io::Result<()>
    where
        F: FnMut(&[u8], RecordRef<'_>) -> io::Result<()>,
    {
        let Some(per_bam) = self.task.per_bam.get(bam_idx) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("BAM index {bam_idx} out of range"),
            ));
        };
        let Some(ref_id) = per_bam.reference_sequence_id else {
            return Ok(());
        };
        if per_bam.bgzf_chunks.is_empty() {
            return Ok(());
        }
        let stream = self.streams.get_mut(bam_idx).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("BAM stream {bam_idx} out of range"),
            )
        })?;

        let fetch_start = self.task.fetch_interval.start().unwrap_or(Position::MIN);
        let fetch_end = self.task.fetch_interval.end().unwrap_or(Position::MAX);

        crate::reader::stream_interval_records(
            stream,
            ref_id,
            fetch_start,
            fetch_end,
            &per_bam.bgzf_chunks,
            f,
        )
    }
}

/// Synchronized multi-BAM parallel window reader (e.g., paired Tumor/Normal or multi-sample cohort).
///
/// Partitions genomic windows by **joint compressed byte cost** summed across all BAMs so deep
/// tumor regions and shallow normal regions still balance evenly across Rayon workers.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{MultiBamReader, ParallelReader, RecordFilter, RecordRefExt};
/// use noodles_core::Region;
///
/// let region: Region = "chr20:1-1000000".parse()?;
/// let filter = RecordFilter::mapped_primary();
/// let tumor = ParallelReader::builder("tumor.bam").filter(filter).build()?;
/// let normal = ParallelReader::builder("normal.bam").filter(filter).build()?;
/// let multi = MultiBamReader::new(vec![tumor, normal])?; // 0 = tumor, 1 = normal
///
/// let counts = multi.par_windows_with(
///     Some(std::slice::from_ref(&region)),
///     Vec::new, // reusable per-thread `(tumor, normal)` depth scratch
///     |scratch: &mut Vec<(u32, u32)>, task, streams| {
///         let (start, end) = task.emit_range();
///         scratch.clear();
///         scratch.resize(task.emit_len(), (0, 0));
///
///         for bam_idx in 0..2 {
///             streams.for_each_record(bam_idx, |rec| {
///                 if let (Some(s), Some(e)) = (
///                     rec.alignment_start().transpose()?,
///                     rec.alignment_end_fast().transpose()?,
///                 ) {
///                     for pos in s.get().max(start)..=e.get().min(end) {
///                         if bam_idx == 0 { scratch[pos - start].0 += 1; } else { scratch[pos - start].1 += 1; }
///                     }
///                 }
///                 Ok(())
///             })?;
///         }
///         Ok((
///             scratch.iter().map(|&(t, _)| u64::from(t)).sum::<u64>(),
///             scratch.iter().map(|&(_, n)| u64::from(n)).sum::<u64>(),
///         ))
///     },
/// )?;
/// # let _ = counts;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
#[derive(Debug)]
pub struct MultiBamReader {
    readers: Vec<ParallelReader>,
}

impl MultiBamReader {
    /// Builds a synchronized reader from an ordered list of indexed [`ParallelReader`]s
    /// (e.g., `[tumor, normal]`).
    ///
    /// Contigs are matched by name. The BAMs may list them in a different order or lack some
    /// (such a sample has empty columns there), but a name present in several headers must have
    /// the same length in all of them, otherwise this returns [`io::ErrorKind::InvalidInput`]
    /// (BAMs aligned to different reference builds cannot be piled up together).
    ///
    /// # The first reader decides the contigs
    ///
    /// Windows and sites are planned with the header of the **first** reader (sample 0). With
    /// `regions = None` only the contigs of sample 0 are visited, and a region on a contig that only a
    /// later sample has gives [`io::ErrorKind::InvalidInput`]. Put the reader whose header has all the
    /// contigs you need first. A later sample that lacks a contig of sample 0 gets empty columns there.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{MultiBamReader, ParallelReader};
    ///
    /// let tumor = ParallelReader::open("tumor.bam")?;
    /// let normal = ParallelReader::open("normal.bam")?;
    /// let multi = MultiBamReader::new(vec![tumor, normal])?; // sample 0 = tumor, 1 = normal
    /// assert_eq!(multi.readers().len(), 2);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn new(readers: Vec<ParallelReader>) -> io::Result<Self> {
        if readers.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "MultiBamReader requires at least one ParallelReader",
            ));
        }
        for (i, r) in readers.iter().enumerate() {
            if r.index_arc().is_none() {
                return Err(io::Error::new(
                    io::ErrorKind::NotFound,
                    format!(
                        "reader {i} is missing an index (.bai/.csi required for MultiBamReader)"
                    ),
                ));
            }
        }
        let mut first_seen: HashMap<&[u8], (usize, usize)> = HashMap::new();
        for (i, r) in readers.iter().enumerate() {
            for (name, rs) in r.header().reference_sequences() {
                let len = rs.length().get();
                let (j, first_len) = *first_seen.entry(name.as_slice()).or_insert((i, len));
                if first_len != len {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidInput,
                        format!(
                            "reference sequence {} has length {first_len} in reader {j} but \
                             {len} in reader {i}",
                            String::from_utf8_lossy(name.as_slice()),
                        ),
                    ));
                }
            }
        }
        Ok(Self { readers })
    }

    /// Returns the slice of underlying [`ParallelReader`]s.
    ///
    /// See the example on [`MultiBamReader::new`].
    pub fn readers(&self) -> &[ParallelReader] {
        &self.readers
    }

    /// Plans joint byte-weighted windows in deterministic genomic order (`0..N`).
    ///
    /// See the examples on [`PerBamWindow`] and [`MultiWindowTask`].
    ///
    /// # Contigs
    ///
    /// Contigs and regions are resolved with the header of the first reader, as described at
    /// [`MultiBamReader::new`]; results come in that header's contig order, then by position.
    pub fn plan_windows_in_order(
        &self,
        regions: Option<&[Region]>,
    ) -> io::Result<Vec<MultiWindowTask>> {
        self.plan_windows_in_order_impl(regions, false, 0, false)
            .map(|(windows, _)| windows)
    }

    /// [`Self::plan_windows_in_order`] for the pileup engines: internal byte-balanced split points
    /// are placed at `leaf start + PILEUP_SPLIT_OFFSET_BP` of the coarsest index leaf of all
    /// readers (leaves nest, so the finer leaves of the other readers start at or before it), so
    /// short reads never need a `max_depth` certificate restart at an internal boundary.
    ///
    /// Also returns, per window (indexed by [`MultiWindowTask::window_index`]), the fetch regions
    /// that intersect its emit interval (see `plan_windows_for_pileup_segs`).
    pub(crate) fn plan_windows_for_pileup(
        &self,
        regions: Option<&[Region]>,
        include_empty: bool,
    ) -> io::Result<(Vec<MultiWindowTask>, WindowSegs)> {
        self.plan_windows_in_order_impl(regions, include_empty, PILEUP_SPLIT_OFFSET_BP, true)
    }

    /// Task count the planner aims for (`2 x threads`), `None` for a single thread.
    fn adaptive_min_tasks(&self) -> Option<usize> {
        let threads = self.worker_count(usize::MAX);
        (threads > 1).then_some(threads.saturating_mul(2))
    }

    /// Joint `(common_bin_idx, bam_i, coffset)` events of `start..=end` across all BAMs, sorted
    /// and deduplicated per bin and BAM.
    fn collect_events(
        &self,
        per_bam_tids: &[Option<usize>],
        common_shift: usize,
        start: Position,
        end: Position,
    ) -> Events {
        let mut events: Events = Vec::new();
        for (bam_i, (reader, &tid_opt)) in self.readers.iter().zip(per_bam_tids).enumerate() {
            let Some(tid) = tid_opt else { continue };
            let Some(idx) = reader.index_arc() else {
                continue;
            };
            let (shift, pts) = collect_bin_compressed_points(idx, tid, start.get(), end.get());
            let shift_diff = common_shift.saturating_sub(shift);
            for (bin_idx, coff) in pts {
                events.push((bin_idx >> shift_diff, bam_i, coff));
            }
        }
        events.sort_unstable();
        events.dedup_by(|a, b| a.0 == b.0 && a.1 == b.1);
        events
    }

    /// Chooses the byte target at which the multi-leaf `items` are split (see
    /// [`adaptive_target_bytes`]; bytes are summed over all BAMs) and returns the events it had to
    /// collect so splitting does not collect them again. Collection stops once the input is known
    /// to be large enough to keep the configured target, so large inputs pay nothing extra.
    fn plan_split_target(
        &self,
        cfg: &PlanConfig,
        common_shift: usize,
        items: &[Option<SplitItem<'_>>],
    ) -> (u64, Vec<Option<Events>>) {
        let target_bytes = cfg.target_chunk_bytes.max(1);
        let min_tasks = self.adaptive_min_tasks();
        let Some(tasks) = min_tasks.filter(|_| adaptive_target_allowed(cfg, min_tasks)) else {
            return (target_bytes, vec![None; items.len()]);
        };
        let enough = (tasks as u64).saturating_mul(target_bytes);
        let total = AtomicU64::new(0);
        let collect = |item: &Option<SplitItem<'_>>| -> Option<Events> {
            let (tids, start, end) = (*item)?;
            if total.load(Ordering::Relaxed) >= enough {
                return None;
            }
            let events = self.collect_events(tids, common_shift, start, end);
            total.fetch_add(events_comp_bytes(&events), Ordering::Relaxed);
            Some(events)
        };
        let run = || items.par_iter().map(collect).collect::<Vec<_>>();
        let collected = if items.len() >= 64 || (items.len() >= 2 && self.readers.len() >= 2) {
            match self.readers.iter().find_map(ParallelReader::pool_ref) {
                Some(pool) => pool.install(run),
                None => run(),
            }
        } else {
            items.iter().map(collect).collect()
        };
        let target = adaptive_target_bytes(
            cfg,
            total.load(Ordering::Relaxed),
            min_tasks,
            MIN_ADAPTIVE_TARGET_BYTES,
        );
        (target, collected)
    }

    fn plan_windows_in_order_impl(
        &self,
        regions: Option<&[Region]>,
        include_empty: bool,
        split_offset_bp: usize,
        with_segs: bool,
    ) -> io::Result<(Vec<MultiWindowTask>, WindowSegs)> {
        let primary = &self.readers[0];
        let cfg = primary.plan_config();

        let mut resolved: Vec<(usize, Position, Position, usize)> = match regions {
            Some(regs) => resolve_regions_parallel(
                primary.header(),
                regs,
                |ref_id, start, end, contig_len, _| (ref_id, start, end, contig_len),
            )?,
            None => {
                let mut v = Vec::with_capacity(primary.header().reference_sequences().len());
                for (ref_id, (_, rs_map)) in
                    primary.header().reference_sequences().iter().enumerate()
                {
                    let len = rs_map.length().get();
                    v.push((ref_id, Position::MIN, pos_or_err(len)?, len));
                }
                v
            }
        };

        if resolved.is_empty() {
            return Ok((Vec::new(), Vec::new()));
        }

        resolved.sort_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| a.1.cmp(&b.1))
                .then_with(|| a.2.cmp(&b.2))
        });
        let ref_seqs = primary.header().reference_sequences();
        // Fetch regions (overlapping ones merged, touching ones apart); touching ones still
        // share a planning span, with the range of `fetches` inside.
        let fetches = merge_fetch_regions(resolved);
        let mut merged_spans: Vec<MergedSpan> = Vec::with_capacity(fetches.len());
        let mut span_fetches: Vec<Range<usize>> = Vec::with_capacity(fetches.len());
        for (i, &(ref_id, start, end, contig_len)) in fetches.iter().enumerate() {
            if let Some(last) = merged_spans.last_mut()
                && last.0 == ref_id
                && start.get() <= last.3.get().saturating_add(1)
            {
                if end > last.3 {
                    last.3 = end;
                }
                if let Some(range) = span_fetches.last_mut() {
                    range.end = i + 1;
                }
                continue;
            }
            let name = ref_seqs
                .get_index(ref_id)
                .map(|(n, _)| n.clone())
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing contig"))?;
            merged_spans.push((ref_id, name, start, end, contig_len));
            span_fetches.push(i..i + 1);
        }

        let common_shift = self
            .readers
            .iter()
            .filter_map(|r| r.index_arc().map(|idx| index_shift(idx)))
            .max()
            .unwrap_or(14);
        let common_window = 1usize << common_shift;

        let per_span_tids: Vec<Vec<Option<usize>>> = merged_spans
            .iter()
            .map(|span| {
                self.readers
                    .iter()
                    .map(|r| {
                        r.header()
                            .reference_sequences()
                            .get_index_of(span.1.as_slice())
                    })
                    .collect()
            })
            .collect();
        let split_items: Vec<_> = merged_spans
            .iter()
            .zip(&per_span_tids)
            .map(|(span, tids)| Some((tids.as_slice(), span.2, span.3)))
            .collect();
        let (target_bytes, span_events) = self.plan_split_target(&cfg, common_shift, &split_items);
        drop(split_items);
        let span_inputs: Vec<_> = merged_spans
            .iter()
            .zip(&per_span_tids)
            .zip(span_events)
            .zip(span_fetches)
            .collect();

        let build_span_windows = |(((span, per_bam_tids), events), fetch_range): SpanWork<'_>|
         -> io::Result<Vec<(MultiWindowTask, Vec<Seg>)>> {
            let span_fetch_regions = &fetches[fetch_range];
            let (contig_name, span_start, span_end, contig_len) = (&span.1, span.2, span.3, span.4);
            let events = match events {
                Some(events) => events,
                None => self.collect_events(per_bam_tids, common_shift, span_start, span_end),
            };

            let emit_ranges = split_multi_by_joint_bytes(
                &events,
                self.readers.len(),
                span_start,
                span_end,
                common_window,
                target_bytes,
                cfg.max_window_bp,
                split_offset_bp,
            )?;

            let mut local = Vec::with_capacity(emit_ranges.len());
            for (emit_start, emit_end) in emit_ranges {
                let fetch_start_bp = emit_start.get().saturating_sub(cfg.halo_bp).max(1);
                let fetch_end_bp = emit_end.get().saturating_add(cfg.halo_bp).min(contig_len);
                let fetch_start = pos_or_err(fetch_start_bp)?;
                let fetch_end = pos_or_err(fetch_end_bp)?;
                let fetch_interval = Interval::from(fetch_start..=fetch_end);
                let emit_interval = Interval::from(emit_start..=emit_end);

                let mut per_bam = Vec::with_capacity(self.readers.len());
                let mut total_bytes = 0u64;
                let mut any_chunks = false;

                for (reader, &tid_opt) in self.readers.iter().zip(per_bam_tids.iter()) {
                    if let (Some(tid), Some(idx)) = (tid_opt, reader.index_arc()) {
                        let bgzf_chunks = query_index_fast(
                            idx,
                            tid,
                            fetch_start,
                            fetch_end,
                            reader.excludes_unmapped(),
                        )?;
                        if let (Some(first), Some(last)) = (bgzf_chunks.first(), bgzf_chunks.last())
                        {
                            any_chunks = true;
                            let raw_sum = sum_chunk_comp_bytes(&bgzf_chunks);
                            let min_c = first.start().compressed();
                            let raw_max_c = last.end().compressed();
                            let eff_end =
                                effective_compressed_end(idx, tid, fetch_end, min_c, raw_max_c);
                            total_bytes += eff_end.saturating_sub(min_c).max(1).min(raw_sum);
                        }
                        per_bam.push(PerBamWindow {
                            reference_sequence_id: Some(tid),
                            bgzf_chunks,
                        });
                    } else {
                        per_bam.push(PerBamWindow {
                            reference_sequence_id: None,
                            bgzf_chunks: Vec::new(),
                        });
                    }
                }

                if !include_empty && !any_chunks {
                    continue;
                }

                let segs = if with_segs {
                    window_segs_of(span_fetch_regions, emit_start, emit_end)
                } else {
                    Vec::new()
                };
                local.push((
                    MultiWindowTask {
                        window_index: 0,
                        reference_name: contig_name.clone(),
                        emit_interval,
                        fetch_interval,
                        per_bam,
                        estimated_comp_bytes: total_bytes.max(1),
                    },
                    segs,
                ));
            }
            Ok(local)
        };

        let pairs: Vec<(MultiWindowTask, Vec<Seg>)> =
            if merged_spans.len() >= 64 || (merged_spans.len() >= 2 && self.readers.len() >= 2) {
                let run = || {
                    span_inputs
                        .into_par_iter()
                        .map(build_span_windows)
                        .collect::<io::Result<Vec<_>>>()
                };
                let per_span = match self.readers.iter().find_map(ParallelReader::pool_ref) {
                    Some(pool) => pool.install(run),
                    None => run(),
                }?;
                per_span.into_iter().flatten().collect()
            } else {
                let mut out = Vec::with_capacity(merged_spans.len());
                for span in span_inputs {
                    out.extend(build_span_windows(span)?);
                }
                out
            };

        let (mut windows, segs_table): (Vec<MultiWindowTask>, WindowSegs) =
            pairs.into_iter().unzip();
        for (idx, w) in windows.iter_mut().enumerate() {
            w.window_index = idx;
        }

        Ok((windows, segs_table))
    }

    /// Per-sample context of the `max_depth` admission restarts (index, leaf size, stats).
    fn admit_ctxs(&self) -> Vec<AdmitCtx<'_>> {
        self.readers
            .iter()
            .map(|r| {
                AdmitCtx::new(
                    r.index_arc().expect("MultiBamReader readers are indexed"),
                    r.excludes_unmapped(),
                    r.progress().map(|p| &**p),
                )
            })
            .collect()
    }

    fn worker_count(&self, len: usize) -> usize {
        if len == 0 {
            return 0;
        }
        let max_t = self
            .readers
            .iter()
            .find_map(ParallelReader::pool_ref)
            .map_or_else(
                rayon::current_num_threads,
                rayon::ThreadPool::current_num_threads,
            );
        max_t.min(len).max(1)
    }

    #[allow(clippy::type_complexity)]
    fn run_multi_workers<W, R, Init, RunTask, Finish>(
        &self,
        len: usize,
        single_prefix: usize,
        with_engines: bool,
        init: &Init,
        run_task: RunTask,
        finish: Finish,
    ) -> io::Result<Vec<R>>
    where
        R: Send,
        Init: Fn() -> W + Sync,
        RunTask: Fn(
                &mut W,
                &mut [BlockStream],
                &mut [PileupEngine],
                &mut [SampleState],
                usize,
            ) -> io::Result<()>
            + Sync,
        Finish: Fn(W) -> R + Sync,
    {
        if len == 0 {
            return Ok(Vec::new());
        }
        let num_bams = self.readers.len();
        let batch_cancel = CancelToken::new();
        let n_workers = self.worker_count(len);
        // Like `ParallelReader::run_pooled_workers`: past `single_prefix`, many small tasks are
        // claimed four at a time, so neighbouring tasks share a worker and its block caches.
        let tail_stride = if len > n_workers.saturating_mul(32) && len > 512 {
            4
        } else {
            1
        };
        let next_idx = AtomicUsize::new(0);
        let claim_slice = || -> Option<(usize, usize)> {
            let step = if tail_stride > 1 && next_idx.load(Ordering::Relaxed) >= single_prefix {
                tail_stride
            } else {
                1
            };
            let start = next_idx.fetch_add(step, Ordering::Relaxed);
            (start < len).then(|| (start, start.saturating_add(step).min(len)))
        };

        let run = || {
            (0..n_workers)
                .into_par_iter()
                .map(|_| -> io::Result<Option<R>> {
                    if batch_cancel.is_cancelled()
                        || self.readers.iter().any(|r| r.cancel_token().is_cancelled())
                    {
                        return Ok(None);
                    }
                    let Some((mut start, mut end)) = claim_slice() else {
                        return Ok(None);
                    };
                    let mut streams = Vec::with_capacity(num_bams);
                    for r in &self.readers {
                        streams.push(r.checkout_stream(Some(&batch_cancel))?);
                    }
                    let mut engines = Vec::new();
                    let engine_guard = ReturnEngines {
                        engines: &mut engines,
                    };
                    let mut samples = if with_engines {
                        engine_guard.engines.reserve(num_bams);
                        for _ in 0..num_bams {
                            engine_guard
                                .engines
                                .push(checkout_local_pileup_engine_raw());
                        }
                        (0..num_bams)
                            .map(|_| SampleState::default())
                            .collect::<Vec<_>>()
                    } else {
                        Vec::new()
                    };
                    let mut state = init();
                    loop {
                        for idx in start..end {
                            if batch_cancel.is_cancelled()
                                || self.readers.iter().any(|r| r.cancel_token().is_cancelled())
                            {
                                break;
                            }
                            if let Err(e) = run_task(
                                &mut state,
                                &mut streams,
                                engine_guard.engines,
                                &mut samples,
                                idx,
                            ) {
                                batch_cancel.cancel();
                                return Err(e);
                            }
                        }
                        if batch_cancel.is_cancelled()
                            || self.readers.iter().any(|r| r.cancel_token().is_cancelled())
                        {
                            break;
                        }
                        let Some(next_slice) = claim_slice() else {
                            break;
                        };
                        (start, end) = next_slice;
                    }
                    Ok(Some(finish(state)))
                })
                .collect::<io::Result<Vec<_>>>()
        };

        let per_worker = match self.readers.iter().find_map(ParallelReader::pool_ref) {
            Some(pool) => pool.install(run),
            None => run(),
        }?;

        Ok(per_worker.into_iter().flatten().collect())
    }

    /// Streams synchronized windows across Rayon workers reusing caller state `S` and all per-BAM
    /// [`BlockStream`]s per thread, returning results sorted in deterministic genomic order.
    ///
    /// See the example on [`MultiWindowStreams`], and the one on [`MultiBamReader`] for depth per sample.
    ///
    /// # Contigs
    ///
    /// Contigs and regions are resolved with the header of the first reader, as described at
    /// [`MultiBamReader::new`]; results come in that header's contig order, then by position.
    pub fn par_windows_with<S, T, Init, F>(
        &self,
        regions: Option<&[Region]>,
        init: Init,
        f: F,
    ) -> io::Result<Vec<T>>
    where
        S: Send,
        T: Send,
        Init: Fn() -> S + Sync,
        F: Fn(&mut S, &MultiWindowTask, &mut MultiWindowStreams<'_>) -> io::Result<T> + Sync,
    {
        if self.readers.iter().any(|r| r.cancel_token().is_cancelled()) {
            return Ok(Vec::new());
        }
        for r in &self.readers {
            r.source_ref().advise_sequential();
        }
        let mut windows = self.plan_windows_in_order(regions)?;
        if windows.is_empty() {
            return Ok(Vec::new());
        }
        windows.sort_by(|a, b| {
            b.estimated_comp_bytes
                .cmp(&a.estimated_comp_bytes)
                .then_with(|| a.window_index.cmp(&b.window_index))
        });

        let per_worker = self.run_multi_workers(
            windows.len(),
            windows.len(),
            false,
            &|| (init(), Vec::new()),
            |(state, local), streams, _, _, idx| {
                let task = &windows[idx];
                let mut mws = MultiWindowStreams { streams, task };
                let val = f(state, task, &mut mws)?;
                local.push((task.window_index, val));
                Ok(())
            },
            |(_, local)| local,
        )?;

        let mut results = crate::reader::flatten_window_vecs(per_worker);
        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Streams synchronized windows across Rayon workers and feeds outputs sequentially to
    /// `consumer(window_index, item)` in strict genomic order while keeping `<= max_in_flight` buffered.
    ///
    /// # Contigs
    ///
    /// Contigs and regions are resolved with the header of the first reader, as described at
    /// [`MultiBamReader::new`]; results come in that header's contig order, then by position.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{MultiBamReader, ParallelReader};
    ///
    /// let multi = MultiBamReader::new(vec![ParallelReader::open("tumor.bam")?, ParallelReader::open("normal.bam")?])?;
    ///
    /// multi.par_windows_ordered(
    ///     None,
    ///     16,
    ///     || (),
    ///     |_state, task, streams| {
    ///         let mut n = vec![0u64; streams.len()];
    ///         for sample in 0..streams.len() {
    ///             streams.for_each_record(sample, |_rec| {
    ///                 n[sample] += 1;
    ///                 Ok(())
    ///             })?;
    ///         }
    ///         Ok((task.window_index, n))
    ///     },
    ///     |_window_index, (window, counts)| {
    ///         println!("window {window}: {counts:?}"); // in genomic order
    ///         Ok(())
    ///     },
    /// )?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_windows_ordered<S, T, Init, Prod, Cons>(
        &self,
        regions: Option<&[Region]>,
        max_in_flight: usize,
        init: Init,
        producer: Prod,
        consumer: Cons,
    ) -> io::Result<()>
    where
        T: Send,
        Init: Fn() -> S + Sync,
        Prod: Fn(&mut S, &MultiWindowTask, &mut MultiWindowStreams<'_>) -> io::Result<T> + Sync,
        Cons: FnMut(usize, T) -> io::Result<()> + Send,
    {
        let watch = CancelWatch::new(self.readers.iter().map(ParallelReader::cancel_token));
        if self.readers.iter().any(|r| r.cancel_token().is_cancelled()) {
            return Ok(());
        }
        for r in &self.readers {
            r.source_ref().advise_sequential();
        }
        let windows = self.plan_windows_in_order(regions)?;
        let batch_cancel = CancelToken::new();

        run_ordered_bounded(
            self.readers.iter().find_map(ParallelReader::pool_ref),
            &windows,
            max_in_flight,
            &batch_cancel,
            || watch.tripped(),
            || {
                let mut streams = Vec::with_capacity(self.readers.len());
                for r in &self.readers {
                    streams.push(r.checkout_stream(Some(&batch_cancel))?);
                }
                Ok((init(), streams))
            },
            |(state, streams), task| {
                let mut mws = MultiWindowStreams { streams, task };
                producer(state, task, &mut mws)
            },
            consumer,
        )
    }

    /// Visits synchronized per-base [`MultiPileupColumn`]s (`mpileup`) over a single `region` in
    /// parallel across joint byte-balanced windows.
    ///
    /// # Performance
    ///
    /// Intended for a single large region. For multiple batches, pass `Some(&batches)` once to
    /// [`Self::par_pileup_windows`] instead of calling `par_pileup` in a loop.
    ///
    /// # Contigs
    ///
    /// Contigs and regions are resolved with the header of the first reader, as described at
    /// [`MultiBamReader::new`]; results come in that header's contig order, then by position.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::atomic::{AtomicU64, Ordering};
    /// use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig};
    ///
    /// let multi = MultiBamReader::new(vec![
    ///     ParallelReader::open("tumor.bam")?,
    ///     ParallelReader::open("normal.bam")?,
    /// ])?;
    /// let region = "chr20:1-1000000".parse()?;
    /// let deep_in_both = AtomicU64::new(0);
    ///
    /// multi.par_pileup(&region, PileupConfig::default(), |col| {
    ///     if col.sample(0).depth() >= 30 && col.sample(1).depth() >= 20 {
    ///         deep_in_both.fetch_add(1, Ordering::Relaxed);
    ///     }
    ///     Ok(())
    /// })?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup<F>(&self, region: &Region, config: PileupConfig, f: F) -> io::Result<()>
    where
        F: Fn(MultiPileupColumn<'_>) -> io::Result<()> + Sync,
    {
        let _ = self.par_pileup_windows(
            Some(std::slice::from_ref(region)),
            config,
            || (),
            |_, _task, col| f(col),
        )?;
        Ok(())
    }

    /// Streams synchronized per-base [`MultiPileupColumn`]s across joint byte-balanced windows in
    /// parallel, returning per-window accumulators in deterministic genomic order.
    ///
    /// # `max_depth`
    ///
    /// Every sample's part of a column is exactly the column `htslib` yields for that BAM alone
    /// when it fetches the region ([`PileupConfig::max_depth`]), over the reads its reader's
    /// [`RecordFilter`](crate::RecordFilter) accepts, whatever the other BAMs contain and however
    /// the windows are cut. Overlapping or identical `regions` are one fetch; regions that only
    /// touch are separate fetches. A sample whose index stream cannot decide a read's admission
    /// is re-read from further back on its own, at most to the start of its region
    /// ([`Progress::pileup_restarts`](crate::Progress::pileup_restarts)
    /// of its reader). Internal byte-balanced window boundaries are placed `1024` bp inside an
    /// index leaf (`leaf start + 1024`, of the reader with the coarsest index), so the
    /// `&MultiWindowTask` handed to `f` can differ from [`Self::plan_windows_in_order`] by that
    /// offset; user region starts and [`PlanConfig::max_window_bp`](crate::PlanConfig::max_window_bp)
    /// cuts are never moved.
    ///
    /// # Cancellation
    ///
    /// After a [`CancelToken`] of any reader fires the call returns `Ok` with
    /// an incomplete result: the columns already handed to `f` are exact (none is built from
    /// the reads read so far only), and a window or task cut short is dropped from the returned
    /// `Vec` (`par_pileup_sites` too; the `_fold` variants keep what was folded before the cut).
    ///
    /// # Performance
    ///
    /// Group nearby VCF sites into `2–10 kb` batch intervals before passing `regions` so adjacent
    /// small windows do not re-inflate shared BGZF blocks.
    ///
    /// # Contigs
    ///
    /// Contigs and regions are resolved with the header of the first reader, as described at
    /// [`MultiBamReader::new`]; results come in that header's contig order, then by position.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig};
    /// use noodles_core::Region;
    ///
    /// let multi = MultiBamReader::new(vec![
    ///     ParallelReader::open("tumor.bam")?,
    ///     ParallelReader::open("normal.bam")?,
    /// ])?;
    /// let regions: Vec<Region> = vec!["chr20:1-1000000".parse()?];
    ///
    /// // One `Vec` per window, in genomic order: (position, tumor depth, normal depth).
    /// let per_window = multi.par_pileup_windows(
    ///     Some(&regions[..]),
    ///     PileupConfig::default(),
    ///     Vec::new,
    ///     |acc, _task, col| {
    ///         acc.push((col.pos(), col.sample(0).depth(), col.sample(1).depth()));
    ///         Ok(())
    ///     },
    /// )?;
    /// # let _ = per_window;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup_windows<T, Init, F>(
        &self,
        regions: Option<&[Region]>,
        config: PileupConfig,
        init: Init,
        f: F,
    ) -> io::Result<Vec<T>>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        F: Fn(&mut T, &MultiWindowTask, MultiPileupColumn<'_>) -> io::Result<()> + Sync,
    {
        if self.readers.iter().any(|r| r.cancel_token().is_cancelled()) {
            return Ok(Vec::new());
        }
        for r in &self.readers {
            r.source_ref().advise_sequential();
        }
        let (mut windows, segs) = self.plan_windows_for_pileup(regions, !config.skip_empty)?;
        if windows.is_empty() {
            return Ok(Vec::new());
        }
        windows.sort_by(|a, b| {
            b.estimated_comp_bytes
                .cmp(&a.estimated_comp_bytes)
                .then_with(|| a.window_index.cmp(&b.window_index))
        });

        let ctxs = self.admit_ctxs();
        let per_worker = self.run_multi_workers(
            windows.len(),
            windows.len(),
            true,
            &Vec::new,
            |local, streams, engines, samples, w_idx| {
                let task = &windows[w_idx];
                let mut acc = init();
                // A window cut short by cancellation is dropped, not returned partly filled.
                if run_multi_pileup_window_into(
                    task,
                    &segs[task.window_index],
                    &ctxs,
                    streams,
                    engines,
                    samples,
                    config,
                    &mut acc,
                    &f,
                )? {
                    local.push((task.window_index, acc));
                }
                Ok(())
            },
            std::convert::identity,
        )?;

        let mut results = crate::reader::flatten_window_vecs(per_worker);
        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Like [`Self::par_pileup_windows`], keeping **one** reusable accumulator `T` per Rayon
    /// worker thread across all synchronized windows claimed by that thread (returned in worker order).
    ///
    /// # Contigs
    ///
    /// Contigs and regions are resolved with the header of the first reader, as described at
    /// [`MultiBamReader::new`]; results come in that header's contig order, then by position.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig};
    ///
    /// let multi = MultiBamReader::new(vec![
    ///     ParallelReader::open("tumor.bam")?,
    ///     ParallelReader::open("normal.bam")?,
    /// ])?;
    ///
    /// // One counter per worker thread (`None`: all contigs of sample 0). Merge them yourself.
    /// let per_thread = multi.par_pileup_windows_fold(None, PileupConfig::default(), || 0u64, |n, _task, col| {
    ///     *n += col.total_depth() as u64;
    ///     Ok(())
    /// })?;
    /// let total: u64 = per_thread.iter().sum();
    /// # let _ = total;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_pileup_windows_fold<T, Init, F>(
        &self,
        regions: Option<&[Region]>,
        config: PileupConfig,
        init: Init,
        f: F,
    ) -> io::Result<Vec<T>>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        F: Fn(&mut T, &MultiWindowTask, MultiPileupColumn<'_>) -> io::Result<()> + Sync,
    {
        if self.readers.iter().any(|r| r.cancel_token().is_cancelled()) {
            return Ok(Vec::new());
        }
        for r in &self.readers {
            r.source_ref().advise_sequential();
        }
        let (mut windows, segs) = self.plan_windows_for_pileup(regions, !config.skip_empty)?;
        if windows.is_empty() {
            return Ok(Vec::new());
        }
        windows.sort_by(|a, b| {
            b.estimated_comp_bytes
                .cmp(&a.estimated_comp_bytes)
                .then_with(|| a.window_index.cmp(&b.window_index))
        });

        let ctxs = self.admit_ctxs();
        self.run_multi_workers(
            windows.len(),
            windows.len(),
            true,
            &init,
            |acc, streams, engines, samples, w_idx| {
                let task = &windows[w_idx];
                run_multi_pileup_window_into(
                    task,
                    &segs[task.window_index],
                    &ctxs,
                    streams,
                    engines,
                    samples,
                    config,
                    acc,
                    &f,
                )
                .map(drop)
            },
            std::convert::identity,
        )
    }

    /// Streams synchronized per-base [`MultiPileupColumn`]s across **target `sites`** only in
    /// lockstep across all attached BAMs, coalescing nearby sites sharing BGZF blocks and jumping
    /// over gap coordinates without stepping intervening bases.
    ///
    /// Returns per-task accumulators sorted in deterministic genomic order.
    ///
    /// Every sample follows `htslib` exactly for [`PileupConfig::max_depth`] (see
    /// [`Self::par_pileup_windows`]), however the sites are batched into tasks: every site is a
    /// fetch of its own and a site never needs a re-read. Overlapping or identical sites are
    /// merged into one fetch; sites that only touch (`chr1:100` and `chr1:101`) are separate
    /// fetches. Internal splits of sites spanning several index leaves are placed `1024` bp
    /// inside a leaf.
    ///
    /// Nearby sites are grouped into tasks, and only sites of one index leaf (16 kb for a BAI)
    /// share a task, as in [`ParallelReader::par_pileup_sites`], so a task never streams the
    /// blocks between sites that lie several leaves apart.
    ///
    /// # When to Use
    ///
    /// Intended for synchronized Tumor/Normal or joint multi-sample calling where all BAMs must
    /// be stepped in lockstep at shared loci (note `col.sample(b)` returns a zero-depth column for
    /// samples lacking coverage at a site). For independent N-BAM cohorts processed separately,
    /// prefer [`ParallelReader::par_pileup_sites_fold`](crate::ParallelReader::par_pileup_sites_fold)
    /// across `readers.par_iter()` inside one shared `rayon::ThreadPool`.
    ///
    /// # Contigs
    ///
    /// Contigs and regions are resolved with the header of the first reader, as described at
    /// [`MultiBamReader::new`]; results come in that header's contig order, then by position.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig};
    /// use noodles_core::Region;
    ///
    /// let multi = MultiBamReader::new(vec![
    ///     ParallelReader::open("tumor.bam")?,
    ///     ParallelReader::open("normal.bam")?,
    /// ])?;
    /// let sites: Vec<Region> = vec!["chr20:100000-100000".parse()?, "chr20:250000-250000".parse()?];
    ///
    /// // One `Vec` per task, in genomic order: (position, tumor depth, normal depth).
    /// let per_task = multi.par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |acc, col| {
    ///     acc.push((col.pos(), col.sample(0).depth(), col.sample(1).depth()));
    ///     Ok(())
    /// })?;
    /// # let _ = per_task;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup_sites<T, Init, F>(
        &self,
        sites: &[Region],
        config: PileupConfig,
        init: Init,
        f: F,
    ) -> io::Result<Vec<T>>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        F: Fn(&mut T, MultiPileupColumn<'_>) -> io::Result<()> + Sync,
    {
        if self.readers.iter().any(|r| r.cancel_token().is_cancelled()) || sites.is_empty() {
            return Ok(Vec::new());
        }
        for r in &self.readers {
            r.source_ref().advise_random();
        }
        let (mut tasks, target_bytes) = self.plan_sites_with_target(sites, !config.skip_empty)?;
        if tasks.is_empty() {
            return Ok(Vec::new());
        }
        let single_prefix = schedule_multi_site_tasks(&mut tasks, target_bytes);

        let ctxs = self.admit_ctxs();
        let per_worker = self.run_multi_workers(
            tasks.len(),
            single_prefix,
            true,
            &Vec::new,
            |local, streams, engines, samples, w_idx| {
                let task = &tasks[w_idx];
                let mut acc = init();
                // A task cut short by cancellation is dropped, not returned partly filled.
                if run_multi_pileup_sites_into(
                    task, &ctxs, streams, engines, samples, config, &mut acc, &f,
                )? {
                    local.push((task.task_index, acc));
                }
                Ok(())
            },
            std::convert::identity,
        )?;

        let mut results = crate::reader::flatten_window_vecs(per_worker);
        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Like [`Self::par_pileup_sites`], keeping **one** reusable accumulator `T` per Rayon
    /// worker thread across all site tasks claimed by that thread (returned in worker order).
    /// Sites are grouped into tasks as in [`Self::par_pileup_sites`]: only sites of one index
    /// leaf share a task.
    ///
    /// # Contigs
    ///
    /// Contigs and regions are resolved with the header of the first reader, as described at
    /// [`MultiBamReader::new`]; results come in that header's contig order, then by position.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig};
    /// use noodles_core::Region;
    ///
    /// let multi = MultiBamReader::new(vec![
    ///     ParallelReader::open("tumor.bam")?,
    ///     ParallelReader::open("normal.bam")?,
    /// ])?;
    /// let sites: Vec<Region> = vec!["chr20:100000-100000".parse()?];
    ///
    /// let per_thread = multi.par_pileup_sites_fold(&sites, PileupConfig::default(), || 0u64, |n, col| {
    ///     *n += col.total_aligned_depth() as u64;
    ///     Ok(())
    /// })?;
    /// # let _ = per_thread;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup_sites_fold<T, Init, F>(
        &self,
        sites: &[Region],
        config: PileupConfig,
        init: Init,
        f: F,
    ) -> io::Result<Vec<T>>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        F: Fn(&mut T, MultiPileupColumn<'_>) -> io::Result<()> + Sync,
    {
        if self.readers.iter().any(|r| r.cancel_token().is_cancelled()) || sites.is_empty() {
            return Ok(Vec::new());
        }
        for r in &self.readers {
            r.source_ref().advise_random();
        }
        let (mut tasks, target_bytes) = self.plan_sites_with_target(sites, !config.skip_empty)?;
        if tasks.is_empty() {
            return Ok(Vec::new());
        }
        let single_prefix = schedule_multi_site_tasks(&mut tasks, target_bytes);

        let ctxs = self.admit_ctxs();
        self.run_multi_workers(
            tasks.len(),
            single_prefix,
            true,
            &init,
            |acc, streams, engines, samples, w_idx| {
                let task = &tasks[w_idx];
                run_multi_pileup_sites_into(task, &ctxs, streams, engines, samples, config, acc, &f)
                    .map(drop)
            },
            std::convert::identity,
        )
    }

    #[cfg(test)]
    pub(crate) fn plan_sites_in_order(
        &self,
        sites: &[Region],
        include_empty: bool,
    ) -> io::Result<Vec<MultiSiteTask>> {
        self.plan_sites_with_target(sites, include_empty)
            .map(|(tasks, _)| tasks)
    }

    /// [`Self::plan_sites_in_order`], also returning the target task size in compressed bytes the
    /// tasks were merged at (0 when there are no tasks), for [`schedule_multi_site_tasks`].
    pub(crate) fn plan_sites_with_target(
        &self,
        sites: &[Region],
        include_empty: bool,
    ) -> io::Result<(Vec<MultiSiteTask>, u64)> {
        let primary = &self.readers[0];
        let cfg = primary.plan_config();

        let mut resolved: Vec<(usize, Position, Position)> =
            resolve_regions_parallel(primary.header(), sites, |ref_id, s, e, _, _| (ref_id, s, e))?;
        if resolved.is_empty() {
            return Ok((Vec::new(), 0));
        }
        resolved.sort_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| a.1.cmp(&b.1))
                .then_with(|| a.2.cmp(&b.2))
        });

        let mut merged: Vec<(usize, Position, Position)> = Vec::with_capacity(resolved.len());
        for (ref_id, start, end) in resolved {
            // Every site is one fetch: overlapping or identical sites are merged, sites that only
            // touch stay separate.
            if let Some(last) = merged.last_mut()
                && last.0 == ref_id
                && start.get() <= last.2.get()
            {
                if end > last.2 {
                    last.2 = end;
                }
                continue;
            }
            merged.push((ref_id, start, end));
        }

        let common_shift = self
            .readers
            .iter()
            .filter_map(|r| r.index_arc().map(|idx| index_shift(idx)))
            .max()
            .unwrap_or(14);
        let common_window = 1usize << common_shift;
        let num_bams = self.readers.len();

        struct ContigMeta {
            primary_tid: usize,
            reference_name: BString,
            per_bam_tids: Vec<Option<usize>>,
        }
        enum MultiSiteWork {
            SingleBinGroup {
                contig_idx: usize,
                min_start: Position,
                max_end: Position,
                targets: Vec<MultiTarget>,
            },
            MultiBin {
                contig_idx: usize,
                start: Position,
                end: Position,
            },
        }
        struct RawMultiTile {
            contig_idx: usize,
            targets: Vec<MultiTarget>,
            per_bam_chunks: Vec<Vec<Chunk>>,
            per_bam_ranges: Vec<Option<(u64, u64)>>,
            any_chunks: bool,
            est_bytes: u64,
        }

        let ref_seqs = primary.header().reference_sequences();
        let mut contig_meta: Vec<ContigMeta> = Vec::new();
        let mut work: Vec<MultiSiteWork> = Vec::with_capacity(merged.len());

        let mut i = 0usize;
        while i < merged.len() {
            let (ref_id, s0, e0) = merged[i];
            let contig_idx = if let Some(last_idx) = contig_meta
                .len()
                .checked_sub(1)
                .filter(|&idx| contig_meta[idx].primary_tid == ref_id)
            {
                last_idx
            } else {
                let name = ref_seqs
                    .get_index(ref_id)
                    .map(|(n, _)| n.clone())
                    .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing contig"))?;
                let per_bam_tids = self
                    .readers
                    .iter()
                    .map(|r| {
                        r.header()
                            .reference_sequences()
                            .get_index_of(name.as_slice())
                    })
                    .collect();
                contig_meta.push(ContigMeta {
                    primary_tid: ref_id,
                    reference_name: name,
                    per_bam_tids,
                });
                contig_meta.len() - 1
            };

            let bin0 = (s0.get() - 1) >> common_shift;
            let ebin0 = (e0.get() - 1) >> common_shift;
            if bin0 == ebin0 {
                let mut group_targets = vec![MultiTarget::new(s0.get(), e0.get())];
                let mut max_end = e0;
                i += 1;
                while i < merged.len() {
                    let (ri, si, ei) = merged[i];
                    if ri == ref_id
                        && ((si.get() - 1) >> common_shift) == bin0
                        && ((ei.get() - 1) >> common_shift) == bin0
                    {
                        group_targets.push(MultiTarget::new(si.get(), ei.get()));
                        if ei > max_end {
                            max_end = ei;
                        }
                        i += 1;
                    } else {
                        break;
                    }
                }
                work.push(MultiSiteWork::SingleBinGroup {
                    contig_idx,
                    min_start: s0,
                    max_end,
                    targets: group_targets,
                });
            } else {
                work.push(MultiSiteWork::MultiBin {
                    contig_idx,
                    start: s0,
                    end: e0,
                });
                i += 1;
            }
        }

        let push_raw_tile = |tiles: &mut Vec<RawMultiTile>,
                             contig_idx: usize,
                             query_start: Position,
                             query_end: Position,
                             targets: Vec<MultiTarget>|
         -> io::Result<()> {
            let meta = &contig_meta[contig_idx];
            let mut per_bam_chunks = Vec::with_capacity(num_bams);
            let mut per_bam_ranges = Vec::with_capacity(num_bams);
            let mut any_chunks = false;
            let mut est_bytes = 0u64;
            for (reader, &tid_opt) in self.readers.iter().zip(meta.per_bam_tids.iter()) {
                if let (Some(tid), Some(idx)) = (tid_opt, reader.index_arc()) {
                    let chunks = query_index_fast(
                        idx,
                        tid,
                        query_start,
                        query_end,
                        reader.excludes_unmapped(),
                    )?;
                    if let Some((min_c, eff_end)) =
                        tile_compressed_span(idx, tid, query_end, &chunks)
                    {
                        any_chunks = true;
                        let raw_sum = sum_chunk_comp_bytes(&chunks);
                        est_bytes += eff_end.saturating_sub(min_c).max(1).min(raw_sum);
                        per_bam_ranges.push(Some((min_c, eff_end)));
                    } else {
                        per_bam_ranges.push(None);
                    }
                    per_bam_chunks.push(chunks);
                } else {
                    per_bam_chunks.push(Vec::new());
                    per_bam_ranges.push(None);
                }
            }
            if !include_empty && !any_chunks {
                return Ok(());
            }
            tiles.push(RawMultiTile {
                contig_idx,
                targets,
                per_bam_chunks,
                per_bam_ranges,
                any_chunks,
                est_bytes,
            });
            Ok(())
        };

        let split_items: Vec<_> = work
            .iter()
            .map(|item| match item {
                MultiSiteWork::MultiBin {
                    contig_idx,
                    start,
                    end,
                } => Some((
                    contig_meta[*contig_idx].per_bam_tids.as_slice(),
                    *start,
                    *end,
                )),
                MultiSiteWork::SingleBinGroup { .. } => None,
            })
            .collect();
        let (target_bytes, work_events) = self.plan_split_target(&cfg, common_shift, &split_items);
        drop(split_items);
        let work: Vec<_> = work.into_iter().zip(work_events).collect();

        let build_work_item =
            |(item, events): (MultiSiteWork, Option<Events>)| -> io::Result<Vec<RawMultiTile>> {
                let mut local_tiles = Vec::new();
                match item {
                    MultiSiteWork::SingleBinGroup {
                        contig_idx,
                        min_start,
                        max_end,
                        targets,
                    } => {
                        if let Some(cap) = cfg.max_targets_per_task.filter(|&c| targets.len() > c) {
                            for slice in targets.chunks(cap) {
                                let qs = pos_or_err(slice.first().map(|t| t.start).unwrap_or(1))?;
                                let qe =
                                    pos_or_err(slice.iter().map(|t| t.end).max().unwrap_or(1))?;
                                push_raw_tile(
                                    &mut local_tiles,
                                    contig_idx,
                                    qs,
                                    qe,
                                    slice.to_vec(),
                                )?;
                            }
                        } else {
                            push_raw_tile(
                                &mut local_tiles,
                                contig_idx,
                                min_start,
                                max_end,
                                targets,
                            )?;
                        }
                    }
                    MultiSiteWork::MultiBin {
                        contig_idx,
                        start: s0,
                        end: e0,
                    } => {
                        let meta = &contig_meta[contig_idx];
                        let events = match events {
                            Some(events) => events,
                            None => self.collect_events(&meta.per_bam_tids, common_shift, s0, e0),
                        };
                        let subs = split_multi_by_joint_bytes(
                            &events,
                            num_bams,
                            s0,
                            e0,
                            common_window,
                            target_bytes,
                            None,
                            PILEUP_SPLIT_OFFSET_BP,
                        )?;
                        for (piece_idx, (ss, se)) in subs.into_iter().enumerate() {
                            // A piece after the first continues the fetch that began at `s0`.
                            let target = MultiTarget {
                                start: ss.get(),
                                end: se.get(),
                                fetch_start: (piece_idx > 0).then_some(s0.get()),
                            };
                            push_raw_tile(&mut local_tiles, contig_idx, ss, se, vec![target])?;
                        }
                    }
                }
                Ok(local_tiles)
            };

        let raw_tiles: Vec<RawMultiTile> = if work.len() >= 64 || (work.len() >= 2 && num_bams >= 2)
        {
            let run = || {
                work.into_par_iter()
                    .map(build_work_item)
                    .collect::<io::Result<Vec<_>>>()
            };
            let per_item = match self.readers.iter().find_map(ParallelReader::pool_ref) {
                Some(pool) => pool.install(run),
                None => run(),
            }?;
            per_item.into_iter().flatten().collect()
        } else {
            let mut out = Vec::with_capacity(work.len());
            for item in work {
                out.extend(build_work_item(item)?);
            }
            out
        };

        if raw_tiles.is_empty() {
            return Ok((Vec::new(), 0));
        }

        // Never merge past the target the tiles were split at (see `coalesce_raw_tiles`).
        let total_est_bytes: u64 = raw_tiles.iter().map(|t| t.est_bytes).sum();
        let eff_target = adaptive_target_bytes(
            &cfg,
            total_est_bytes,
            self.adaptive_min_tasks(),
            MIN_COALESCE_TARGET_BYTES,
        )
        .min(target_bytes);

        let mut tasks: Vec<MultiSiteTask> = Vec::new();
        let mut cur_contig: Option<usize> = None;
        let mut cur_empty = false;
        let mut cur_targets: Vec<MultiTarget> = Vec::new();
        let mut cur_chunks: Vec<Vec<Chunk>> = Vec::new();
        let mut cur_ranges: Vec<Option<(u64, u64)>> = Vec::new();
        // First start and last end of the targets of the current task, for the leaf rule below.
        let mut cur_first_start = 0usize;
        let mut cur_max_end = 0usize;
        let leaf = |p: usize| (p - 1) >> common_shift;

        let flush = |tasks: &mut Vec<MultiSiteTask>,
                     meta: &ContigMeta,
                     cur_targets: &mut Vec<MultiTarget>,
                     cur_chunks: &mut Vec<Vec<Chunk>>,
                     cur_ranges: &[Option<(u64, u64)>]| {
            if cur_targets.is_empty() {
                return;
            }
            let targets = std::mem::take(cur_targets);
            let max_target_end = targets.iter().map(|t| t.end).max().unwrap_or(1);
            let mut per_bam = Vec::with_capacity(num_bams);
            let mut total_bytes = 0u64;
            for ((&tid_opt, raw_c), &range_opt) in meta
                .per_bam_tids
                .iter()
                .zip(cur_chunks.drain(..))
                .zip(cur_ranges.iter())
            {
                let merged_c = merge_bgzf_chunks(raw_c, 0);
                if !merged_c.is_empty() {
                    let raw_sum = sum_chunk_comp_bytes(&merged_c);
                    let est_bam = match range_opt {
                        Some((min_c, eff_end_c)) => {
                            eff_end_c.saturating_sub(min_c).max(1).min(raw_sum)
                        }
                        None => raw_sum,
                    };
                    total_bytes += est_bam;
                }
                per_bam.push(PerBamWindow {
                    reference_sequence_id: tid_opt,
                    bgzf_chunks: merged_c,
                });
            }
            tasks.push(MultiSiteTask {
                task_index: tasks.len(),
                reference_name: meta.reference_name.clone(),
                targets,
                max_target_end,
                per_bam,
                estimated_comp_bytes: total_bytes.max(1),
            });
        };

        for tile in raw_tiles {
            let tile_empty = !tile.any_chunks;
            let under_cap = cfg
                .max_targets_per_task
                .is_none_or(|c| cur_targets.len().saturating_add(tile.targets.len()) <= c);
            let can_merge = match cur_contig {
                Some(c) if c == tile.contig_idx && cur_empty == tile_empty && under_cap => {
                    if tile_empty {
                        true
                    } else if leaf(
                        cur_max_end.max(tile.targets.iter().map(|t| t.end).max().unwrap_or(0)),
                    ) != leaf(cur_first_start)
                    {
                        // The index query of a site also returns the chunks of the coarser bins,
                        // which reach far ahead, so sites many leaves apart look close in bytes
                        // and the task would stream every block between them. A task only takes
                        // sites of one index leaf, like `coalesce_raw_tiles` does.
                        false
                    } else {
                        let mut all_shared_close = true;
                        let mut joint_span = 0u64;
                        let mut adds_no_bytes = true;
                        for (&cur_r, &tile_r) in cur_ranges.iter().zip(tile.per_bam_ranges.iter()) {
                            match (cur_r, tile_r) {
                                (Some((cs, ce)), Some((ts, te))) => {
                                    if ts > ce.saturating_add(cfg.merge_gap_bytes) {
                                        all_shared_close = false;
                                        break;
                                    }
                                    if ts < cs || te > ce {
                                        adds_no_bytes = false;
                                    }
                                    joint_span += ce.max(te).saturating_sub(cs.min(ts));
                                }
                                (Some((cs, ce)), None) => {
                                    joint_span += ce.saturating_sub(cs);
                                }
                                (None, Some((ts, te))) => {
                                    adds_no_bytes = false;
                                    joint_span += te.saturating_sub(ts);
                                }
                                (None, None) => {}
                            }
                        }
                        all_shared_close && (adds_no_bytes || joint_span <= eff_target)
                    }
                }
                _ => false,
            };

            if !can_merge {
                if let Some(prev_c) = cur_contig {
                    flush(
                        &mut tasks,
                        &contig_meta[prev_c],
                        &mut cur_targets,
                        &mut cur_chunks,
                        &cur_ranges,
                    );
                }
                cur_contig = Some(tile.contig_idx);
                cur_empty = tile_empty;
                cur_first_start = tile.targets.first().map_or(1, |t| t.start);
                cur_max_end = tile.targets.iter().map(|t| t.end).max().unwrap_or(1);
                cur_targets = tile.targets;
                cur_chunks = tile.per_bam_chunks;
                cur_ranges = tile.per_bam_ranges;
            } else {
                cur_max_end =
                    cur_max_end.max(tile.targets.iter().map(|t| t.end).max().unwrap_or(0));
                cur_targets.extend(tile.targets);
                for b in 0..num_bams {
                    cur_chunks[b].extend(tile.per_bam_chunks[b].iter().copied());
                    cur_ranges[b] = match (cur_ranges[b], tile.per_bam_ranges[b]) {
                        (Some((cs, ce)), Some((ts, te))) => Some((cs.min(ts), ce.max(te))),
                        (a @ Some(_), None) => a,
                        (None, b) => b,
                    };
                }
            }
        }

        if let Some(prev_c) = cur_contig {
            flush(
                &mut tasks,
                &contig_meta[prev_c],
                &mut cur_targets,
                &mut cur_chunks,
                &cur_ranges,
            );
        }

        Ok((tasks, eff_target))
    }
}

/// A target of a multi-BAM site task: a 1-based inclusive interval that is (a piece of) one fetch.
#[derive(Clone, Copy, Debug)]
pub(crate) struct MultiTarget {
    pub(crate) start: usize,
    pub(crate) end: usize,
    /// For a piece of a long site that the planner split: the start of the whole site, which lies
    /// before `start` (every piece after the first of the site).
    pub(crate) fetch_start: Option<usize>,
}

impl MultiTarget {
    fn new(start: usize, end: usize) -> Self {
        Self {
            start,
            end,
            fetch_start: None,
        }
    }
}

/// Orders site tasks for the workers of `par_pileup_sites` and returns the number of leading
/// tasks that `MultiBamReader::run_multi_workers` claims one at a time.
///
/// The order is that of the single reader's site tasks (`schedule_tasks_hybrid` with
/// `region_task_sched_weight`): with more than 256 tasks, the heavy ones (weight of at least half
/// of `target_bytes`) come first, largest first, and the light ones follow in file order, so that
/// a worker that claims several of them in a row walks neighbouring sites and finds the blocks
/// they share in its streams; up to 256 tasks are all sorted largest first.
pub(crate) fn schedule_multi_site_tasks(tasks: &mut [MultiSiteTask], target_bytes: u64) -> usize {
    crate::planner::schedule_tasks_hybrid(
        tasks,
        target_bytes,
        |t| {
            t.estimated_comp_bytes
                .saturating_add((t.targets.len() as u64).saturating_mul(4096))
        },
        |t| t.task_index,
    )
}

pub(crate) struct MultiSiteTask {
    pub(crate) task_index: usize,
    reference_name: BString,
    /// Sorted by start.
    pub(crate) targets: Vec<MultiTarget>,
    max_target_end: usize,
    per_bam: Vec<PerBamWindow>,
    pub(crate) estimated_comp_bytes: u64,
}

#[cfg(test)]
impl MultiSiteTask {
    /// Joins planned tasks of one contig into a single task: targets concatenated in order,
    /// per-BAM chunks concatenated and merged like the planner's `flush`, `max_target_end` the
    /// maximum, `estimated_comp_bytes` the sum, `task_index` 0. For tests of the site runner on a
    /// task the planner would not build (several index leaves).
    pub(crate) fn join_for_test(tasks: Vec<MultiSiteTask>) -> MultiSiteTask {
        let mut it = tasks.into_iter();
        let mut joined = it.next().expect("at least one task");
        joined.task_index = 0;
        for t in it {
            assert_eq!(t.reference_name, joined.reference_name, "same contig");
            joined.targets.extend(t.targets);
            joined.max_target_end = joined.max_target_end.max(t.max_target_end);
            joined.estimated_comp_bytes += t.estimated_comp_bytes;
            for (j, w) in joined.per_bam.iter_mut().zip(t.per_bam) {
                assert_eq!(j.reference_sequence_id, w.reference_sequence_id);
                let mut chunks = std::mem::take(&mut j.bgzf_chunks);
                chunks.extend(w.bgzf_chunks);
                j.bgzf_chunks = merge_bgzf_chunks(chunks, 0);
            }
        }
        joined
    }
}

#[cfg(test)]
impl MultiBamReader {
    /// Runs one given site task on one worker, set up like [`Self::par_pileup_sites`] does for
    /// each of its workers (streams, engines, sample state, admission contexts), and returns the
    /// accumulator. Errors with `Interrupted` when the task was cut short by cancellation.
    pub(crate) fn run_one_site_task_for_test<T, F>(
        &self,
        task: &MultiSiteTask,
        config: PileupConfig,
        init: impl Fn() -> T + Sync,
        f: F,
    ) -> io::Result<T>
    where
        T: Send,
        F: Fn(&mut T, MultiPileupColumn<'_>) -> io::Result<()> + Sync,
    {
        for r in &self.readers {
            r.source_ref().advise_random();
        }
        let ctxs = self.admit_ctxs();
        let mut per_worker = self.run_multi_workers(
            1,
            1,
            true,
            &|| None,
            |slot: &mut Option<T>, streams, engines, samples, _| {
                let mut acc = init();
                if run_multi_pileup_sites_into(
                    task, &ctxs, streams, engines, samples, config, &mut acc, &f,
                )? {
                    *slot = Some(acc);
                }
                Ok(())
            },
            std::convert::identity,
        )?;
        per_worker
            .pop()
            .flatten()
            .ok_or_else(|| io::Error::from(io::ErrorKind::Interrupted))
    }
}

struct ReturnEngines<'b> {
    engines: &'b mut Vec<PileupEngine>,
}

impl Drop for ReturnEngines<'_> {
    fn drop(&mut self) {
        for engine in self.engines.drain(..) {
            return_local_pileup_engine(engine);
        }
    }
}

/// Lazy forward reader of one sample's stream: peeks the first read that starts after `cur_pos`.
#[derive(Default)]
struct BamPeekCursor {
    chunk_idx: usize,
    chunk_hint_c: u64,
    chunk_started: bool,
    exhausted: bool,
    /// A scan ended because of cancellation: reads are missing, so no column may be emitted.
    cancelled: bool,
    /// `(1-based start, reference span)` of the peeked read (`peek_raw`); it has not been admitted
    /// yet: a read is admitted when the column position reaches its start.
    peeked: Option<(usize, u64)>,
    peek_raw: RawRecord,
}

impl BamPeekCursor {
    #[inline]
    fn reset(&mut self) {
        self.chunk_idx = 0;
        self.chunk_hint_c = 0;
        self.chunk_started = false;
        self.exhausted = false;
        self.cancelled = false;
        self.peeked = None;
    }

    #[inline(always)]
    fn needs_pump(&self, cur_pos: usize) -> bool {
        match self.peeked {
            Some((as_, _)) => as_ <= cur_pos,
            None => !self.exhausted,
        }
    }
}

/// Everything one sample (BAM) of a multi-BAM pileup carries through a task: the lazy stream
/// cursor, its own per-fetch `htslib` read admission and, after a certificate failure, its
/// restarted stream.
///
/// A sample is checked and restarted on its own: the other samples keep their streams.
struct SampleState {
    cursor: BamPeekCursor,
    fa: FetchAdmission,
    /// The sample's restarted stream, after a certificate failure.
    restart: Option<Vec<Chunk>>,
    /// 0-based start of the index leaf (of this BAM's own index) the current stream begins at.
    leaf: u64,
    /// First leaf at which the stream holds every read of the task's first fetch region.
    l1: u64,
}

impl Default for SampleState {
    fn default() -> Self {
        Self {
            cursor: BamPeekCursor::default(),
            fa: FetchAdmission::new(),
            restart: None,
            leaf: 0,
            l1: 0,
        }
    }
}

/// Per-task inputs shared by all samples of a multi-BAM pileup task.
#[derive(Clone, Copy)]
struct TaskView<'a> {
    reference_name: &'a BStr,
    per_bam: &'a [PerBamWindow],
    /// Per sample: index and stats needed to restart its stream.
    ctxs: &'a [AdmitCtx<'a>],
    /// The pieces of the task's fetch regions that are emitted.
    pieces: &'a [Piece],
    /// Last position any stream of the task is read up to.
    max_end: usize,
    /// End of the last piece of the first fetch region: a restart's look-back query reads up to
    /// there.
    first_end: usize,
}

impl SampleState {
    /// Resets the sample for a task on its contig `tid` (`None`: the BAM lacks the contig).
    ///
    /// `stream_start` is the 1-based position at which the index query behind the sample's chunks
    /// starts (the fetch start of a window, the first target of a site task). The stream holds
    /// every read that ends after the start of that position's leaf (of this BAM's own index), so
    /// it holds every read of every fetch region that starts at or after the leaf; only the first
    /// region can start before it, and then its admission is exact only for starts above the leaf
    /// ([`FetchAdmission`]).
    fn begin_task(
        &mut self,
        tid: Option<usize>,
        ctx: &AdmitCtx<'_>,
        stream_start: usize,
        segs: &[Seg],
        max_depth: usize,
    ) {
        self.cursor.reset();
        self.restart = None;
        let (Some(tid), Some(first)) = (tid, segs.first()) else {
            self.leaf = 0;
            self.l1 = 0;
            self.fa.begin(0, &[], max_depth, None);
            return;
        };
        self.leaf = leaf_floor((stream_start - 1) as u64, ctx.min_shift);
        self.l1 = leaf_floor((first.start - 1) as u64, ctx.min_shift);
        self.fa.begin(
            tid,
            segs,
            max_depth,
            (self.leaf > self.l1).then_some(self.leaf + 1),
        );
    }

    /// Admits every read of the stream whose start is `<= cur_pos` (and peeks the first one that
    /// starts later). Kept reads that reach `cur_pos` enter `engine`.
    #[allow(clippy::too_many_arguments)]
    fn pump(
        &mut self,
        stream: &mut BlockStream,
        tid: Option<usize>,
        orig_chunks: &[Chunk],
        cur_pos: usize,
        max_end: usize,
        engine: &mut PileupEngine,
    ) -> io::Result<()> {
        let Self {
            cursor,
            fa,
            restart,
            ..
        } = self;
        let chunks: &[Chunk] = restart.as_deref().unwrap_or(orig_chunks);
        if let Some((as_, span)) = cursor.peeked {
            if as_ > cur_pos {
                return Ok(());
            }
            admit_and_push(fa, engine, cursor.peek_raw.as_bytes(), as_, span, cur_pos)?;
            cursor.peeked = None;
        }
        if cursor.exhausted {
            return Ok(());
        }
        let Some(tid) = tid else {
            cursor.exhausted = true;
            return Ok(());
        };

        let reference_count = stream.reference_count();
        while cursor.chunk_idx < chunks.len() {
            let chunk = chunks[cursor.chunk_idx];
            if !cursor.chunk_started {
                cursor.chunk_hint_c = chunk_readahead_hint(chunks, cursor.chunk_idx);
            }
            let hint_c = cursor.chunk_hint_c;
            let mut found_stop = false;
            let BamPeekCursor {
                chunk_started,
                exhausted,
                peeked,
                peek_raw,
                ..
            } = cursor;
            stream.scan_raw_bytes_resumable(
                chunk.start(),
                chunk.end(),
                hint_c,
                chunk_started,
                |raw| {
                    let (rec_ref, align_start_opt) = parse_raw_ref_and_pos(raw)?;
                    let Some(rec_ref) = rec_ref else {
                        *exhausted = true;
                        found_stop = true;
                        return Ok(ControlFlow::Break(()));
                    };
                    if rec_ref < tid {
                        return Ok(ControlFlow::Continue(()));
                    }
                    if rec_ref > tid {
                        crate::reader::check_later_contig(rec_ref, reference_count)?;
                        *exhausted = true;
                        found_stop = true;
                        return Ok(ControlFlow::Break(()));
                    }
                    let Some(align_start) = align_start_opt else {
                        return Ok(ControlFlow::Continue(()));
                    };
                    if align_start > max_end {
                        *exhausted = true;
                        found_stop = true;
                        return Ok(ControlFlow::Break(()));
                    }
                    // `bam_plp_push` skips unmapped reads before admission. Checked after the
                    // contig/end stop conditions so an unmapped record past the task still ends
                    // the scan, as in the single-BAM path.
                    if raw[14] & 0x04 != 0 {
                        return Ok(ControlFlow::Continue(()));
                    }
                    let span = read_ref_span(raw)?;
                    if align_start <= cur_pos {
                        admit_and_push(fa, engine, raw, align_start, span, cur_pos)?;
                        return Ok(ControlFlow::Continue(()));
                    }
                    peek_raw.copy_from_validated_slice(raw);
                    *peeked = Some((align_start, span));
                    found_stop = true;
                    Ok(ControlFlow::Break(()))
                },
            )?;
            if found_stop {
                return Ok(());
            }
            if stream.last_scan_cancelled() {
                cursor.exhausted = true;
                cursor.cancelled = true;
                return Ok(());
            }
            cursor.chunk_idx += 1;
            cursor.chunk_started = false;
        }
        cursor.exhausted = true;
        Ok(())
    }

    /// Restarts the stream of this sample until column `cur_pos` of fetch region `seg` is certain
    /// (see [`FetchAdmission::is_certain`]); stops early if the stream is cancelled.
    ///
    /// Each restart re-reads the sample from an earlier index leaf (4x longer look-back each time,
    /// at most to the leaf of the first region's start, which is complete) and replays the
    /// admission of every read with a start `<= cur_pos`, so the engine holds exactly the kept
    /// reads that cover `cur_pos`. Nothing is emitted; only this sample is touched.
    #[cold]
    #[inline(never)]
    #[allow(clippy::too_many_arguments)]
    fn restart_until_certain(
        &mut self,
        stream: &mut BlockStream,
        tid: usize,
        ctx: &AdmitCtx<'_>,
        view: &TaskView<'_>,
        orig_chunks: &[Chunk],
        cur_pos: usize,
        seg: u32,
        engine: &mut PileupEngine,
    ) -> io::Result<()> {
        while !self.fa.is_certain(seg, cur_pos) {
            if self.cursor.cancelled {
                return Ok(());
            }
            self.restart_once(stream, tid, ctx, view, orig_chunks, cur_pos, engine)?;
        }
        Ok(())
    }

    /// Mirrors the restart of the single-BAM pileup (`PileupEngine::run_task_passes`).
    #[allow(clippy::too_many_arguments)]
    fn restart_once(
        &mut self,
        stream: &mut BlockStream,
        tid: usize,
        ctx: &AdmitCtx<'_>,
        view: &TaskView<'_>,
        orig_chunks: &[Chunk],
        cur_pos: usize,
        engine: &mut PileupEngine,
    ) -> io::Result<()> {
        let shift = ctx.min_shift;
        let c0 = (cur_pos - 1) as u64;
        debug_assert!(self.leaf > self.l1, "a complete stream is always certain");
        let back = if self.restart.is_some() {
            // Already restarted for this column: 4x longer look-back.
            c0.saturating_sub(4u64.saturating_mul(c0.saturating_sub(self.leaf)))
        } else {
            // Strictly before the query leaf and before the first undecided read, so that read
            // becomes a complete start of the new stream.
            self.fa
                .unknown_min_start0()
                .map_or(u64::MAX, |s| s.saturating_sub(1))
        };
        self.leaf = leaf_floor(back.min(self.leaf - 1), shift).max(self.l1);
        // The look-back query up to the end of the first region's pieces, plus the task's
        // original chunks (from the look-back's first record on) which cover the rest.
        let mut chunks = query_index_fast(
            ctx.index,
            tid,
            pos_or_err(self.leaf as usize + 1)?,
            pos_or_err(view.first_end)?,
            ctx.exclude_unmapped,
        )?;
        let first = chunks.iter().map(|c| c.start()).min();
        for c in orig_chunks {
            match first {
                Some(f) if c.end() <= f => {}
                Some(f) => chunks.push(Chunk::new(c.start().max(f), c.end())),
                None => chunks.push(*c),
            }
        }
        let chunks = merge_bgzf_chunks(chunks, 0);
        if let Some(stats) = ctx.stats {
            stats.add_pileup_restart(sum_chunk_comp_bytes(&chunks));
        }
        self.restart = Some(chunks);
        engine.clear_active();
        self.cursor.reset();
        self.fa
            .reset((self.leaf > self.l1).then_some(self.leaf + 1));
        self.pump(
            stream,
            Some(tid),
            orig_chunks,
            cur_pos,
            view.max_end,
            engine,
        )
    }
}

/// Admits the read (`span` = reference span of its effective CIGAR) in file order and, if it is
/// kept for at least one fetch region and reaches `cur_pos`, pushes it to `engine` with its
/// cursor initialised at `cur_pos`.
#[inline(always)]
fn admit_and_push(
    fa: &mut FetchAdmission,
    engine: &mut PileupEngine,
    raw: &[u8],
    align_start: usize,
    span: u64,
    cur_pos: usize,
) -> io::Result<()> {
    if fa.admit(align_start, span) {
        let align_end = align_start.checked_add(span as usize - 1).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "alignment end position overflow",
            )
        })?;
        if align_end >= cur_pos {
            engine.push_admitted(
                raw,
                align_start,
                align_end,
                cur_pos.max(align_start),
                &fa.not_kept,
            )?;
        }
    }
    Ok(())
}

/// Advances all samples over the columns of `piece` one by one.
///
/// Per column and sample: (1) every read that starts at or before the column is admitted (reads
/// are admitted in file order, exactly when the column reaches their start); (2) the sample's
/// `max_depth` certificate is checked for the column (`FetchAdmission::is_certain`: cheap, a few
/// compares, so it is done for every visited column rather than tracking when it can change) and,
/// if it fails, only this sample's stream is restarted from further back; (3) the sample's column
/// is stepped, leaving out the reads that were not kept for the piece's fetch region.
///
/// Returns `false` if cancellation cut a sample's stream short: the columns emitted before are
/// exact, but none is emitted from reads admitted so far only.
fn step_multi_pileup_interval<F>(
    view: &TaskView<'_>,
    streams: &mut [BlockStream],
    engines: &mut [PileupEngine],
    samples: &mut [SampleState],
    piece: Piece,
    config: PileupConfig,
    mut on_column: F,
) -> io::Result<bool>
where
    F: FnMut(MultiPileupColumn<'_>) -> io::Result<()>,
{
    let num_bams = streams.len();
    let per_bam = view.per_bam;
    let (range_end, max_end) = (piece.end, view.max_end);
    let mut cur_pos = piece.start;
    while cur_pos <= range_end {
        let mut any_active = false;
        let mut any_entries = false;
        for i in 0..num_bams {
            let engine = &mut engines[i];
            let sample = &mut samples[i];
            if sample.cursor.needs_pump(cur_pos) {
                sample.pump(
                    &mut streams[i],
                    per_bam[i].reference_sequence_id,
                    &per_bam[i].bgzf_chunks,
                    cur_pos,
                    max_end,
                    engine,
                )?;
                if sample.cursor.cancelled {
                    return Ok(false);
                }
            }
            if !sample.fa.is_certain(piece.seg, cur_pos)
                && let Some(tid) = per_bam[i].reference_sequence_id
            {
                sample.restart_until_certain(
                    &mut streams[i],
                    tid,
                    &view.ctxs[i],
                    view,
                    &per_bam[i].bgzf_chunks,
                    cur_pos,
                    piece.seg,
                    engine,
                )?;
                if sample.cursor.cancelled {
                    return Ok(false);
                }
            }
            if engine.step_pos(cur_pos, config.min_base_quality, piece.seg)? {
                any_entries = true;
            }
            if engine.has_active() {
                any_active = true;
            }
        }

        if !any_active && !any_entries && config.skip_empty {
            let next_pos = samples
                .iter()
                .filter_map(|s| s.cursor.peeked.map(|(start, _)| start))
                .min()
                .unwrap_or(range_end.saturating_add(1));
            cur_pos = next_pos.min(range_end.saturating_add(1)).max(cur_pos + 1);
            continue;
        }

        if any_entries || !config.skip_empty {
            let position = pos_or_err(cur_pos)?;
            let col = MultiPileupColumn {
                reference_name: view.reference_name,
                position,
                per_bam,
                engines,
            };
            on_column(col)?;
        }

        cur_pos += 1;
    }
    Ok(true)
}

/// Runs the pieces of one task (see [`step_multi_pileup_interval`]); the engines keep the reads
/// that are active between pieces.
#[allow(clippy::too_many_arguments)]
fn run_multi_pieces<F>(
    view: &TaskView<'_>,
    streams: &mut [BlockStream],
    engines: &mut [PileupEngine],
    samples: &mut [SampleState],
    config: PileupConfig,
    mut on_column: F,
) -> io::Result<bool>
where
    F: FnMut(MultiPileupColumn<'_>) -> io::Result<()>,
{
    let mut complete = true;
    for &piece in view.pieces {
        for engine in engines.iter_mut() {
            if engine.has_active() {
                engine.prune_expired(piece.start);
            }
        }
        complete = step_multi_pileup_interval(
            view,
            streams,
            engines,
            samples,
            piece,
            config,
            &mut on_column,
        )?;
        if !complete {
            break;
        }
    }
    for engine in engines.iter_mut() {
        engine.clear_active();
    }
    Ok(complete)
}

/// The fetch regions of a window and the pieces of them it emits (see
/// `PileupEngine::run_window`).
fn window_pieces(
    segs: &[Seg],
    emit_start: usize,
    emit_end: usize,
    out_segs: &mut Vec<Seg>,
    pieces: &mut Vec<Piece>,
) {
    for s in segs {
        let (start, end) = (s.start.max(emit_start), s.end.min(emit_end));
        if start <= end {
            pieces.push(Piece {
                start,
                end,
                seg: out_segs.len() as u32,
            });
            out_segs.push(*s);
        }
    }
    if out_segs.is_empty() {
        // Not planned by the pileup planner: the emit interval is one fetch.
        out_segs.push(Seg {
            start: emit_start,
            end: emit_end,
        });
        pieces.push(Piece {
            start: emit_start,
            end: emit_end,
            seg: 0,
        });
    }
}

#[allow(clippy::too_many_arguments)]
fn run_multi_pileup_window_into<T, F>(
    task: &MultiWindowTask,
    window_segs: &[Seg],
    ctxs: &[AdmitCtx<'_>],
    streams: &mut [BlockStream],
    engines: &mut [PileupEngine],
    samples: &mut [SampleState],
    config: PileupConfig,
    acc: &mut T,
    f: &F,
) -> io::Result<bool>
where
    F: Fn(&mut T, &MultiWindowTask, MultiPileupColumn<'_>) -> io::Result<()>,
{
    let num_bams = streams.len();
    let (start, end) = task.emit_range();
    let fetch_start = task.fetch_interval.start().unwrap_or(Position::MIN);
    let mut segs = Vec::new();
    let mut pieces = Vec::new();
    window_pieces(window_segs, start, end, &mut segs, &mut pieces);
    for i in 0..num_bams {
        engines[i].clear_active();
        // The chunks of every BAM are the index query of the fetch interval.
        samples[i].begin_task(
            task.per_bam[i].reference_sequence_id,
            &ctxs[i],
            fetch_start.get(),
            &segs,
            config.max_depth,
        );
    }
    let first_end = pieces
        .iter()
        .take_while(|p| p.seg == 0)
        .map(|p| p.end)
        .max()
        .unwrap_or(end);
    let view = TaskView {
        reference_name: task.reference_name.as_ref(),
        per_bam: &task.per_bam,
        ctxs,
        pieces: &pieces,
        max_end: end,
        first_end,
    };
    run_multi_pieces(&view, streams, engines, samples, config, |col| {
        f(acc, task, col)
    })
}

#[allow(clippy::too_many_arguments)]
fn run_multi_pileup_sites_into<T, F>(
    task: &MultiSiteTask,
    ctxs: &[AdmitCtx<'_>],
    streams: &mut [BlockStream],
    engines: &mut [PileupEngine],
    samples: &mut [SampleState],
    config: PileupConfig,
    acc: &mut T,
    f: &F,
) -> io::Result<bool>
where
    F: Fn(&mut T, MultiPileupColumn<'_>) -> io::Result<()>,
{
    let num_bams = streams.len();
    let Some(first) = task.targets.first() else {
        return Ok(true);
    };
    // Every target is a fetch of its own; a piece after the first of a split site continues the
    // fetch of the previous piece (see `PileupEngine::run_region_task_sites`).
    let mut segs: Vec<Seg> = Vec::with_capacity(task.targets.len());
    let mut pieces: Vec<Piece> = Vec::with_capacity(task.targets.len());
    for (i, t) in task.targets.iter().enumerate() {
        match t.fetch_start {
            Some(_) if i > 0 => {
                debug_assert_eq!(pieces[i - 1].end + 1, t.start);
                if let Some(seg) = segs.last_mut() {
                    seg.end = t.end;
                }
            }
            fetch_start => segs.push(Seg {
                start: fetch_start.unwrap_or(t.start),
                end: t.end,
            }),
        }
        pieces.push(Piece {
            start: t.start,
            end: t.end,
            seg: (segs.len() - 1) as u32,
        });
    }
    for i in 0..num_bams {
        engines[i].clear_active();
        samples[i].begin_task(
            task.per_bam[i].reference_sequence_id,
            &ctxs[i],
            first.start,
            &segs,
            config.max_depth,
        );
    }
    let first_end = pieces
        .iter()
        .take_while(|p| p.seg == 0)
        .map(|p| p.end)
        .max()
        .unwrap_or(first.end);
    let view = TaskView {
        reference_name: task.reference_name.as_ref(),
        per_bam: &task.per_bam,
        ctxs,
        pieces: &pieces,
        max_end: task.max_target_end,
        first_end,
    };
    run_multi_pieces(&view, streams, engines, samples, config, |col| f(acc, col))
}

/// Synchronized per-base pileup column across all BAM samples in a [`MultiBamReader`] (`mpileup`).
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig};
///
/// let multi = MultiBamReader::new(vec![
///     ParallelReader::open("tumor.bam")?,
///     ParallelReader::open("normal.bam")?,
/// ])?;
/// let region = "chr20:1-1000000".parse()?;
///
/// let rows = multi.par_pileup_windows(Some(&[region][..]), PileupConfig::default(), Vec::new, |acc, _task, col| {
///     assert_eq!(col.len(), 2); // samples
///     let tumor = col.sample(0); // panics if out of range; `col.get(i)` returns an `Option`
///     let normal = col.get(1).map(|c| c.depth());
///     acc.push((col.reference_name().to_string(), col.pos(), tumor.depth(), normal, col.total_depth()));
///     Ok(())
/// })?;
/// # let _ = rows;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
pub struct MultiPileupColumn<'a> {
    reference_name: &'a BStr,
    position: Position,
    per_bam: &'a [PerBamWindow],
    engines: &'a [PileupEngine],
}

impl fmt::Debug for MultiPileupColumn<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("MultiPileupColumn")
            .field("reference_name", &self.reference_name)
            .field("position", &self.position)
            .field("samples", &self.per_bam.len())
            .finish_non_exhaustive()
    }
}

impl<'a> MultiPileupColumn<'a> {
    /// Returns the reference sequence name (e.g. `"chr20"`).
    ///
    /// See the example on [`MultiPileupColumn`].
    #[inline]
    pub fn reference_name(&self) -> &'a BStr {
        self.reference_name
    }

    /// Returns the 1-based genomic [`Position`] of this column.
    ///
    /// See the example on [`MultiPileupColumn`].
    #[inline]
    pub fn position(&self) -> Position {
        self.position
    }

    /// Returns the 1-based genomic coordinate of this column (`position().get()`).
    ///
    /// See the example on [`MultiPileupColumn`].
    #[inline]
    pub fn pos(&self) -> usize {
        self.position.get()
    }

    /// Returns the number of BAM samples (`readers.len()`).
    ///
    /// See the example on [`MultiPileupColumn`].
    #[inline]
    pub fn len(&self) -> usize {
        self.engines.len()
    }

    /// Returns `true` if there are no BAM samples.
    ///
    /// See the example on [`MultiPileupColumn`].
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.engines.is_empty()
    }

    /// Returns the [`PileupColumn`] for sample `bam_idx` (empty if that sample lacks this contig).
    ///
    /// See the example on [`MultiPileupColumn`]. It panics if `bam_idx` is not the index of a reader;
    /// [`Self::get`] returns `None` instead.
    #[inline]
    pub fn sample(&self, bam_idx: usize) -> PileupColumn<'a> {
        self.get(bam_idx)
            .unwrap_or_else(|| panic!("BAM index {bam_idx} out of range"))
    }

    /// Checked version of [`Self::sample`].
    ///
    /// See the example on [`MultiPileupColumn`].
    #[inline]
    pub fn get(&self, bam_idx: usize) -> Option<PileupColumn<'a>> {
        let engine = self.engines.get(bam_idx)?;
        let per = self.per_bam.get(bam_idx)?;
        match per.reference_sequence_id {
            Some(tid) => Some(engine.column_view(tid, self.position)),
            None => Some(PileupColumn::empty(0, self.position)),
        }
    }

    /// Returns the summed total segment depth across all BAM samples at this position.
    ///
    /// See the example on [`MultiPileupColumn`].
    #[inline]
    pub fn total_depth(&self) -> usize {
        (0..self.engines.len())
            .map(|i| self.sample(i).depth())
            .sum()
    }

    /// Returns the summed aligned-base depth (`!is_del && !is_refskip`) across all BAM samples.
    ///
    /// See the example on [`MultiPileupColumn`].
    #[inline]
    pub fn total_aligned_depth(&self) -> usize {
        (0..self.engines.len())
            .map(|i| self.sample(i).aligned_depth())
            .sum()
    }
}

#[allow(clippy::too_many_arguments)]
fn split_multi_by_joint_bytes(
    events: &[(usize, usize, u64)],
    num_bams: usize,
    start: Position,
    end: Position,
    window_size: usize,
    target_bytes: u64,
    max_window_bp: Option<usize>,
    split_offset_bp: usize,
) -> io::Result<Vec<(Position, Position)>> {
    let start_bp = start.get();
    let end_bp = end.get();
    if events.is_empty() {
        let mut out = Vec::new();
        push_capped_range(&mut out, start_bp, end_bp, max_window_bp)?;
        return Ok(out);
    }

    // Splits land `offset` bp inside the leaf (`offset < window_size`; 0 = on the leaf boundary).
    let offset = split_offset_bp.min(window_size / 2);
    let mut anchors: Vec<Option<u64>> = vec![None; num_bams];
    let mut current: Vec<u64> = vec![0; num_bams];
    let mut has_seen = vec![false; num_bams];
    let mut out = Vec::new();
    let mut cur_start = start_bp;

    let mut i = 0usize;
    while i < events.len() {
        let bin_idx = events[i].0;
        while i < events.len() && events[i].0 == bin_idx {
            let bam_i = events[i].1;
            let coff = events[i].2;
            if anchors[bam_i].is_none() {
                anchors[bam_i] = Some(coff);
            }
            current[bam_i] = coff;
            has_seen[bam_i] = true;
            i += 1;
        }

        let joint_delta: u64 = (0..num_bams)
            .map(|b| match (anchors[b], has_seen[b]) {
                (Some(anc), true) => current[b].saturating_sub(anc),
                _ => 0,
            })
            .sum();

        if joint_delta >= target_bytes {
            let split_end = bin_idx.saturating_mul(window_size).saturating_add(offset);
            if split_end >= cur_start && split_end < end_bp {
                push_capped_range(&mut out, cur_start, split_end, max_window_bp)?;
                cur_start = split_end + 1;
                for b in 0..num_bams {
                    if has_seen[b] {
                        anchors[b] = Some(current[b]);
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
