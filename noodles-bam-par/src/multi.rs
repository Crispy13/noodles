//! Synchronized multi-BAM parallel window streaming (Tumor/Normal & cohort `mpileup`).

use std::{
    collections::HashMap,
    fmt, io,
    ops::ControlFlow,
    sync::atomic::{AtomicU64, AtomicUsize, Ordering},
};

use bstr::{BStr, BString};
use noodles_bam::RecordRef;
use noodles_core::{Position, Region, region::Interval};
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use rayon::prelude::*;

use crate::{
    PlanConfig, RawRecord,
    admission::{Admission, Complete, Verdict},
    block_stream::BlockStream,
    ordered::run_ordered_bounded,
    pileup::{
        AdmitCtx, PileupColumn, PileupConfig, PileupEngine, checkout_local_pileup_engine_raw,
        normalize_intervals, read_ref_span, return_local_pileup_engine,
    },
    planner::{
        MIN_ADAPTIVE_TARGET_BYTES, MIN_COALESCE_TARGET_BYTES, PILEUP_SPLIT_OFFSET_BP,
        adaptive_target_allowed, adaptive_target_bytes, collect_bin_compressed_points,
        effective_compressed_end, index_shift, leaf_end, leaf_floor, merge_bgzf_chunks, pos_or_err,
        push_capped_range, query_index_fast, resolve_regions_parallel, sum_chunk_comp_bytes,
        tile_compressed_span,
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
        self.plan_windows_in_order_impl(regions, false, 0)
    }

    /// [`Self::plan_windows_in_order`] for the pileup engines: internal byte-balanced split points
    /// are placed at `leaf start + PILEUP_SPLIT_OFFSET_BP` of the coarsest index leaf of all
    /// readers (leaves nest, so the finer leaves of the other readers start at or before it), so
    /// short reads never need a `max_depth` certificate restart at an internal boundary.
    pub(crate) fn plan_windows_for_pileup(
        &self,
        regions: Option<&[Region]>,
        include_empty: bool,
    ) -> io::Result<Vec<MultiWindowTask>> {
        self.plan_windows_in_order_impl(regions, include_empty, PILEUP_SPLIT_OFFSET_BP)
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
    ) -> io::Result<Vec<MultiWindowTask>> {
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
            return Ok(Vec::new());
        }

        resolved.sort_by(|a, b| {
            a.0.cmp(&b.0)
                .then_with(|| a.1.cmp(&b.1))
                .then_with(|| a.2.cmp(&b.2))
        });
        let ref_seqs = primary.header().reference_sequences();
        let mut merged_spans: Vec<MergedSpan> = Vec::with_capacity(resolved.len());
        for (ref_id, start, end, contig_len) in resolved {
            if let Some(last) = merged_spans.last_mut()
                && last.0 == ref_id
                && start.get() <= last.3.get().saturating_add(1)
            {
                if end > last.3 {
                    last.3 = end;
                }
                continue;
            }
            let name = ref_seqs
                .get_index(ref_id)
                .map(|(n, _)| n.clone())
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing contig"))?;
            merged_spans.push((ref_id, name, start, end, contig_len));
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
            .collect();

        let build_span_windows = |((span, per_bam_tids), events): (
            (&MergedSpan, &Vec<Option<usize>>),
            Option<Events>,
        )|
         -> io::Result<Vec<MultiWindowTask>> {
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

                local.push(MultiWindowTask {
                    window_index: 0,
                    reference_name: contig_name.clone(),
                    emit_interval,
                    fetch_interval,
                    per_bam,
                    estimated_comp_bytes: total_bytes.max(1),
                });
            }
            Ok(local)
        };

        let mut windows: Vec<MultiWindowTask> =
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

        for (idx, w) in windows.iter_mut().enumerate() {
            w.window_index = idx;
        }

        Ok(windows)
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
        let next_idx = AtomicUsize::new(0);

        let run = || {
            (0..n_workers)
                .into_par_iter()
                .map(|_| -> io::Result<Option<R>> {
                    if batch_cancel.is_cancelled()
                        || self.readers.iter().any(|r| r.cancel_token().is_cancelled())
                    {
                        return Ok(None);
                    }
                    let mut idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= len {
                        return Ok(None);
                    }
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
                        if batch_cancel.is_cancelled()
                            || self.readers.iter().any(|r| r.cancel_token().is_cancelled())
                        {
                            break;
                        }
                        idx = next_idx.fetch_add(1, Ordering::Relaxed);
                        if idx >= len {
                            break;
                        }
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
    /// ([`PileupConfig::max_depth`]), over the reads its reader's
    /// [`RecordFilter`](crate::RecordFilter) accepts, whatever the other BAMs contain and however
    /// the windows are cut. A sample whose index stream cannot decide a read's admission is
    /// re-read from further back on its own ([`Progress::pileup_restarts`](crate::Progress::pileup_restarts)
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
        let mut windows = self.plan_windows_for_pileup(regions, !config.skip_empty)?;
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
            true,
            &Vec::new,
            |local, streams, engines, samples, w_idx| {
                let task = &windows[w_idx];
                let mut acc = init();
                // A window cut short by cancellation is dropped, not returned partly filled.
                if run_multi_pileup_window_into(
                    task, &ctxs, streams, engines, samples, config, &mut acc, &f,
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
        let mut windows = self.plan_windows_for_pileup(regions, !config.skip_empty)?;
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
            true,
            &init,
            |acc, streams, engines, samples, w_idx| {
                let task = &windows[w_idx];
                run_multi_pileup_window_into(
                    task, &ctxs, streams, engines, samples, config, acc, &f,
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
    /// [`Self::par_pileup_windows`]), however the sites are batched into tasks. Internal splits of
    /// sites spanning several index leaves are placed `1024` bp inside a leaf.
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
        let mut tasks = self.plan_sites_in_order(sites, !config.skip_empty)?;
        if tasks.is_empty() {
            return Ok(Vec::new());
        }
        tasks.sort_by(|a, b| {
            b.estimated_comp_bytes
                .cmp(&a.estimated_comp_bytes)
                .then_with(|| a.task_index.cmp(&b.task_index))
        });

        let ctxs = self.admit_ctxs();
        let per_worker = self.run_multi_workers(
            tasks.len(),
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
        let mut tasks = self.plan_sites_in_order(sites, !config.skip_empty)?;
        if tasks.is_empty() {
            return Ok(Vec::new());
        }
        tasks.sort_by(|a, b| {
            b.estimated_comp_bytes
                .cmp(&a.estimated_comp_bytes)
                .then_with(|| a.task_index.cmp(&b.task_index))
        });

        let ctxs = self.admit_ctxs();
        self.run_multi_workers(
            tasks.len(),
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

    fn plan_sites_in_order(
        &self,
        sites: &[Region],
        include_empty: bool,
    ) -> io::Result<Vec<MultiSiteTask>> {
        let primary = &self.readers[0];
        let cfg = primary.plan_config();

        let mut resolved: Vec<(usize, Position, Position)> =
            resolve_regions_parallel(primary.header(), sites, |ref_id, s, e, _, _| (ref_id, s, e))?;
        if resolved.is_empty() {
            return Ok(Vec::new());
        }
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
                targets: Vec<(usize, usize)>,
            },
            MultiBin {
                contig_idx: usize,
                start: Position,
                end: Position,
            },
        }
        struct RawMultiTile {
            contig_idx: usize,
            targets: Vec<(usize, usize)>,
            /// The 1-based inclusive interval whose index query produced the chunks (all BAMs).
            query: (Position, Position),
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
                let mut group_targets = vec![(s0.get(), e0.get())];
                let mut max_end = e0;
                i += 1;
                while i < merged.len() {
                    let (ri, si, ei) = merged[i];
                    if ri == ref_id
                        && ((si.get() - 1) >> common_shift) == bin0
                        && ((ei.get() - 1) >> common_shift) == bin0
                    {
                        group_targets.push((si.get(), ei.get()));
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
                             targets: Vec<(usize, usize)>|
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
                query: (query_start, query_end),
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
                                let qs = pos_or_err(slice.first().map(|t| t.0).unwrap_or(1))?;
                                let qe = pos_or_err(slice.iter().map(|t| t.1).max().unwrap_or(1))?;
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
                        for (ss, se) in subs {
                            push_raw_tile(
                                &mut local_tiles,
                                contig_idx,
                                ss,
                                se,
                                vec![(ss.get(), se.get())],
                            )?;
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
            return Ok(Vec::new());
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
        let mut cur_targets: Vec<(usize, usize)> = Vec::new();
        let mut cur_queries: Vec<(Position, Position)> = Vec::new();
        let mut cur_chunks: Vec<Vec<Chunk>> = Vec::new();
        let mut cur_ranges: Vec<Option<(u64, u64)>> = Vec::new();

        let flush = |tasks: &mut Vec<MultiSiteTask>,
                     meta: &ContigMeta,
                     cur_targets: &mut Vec<(usize, usize)>,
                     cur_queries: &mut Vec<(Position, Position)>,
                     cur_chunks: &mut Vec<Vec<Chunk>>,
                     cur_ranges: &[Option<(u64, u64)>]| {
            if cur_targets.is_empty() {
                return;
            }
            let targets = std::mem::take(cur_targets);
            let mut queries = std::mem::take(cur_queries);
            queries.sort_unstable();
            queries.dedup();
            let max_target_end = targets.iter().map(|&(_, e)| e).max().unwrap_or(1);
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
                queries,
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
                        &mut cur_queries,
                        &mut cur_chunks,
                        &cur_ranges,
                    );
                }
                cur_contig = Some(tile.contig_idx);
                cur_empty = tile_empty;
                cur_targets = tile.targets;
                cur_queries = vec![tile.query];
                cur_chunks = tile.per_bam_chunks;
                cur_ranges = tile.per_bam_ranges;
            } else {
                cur_targets.extend(tile.targets);
                cur_queries.push(tile.query);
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
                &mut cur_queries,
                &mut cur_chunks,
                &cur_ranges,
            );
        }

        Ok(tasks)
    }
}

struct MultiSiteTask {
    task_index: usize,
    reference_name: BString,
    targets: Vec<(usize, usize)>,
    /// Sorted, deduplicated 1-based inclusive intervals whose index queries make up every BAM's
    /// `per_bam[..].bgzf_chunks` (see `SampleState::begin_task`).
    queries: Vec<(Position, Position)>,
    max_target_end: usize,
    per_bam: Vec<PerBamWindow>,
    estimated_comp_bytes: u64,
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

/// Stream of a restarted sample (see [`SampleState::restart_once`]).
struct SampleRestart {
    /// 0-based start of the look-back leaf; `0` means an exact stream from the contig's start.
    l: u64,
    /// End (exclusive, 0-based) of the look-back's complete range `[l + 1, e)`.
    e: u64,
    chunks: Vec<Chunk>,
}

/// Everything one sample (BAM) of a multi-BAM pileup carries through a task: the lazy stream
/// cursor, its own `htslib` read admission and, after a certificate failure, its restarted stream.
///
/// A sample is checked and restarted on its own: the other samples keep their streams.
struct SampleState {
    cursor: BamPeekCursor,
    admission: Admission,
    restart: Option<SampleRestart>,
    /// Complete-start intervals of the task's own chunks (see [`Self::begin_task`]).
    ivs: Vec<(u64, u64)>,
    scratch: Vec<(u64, u64)>,
}

impl Default for SampleState {
    fn default() -> Self {
        Self {
            cursor: BamPeekCursor::default(),
            admission: Admission::new(PileupConfig::default().max_depth),
            restart: None,
            ivs: Vec::new(),
            scratch: Vec::new(),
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
    /// 1-based inclusive intervals whose index queries make up every sample's chunks.
    queries: &'a [(Position, Position)],
    /// Last position any stream of the task is read up to (end of a restart's contig-start query).
    task_end: Position,
}

impl SampleState {
    /// Resets the sample for a task on its contig `tid` (`None`: the BAM lacks the contig).
    ///
    /// `queries` are the 1-based inclusive intervals whose index queries produced the sample's
    /// chunks. For each, the stream holds every read that overlaps the leaf-widened interval, so
    /// the read starts in `[leaf_floor(a - 1) + 1, leaf_end(b - 1))` (of this BAM's own index) are
    /// complete: [`Admission`] decides them exactly and reports the others as unknown.
    fn begin_task(
        &mut self,
        tid: Option<usize>,
        ctx: &AdmitCtx<'_>,
        queries: &[(Position, Position)],
        max_depth: usize,
    ) {
        self.cursor.reset();
        self.restart = None;
        self.admission.set_maxcnt(max_depth);
        let Some(tid) = tid else {
            self.ivs.clear();
            self.admission.begin_contig(0, Complete::All);
            return;
        };
        self.ivs.clear();
        for &(a, b) in queries {
            let y = leaf_floor((a.get() - 1) as u64, ctx.min_shift);
            let lo = if y == 0 { 0 } else { y + 1 };
            self.ivs
                .push((lo, leaf_end((b.get() - 1) as u64, ctx.min_shift)));
        }
        normalize_intervals(&mut self.ivs);
        let complete = match (queries.len(), self.ivs.first()) {
            // One query from the contig's first leaf: the stream starts at its first record.
            (1, Some(&(0, _))) => Complete::All,
            _ => Complete::Intervals(&self.ivs),
        };
        self.admission.begin_contig(tid, complete);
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
            admission,
            restart,
            ..
        } = self;
        let chunks: &[Chunk] = restart.as_ref().map_or(orig_chunks, |r| &r.chunks);
        if let Some((as_, span)) = cursor.peeked {
            if as_ > cur_pos {
                return Ok(());
            }
            admit_and_push(
                admission,
                engine,
                cursor.peek_raw.as_bytes(),
                as_,
                span,
                cur_pos,
            )?;
            cursor.peeked = None;
        }
        if cursor.exhausted {
            return Ok(());
        }
        let Some(tid) = tid else {
            cursor.exhausted = true;
            return Ok(());
        };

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
                        admit_and_push(admission, engine, raw, align_start, span, cur_pos)?;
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

    /// Restarts the stream of this sample until column `cur_pos` is certain (see
    /// [`Admission::is_certain`]); stops early if the stream is cancelled.
    ///
    /// Each restart re-reads the sample from an earlier index leaf (4x longer look-back each time,
    /// ending at the contig's first record, which is always exact) and replays the admission of
    /// every read with a start `<= cur_pos`, so the engine holds exactly the kept reads that cover
    /// `cur_pos`. Nothing is emitted; only this sample is touched.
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
        max_end: usize,
        seg_end: Position,
        engine: &mut PileupEngine,
    ) -> io::Result<()> {
        let c0 = (cur_pos - 1) as u64;
        while !self.admission.is_certain(c0) {
            if self.cursor.cancelled {
                return Ok(());
            }
            self.restart_once(
                stream,
                tid,
                ctx,
                view,
                orig_chunks,
                cur_pos,
                max_end,
                seg_end,
                engine,
            )?;
        }
        Ok(())
    }

    /// Mirrors the site-mode restart of the single-BAM pileup (`run_sites_with_restarts`); the
    /// window mode is the case of a single query.
    #[allow(clippy::too_many_arguments)]
    fn restart_once(
        &mut self,
        stream: &mut BlockStream,
        tid: usize,
        ctx: &AdmitCtx<'_>,
        view: &TaskView<'_>,
        orig_chunks: &[Chunk],
        cur_pos: usize,
        max_end: usize,
        seg_end: Position,
        engine: &mut PileupEngine,
    ) -> io::Result<()> {
        let shift = ctx.min_shift;
        let c0 = (cur_pos - 1) as u64;
        // New stream start `l` (an index leaf start, 0-based).
        let in_restart = self.restart.as_ref().filter(|r| r.l <= c0 && c0 < r.e);
        let l = if let Some(r) = in_restart {
            // Already restarted for this column: 4x longer look-back.
            debug_assert!(r.l > 0, "an exact stream is always certain");
            let dist = c0 - r.l;
            leaf_floor(
                c0.saturating_sub(dist.saturating_mul(4)).min(r.l - 1),
                shift,
            )
        } else {
            // Leaf start `y` of the query interval containing the column.
            let y = view
                .queries
                .iter()
                .filter_map(|&(a, b)| {
                    let y = leaf_floor((a.get() - 1) as u64, shift);
                    (y <= c0 && c0 < leaf_end((b.get() - 1) as u64, shift)).then_some(y)
                })
                .max()
                .unwrap_or_else(|| leaf_floor(c0, shift));
            if y == 0 {
                0
            } else {
                // Strictly before the query leaf and before the first undecided read that covers
                // the column, so that read becomes a complete start of the new stream.
                let first_unknown = self.admission.first_unknown_start_covering(c0).unwrap_or(y);
                leaf_floor(first_unknown.saturating_sub(1).min(y - 1), shift)
            }
        };
        let chunks = if l == 0 {
            // Exact fallback: a contiguous stream from the contig's first record.
            query_index_fast(
                ctx.index,
                tid,
                Position::MIN,
                view.task_end,
                ctx.exclude_unmapped,
            )?
        } else {
            // The look-back query up to the end of the current segment (target / window), plus the
            // task's original chunks (from the look-back's first record on) which cover the rest.
            let mut chunks = query_index_fast(
                ctx.index,
                tid,
                pos_or_err(l as usize + 1)?,
                seg_end,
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
            merge_bgzf_chunks(chunks, 0)
        };
        let e = leaf_end((seg_end.get() - 1) as u64, shift);
        self.scratch.clear();
        if l > 0 {
            self.scratch.push((l + 1, e));
            for &(lo, hi) in &self.ivs {
                if hi > l + 1 {
                    self.scratch.push((lo.max(l + 1), hi));
                }
            }
            normalize_intervals(&mut self.scratch);
        }
        if let Some(stats) = ctx.stats {
            stats.add_pileup_restart(sum_chunk_comp_bytes(&chunks));
        }
        self.restart = Some(SampleRestart { l, e, chunks });
        engine.clear_active();
        self.cursor.reset();
        self.admission.begin_contig(
            tid,
            if l == 0 {
                Complete::All
            } else {
                Complete::Intervals(&self.scratch)
            },
        );
        self.pump(stream, Some(tid), orig_chunks, cur_pos, max_end, engine)
    }
}

/// Admits the read (`span` = reference span of its effective CIGAR) in file order and, if it is
/// kept and reaches `cur_pos`, pushes it to `engine` with its cursor initialised at `cur_pos`.
#[inline(always)]
fn admit_and_push(
    admission: &mut Admission,
    engine: &mut PileupEngine,
    raw: &[u8],
    align_start: usize,
    span: u64,
    cur_pos: usize,
) -> io::Result<()> {
    let start0 = (align_start - 1) as u64;
    if admission.admit(start0, start0 + span) == Verdict::Keep && span > 0 {
        let align_end = align_start.checked_add(span as usize - 1).ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                "alignment end position overflow",
            )
        })?;
        if align_end >= cur_pos {
            engine.push_admitted(raw, align_start, align_end, cur_pos.max(align_start))?;
        }
    }
    Ok(())
}

/// Advances all samples over `[range_start, range_end]` column by column.
///
/// Per column and sample: (1) every read that starts at or before the column is admitted (reads
/// are admitted in file order, exactly when the column reaches their start); (2) the sample's
/// `max_depth` certificate is checked for the column (`Admission::is_certain`: cheap, a few
/// compares, so it is done for every visited column rather than tracking when it can change) and,
/// if it fails, only this sample's stream is restarted from further back; (3) the sample's column
/// is stepped. `seg_end` is the end of the current segment (window fetch end / target end): the
/// look-back query of a restart reads up to there.
///
/// Returns `false` if cancellation cut a sample's stream short: the columns emitted before are
/// exact, but none is emitted from reads admitted so far only.
#[allow(clippy::too_many_arguments)]
fn step_multi_pileup_interval<F>(
    view: &TaskView<'_>,
    streams: &mut [BlockStream],
    engines: &mut [PileupEngine],
    samples: &mut [SampleState],
    range_start: usize,
    range_end: usize,
    max_end: usize,
    seg_end: Position,
    config: PileupConfig,
    mut on_column: F,
) -> io::Result<bool>
where
    F: FnMut(MultiPileupColumn<'_>) -> io::Result<()>,
{
    let num_bams = streams.len();
    let per_bam = view.per_bam;
    let mut cur_pos = range_start;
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
            if !sample.admission.is_certain((cur_pos - 1) as u64)
                && let Some(tid) = per_bam[i].reference_sequence_id
            {
                sample.restart_until_certain(
                    &mut streams[i],
                    tid,
                    &view.ctxs[i],
                    view,
                    &per_bam[i].bgzf_chunks,
                    cur_pos,
                    max_end,
                    seg_end,
                    engine,
                )?;
                if sample.cursor.cancelled {
                    return Ok(false);
                }
            }
            if engine.step_pos(cur_pos, config.min_base_quality)? {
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

#[allow(clippy::too_many_arguments)]
fn run_multi_pileup_window_into<T, F>(
    task: &MultiWindowTask,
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
    let fetch_end = task.fetch_interval.end().unwrap_or(Position::MAX);
    // The chunks of every BAM are the index query of the fetch interval.
    let queries = [(fetch_start, fetch_end)];
    for i in 0..num_bams {
        engines[i].clear_active();
        samples[i].begin_task(
            task.per_bam[i].reference_sequence_id,
            &ctxs[i],
            &queries,
            config.max_depth,
        );
    }
    let view = TaskView {
        reference_name: task.reference_name.as_ref(),
        per_bam: &task.per_bam,
        ctxs,
        queries: &queries,
        task_end: fetch_end,
    };

    let complete = step_multi_pileup_interval(
        &view,
        streams,
        engines,
        samples,
        start,
        end,
        end,
        fetch_end,
        config,
        |col| f(acc, task, col),
    )?;

    for engine in engines.iter_mut() {
        engine.clear_active();
    }

    Ok(complete)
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
    if task.targets.is_empty() {
        return Ok(true);
    }
    let max_end = task.max_target_end;
    let task_end = pos_or_err(max_end)?;

    for i in 0..num_bams {
        engines[i].clear_active();
        samples[i].begin_task(
            task.per_bam[i].reference_sequence_id,
            &ctxs[i],
            &task.queries,
            config.max_depth,
        );
    }
    let view = TaskView {
        reference_name: task.reference_name.as_ref(),
        per_bam: &task.per_bam,
        ctxs,
        queries: &task.queries,
        task_end,
    };

    let mut complete = true;
    for &(t_start, t_end) in &task.targets {
        for engine in engines.iter_mut() {
            if engine.has_active() {
                engine.prune_expired(t_start);
            }
        }
        complete = step_multi_pileup_interval(
            &view,
            streams,
            engines,
            samples,
            t_start,
            t_end,
            max_end,
            pos_or_err(t_end)?,
            config,
            |col| f(acc, col),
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
