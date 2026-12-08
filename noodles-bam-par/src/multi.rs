//! Synchronized multi-BAM parallel window streaming (Tumor/Normal & cohort `mpileup`).

use std::{
    io,
    sync::atomic::{AtomicUsize, Ordering},
};

use bstr::{BStr, BString};
use noodles_bam::RecordRef;
use noodles_core::{Position, Region, region::Interval};
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use rayon::prelude::*;

use crate::{
    RawRecord,
    block_stream::BlockStream,
    ext::alignment_span_fast_raw,
    ordered::run_ordered_bounded,
    pileup::{
        PileupColumn, PileupConfig, PileupEngine, checkout_local_pileup_engine_raw,
        return_local_pileup_engine,
    },
    planner::{
        collect_bin_compressed_points, index_shift, merge_bgzf_chunks, pos_or_err,
        push_capped_range, query_index_fast, resolve_regions_parallel, sum_chunk_comp_bytes,
    },
    progress::CancelToken,
    reader::{ParallelReader, chunk_readahead_hint, parse_raw_ref_and_pos},
};

/// Per-BAM slice of chunks and resolved reference sequence ID for one [`MultiWindowTask`].
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct PerBamWindow {
    /// Reference sequence ID in that BAM's header (`None` if contig is absent in that BAM).
    pub reference_sequence_id: Option<usize>,
    /// Merged BGZF chunks covering `fetch_interval` in that BAM.
    pub bgzf_chunks: Vec<Chunk>,
}

/// Synchronized genomic window shared across all BAMs in a [`MultiBamReader`],
/// load-balanced by joint compressed byte cost (`sum_i bytes_i`).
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

/// Synchronized per-worker BAM stream handles for a single [`MultiWindowTask`].
pub struct MultiWindowStreams<'a> {
    streams: &'a mut [BlockStream],
    task: &'a MultiWindowTask,
}

impl MultiWindowStreams<'_> {
    /// Number of BAM readers attached to this multi-BAM stream.
    #[inline]
    pub fn len(&self) -> usize {
        self.streams.len()
    }

    /// Returns `true` if there are no BAM readers.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.streams.is_empty()
    }

    /// Streams every matching [`RecordRef`] from BAM `bam_idx` intersecting `task.fetch_interval`.
    pub fn for_each_record<F>(&mut self, bam_idx: usize, mut f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record(bam_idx, |_, rec| f(rec))
    }

    /// Streams every matching record from BAM `bam_idx` passing both the raw binary bytes
    /// (for 1-copy [`RawRecord`]) and zero-copy [`RecordRef`].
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
        Ok(Self { readers })
    }

    /// Returns the slice of underlying [`ParallelReader`]s.
    pub fn readers(&self) -> &[ParallelReader] {
        &self.readers
    }

    /// Plans joint byte-weighted windows in deterministic genomic order (`0..N`).
    pub fn plan_windows_in_order(
        &self,
        regions: Option<&[Region]>,
    ) -> io::Result<Vec<MultiWindowTask>> {
        self.plan_windows_in_order_all(regions, false)
    }

    pub(crate) fn plan_windows_in_order_all(
        &self,
        regions: Option<&[Region]>,
        include_empty: bool,
    ) -> io::Result<Vec<MultiWindowTask>> {
        let primary = &self.readers[0];
        let cfg = primary.plan_config();
        let target_bytes = cfg.target_chunk_bytes.max(1);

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
        let mut merged_spans: Vec<(usize, BString, Position, Position, usize)> =
            Vec::with_capacity(resolved.len());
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

        let build_span_windows = |span: &(usize, BString, Position, Position, usize)|
         -> io::Result<Vec<MultiWindowTask>> {
            let (_primary_tid, contig_name, span_start, span_end, contig_len) =
                (&span.0, &span.1, span.2, span.3, span.4);
            let per_bam_tids: Vec<Option<usize>> = self
                .readers
                .iter()
                .map(|r| {
                    r.header()
                        .reference_sequences()
                        .get_index_of(contig_name.as_slice())
                })
                .collect();

            // Gather normalized `(common_bin_idx, bam_i, coffset)` entries across all BAMs.
            let mut events: Vec<(usize, usize, u64)> = Vec::new();
            for (bam_i, (reader, &tid_opt)) in
                self.readers.iter().zip(per_bam_tids.iter()).enumerate()
            {
                let Some(tid) = tid_opt else { continue };
                let Some(idx) = reader.index_arc() else {
                    continue;
                };
                let (shift, pts) =
                    collect_bin_compressed_points(idx, tid, span_start.get(), span_end.get());
                let shift_diff = common_shift.saturating_sub(shift);
                for (bin_idx, coff) in pts {
                    let norm_bin = bin_idx >> shift_diff;
                    events.push((norm_bin, bam_i, coff));
                }
            }
            events.sort_unstable();
            events.dedup_by(|a, b| a.0 == b.0 && a.1 == b.1);

            let emit_ranges = split_multi_by_joint_bytes(
                &events,
                self.readers.len(),
                span_start,
                span_end,
                common_window,
                target_bytes,
                cfg.max_window_bp,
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
                        if !bgzf_chunks.is_empty() {
                            any_chunks = true;
                            total_bytes += sum_chunk_comp_bytes(&bgzf_chunks);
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

        let mut windows: Vec<MultiWindowTask> = if merged_spans.len() >= 64 {
            let run = || {
                merged_spans
                    .par_iter()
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
            for span in &merged_spans {
                out.extend(build_span_windows(span)?);
            }
            out
        };

        for (idx, w) in windows.iter_mut().enumerate() {
            w.window_index = idx;
        }

        Ok(windows)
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

    /// Streams synchronized windows across Rayon workers reusing caller state `S` and all per-BAM
    /// [`BlockStream`]s per thread, returning results sorted in deterministic genomic order.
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

        let batch_cancel = CancelToken::new();
        let n_workers = self.worker_count(windows.len());
        let next_idx = AtomicUsize::new(0);

        let run = || {
            (0..n_workers)
                .into_par_iter()
                .map(|_| -> io::Result<Vec<(usize, T)>> {
                    if batch_cancel.is_cancelled()
                        || self.readers.iter().any(|r| r.cancel_token().is_cancelled())
                    {
                        return Ok(Vec::new());
                    }
                    let mut idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if idx >= windows.len() {
                        return Ok(Vec::new());
                    }
                    let mut streams = Vec::with_capacity(self.readers.len());
                    let stream_guard = ReturnStreams {
                        readers: &self.readers,
                        streams: &mut streams,
                    };
                    for r in stream_guard.readers {
                        stream_guard
                            .streams
                            .push(r.checkout_stream_raw(Some(&batch_cancel))?);
                    }
                    let mut state = init();
                    let mut local = Vec::new();
                    loop {
                        let task = &windows[idx];
                        let mut mws = MultiWindowStreams {
                            streams: stream_guard.streams,
                            task,
                        };
                        match f(&mut state, task, &mut mws) {
                            Ok(val) => local.push((task.window_index, val)),
                            Err(e) => {
                                batch_cancel.cancel();
                                return Err(e);
                            }
                        }
                        if batch_cancel.is_cancelled()
                            || stream_guard
                                .readers
                                .iter()
                                .any(|r| r.cancel_token().is_cancelled())
                        {
                            break;
                        }
                        idx = next_idx.fetch_add(1, Ordering::Relaxed);
                        if idx >= windows.len() {
                            break;
                        }
                    }
                    Ok(local)
                })
                .collect::<io::Result<Vec<_>>>()
        };

        let per_worker = match self.readers.iter().find_map(ParallelReader::pool_ref) {
            Some(pool) => pool.install(run),
            None => run(),
        }?;

        let total: usize = per_worker.iter().map(Vec::len).sum();
        let mut results = Vec::with_capacity(total);
        for mut part in per_worker {
            results.append(&mut part);
        }
        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Streams synchronized windows across Rayon workers and feeds outputs sequentially to
    /// `consumer(window_index, item)` in strict genomic order while keeping `<= max_in_flight` buffered.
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
            || self.readers.iter().any(|r| r.cancel_token().is_cancelled()),
            || {
                let mut streams = Vec::with_capacity(self.readers.len());
                for r in &self.readers {
                    streams.push(r.checkout_stream_raw(Some(&batch_cancel))?);
                }
                Ok((
                    init(),
                    ReturnOwnedStreams {
                        readers: &self.readers,
                        streams,
                    },
                ))
            },
            |(state, owned), task| {
                let mut mws = MultiWindowStreams {
                    streams: &mut owned.streams,
                    task,
                };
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
    /// # Performance
    ///
    /// Group nearby VCF sites into `2–10 kb` batch intervals before passing `regions` so adjacent
    /// small windows do not re-inflate shared BGZF blocks.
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
        let mut windows = self.plan_windows_in_order_all(regions, !config.skip_empty)?;
        if windows.is_empty() {
            return Ok(Vec::new());
        }
        windows.sort_by(|a, b| {
            b.estimated_comp_bytes
                .cmp(&a.estimated_comp_bytes)
                .then_with(|| a.window_index.cmp(&b.window_index))
        });

        let num_bams = self.readers.len();
        let batch_cancel = CancelToken::new();
        let n_workers = self.worker_count(windows.len());
        let next_idx = AtomicUsize::new(0);

        let run = || {
            (0..n_workers)
                .into_par_iter()
                .map(|_| -> io::Result<Vec<(usize, T)>> {
                    if batch_cancel.is_cancelled()
                        || self.readers.iter().any(|r| r.cancel_token().is_cancelled())
                    {
                        return Ok(Vec::new());
                    }
                    let mut w_idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if w_idx >= windows.len() {
                        return Ok(Vec::new());
                    }
                    let mut streams = Vec::with_capacity(num_bams);
                    let stream_guard = ReturnStreams {
                        readers: &self.readers,
                        streams: &mut streams,
                    };
                    for r in stream_guard.readers {
                        stream_guard
                            .streams
                            .push(r.checkout_stream_raw(Some(&batch_cancel))?);
                    }
                    let mut engines = Vec::with_capacity(num_bams);
                    let engine_guard = ReturnEngines {
                        engines: &mut engines,
                    };
                    for _ in 0..num_bams {
                        engine_guard
                            .engines
                            .push(checkout_local_pileup_engine_raw());
                    }
                    let mut cursors: Vec<BamPeekCursor> =
                        (0..num_bams).map(|_| BamPeekCursor::default()).collect();
                    let mut local = Vec::new();

                    loop {
                        let task = &windows[w_idx];
                        let res = run_multi_pileup_window(
                            task,
                            stream_guard.streams,
                            engine_guard.engines,
                            &mut cursors,
                            config,
                            &init,
                            &f,
                        );
                        match res {
                            Ok(val) => local.push((task.window_index, val)),
                            Err(e) => {
                                batch_cancel.cancel();
                                return Err(e);
                            }
                        }
                        if batch_cancel.is_cancelled()
                            || stream_guard
                                .readers
                                .iter()
                                .any(|r| r.cancel_token().is_cancelled())
                        {
                            break;
                        }
                        w_idx = next_idx.fetch_add(1, Ordering::Relaxed);
                        if w_idx >= windows.len() {
                            break;
                        }
                    }

                    Ok(local)
                })
                .collect::<io::Result<Vec<_>>>()
        };

        let per_worker = match self.readers.iter().find_map(ParallelReader::pool_ref) {
            Some(pool) => pool.install(run),
            None => run(),
        }?;

        let total: usize = per_worker.iter().map(Vec::len).sum();
        let mut results = Vec::with_capacity(total);
        for mut part in per_worker {
            results.append(&mut part);
        }
        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Streams synchronized per-base [`MultiPileupColumn`]s across **target `sites`** only in
    /// lockstep across all attached BAMs, coalescing nearby sites sharing BGZF blocks and jumping
    /// over gap coordinates without stepping intervening bases.
    ///
    /// Returns per-task accumulators sorted in deterministic genomic order. Unlike
    /// [`Self::par_pileup_windows`], callers can pass raw 1-bp VCF coordinates directly without
    /// manual batching.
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

        let num_bams = self.readers.len();
        let batch_cancel = CancelToken::new();
        let n_workers = self.worker_count(tasks.len());
        let next_idx = AtomicUsize::new(0);

        let run = || {
            (0..n_workers)
                .into_par_iter()
                .map(|_| -> io::Result<Vec<(usize, T)>> {
                    if batch_cancel.is_cancelled()
                        || self.readers.iter().any(|r| r.cancel_token().is_cancelled())
                    {
                        return Ok(Vec::new());
                    }
                    let mut w_idx = next_idx.fetch_add(1, Ordering::Relaxed);
                    if w_idx >= tasks.len() {
                        return Ok(Vec::new());
                    }
                    let mut streams = Vec::with_capacity(num_bams);
                    let stream_guard = ReturnStreams {
                        readers: &self.readers,
                        streams: &mut streams,
                    };
                    for r in stream_guard.readers {
                        stream_guard
                            .streams
                            .push(r.checkout_stream_raw(Some(&batch_cancel))?);
                    }
                    let mut engines = Vec::with_capacity(num_bams);
                    let engine_guard = ReturnEngines {
                        engines: &mut engines,
                    };
                    for _ in 0..num_bams {
                        engine_guard
                            .engines
                            .push(checkout_local_pileup_engine_raw());
                    }
                    let mut cursors: Vec<BamPeekCursor> =
                        (0..num_bams).map(|_| BamPeekCursor::default()).collect();
                    let mut local = Vec::new();

                    loop {
                        let task = &tasks[w_idx];
                        let res = run_multi_pileup_sites(
                            task,
                            stream_guard.streams,
                            engine_guard.engines,
                            &mut cursors,
                            config,
                            &init,
                            &f,
                        );
                        match res {
                            Ok(val) => local.push((task.task_index, val)),
                            Err(e) => {
                                batch_cancel.cancel();
                                return Err(e);
                            }
                        }
                        if batch_cancel.is_cancelled()
                            || stream_guard
                                .readers
                                .iter()
                                .any(|r| r.cancel_token().is_cancelled())
                        {
                            break;
                        }
                        w_idx = next_idx.fetch_add(1, Ordering::Relaxed);
                        if w_idx >= tasks.len() {
                            break;
                        }
                    }

                    Ok(local)
                })
                .collect::<io::Result<Vec<_>>>()
        };

        let per_worker = match self.readers.iter().find_map(ParallelReader::pool_ref) {
            Some(pool) => pool.install(run),
            None => run(),
        }?;

        let total: usize = per_worker.iter().map(Vec::len).sum();
        let mut results = Vec::with_capacity(total);
        for mut part in per_worker {
            results.append(&mut part);
        }
        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    fn plan_sites_in_order(
        &self,
        sites: &[Region],
        include_empty: bool,
    ) -> io::Result<Vec<MultiSiteTask>> {
        let primary = &self.readers[0];
        let cfg = primary.plan_config();
        let target_bytes = cfg.target_chunk_bytes.max(1);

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

        struct ContigSites {
            primary_tid: usize,
            reference_name: BString,
            intervals: Vec<(Position, Position)>,
        }
        let ref_seqs = primary.header().reference_sequences();
        let mut by_contig: Vec<ContigSites> = Vec::new();
        for (ref_id, s, e) in merged {
            if let Some(last) = by_contig.last_mut()
                && last.primary_tid == ref_id
            {
                last.intervals.push((s, e));
                continue;
            }
            let name = ref_seqs
                .get_index(ref_id)
                .map(|(n, _)| n.clone())
                .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing contig"))?;
            by_contig.push(ContigSites {
                primary_tid: ref_id,
                reference_name: name,
                intervals: vec![(s, e)],
            });
        }

        struct RawMultiTile {
            primary_tid: usize,
            reference_name: BString,
            per_bam_tids: Vec<Option<usize>>,
            targets: Vec<(usize, usize)>,
            per_bam_chunks: Vec<Vec<Chunk>>,
            per_bam_ranges: Vec<Option<(u64, u64)>>,
            any_chunks: bool,
            est_bytes: u64,
        }

        let mut raw_tiles: Vec<RawMultiTile> = Vec::new();
        let push_raw_tile = |tiles: &mut Vec<RawMultiTile>,
                             primary_tid: usize,
                             reference_name: &BString,
                             per_bam_tids: &[Option<usize>],
                             query_start: Position,
                             query_end: Position,
                             targets: Vec<(usize, usize)>|
         -> io::Result<()> {
            let mut per_bam_chunks = Vec::with_capacity(num_bams);
            let mut per_bam_ranges = Vec::with_capacity(num_bams);
            let mut any_chunks = false;
            let mut est_bytes = 0u64;
            for (reader, &tid_opt) in self.readers.iter().zip(per_bam_tids.iter()) {
                if let (Some(tid), Some(idx)) = (tid_opt, reader.index_arc()) {
                    let chunks = query_index_fast(
                        idx,
                        tid,
                        query_start,
                        query_end,
                        reader.excludes_unmapped(),
                    )?;
                    if let (Some(first), Some(last)) = (chunks.first(), chunks.last()) {
                        any_chunks = true;
                        est_bytes += sum_chunk_comp_bytes(&chunks);
                        per_bam_ranges
                            .push(Some((first.start().compressed(), last.end().compressed())));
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
                primary_tid,
                reference_name: reference_name.clone(),
                per_bam_tids: per_bam_tids.to_vec(),
                targets,
                per_bam_chunks,
                per_bam_ranges,
                any_chunks,
                est_bytes,
            });
            Ok(())
        };

        for ContigSites {
            primary_tid,
            reference_name: contig_name,
            intervals,
        } in by_contig
        {
            let per_bam_tids: Vec<Option<usize>> = self
                .readers
                .iter()
                .map(|r| {
                    r.header()
                        .reference_sequences()
                        .get_index_of(contig_name.as_slice())
                })
                .collect();

            let mut idx_i = 0usize;
            while idx_i < intervals.len() {
                let (s0, e0) = intervals[idx_i];
                let bin0 = (s0.get() - 1) >> common_shift;
                let ebin0 = (e0.get() - 1) >> common_shift;

                if bin0 == ebin0 {
                    let mut group_targets = vec![(s0.get(), e0.get())];
                    let mut max_end = e0;
                    idx_i += 1;
                    while idx_i < intervals.len() {
                        let (si, ei) = intervals[idx_i];
                        if ((si.get() - 1) >> common_shift) == bin0
                            && ((ei.get() - 1) >> common_shift) == bin0
                        {
                            group_targets.push((si.get(), ei.get()));
                            if ei > max_end {
                                max_end = ei;
                            }
                            idx_i += 1;
                        } else {
                            break;
                        }
                    }
                    if let Some(cap) = cfg
                        .max_targets_per_task
                        .filter(|&c| group_targets.len() > c)
                    {
                        for slice in group_targets.chunks(cap) {
                            let qs = pos_or_err(slice.first().map(|t| t.0).unwrap_or(1))?;
                            let qe = pos_or_err(slice.iter().map(|t| t.1).max().unwrap_or(1))?;
                            push_raw_tile(
                                &mut raw_tiles,
                                primary_tid,
                                &contig_name,
                                &per_bam_tids,
                                qs,
                                qe,
                                slice.to_vec(),
                            )?;
                        }
                    } else {
                        push_raw_tile(
                            &mut raw_tiles,
                            primary_tid,
                            &contig_name,
                            &per_bam_tids,
                            s0,
                            max_end,
                            group_targets,
                        )?;
                    }
                } else {
                    idx_i += 1;
                    let mut events: Vec<(usize, usize, u64)> = Vec::new();
                    for (bam_i, (reader, &tid_opt)) in
                        self.readers.iter().zip(per_bam_tids.iter()).enumerate()
                    {
                        let Some(tid) = tid_opt else { continue };
                        let Some(idx) = reader.index_arc() else {
                            continue;
                        };
                        let (shift, pts) =
                            collect_bin_compressed_points(idx, tid, s0.get(), e0.get());
                        let shift_diff = common_shift.saturating_sub(shift);
                        for (bin_idx, coff) in pts {
                            events.push((bin_idx >> shift_diff, bam_i, coff));
                        }
                    }
                    events.sort_unstable();
                    events.dedup_by(|a, b| a.0 == b.0 && a.1 == b.1);
                    let subs = split_multi_by_joint_bytes(
                        &events,
                        num_bams,
                        s0,
                        e0,
                        common_window,
                        target_bytes,
                        None,
                    )?;
                    for (ss, se) in subs {
                        push_raw_tile(
                            &mut raw_tiles,
                            primary_tid,
                            &contig_name,
                            &per_bam_tids,
                            ss,
                            se,
                            vec![(ss.get(), se.get())],
                        )?;
                    }
                }
            }
        }

        if raw_tiles.is_empty() {
            return Ok(Vec::new());
        }

        let total_est_bytes: u64 = raw_tiles.iter().map(|t| t.est_bytes).sum();
        let default_target = crate::PlanConfig::default().target_chunk_bytes;
        let adaptive_tasks = self.worker_count(usize::MAX).saturating_mul(2);
        let eff_target = if adaptive_tasks > 1
            && cfg.target_chunk_bytes == default_target
            && total_est_bytes > 0
        {
            target_bytes.min((total_est_bytes / adaptive_tasks as u64).max(512 * 1024))
        } else {
            target_bytes
        };

        let mut tasks: Vec<MultiSiteTask> = Vec::new();
        let mut cur_tid: Option<usize> = None;
        let mut cur_name = BString::default();
        let mut cur_per_bam_tids: Vec<Option<usize>> = Vec::new();
        let mut cur_empty = false;
        let mut cur_targets: Vec<(usize, usize)> = Vec::new();
        let mut cur_chunks: Vec<Vec<Chunk>> = Vec::new();
        let mut cur_ranges: Vec<Option<(u64, u64)>> = Vec::new();

        let flush = |tasks: &mut Vec<MultiSiteTask>,
                     cur_name: &BString,
                     cur_per_bam_tids: &[Option<usize>],
                     cur_targets: &mut Vec<(usize, usize)>,
                     cur_chunks: &mut Vec<Vec<Chunk>>| {
            if cur_targets.is_empty() {
                return;
            }
            let targets = std::mem::take(cur_targets);
            let max_target_end = targets.iter().map(|&(_, e)| e).max().unwrap_or(1);
            let mut per_bam = Vec::with_capacity(num_bams);
            let mut total_bytes = 0u64;
            for (tid_opt, raw_c) in cur_per_bam_tids.iter().zip(cur_chunks.drain(..)) {
                let merged_c = merge_bgzf_chunks(raw_c, 0);
                total_bytes += sum_chunk_comp_bytes(&merged_c);
                per_bam.push(PerBamWindow {
                    reference_sequence_id: *tid_opt,
                    bgzf_chunks: merged_c,
                });
            }
            tasks.push(MultiSiteTask {
                task_index: tasks.len(),
                reference_name: cur_name.clone(),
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
            let can_merge = match cur_tid {
                Some(t) if t == tile.primary_tid && cur_empty == tile_empty && under_cap => {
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
                if cur_tid.is_some() {
                    flush(
                        &mut tasks,
                        &cur_name,
                        &cur_per_bam_tids,
                        &mut cur_targets,
                        &mut cur_chunks,
                    );
                }
                cur_tid = Some(tile.primary_tid);
                cur_name = tile.reference_name;
                cur_per_bam_tids = tile.per_bam_tids;
                cur_empty = tile_empty;
                cur_targets = tile.targets;
                cur_chunks = tile.per_bam_chunks;
                cur_ranges = tile.per_bam_ranges;
            } else {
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

        if cur_tid.is_some() {
            flush(
                &mut tasks,
                &cur_name,
                &cur_per_bam_tids,
                &mut cur_targets,
                &mut cur_chunks,
            );
        }

        Ok(tasks)
    }
}

struct MultiSiteTask {
    task_index: usize,
    reference_name: BString,
    targets: Vec<(usize, usize)>,
    max_target_end: usize,
    per_bam: Vec<PerBamWindow>,
    estimated_comp_bytes: u64,
}

struct ReturnStreams<'a, 'b> {
    readers: &'a [ParallelReader],
    streams: &'b mut Vec<BlockStream>,
}

impl Drop for ReturnStreams<'_, '_> {
    fn drop(&mut self) {
        for (reader, stream) in self.readers.iter().zip(self.streams.drain(..)) {
            reader.release_stream(stream);
        }
    }
}

struct ReturnOwnedStreams<'a> {
    readers: &'a [ParallelReader],
    streams: Vec<BlockStream>,
}

impl Drop for ReturnOwnedStreams<'_> {
    fn drop(&mut self) {
        for (reader, stream) in self.readers.iter().zip(self.streams.drain(..)) {
            reader.release_stream(stream);
        }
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

#[derive(Default)]
struct BamPeekCursor {
    chunk_idx: usize,
    chunk_started: bool,
    exhausted: bool,
    peeked: Option<(usize, usize)>,
    peek_raw: RawRecord,
}

impl BamPeekCursor {
    #[inline]
    fn reset(&mut self) {
        self.chunk_idx = 0;
        self.chunk_started = false;
        self.exhausted = false;
        self.peeked = None;
    }

    fn advance_peek(
        &mut self,
        stream: &mut BlockStream,
        ref_id: Option<usize>,
        bgzf_chunks: &[Chunk],
        start: usize,
        end: usize,
    ) -> io::Result<()> {
        if self.exhausted || self.peeked.is_some() {
            return Ok(());
        }
        let Some(ref_id) = ref_id else {
            self.exhausted = true;
            return Ok(());
        };
        while self.chunk_idx < bgzf_chunks.len() {
            let chunk = bgzf_chunks[self.chunk_idx];
            let hint_c = chunk_readahead_hint(bgzf_chunks, self.chunk_idx);
            while stream.next_raw_record_into(
                chunk.start(),
                chunk.end(),
                hint_c,
                &mut self.chunk_started,
                &mut self.peek_raw,
            )? {
                let raw = self.peek_raw.as_bytes();
                let (rec_ref, align_start_opt) = parse_raw_ref_and_pos(raw)?;
                let Some(rec_ref) = rec_ref else {
                    self.exhausted = true;
                    return Ok(());
                };
                if rec_ref < ref_id {
                    continue;
                }
                if rec_ref > ref_id {
                    self.exhausted = true;
                    return Ok(());
                }
                let Some(align_start) = align_start_opt else {
                    continue;
                };
                if align_start > end {
                    self.exhausted = true;
                    return Ok(());
                }
                let Some(span) = alignment_span_fast_raw(raw)? else {
                    continue;
                };
                let align_end =
                    align_start
                        .checked_add(span.saturating_sub(1))
                        .ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                "alignment end position overflow",
                            )
                        })?;
                if align_end < start {
                    continue;
                }
                self.peeked = Some((align_start, align_end));
                return Ok(());
            }
            self.chunk_idx += 1;
            self.chunk_started = false;
        }
        self.exhausted = true;
        Ok(())
    }
}

#[allow(clippy::too_many_arguments)]
fn step_multi_pileup_interval<F>(
    reference_name: &BStr,
    per_bam: &[PerBamWindow],
    streams: &mut [BlockStream],
    engines: &mut [PileupEngine],
    cursors: &mut [BamPeekCursor],
    range_start: usize,
    range_end: usize,
    max_end: usize,
    config: PileupConfig,
    mut on_column: F,
) -> io::Result<()>
where
    F: FnMut(MultiPileupColumn<'_>) -> io::Result<()>,
{
    let num_bams = streams.len();
    let mut cur_pos = range_start;
    while cur_pos <= range_end {
        let mut any_active = false;
        let mut any_entries = false;
        for i in 0..num_bams {
            let engine = &mut engines[i];
            let cursor = &mut cursors[i];
            let ref_id = per_bam[i].reference_sequence_id;
            let chunks = &per_bam[i].bgzf_chunks;
            while let Some((as_, ae_)) = cursor.peeked {
                if as_ > cur_pos {
                    break;
                }
                if ae_ >= cur_pos {
                    engine.push_from_raw_slice(
                        cursor.peek_raw.as_bytes(),
                        as_,
                        ae_,
                        cur_pos,
                        config.max_depth,
                    )?;
                }
                cursor.peeked = None;
                cursor.advance_peek(&mut streams[i], ref_id, chunks, cur_pos, max_end)?;
            }
            if engine.step_pos(cur_pos, config.min_base_quality)? {
                any_entries = true;
            }
            if engine.has_active() {
                any_active = true;
            }
        }

        if !any_active && !any_entries && config.skip_empty {
            let next_pos = cursors
                .iter()
                .filter_map(|c| c.peeked.map(|(s, _)| s))
                .min()
                .unwrap_or(range_end.saturating_add(1));
            cur_pos = next_pos.min(range_end.saturating_add(1)).max(cur_pos + 1);
            continue;
        }

        if any_entries || !config.skip_empty {
            let position = pos_or_err(cur_pos)?;
            let col = MultiPileupColumn {
                reference_name,
                position,
                per_bam,
                engines,
            };
            on_column(col)?;
        }

        cur_pos += 1;
    }
    Ok(())
}

fn run_multi_pileup_window<T, Init, F>(
    task: &MultiWindowTask,
    streams: &mut [BlockStream],
    engines: &mut [PileupEngine],
    cursors: &mut [BamPeekCursor],
    config: PileupConfig,
    init: &Init,
    f: &F,
) -> io::Result<T>
where
    Init: Fn() -> T,
    F: Fn(&mut T, &MultiWindowTask, MultiPileupColumn<'_>) -> io::Result<()>,
{
    let num_bams = streams.len();
    let (start, end) = task.emit_range();
    for i in 0..num_bams {
        engines[i].clear_active();
        cursors[i].reset();
        cursors[i].advance_peek(
            &mut streams[i],
            task.per_bam[i].reference_sequence_id,
            &task.per_bam[i].bgzf_chunks,
            start,
            end,
        )?;
    }

    let mut acc = init();
    step_multi_pileup_interval(
        task.reference_name.as_ref(),
        &task.per_bam,
        streams,
        engines,
        cursors,
        start,
        end,
        end,
        config,
        |col| f(&mut acc, task, col),
    )?;

    for engine in engines.iter_mut() {
        engine.clear_active();
    }

    Ok(acc)
}

fn run_multi_pileup_sites<T, Init, F>(
    task: &MultiSiteTask,
    streams: &mut [BlockStream],
    engines: &mut [PileupEngine],
    cursors: &mut [BamPeekCursor],
    config: PileupConfig,
    init: &Init,
    f: &F,
) -> io::Result<T>
where
    Init: Fn() -> T,
    F: Fn(&mut T, MultiPileupColumn<'_>) -> io::Result<()>,
{
    let num_bams = streams.len();
    let mut acc = init();
    let Some(&(first_start, _)) = task.targets.first() else {
        return Ok(acc);
    };
    let max_end = task.max_target_end;

    for i in 0..num_bams {
        engines[i].clear_active();
        cursors[i].reset();
        cursors[i].advance_peek(
            &mut streams[i],
            task.per_bam[i].reference_sequence_id,
            &task.per_bam[i].bgzf_chunks,
            first_start,
            max_end,
        )?;
    }

    for &(t_start, t_end) in &task.targets {
        for engine in engines.iter_mut() {
            if engine.has_active() {
                engine.prune_expired(t_start);
            }
        }
        step_multi_pileup_interval(
            task.reference_name.as_ref(),
            &task.per_bam,
            streams,
            engines,
            cursors,
            t_start,
            t_end,
            max_end,
            config,
            |col| f(&mut acc, col),
        )?;
    }

    for engine in engines.iter_mut() {
        engine.clear_active();
    }

    Ok(acc)
}

/// Synchronized per-base pileup column across all BAM samples in a [`MultiBamReader`] (`mpileup`).
pub struct MultiPileupColumn<'a> {
    reference_name: &'a BStr,
    position: Position,
    per_bam: &'a [PerBamWindow],
    engines: &'a [PileupEngine],
}

impl<'a> MultiPileupColumn<'a> {
    /// Returns the reference sequence name (e.g. `"chr20"`).
    #[inline]
    pub fn reference_name(&self) -> &'a BStr {
        self.reference_name
    }

    /// Returns the 1-based genomic [`Position`] of this column.
    #[inline]
    pub fn position(&self) -> Position {
        self.position
    }

    /// Returns the 1-based genomic coordinate of this column (`position().get()`).
    #[inline]
    pub fn pos(&self) -> usize {
        self.position.get()
    }

    /// Returns the number of BAM samples (`readers.len()`).
    #[inline]
    pub fn len(&self) -> usize {
        self.engines.len()
    }

    /// Returns `true` if there are no BAM samples.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.engines.is_empty()
    }

    /// Returns the [`PileupColumn`] for sample `bam_idx` (empty if that sample lacks this contig).
    #[inline]
    pub fn sample(&self, bam_idx: usize) -> PileupColumn<'a> {
        self.get(bam_idx)
            .unwrap_or_else(|| panic!("BAM index {bam_idx} out of range"))
    }

    /// Checked version of [`Self::sample`].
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
    #[inline]
    pub fn total_depth(&self) -> usize {
        (0..self.engines.len())
            .map(|i| self.sample(i).depth())
            .sum()
    }

    /// Returns the summed aligned-base depth (`!is_del && !is_refskip`) across all BAM samples.
    #[inline]
    pub fn total_aligned_depth(&self) -> usize {
        (0..self.engines.len())
            .map(|i| self.sample(i).aligned_depth())
            .sum()
    }
}

fn split_multi_by_joint_bytes(
    events: &[(usize, usize, u64)],
    num_bams: usize,
    start: Position,
    end: Position,
    window_size: usize,
    target_bytes: u64,
    max_window_bp: Option<usize>,
) -> io::Result<Vec<(Position, Position)>> {
    let start_bp = start.get();
    let end_bp = end.get();
    if events.is_empty() {
        let mut out = Vec::new();
        push_capped_range(&mut out, start_bp, end_bp, max_window_bp)?;
        return Ok(out);
    }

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
            let split_end = bin_idx.saturating_mul(window_size);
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
