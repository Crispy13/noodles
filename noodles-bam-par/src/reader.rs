//! High-level Rayon-backed parallel BAM reader (`ParallelReader`).

use std::{
    fs::File,
    io,
    path::{Path, PathBuf},
    sync::Arc,
};

use noodles_bam::{self as bam, RecordRef, bai};
use noodles_bgzf::VirtualPosition;
use noodles_core::Region;
use noodles_sam as sam;
use rayon::prelude::*;

use crate::{
    block_stream::{BlockSource, BlockStream, IoMode},
    ext::RecordRefExt,
    filter::RecordFilter,
    planner::{
        ByteChunk, PlanConfig, RegionTask, WindowTask, plan_regions, plan_whole_file_with_tail_sync,
        plan_windows,
    },
    sync::plan_unindexed_range,
};

/// Builder for configuring a [`ParallelReader`].
#[derive(Debug)]
pub struct ParallelReaderBuilder {
    path: PathBuf,
    index: Option<Arc<bai::Index>>,
    allow_unindexed: bool,
    ignore_index: bool,
    threads: Option<usize>,
    verify_crc: bool,
    io_mode: IoMode,
    filter: RecordFilter,
    plan_config: PlanConfig,
}

impl ParallelReaderBuilder {
    /// Creates a builder for the BAM file at `path` (requires `.bai` unless [`Self::allow_unindexed`] is set).
    pub fn new<P: Into<PathBuf>>(path: P) -> Self {
        Self {
            path: path.into(),
            index: None,
            allow_unindexed: false,
            ignore_index: false,
            threads: None,
            verify_crc: true,
            io_mode: IoMode::Pread,
            filter: RecordFilter::all(),
            plan_config: PlanConfig::default(),
        }
    }

    /// Supplies a pre-loaded `.bai` index (avoids re-reading it from disk).
    pub fn index(mut self, index: Arc<bai::Index>) -> Self {
        self.index = Some(index);
        self
    }

    /// Enables whole-file parallel scanning without requiring a `.bai` index.
    ///
    /// Also supports unsorted BAM files. Note that region/window queries still require `.bai`.
    pub fn allow_unindexed(mut self, allow: bool) -> Self {
        self.allow_unindexed = allow;
        self
    }

    /// Ignores any on-disk `.bai` index and forces speculative record-boundary sync.
    pub fn ignore_index(mut self, ignore: bool) -> Self {
        self.ignore_index = ignore;
        if ignore {
            self.allow_unindexed = true;
        }
        self
    }

    /// Sets the number of Rayon worker threads (uses the global pool if unset).
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads.max(1));
        self
    }

    /// Enables or disables per-block BGZF CRC32 verification (default: `true`).
    pub fn verify_crc(mut self, verify: bool) -> Self {
        self.verify_crc = verify;
        self
    }

    /// Configures compressed file I/O mode ([`IoMode::Pread`] default, or [`IoMode::Mmap`]).
    pub fn io_mode(mut self, io_mode: IoMode) -> Self {
        self.io_mode = io_mode;
        self
    }

    /// Pushes a 32-byte raw BAM header [`RecordFilter`] down into every worker's [`BlockStream`].
    pub fn filter(mut self, filter: RecordFilter) -> Self {
        self.filter = filter;
        self
    }

    /// Sets partitioning and coalescing parameters.
    pub fn plan_config(mut self, config: PlanConfig) -> Self {
        self.plan_config = config;
        self
    }

    /// Opens the BAM file, reads its SAM header once, optionally loads `.bai`, and builds [`ParallelReader`].
    pub fn build(self) -> io::Result<ParallelReader> {
        let file = Arc::new(File::open(&self.path)?);
        let file_len = file.metadata()?.len();

        let (header, header_end) = {
            let hdr_file = file.try_clone()?;
            let mut reader = bam::io::Reader::new(hdr_file);
            let header = reader.read_header()?;
            let header_end = reader.get_ref().virtual_position();
            (header, header_end)
        };

        let index = if self.ignore_index {
            None
        } else {
            match self.index {
                Some(idx) => Some(idx),
                None => match discover_bai_path(&self.path) {
                    Some(bai_path) => Some(Arc::new(bai::fs::read(bai_path)?)),
                    None if self.allow_unindexed => None,
                    None => {
                        return Err(io::Error::new(
                            io::ErrorKind::NotFound,
                            format!(
                                "no associated .bai index found for {} (checked .bam.bai and .bai; use allow_unindexed(true) for unindexed scans)",
                                self.path.display()
                            ),
                        ));
                    }
                },
            }
        };

        let source = BlockSource::open(file, file_len, self.io_mode)?;

        let pool = match self.threads {
            Some(n) => Some(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(n)
                    .build()
                    .map_err(|e| io::Error::other(format!("rayon thread pool error: {e}")))?,
            ),
            None => None,
        };

        Ok(ParallelReader {
            source,
            file_len,
            header,
            header_end,
            index,
            verify_crc: self.verify_crc,
            io_mode: self.io_mode,
            filter: self.filter,
            plan_config: self.plan_config,
            pool,
        })
    }
}

/// Multi-threaded BGZF block-parallel BAM reader built around [`BlockStream`],
/// `.bai` compressed-byte partitioning, and speculative record sync.
#[derive(Debug)]
pub struct ParallelReader {
    source: BlockSource,
    file_len: u64,
    header: sam::Header,
    header_end: VirtualPosition,
    index: Option<Arc<bai::Index>>,
    verify_crc: bool,
    io_mode: IoMode,
    filter: RecordFilter,
    plan_config: PlanConfig,
    pool: Option<rayon::ThreadPool>,
}

impl ParallelReader {
    /// Opens the indexed BAM file at `path` (auto-loads `.bai`) with default settings.
    pub fn from_path<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        ParallelReaderBuilder::new(path.as_ref()).build()
    }

    /// Opens an indexed or unindexed (even unsorted) BAM file for whole-file parallel scanning.
    pub fn from_path_unindexed<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        ParallelReaderBuilder::new(path.as_ref())
            .allow_unindexed(true)
            .build()
    }

    /// Returns a [`ParallelReaderBuilder`] for configuring threads, `IoMode`, filters, CRC checks, and chunks.
    pub fn builder<P: Into<PathBuf>>(path: P) -> ParallelReaderBuilder {
        ParallelReaderBuilder::new(path)
    }

    /// Returns the parsed SAM header.
    pub fn header(&self) -> &sam::Header {
        &self.header
    }

    /// Returns the loaded `.bai` index, if available.
    pub fn index(&self) -> Option<&bai::Index> {
        self.index.as_deref()
    }

    /// Returns the exact uncompressed-stream start position after the BAM header.
    pub fn header_end(&self) -> VirtualPosition {
        self.header_end
    }

    /// Returns the active [`IoMode`].
    pub fn io_mode(&self) -> IoMode {
        self.io_mode
    }

    /// Returns the active [`RecordFilter`] pushed down into worker [`BlockStream`]s.
    pub fn filter(&self) -> RecordFilter {
        self.filter
    }

    /// Returns the active [`PlanConfig`].
    pub fn plan_config(&self) -> PlanConfig {
        self.plan_config
    }

    /// Processes all BAM records across balanced whole-file chunks in parallel, returning
    /// per-chunk results sorted in deterministic file order.
    ///
    /// Uses `.bai` offsets when indexed (and subdivides large unmapped tails automatically),
    /// or falls back to speculative BGZF + BAM record boundary sync when unindexed/unsorted.
    pub fn par_map_chunks<T, F>(&self, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(usize, &mut ChunkStream<'_>) -> io::Result<T> + Sync,
    {
        self.source.advise_sequential();
        let eof_c = self.file_len.min((1u64 << 48) - 1);
        let eof_vpos = VirtualPosition::new(eof_c, 0).unwrap_or(VirtualPosition::MAX);

        let chunks = self.install(|| match &self.index {
            Some(idx) => plan_whole_file_with_tail_sync(
                &self.header,
                self.header_end,
                &self.source,
                idx,
                self.verify_crc,
                self.plan_config,
            ),
            None => plan_unindexed_range(
                &self.header,
                self.header_end,
                eof_vpos,
                &self.source,
                self.verify_crc,
                self.plan_config,
            ),
        })?;

        let mut results = self.install(|| {
            chunks
                .par_iter()
                .map_init(
                    || BlockStream::from_source(self.source.clone(), self.verify_crc, self.filter),
                    |stream_res, chunk| {
                        let stream = match stream_res {
                            Ok(s) => s,
                            Err(e) => return Err(io::Error::new(e.kind(), e.to_string())),
                        };
                        let mut cs = ChunkStream {
                            stream,
                            chunk: *chunk,
                        };
                        let val = f(chunk.chunk_index, &mut cs)?;
                        Ok((chunk.chunk_index, val))
                    },
                )
                .collect::<io::Result<Vec<(usize, T)>>>()
        })?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Streams all BAM records across balanced whole-file chunks in parallel.
    pub fn par_for_each_chunk<F>(&self, f: F) -> io::Result<()>
    where
        F: Fn(usize, &mut ChunkStream<'_>) -> io::Result<()> + Sync,
    {
        let _ = self.par_map_chunks(f)?;
        Ok(())
    }

    /// Fetches arbitrary BED/genomic regions using coalesced, byte-balanced `.bai` scheduling
    /// and zero-allocation [`RecordRefExt::alignment_end_fast`].
    pub fn par_fetch_regions<T, F>(&self, regions: &[Region], f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(&RegionTask, &mut RegionRecordStream<'_>) -> io::Result<T> + Sync,
    {
        let index = self.require_index()?;
        self.source.advise_random();
        let tasks = self.install(|| plan_regions(&self.header, index, regions, self.plan_config))?;
        let mut results = self.install(|| {
            tasks
                .par_iter()
                .map_init(
                    || BlockStream::from_source(self.source.clone(), self.verify_crc, self.filter),
                    |stream_res, task| {
                        let stream = match stream_res {
                            Ok(s) => s,
                            Err(e) => return Err(io::Error::new(e.kind(), e.to_string())),
                        };
                        let mut rs = RegionRecordStream { stream, task };
                        let val = f(task, &mut rs)?;
                        Ok((task.task_index, val))
                    },
                )
                .collect::<io::Result<Vec<(usize, T)>>>()
        })?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Dispatches byte-balanced `(emit_interval, fetch_interval)` windows across `regions`
    /// (or the entire genome when `None`) with zero-allocation [`RecordRefExt::alignment_end_fast`].
    pub fn par_windows<T, F>(&self, regions: Option<&[Region]>, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(&WindowTask, &mut WindowRecordStream<'_>) -> io::Result<T> + Sync,
    {
        let index = self.require_index()?;
        self.source.advise_sequential();
        let windows = plan_windows(&self.header, index, regions, self.plan_config)?;
        let mut results = self.install(|| {
            windows
                .par_iter()
                .map_init(
                    || BlockStream::from_source(self.source.clone(), self.verify_crc, self.filter),
                    |stream_res, task| {
                        let stream = match stream_res {
                            Ok(s) => s,
                            Err(e) => return Err(io::Error::new(e.kind(), e.to_string())),
                        };
                        let mut ws = WindowRecordStream { stream, task };
                        let val = f(task, &mut ws)?;
                        Ok((task.window_index, val))
                    },
                )
                .collect::<io::Result<Vec<(usize, T)>>>()
        })?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    fn require_index(&self) -> io::Result<&bai::Index> {
        self.index.as_deref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                "a .bai index is required for region/window queries",
            )
        })
    }

    fn install<R, F>(&self, op: F) -> R
    where
        F: FnOnce() -> R + Send,
        R: Send,
    {
        match &self.pool {
            Some(pool) => pool.install(op),
            None => op(),
        }
    }
}

/// Streaming handle for a single whole-file [`ByteChunk`].
pub struct ChunkStream<'a> {
    stream: &'a mut BlockStream,
    chunk: ByteChunk,
}

impl ChunkStream<'_> {
    /// Returns metadata for the active [`ByteChunk`].
    pub fn chunk(&self) -> ByteChunk {
        self.chunk
    }

    /// Streams every [`RecordRef`] in this chunk matching the reader's filter to `f`.
    pub fn for_each_record<F>(&mut self, f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        self.stream.stream_range(self.chunk.start, self.chunk.end, f)
    }
}

/// Streaming handle for a coalesced [`RegionTask`].
pub struct RegionRecordStream<'a> {
    stream: &'a mut BlockStream,
    task: &'a RegionTask,
}

impl RegionRecordStream<'_> {
    /// Streams matching `(original_region_index, &RecordRef<'_>)` hits for this task.
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(usize, &RecordRef<'_>) -> io::Result<()>,
    {
        let task = self.task;
        let mut cursor_idx = 0usize;

        for bgzf_chunk in &task.bgzf_chunks {
            let keep_going = self.stream.stream_range_while(
                bgzf_chunk.start(),
                bgzf_chunk.end(),
                |rec| {
                    let Some(rec_ref_res) = rec.reference_sequence_id() else {
                        return Ok(false);
                    };
                    let rec_ref = rec_ref_res?;
                    if rec_ref < task.reference_sequence_id {
                        return Ok(true);
                    }
                    if rec_ref > task.reference_sequence_id {
                        return Ok(false);
                    }

                    let Some(align_start) = rec.alignment_start().transpose()? else {
                        return Ok(true);
                    };

                    if align_start > task.max_target_end {
                        return Ok(false);
                    }

                    while cursor_idx < task.targets.len()
                        && task.targets[cursor_idx].end < align_start
                    {
                        cursor_idx += 1;
                    }
                    if cursor_idx >= task.targets.len() {
                        return Ok(false);
                    }

                    let Some(align_end) = rec.alignment_end_fast().transpose()? else {
                        return Ok(true);
                    };

                    for t in &task.targets[cursor_idx..] {
                        if t.start > align_end {
                            break;
                        }
                        if align_end >= t.start
                            && align_start <= t.end
                            && t.dedup_start.is_none_or(|d| align_start >= d)
                        {
                            f(t.original_index, &rec)?;
                        }
                    }

                    Ok(true)
                },
            )?;

            if !keep_going {
                break;
            }
        }

        Ok(())
    }
}

/// Streaming handle for a single pileup/analysis [`WindowTask`].
pub struct WindowRecordStream<'a> {
    stream: &'a mut BlockStream,
    task: &'a WindowTask,
}

impl WindowRecordStream<'_> {
    /// Streams every matching [`RecordRef`] on `task.reference_sequence_id` intersecting
    /// `task.fetch_interval` in coordinate order.
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        let task = self.task;
        let fetch_start = task
            .fetch_interval
            .start()
            .unwrap_or(noodles_core::Position::MIN);
        let fetch_end = task
            .fetch_interval
            .end()
            .unwrap_or(noodles_core::Position::MAX);

        for bgzf_chunk in &task.bgzf_chunks {
            let keep_going = self.stream.stream_range_while(
                bgzf_chunk.start(),
                bgzf_chunk.end(),
                |rec| {
                    let Some(rec_ref_res) = rec.reference_sequence_id() else {
                        return Ok(false);
                    };
                    let rec_ref = rec_ref_res?;
                    if rec_ref < task.reference_sequence_id {
                        return Ok(true);
                    }
                    if rec_ref > task.reference_sequence_id {
                        return Ok(false);
                    }

                    let Some(align_start) = rec.alignment_start().transpose()? else {
                        return Ok(true);
                    };

                    if align_start > fetch_end {
                        return Ok(false);
                    }

                    let Some(align_end) = rec.alignment_end_fast().transpose()? else {
                        return Ok(true);
                    };

                    if align_end >= fetch_start {
                        f(rec)?;
                    }

                    Ok(true)
                },
            )?;

            if !keep_going {
                break;
            }
        }

        Ok(())
    }
}

fn discover_bai_path(bam_path: &Path) -> Option<PathBuf> {
    let p1 = bam_path.with_added_extension("bai");
    if p1.exists() {
        return Some(p1);
    }
    let p2 = bam_path.with_extension("bai");
    if p2.exists() {
        return Some(p2);
    }
    None
}
