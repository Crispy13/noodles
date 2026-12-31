//! High-level Rayon-backed parallel BAM reader (`ParallelReader`).

use std::{
    collections::VecDeque,
    fmt,
    fs::File,
    io,
    path::{Path, PathBuf},
    sync::{
        Arc, Mutex, PoisonError,
        atomic::{AtomicUsize, Ordering},
        mpsc,
    },
};

use noodles_bam::{self as bam, Index as BamIndex, RecordRef, bai};
use noodles_bgzf::VirtualPosition;
use noodles_core::{Position, Region};
use noodles_csi::{
    self as csi,
    binning_index::{BinningIndex as _, index::reference_sequence::bin::Chunk},
};
use noodles_sam::{self as sam, alignment::record::Flags};
use rayon::prelude::*;

use crate::{
    ParRecords, Query, RawRecord,
    bgzf::INLINE_SPAN_BYTES,
    block_stream::{
        BlockSource, BlockStream, COMP_READAHEAD_BYTES, IoMode, ReadAt, ReadAtCursor, RecExt,
        SMALL_SEEK_READAHEAD_BYTES,
    },
    ext::alignment_span_fast_raw,
    filter::RecordFilter,
    ordered::{run_ordered_bounded, run_ordered_bounded_checked},
    passthrough::{BamBlockPacker, BufPool},
    pileup::{
        AdmitCtx, LocalPileupEngine, PileupColumn, PileupConfig, PileupEngine,
        checkout_local_pileup_engine,
    },
    planner::{
        ByteChunk, PlanConfig, RegionTask, WindowTask, find_unmapped_start_vpos,
        plan_regions_for_sites_with_filter, plan_regions_with_filter, plan_sites_for_pileup,
        plan_whole_file_with_tail_sync, plan_windows_all, plan_windows_for_pileup_segs,
        resolve_closed_region, sum_chunk_comp_bytes,
    },
    progress::{CancelToken, CancelWatch, Progress},
    raw_record::BamRecordDecoder,
    stream_reader::{JobResult, spawn_catching, wait_pool_job},
    sync::{ChunkResults, PieceSplitter, plan_unindexed_range},
    unindexed_jobs::{JobSizer, UnindexedJob, UnindexedJobs, range_bytes},
    writer::{ParallelWriter, parse_compression_level},
};

enum ReaderInput {
    Path(PathBuf),
    /// An open file, read by position only (it never moves the file offset on Unix).
    File(Arc<File>),
    Source(Arc<dyn ReadAt>),
}

impl fmt::Debug for ReaderInput {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Path(path) => f.debug_tuple("Path").field(path).finish(),
            Self::File(_) => f.debug_tuple("File").finish_non_exhaustive(),
            Self::Source(src) => f
                .debug_struct("Source")
                .field("len", &src.len())
                .finish_non_exhaustive(),
        }
    }
}

/// Builder for configuring a [`ParallelReader`].
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, PileupConfig, PlanConfig, RecordFilter};
///
/// let reader = ParallelReader::builder("sample.bam")
///     .threads(8) // a private pool; omit it to use the global rayon pool
///     .filter(RecordFilter::mapped_primary().min_mapq(20))
///     .plan_config(PlanConfig::default().with_target_chunk_bytes(1 << 20))
///     .pileup_config(PileupConfig::default().with_min_base_quality(20))
///     .build()?;
/// # let _ = reader;
/// # Ok::<_, std::io::Error>(())
/// ```
#[must_use = "a builder does nothing until it is built"]
#[derive(Debug)]
pub struct ParallelReaderBuilder {
    input: ReaderInput,
    index: Option<Arc<BamIndex>>,
    ignore_index: bool,
    threads: Option<usize>,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
    verify_crc: bool,
    io_mode: IoMode,
    filter: RecordFilter,
    plan_config: PlanConfig,
    pileup_config: PileupConfig,
    cancel_token: Option<CancelToken>,
    progress: Option<Arc<Progress>>,
}

impl ParallelReaderBuilder {
    /// Creates a builder for the BAM file at `path` (auto-discovers `.bai` or `.csi` next to it;
    /// a file without an index opens too, and the calls that need an index return `NotFound`).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReaderBuilder;
    ///
    /// // Same as `ParallelReader::builder("sample.bam")`.
    /// let reader = ParallelReaderBuilder::new("sample.bam").build()?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn new<P: Into<PathBuf>>(path: P) -> Self {
        Self {
            input: ReaderInput::Path(path.into()),
            index: None,
            ignore_index: false,
            threads: None,
            thread_pool: None,
            verify_crc: true,
            io_mode: IoMode::Pread,
            filter: RecordFilter::all(),
            plan_config: PlanConfig::default(),
            pileup_config: PileupConfig::default(),
            cancel_token: None,
            progress: None,
        }
    }

    /// Creates a builder from an open file. The file is read by position, so on Unix the shared
    /// file offset of `file` (and of every handle cloned from it) never moves. No index is
    /// discovered, as there is no path: supply [`Self::index`] for the calls that need one.
    pub(crate) fn from_file(file: Arc<File>) -> Self {
        let mut builder = Self::new(PathBuf::new());
        builder.input = ReaderInput::File(file);
        builder
    }

    /// Creates a builder from a pluggable [`ReadAt`] source (supply `.index(...)` for the calls that
    /// need an index: regions, windows, pileups and unmapped reads).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use noodles_bam_par::{Index, ParallelReaderBuilder, bai};
    ///
    /// // Any `ReadAt` works (here the bytes of the file in memory); give it the index yourself.
    /// let bytes = std::fs::read("sample.bam")?;
    /// let index = bai::fs::read("sample.bam.bai")?;
    ///
    /// let reader = ParallelReaderBuilder::from_source(Arc::new(bytes))
    ///     .index(Arc::new(Index::Bai(index)))
    ///     .build()?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_source(source: Arc<dyn ReadAt>) -> Self {
        Self {
            input: ReaderInput::Source(source),
            index: None,
            ignore_index: false,
            threads: None,
            thread_pool: None,
            verify_crc: true,
            io_mode: IoMode::Pread,
            filter: RecordFilter::all(),
            plan_config: PlanConfig::default(),
            pileup_config: PileupConfig::default(),
            cancel_token: None,
            progress: None,
        }
    }

    /// Supplies a pre-loaded unified [`noodles_bam::Index`] (`.bai` or `.csi`).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use noodles_bam_par::{Index, ParallelReader, bai};
    ///
    /// // Load the index once and share it between readers of the same file.
    /// let index = Arc::new(Index::Bai(bai::fs::read("sample.bam.bai")?));
    /// let reader = ParallelReader::builder("sample.bam").index(index).build()?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn index(mut self, index: Arc<BamIndex>) -> Self {
        self.index = Some(index);
        self
    }

    /// Convenience helper to supply a pre-loaded [`bai::Index`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use noodles_bam_par::{ParallelReader, bai};
    ///
    /// let index = Arc::new(bai::fs::read("sample.bam.bai")?);
    /// let reader = ParallelReader::builder("sample.bam").bai_index(index).build()?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn bai_index(mut self, index: Arc<bai::Index>) -> Self {
        let inner = match Arc::try_unwrap(index) {
            Ok(owned) => owned,
            Err(shared) => (*shared).clone(),
        };
        self.index = Some(Arc::new(BamIndex::Bai(inner)));
        self
    }

    /// Enables whole-file parallel scanning without a `.bai`/`.csi` index.
    ///
    /// This is no longer needed: a reader opens without an index whether or not this is set, and
    /// the calls that need an index (regions, windows, pileups and unmapped reads) return
    /// `NotFound` when there is none. It is kept so that existing code compiles and behaves as
    /// before. Unsorted BAM files are supported by the whole-file scans.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// // Has no effect: a file without an index opens anyway.
    /// let reader = ParallelReader::builder("unsorted.bam").allow_unindexed(true).build()?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn allow_unindexed(self, _allow: bool) -> Self {
        self
    }

    /// Ignores any on-disk index and forces speculative record-boundary sync.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// // Do not load `sample.bam.bai`: only the whole-file calls are available.
    /// let reader = ParallelReader::builder("sample.bam").ignore_index(true).build()?;
    /// assert!(reader.index().is_none());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn ignore_index(mut self, ignore: bool) -> Self {
        self.ignore_index = ignore;
        self
    }

    /// Sets the number of Rayon worker threads by creating a dedicated thread pool for this reader
    /// (uses the global or enclosing caller pool if unset).
    ///
    /// Note: when processing many BAMs concurrently inside one caller pool, omit `.threads(...)` or
    /// share one pool via [`Self::thread_pool`] instead of creating one pool per BAM.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::builder("sample.bam").threads(4).build()?;
    /// let n = reader.records().count();
    /// # let _ = n;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads.max(1));
        self.thread_pool = None;
        self
    }

    /// Attaches a caller-managed shared [`rayon::ThreadPool`] to this reader so planning and
    /// execution share workers across multiple BAMs without spawning per-reader OS thread pools.
    ///
    /// A caller that is itself a worker of a *different* pool blocks while it waits for this
    /// reader's pool: producers that run Rayon work on that other pool (for example `par_iter`
    /// inside a `par_chunks_ordered` producer) can deadlock if it has a single thread. Use one
    /// shared pool, or make sure the other pool has a thread to spare.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use noodles_bam_par::{ParallelReader, rayon::ThreadPoolBuilder};
    ///
    /// // One pool for many readers.
    /// let pool = Arc::new(ThreadPoolBuilder::new().num_threads(8).build()?);
    /// let tumor = ParallelReader::builder("tumor.bam").thread_pool(Arc::clone(&pool)).build()?;
    /// let normal = ParallelReader::builder("normal.bam").thread_pool(pool).build()?;
    /// # let _ = (tumor, normal);
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.thread_pool = Some(pool);
        self.threads = None;
        self
    }

    /// Enables or disables per-block BGZF CRC32 verification (default: `true`).
    ///
    /// Keep `true` in production to preserve end-to-end decompression integrity checks.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// // The default is `true`. Turn it off only for data that you have checked another way.
    /// let reader = ParallelReader::builder("sample.bam").verify_crc(false).build()?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn verify_crc(mut self, verify: bool) -> Self {
        self.verify_crc = verify;
        self
    }

    /// Configures compressed file I/O mode ([`IoMode::Pread`] default, or [`IoMode::Mmap`]).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{IoMode, ParallelReader};
    ///
    /// let reader = ParallelReader::builder("sample.bam").io_mode(IoMode::Mmap).build()?;
    /// assert_eq!(reader.io_mode(), IoMode::Mmap);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn io_mode(mut self, io_mode: IoMode) -> Self {
        self.io_mode = io_mode;
        self
    }

    /// Pushes a 32-byte raw BAM header [`RecordFilter`] down into every worker's [`BlockStream`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RecordFilter};
    ///
    /// // Every read and pileup call of the reader sees only these records.
    /// let reader = ParallelReader::builder("sample.bam")
    ///     .filter(RecordFilter::mapped_primary().min_mapq(30))
    ///     .build()?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn filter(mut self, filter: RecordFilter) -> Self {
        self.filter = filter;
        self
    }

    /// Sets partitioning and coalescing parameters.
    ///
    /// See the example on [`ParallelReaderBuilder`] and [`PlanConfig`].
    pub fn plan_config(mut self, config: PlanConfig) -> Self {
        self.plan_config = config;
        self
    }

    /// Sets the default [`PileupConfig`] used by [`ParallelReader::par_pileup`],
    /// [`ParallelReader::par_pileup_map`], [`ParallelReader::par_pileup_filter_map`],
    /// and [`ParallelReader::par_pileup_reduce`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PileupConfig};
    ///
    /// let reader = ParallelReader::builder("sample.bam")
    ///     .pileup_config(PileupConfig::default().with_min_base_quality(20))
    ///     .build()?;
    /// let region = "chr20:1-1000".parse()?;
    ///
    /// // `pileup` starts from the config of the reader.
    /// let columns = reader.pileup(&region).map(|col| Ok(col.depth()))?;
    /// # let _ = columns;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn pileup_config(mut self, config: PileupConfig) -> Self {
        self.pileup_config = config;
        self
    }

    /// Attaches a shared [`CancelToken`] checked once per BGZF block across all workers.
    ///
    /// On cancellation the ordered, writer and pull APIs report it (a strict prefix, or
    /// [`io::ErrorKind::Interrupted`]), but the unordered `par_*` APIs (`par_map_chunks`,
    /// `par_fold_records`, `par_for_each_record`, `par_fetch_regions*`, `par_windows*`,
    /// `par_unmapped*`, `par_depth*`, `par_pileup*`, ...) just stop early and may return `Ok` with
    /// an incomplete result: check [`CancelToken::is_cancelled`] afterwards, and do not
    /// [`reset`](CancelToken::reset) the token while a call is running.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{io, thread, time::Duration};
    /// use noodles_bam_par::{CancelToken, ParallelReader};
    ///
    /// let token = CancelToken::new();
    /// let reader = ParallelReader::builder("sample.bam")
    ///     .cancel_token(token.clone())
    ///     .build()?;
    ///
    /// let canceller = thread::spawn(move || {
    ///     thread::sleep(Duration::from_secs(10));
    ///     token.cancel();
    /// });
    ///
    /// // A pull iterator reports a cancel as `Interrupted`.
    /// for result in reader.records() {
    ///     match result {
    ///         Ok(_record) => {}
    ///         Err(e) if e.kind() == io::ErrorKind::Interrupted => break,
    ///         Err(e) => return Err(e),
    ///     }
    /// }
    /// # canceller.join().unwrap();
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn cancel_token(mut self, token: CancelToken) -> Self {
        self.cancel_token = Some(token);
        self
    }

    /// Attaches a shared [`Progress`] tracker updated once per BGZF block.
    ///
    /// See the example on [`Progress`].
    pub fn progress(mut self, progress: Arc<Progress>) -> Self {
        self.progress = Some(progress);
        self
    }

    /// Opens the BAM source, reads its SAM header once, optionally loads `.bai`/`.csi`, and builds [`ParallelReader`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::builder("sample.bam").threads(4).build()?;
    /// println!("{} reference sequences", reader.header().reference_sequences().len());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The file or its header cannot be read (`NotFound`, `InvalidData`, ...), or an index next to the
    /// file is damaged. A missing index is not an error.
    pub fn build(self) -> io::Result<ParallelReader> {
        let (source, file_len, header, header_end, path_for_idx) = match self.input {
            ReaderInput::Path(path) => {
                let file = Arc::new(File::open(&path)?);
                let file_len = file.metadata()?.len();
                let (header, header_end) = {
                    let hdr_file = file.try_clone()?;
                    let mut reader = bam::io::Reader::new(hdr_file);
                    let header = reader.read_header()?;
                    let header_end = reader.get_ref().virtual_position();
                    (header, header_end)
                };
                let source = BlockSource::open(file, file_len, self.io_mode)?;
                (source, file_len, header, header_end, Some(path))
            }
            ReaderInput::File(file) => {
                let file_len = file.metadata()?.len();
                let source = BlockSource::open(file, file_len, self.io_mode)?;
                let (header, header_end) = {
                    let mut bam_reader = bam::io::Reader::new(ReadAtCursor::new(source.clone()));
                    let header = bam_reader.read_header()?;
                    let header_end = bam_reader.get_ref().virtual_position();
                    (header, header_end)
                };
                (source, file_len, header, header_end, None)
            }
            ReaderInput::Source(reader) => {
                let source = BlockSource::from_custom(reader);
                let file_len = source.file_len();
                let (header, header_end) = {
                    let mut bam_reader = bam::io::Reader::new(ReadAtCursor::new(source.clone()));
                    let header = bam_reader.read_header()?;
                    let header_end = bam_reader.get_ref().virtual_position();
                    (header, header_end)
                };
                (source, file_len, header, header_end, None)
            }
        };

        // No index is not an error: the whole-file scans do not need one, and every call that does
        // returns `NotFound` that says how to get one. A damaged or unreadable index is an error.
        let index = if self.ignore_index {
            None
        } else {
            match self.index {
                Some(idx) => Some(idx),
                None => match path_for_idx {
                    Some(ref path) => discover_associated_index(path)?.map(Arc::new),
                    None => None,
                },
            }
        };

        let pool = match self.thread_pool {
            Some(pool) => Some(pool),
            None => match self.threads {
                Some(n) => Some(Arc::new(
                    rayon::ThreadPoolBuilder::new()
                        .num_threads(n)
                        .build()
                        .map_err(|e| io::Error::other(format!("rayon thread pool error: {e}")))?,
                )),
                None => None,
            },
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
            pileup_config: self.pileup_config,
            cancel_token: self.cancel_token.unwrap_or_default(),
            progress: self.progress,
            pool,
        })
    }
}

/// Multi-threaded BGZF block-parallel BAM reader supporting `.bai`, `.csi`, unindexed/unsorted sync,
/// zero-copy `RecordRefExt`, 32-byte filter pushdown, bounded ordered streaming, and multi-BAM sync.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::from_path("sample.bam")?;
///
/// // Bounded-memory ordered streaming (`max_in_flight = 16`, `|| ()` worker state init):
/// let mut total_reads = 0u64;
/// reader.par_chunks_ordered(
///     16,
///     || (),
///     |_state, stream| { // Parallel worker closure
///         let mut count = 0u64;
///         stream.for_each_record(|_rec| {
///             count += 1;
///             Ok(())
///         })?;
///         Ok(count)
///     },
///     |_chunk_idx, count| { // Sequential consumer in strict file order
///         total_reads += count;
///         Ok(())
///     },
/// )?;
///
/// // Parallel scan of the trailing unplaced-unmapped (`tid == -1`) blocks:
/// let unmapped_batches = reader.par_unmapped(|_, stream| {
///     let mut count = 0u64;
///     stream.for_each_record(|_rec| {
///         count += 1;
///         Ok(())
///     })?;
///     Ok(count)
/// })?;
/// # let _ = (total_reads, unmapped_batches);
/// # Ok::<_, std::io::Error>(())
/// ```
pub struct ParallelReader {
    source: BlockSource,
    file_len: u64,
    header: sam::Header,
    header_end: VirtualPosition,
    index: Option<Arc<BamIndex>>,
    verify_crc: bool,
    io_mode: IoMode,
    filter: RecordFilter,
    plan_config: PlanConfig,
    pileup_config: PileupConfig,
    cancel_token: CancelToken,
    progress: Option<Arc<Progress>>,
    pool: Option<Arc<rayon::ThreadPool>>,
}

impl fmt::Debug for ParallelReader {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParallelReader")
            .field("file_len", &self.file_len)
            .field("io_mode", &self.io_mode)
            .field("verify_crc", &self.verify_crc)
            .field("filter", &self.filter)
            .field("plan_config", &self.plan_config)
            .field("pileup_config", &self.pileup_config)
            .finish_non_exhaustive()
    }
}

impl ParallelReader {
    /// Opens a BAM file at `path` (auto-loads `.bai` or `.csi` if there is one) with default
    /// settings. A file without an index opens too: the whole-file scans work, and the calls that
    /// need an index return `NotFound`.
    ///
    /// Alias for [`Self::from_path`].
    ///
    /// # Performance
    ///
    /// Parses the `.bai`/`.csi` index from disk on open. Construct once and reuse the
    /// [`ParallelReader`] across all region or batch queries.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// println!("{} reference sequences", reader.header().reference_sequences().len());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn open<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        Self::from_path(path)
    }

    /// Opens a BAM file at `path` (auto-loads `.bai` or `.csi` if there is one) with default
    /// settings. A file without an index opens too: the whole-file scans work, and the calls that
    /// need an index return `NotFound`.
    ///
    /// # Performance
    ///
    /// Parses the `.bai`/`.csi` index from disk on open. Construct once and reuse the
    /// [`ParallelReader`] across all region or batch queries.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::from_path("sample.bam")?;
    /// assert!(reader.index().is_some()); // `sample.bam.bai` or `sample.bam.csi` was found
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_path<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        ParallelReaderBuilder::new(path.as_ref()).build()
    }

    /// Opens an indexed or unindexed (even unsorted) BAM file for whole-file parallel scanning.
    ///
    /// This is no longer needed: [`Self::from_path`] opens a file without an index as well.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::from_path_unindexed("unsorted.bam")?;
    /// let n = reader.records().count();
    /// # let _ = n;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_path_unindexed<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        ParallelReaderBuilder::new(path.as_ref()).build()
    }

    /// Creates a [`ParallelReader`] over a pluggable [`ReadAt`] source with an explicit index.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use noodles_bam_par::{Index, ParallelReader, bai};
    ///
    /// let bytes = std::fs::read("sample.bam")?; // `Vec<u8>` implements `ReadAt`
    /// let index = Arc::new(Index::Bai(bai::fs::read("sample.bam.bai")?));
    ///
    /// let reader = ParallelReader::from_source(Arc::new(bytes), index)?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_source(source: Arc<dyn ReadAt>, index: Arc<BamIndex>) -> io::Result<Self> {
        ParallelReaderBuilder::from_source(source)
            .index(index)
            .build()
    }

    /// Creates an unindexed [`ParallelReader`] over a pluggable [`ReadAt`] source for whole-stream
    /// scans.
    ///
    /// This is no longer needed: a reader built by [`ParallelReaderBuilder::from_source`] without
    /// an index opens as well.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let bytes = std::fs::read("sample.bam")?;
    /// let reader = ParallelReader::from_source_unindexed(Arc::new(bytes))?;
    /// let n = reader.records().count();
    /// # let _ = n;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_source_unindexed(source: Arc<dyn ReadAt>) -> io::Result<Self> {
        ParallelReaderBuilder::from_source(source).build()
    }

    /// Returns a [`ParallelReaderBuilder`].
    ///
    /// See the example on [`ParallelReaderBuilder`].
    pub fn builder<P: Into<PathBuf>>(path: P) -> ParallelReaderBuilder {
        ParallelReaderBuilder::new(path)
    }

    /// Returns the parsed SAM header.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// for (name, map) in reader.header().reference_sequences() {
    ///     println!("{name}: {} bp", map.length());
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// The other getters (`index`, `bai_index`, `header_end`, `io_mode`, `filter`, `plan_config`,
    /// `pileup_config`, `cancel_token`, `progress`) return what the builder was given:
    ///
    /// ```no_run
    /// use noodles_bam_par::{IoMode, ParallelReader, RecordFilter};
    ///
    /// let reader = ParallelReader::builder("sample.bam")
    ///     .filter(RecordFilter::mapped_primary())
    ///     .build()?;
    ///
    /// assert_eq!(reader.io_mode(), IoMode::Pread);
    /// assert_eq!(reader.filter(), RecordFilter::mapped_primary());
    /// assert!(reader.index().is_some());
    /// assert!(reader.progress().is_none());
    /// assert!(!reader.cancel_token().is_cancelled());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn header(&self) -> &sam::Header {
        &self.header
    }

    /// Returns the loaded `.bai`/`.csi` unified [`noodles_bam::Index`], if available.
    ///
    /// See the second example on [`ParallelReader::header`].
    pub fn index(&self) -> Option<&BamIndex> {
        self.index.as_deref()
    }

    /// Returns the inner `.bai` index if a `.bai` index was loaded.
    ///
    /// See the second example on [`ParallelReader::header`]. It is `Some` only for a `.bai`; use
    /// [`ParallelReader::index`] for a `.bai` or a `.csi`.
    pub fn bai_index(&self) -> Option<&bai::Index> {
        match self.index.as_deref() {
            Some(BamIndex::Bai(idx)) => Some(idx),
            _ => None,
        }
    }

    /// Returns the exact uncompressed-stream start position after the BAM header.
    ///
    /// See the second example on [`ParallelReader::header`]. It is the position of the first record,
    /// which [`plan_whole_file`](crate::plan_whole_file) and [`BlockStream`] take.
    pub fn header_end(&self) -> VirtualPosition {
        self.header_end
    }

    /// Returns the active [`IoMode`].
    ///
    /// See the second example on [`ParallelReader::header`].
    pub fn io_mode(&self) -> IoMode {
        self.io_mode
    }

    /// Returns the active [`RecordFilter`].
    ///
    /// See the second example on [`ParallelReader::header`].
    pub fn filter(&self) -> RecordFilter {
        self.filter
    }

    /// Returns the active [`PlanConfig`].
    ///
    /// See the second example on [`ParallelReader::header`].
    pub fn plan_config(&self) -> PlanConfig {
        self.plan_config
    }

    /// Returns the active default [`PileupConfig`].
    ///
    /// See the second example on [`ParallelReader::header`].
    pub fn pileup_config(&self) -> PileupConfig {
        self.pileup_config
    }

    /// Returns the reader's cooperative [`CancelToken`].
    ///
    /// See the second example on [`ParallelReader::header`] and the example on [`CancelToken`].
    pub fn cancel_token(&self) -> &CancelToken {
        &self.cancel_token
    }

    /// Returns the attached [`Progress`] tracker, if any.
    ///
    /// See the second example on [`ParallelReader::header`] and the example on [`Progress`].
    pub fn progress(&self) -> Option<&Arc<Progress>> {
        self.progress.as_ref()
    }

    #[inline]
    pub(crate) fn index_arc(&self) -> Option<&Arc<BamIndex>> {
        self.index.as_ref()
    }

    #[inline]
    pub(crate) fn source_ref(&self) -> &BlockSource {
        &self.source
    }

    #[inline]
    pub(crate) fn pool_ref(&self) -> Option<&rayon::ThreadPool> {
        self.pool.as_deref()
    }

    #[inline]
    pub(crate) fn excludes_unmapped(&self) -> bool {
        (self.filter.exclude_flags & Flags::UNMAPPED.bits()) != 0
    }

    #[cfg(test)]
    pub(crate) fn make_worker_stream(
        &self,
        call_cancel: Option<&CancelToken>,
    ) -> io::Result<BlockStream> {
        BlockStream::from_source(
            self.source.clone(),
            self.verify_crc,
            self.filter,
            Some(self.cancel_token.clone()),
            call_cancel.cloned(),
            self.progress.clone(),
        )
    }

    pub(crate) fn checkout_stream(
        &self,
        call_cancel: Option<&CancelToken>,
    ) -> io::Result<BlockStream> {
        BlockStream::checkout_from_tls(
            self.source.clone(),
            self.verify_crc,
            self.filter,
            self.header.reference_sequences().len(),
            Some(self.cancel_token.clone()),
            call_cancel.cloned(),
            self.progress.clone(),
        )
    }

    fn pool_num_threads(&self) -> usize {
        self.pool
            .as_deref()
            .map_or_else(
                rayon::current_num_threads,
                rayon::ThreadPool::current_num_threads,
            )
            .max(1)
    }

    fn adaptive_min_tasks(&self) -> Option<usize> {
        let t = self.pool_num_threads();
        (t > 1).then_some(t.saturating_mul(2))
    }

    /// Inspects how [`Self::par_fetch_regions`] plans `regions` with this reader's active
    /// [`PlanConfig`], [`RecordFilter`], and Rayon thread count (pass result to [`crate::PlanStats::from_region_tasks`]).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PlanStats};
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:1-1000000".parse()?, "chr21:1-500000".parse()?];
    ///
    /// let tasks = reader.plan_regions(&regions)?;
    /// let stats = PlanStats::from_region_tasks(&tasks);
    /// println!("{} tasks, {} targets", stats.task_count, stats.target_count);
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn plan_regions(&self, regions: &[Region]) -> io::Result<Vec<RegionTask>> {
        let index = self.require_index()?;
        let (tasks, _) = self.install(|| {
            plan_regions_with_filter(
                &self.header,
                index,
                regions,
                self.plan_config,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        Ok(tasks)
    }

    /// Inspects how [`Self::par_pileup_sites`] plans `sites` with this reader's active
    /// [`PlanConfig`], [`RecordFilter`], and Rayon thread count (pass result to [`crate::PlanStats::from_region_tasks`]).
    /// Tasks without index data are listed only when the reader's [`Self::pileup_config`] keeps
    /// empty columns (`skip_empty == false`), as `par_pileup_sites` does with that config.
    ///
    /// [`Self::par_pileup_sites`] uses the same plan except that the internal byte-balanced
    /// splits of sites spanning several index leaves are shifted `1024` bp into their leaf.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let sites: Vec<Region> = vec!["chr20:100000-100000".parse()?, "chr20:250000-250000".parse()?];
    ///
    /// for task in reader.plan_sites(&sites)? {
    ///     println!("task {}: {} sites", task.task_index, task.targets.len());
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn plan_sites(&self, sites: &[Region]) -> io::Result<Vec<RegionTask>> {
        let index = self.require_index()?;
        let (tasks, _) = self.install(|| {
            plan_regions_for_sites_with_filter(
                &self.header,
                index,
                sites,
                self.plan_config,
                self.excludes_unmapped(),
                !self.pileup_config.skip_empty,
                self.adaptive_min_tasks(),
            )
        })?;
        Ok(tasks)
    }

    /// Inspects how [`Self::par_windows`] plans `regions` with this reader's active [`PlanConfig`]
    /// and [`RecordFilter`] (pass result to [`crate::PlanStats::from_window_tasks`]). Like
    /// `par_windows`, it leaves out windows with no index data, whatever the reader's
    /// [`PileupConfig::skip_empty`].
    ///
    /// [`Self::par_pileup_windows`] and the other pileup APIs use the same plan except that
    /// internal byte-balanced boundaries are shifted `1024` bp into their index leaf (see
    /// [`Self::par_pileup_windows`]).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PlanConfig, PlanStats};
    ///
    /// let reader = ParallelReader::builder("sample.bam")
    ///     .plan_config(PlanConfig::default().with_max_window_bp(1_000_000))
    ///     .build()?;
    ///
    /// let windows = reader.plan_windows(None)?; // all reference sequences
    /// let stats = PlanStats::from_window_tasks(&windows);
    /// println!("{} windows, {} compressed bytes", stats.task_count, stats.total_estimated_comp_bytes);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn plan_windows(&self, regions: Option<&[Region]>) -> io::Result<Vec<WindowTask>> {
        let index = self.require_index()?;
        let (windows, _) = self.install(|| {
            plan_windows_all(
                &self.header,
                index,
                regions,
                self.plan_config,
                false,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        Ok(windows)
    }

    fn worker_count(&self, len: usize) -> usize {
        if len == 0 {
            return 0;
        }
        self.pool_num_threads().min(len).max(1)
    }

    #[allow(clippy::too_many_arguments)]
    fn run_pooled_workers<W, R, Init, RunTask, Finish>(
        &self,
        len: usize,
        single_prefix: usize,
        init: &Init,
        with_engine: bool,
        call_cancel: &CancelToken,
        run_task: RunTask,
        finish: Finish,
    ) -> io::Result<Vec<R>>
    where
        R: Send,
        Init: Fn() -> W + Sync,
        RunTask:
            Fn(&mut W, Option<&mut PileupEngine>, &mut BlockStream, usize) -> io::Result<()> + Sync,
        Finish: Fn(W) -> R + Sync,
    {
        if len == 0 {
            return Ok(Vec::new());
        }
        let n_workers = self.worker_count(len);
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

        let per_worker = self.install(|| {
            (0..n_workers)
                .into_par_iter()
                .map(|_| -> io::Result<Option<R>> {
                    if self.cancel_token.is_cancelled() || call_cancel.is_cancelled() {
                        return Ok(None);
                    }
                    let Some((mut start, mut end)) = claim_slice() else {
                        return Ok(None);
                    };
                    let mut stream = self.checkout_stream(Some(call_cancel))?;
                    let mut engine_guard = with_engine.then(checkout_local_pileup_engine);
                    let mut state = init();
                    loop {
                        for idx in start..end {
                            if call_cancel.is_cancelled() {
                                break;
                            }
                            if let Err(e) = run_task(
                                &mut state,
                                engine_guard.as_mut().map(LocalPileupEngine::get_mut),
                                &mut stream,
                                idx,
                            ) {
                                call_cancel.cancel();
                                return Err(e);
                            }
                        }
                        if self.cancel_token.is_cancelled() || call_cancel.is_cancelled() {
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
        })?;

        Ok(per_worker.into_iter().flatten().collect())
    }

    #[allow(clippy::too_many_arguments)]
    fn run_pooled_tasks<T, Init, Work, RunTask>(
        &self,
        len: usize,
        single_prefix: usize,
        init: &Init,
        with_engine: bool,
        call_cancel: &CancelToken,
        run_task: RunTask,
    ) -> io::Result<Vec<(usize, T)>>
    where
        T: Send,
        Init: Fn() -> Work + Sync,
        RunTask: Fn(
                &mut Work,
                Option<&mut PileupEngine>,
                &mut BlockStream,
                usize,
            ) -> io::Result<(usize, T)>
            + Sync,
    {
        let per_worker = self.run_pooled_workers(
            len,
            single_prefix,
            &|| (init(), Vec::new()),
            with_engine,
            call_cancel,
            |(state, local), engine, stream, idx| {
                let item = run_task(state, engine, stream, idx)?;
                local.push(item);
                Ok(())
            },
            |(_, local)| local,
        )?;

        let total: usize = per_worker.iter().map(Vec::len).sum();
        let mut out = Vec::with_capacity(total);
        for mut part in per_worker {
            out.append(&mut part);
        }
        Ok(out)
    }

    /// The chunks of the calls that keep one result per chunk until the end, largest first.
    pub(crate) fn plan_whole_file_chunks(
        &self,
        cancel: &CancelToken,
    ) -> io::Result<Vec<ByteChunk>> {
        self.plan_file_chunks(ChunkResults::Kept, cancel)
    }

    /// The chunks of a read of the whole file for `results`, largest first.
    fn plan_file_chunks(
        &self,
        results: ChunkResults,
        cancel: &CancelToken,
    ) -> io::Result<Vec<ByteChunk>> {
        let eof_c = self.file_len.min((1u64 << 48) - 1);
        let eof_vpos = VirtualPosition::new(eof_c, 0).unwrap_or(VirtualPosition::MAX);

        self.install(|| match &self.index {
            Some(idx) => plan_whole_file_with_tail_sync(
                &self.header,
                self.header_end,
                &self.source,
                idx,
                self.verify_crc,
                self.plan_config,
                results,
                Some(cancel),
            ),
            None => plan_unindexed_range(
                &self.header,
                self.header_end,
                eof_vpos,
                &self.source,
                self.verify_crc,
                self.plan_config,
                results,
                Some(cancel),
            ),
        })
    }

    /// Processes all BAM records across balanced whole-file chunks in parallel, returning
    /// per-chunk results sorted in deterministic file order.
    ///
    /// All results are in memory at the end. A file without an index is cut into at most 512
    /// chunks, so they are large in a large file (see [`PlanConfig::target_chunk_bytes`]). If `f`
    /// collects much data per chunk, use [`Self::par_chunks_ordered`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // One value per chunk, in file order. The number of chunks depends on the file and the threads.
    /// let per_chunk: Vec<u64> = reader.par_map_chunks(|_chunk_index, stream| {
    ///     let mut n = 0u64;
    ///     stream.for_each_record(|_rec| {
    ///         n += 1;
    ///         Ok(())
    ///     })?;
    ///     Ok(n)
    /// })?;
    /// let total: u64 = per_chunk.iter().sum();
    /// # let _ = total;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_map_chunks<T, F>(&self, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(usize, &mut ChunkStream<'_>) -> io::Result<T> + Sync,
    {
        self.par_map_chunks_with(|| (), |_, idx, cs| f(idx, cs))
    }

    /// Like [`Self::par_map_chunks`], keeping one reusable worker-local state `S` per Rayon thread.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RecordRefExt};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // `Vec::new` makes one scratch buffer per thread, which every chunk of that thread reuses.
    /// let gc: Vec<u64> = reader.par_map_chunks_with(Vec::new, |seq: &mut Vec<u8>, _chunk_index, stream| {
    ///     let mut n = 0u64;
    ///     stream.for_each_record(|rec| {
    ///         rec.decode_sequence_into(seq);
    ///         n += seq.iter().filter(|&&b| b == b'G' || b == b'C').count() as u64;
    ///         Ok(())
    ///     })?;
    ///     Ok(n)
    /// })?;
    /// # let _ = gc;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_map_chunks_with<S, T, Init, F>(&self, init: Init, f: F) -> io::Result<Vec<T>>
    where
        S: Send,
        T: Send,
        Init: Fn() -> S + Sync,
        F: Fn(&mut S, usize, &mut ChunkStream<'_>) -> io::Result<T> + Sync,
    {
        self.source.advise_sequential();
        let chunks = self.plan_whole_file_chunks(&self.cancel_token)?;
        let call_cancel = CancelToken::new();
        let mut results = self.run_pooled_tasks(
            chunks.len(),
            chunks.len(),
            &init,
            false,
            &call_cancel,
            |state, _, stream, i| {
                let chunk = chunks[i];
                let mut cs = ChunkStream { stream, chunk };
                let val = f(state, chunk.chunk_index, &mut cs)?;
                Ok((chunk.chunk_index, val))
            },
        )?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Streams all BAM records across balanced whole-file chunks in parallel.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::atomic::{AtomicU64, Ordering};
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let total = AtomicU64::new(0);
    ///
    /// reader.par_for_each_chunk(|_chunk_index, stream| {
    ///     let mut n = 0u64;
    ///     stream.for_each_record(|_rec| {
    ///         n += 1;
    ///         Ok(())
    ///     })?;
    ///     total.fetch_add(n, Ordering::Relaxed);
    ///     Ok(())
    /// })?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_for_each_chunk<F>(&self, f: F) -> io::Result<()>
    where
        F: Fn(usize, &mut ChunkStream<'_>) -> io::Result<()> + Sync,
    {
        let _ = self.par_map_chunks(f)?;
        Ok(())
    }

    /// Visits every matching BAM record in the file in parallel across balanced chunks.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::atomic::{AtomicU64, Ordering};
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let bases = AtomicU64::new(0);
    ///
    /// // The closure runs on every thread, in no fixed order.
    /// reader.par_for_each_record(|rec| {
    ///     bases.fetch_add(rec.sequence().len() as u64, Ordering::Relaxed);
    ///     Ok(())
    /// })?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_for_each_record<F>(&self, f: F) -> io::Result<()>
    where
        F: Fn(RecordRef<'_>) -> io::Result<()> + Sync,
    {
        self.par_for_each_chunk(|_, stream| stream.for_each_record(&f))
    }

    /// Folds matching BAM records per whole-file chunk in parallel, returning chunk accumulators
    /// in deterministic file order.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // One counter per chunk, in file order. Merge them yourself.
    /// let per_chunk = reader.par_fold_records(|| 0u64, |n, _rec| {
    ///     *n += 1;
    ///     Ok(())
    /// })?;
    /// let total: u64 = per_chunk.iter().sum();
    /// # let _ = total;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_fold_records<T, Init, F>(&self, init: Init, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        F: Fn(&mut T, RecordRef<'_>) -> io::Result<()> + Sync,
    {
        self.par_map_chunks(|_, stream| {
            let mut acc = init();
            stream.for_each_record(|rec| f(&mut acc, rec))?;
            Ok(acc)
        })
    }

    /// Filters and maps matching BAM records across the whole file in parallel, returning kept
    /// items in deterministic file order.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // The alignment start of every record with a long sequence, in file order.
    /// let starts = reader.par_filter_map_records(|rec| {
    ///     if rec.sequence().len() < 150 {
    ///         return Ok(None);
    ///     }
    ///     Ok(rec.alignment_start().transpose()?)
    /// })?;
    /// # let _ = starts;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_filter_map_records<T, F>(&self, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(RecordRef<'_>) -> io::Result<Option<T>> + Sync,
    {
        let parts = self.par_fold_records(Vec::new, |acc, rec| {
            if let Some(item) = f(rec)? {
                acc.push(item);
            }
            Ok(())
        })?;
        Ok(flatten_window_vecs(parts))
    }

    /// Folds matching BAM records per chunk in parallel and reduces chunk accumulators in
    /// deterministic file order into a single `T` (returns `init()` if empty).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// let bases = reader.par_reduce_records(
    ///     || 0u64,
    ///     |acc, rec| {
    ///         *acc += rec.sequence().len() as u64;
    ///         Ok(())
    ///     },
    ///     |a, b| a + b,
    /// )?;
    /// # let _ = bases;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_reduce_records<T, Init, Fold, Reduce>(
        &self,
        init: Init,
        fold: Fold,
        reduce: Reduce,
    ) -> io::Result<T>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        Fold: Fn(&mut T, RecordRef<'_>) -> io::Result<()> + Sync,
        Reduce: FnMut(T, T) -> T,
    {
        let parts = self.par_fold_records(&init, fold)?;
        Ok(parts.into_iter().reduce(reduce).unwrap_or_else(init))
    }

    /// Visits every matching record overlapping a single `region` in parallel (deduplicated across
    /// hotspot sub-tiles).
    ///
    /// # Performance
    ///
    /// Intended for a single large region. If you have many small regions or VCF batches, do **not**
    /// call this in a loop — pass all regions once to [`Self::par_fetch_regions`] to amortize
    /// worker setup and coalesce overlapping BGZF blocks.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::atomic::{AtomicU64, Ordering};
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-10000000".parse()?;
    /// let n = AtomicU64::new(0);
    ///
    /// reader.par_query(&region, |_rec| {
    ///     n.fetch_add(1, Ordering::Relaxed);
    ///     Ok(())
    /// })?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_query<F>(&self, region: &Region, f: F) -> io::Result<()>
    where
        F: Fn(RecordRef<'_>) -> io::Result<()> + Sync,
    {
        let _ = self.par_fetch_regions(std::slice::from_ref(region), |_task, stream| {
            stream.for_each_raw_record(|_orig_idx, raw, _rec| {
                let rec = RecordRef::new(raw).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "truncated BAM record")
                })?;
                f(rec)
            })
        })?;
        Ok(())
    }

    /// Folds matching records overlapping a single `region` in parallel, returning per-task
    /// accumulators in deterministic genomic order.
    ///
    /// # Performance
    ///
    /// Intended for a single large region. For many small regions or VCF batches, pass the full
    /// `&[Region]` slice once to [`Self::par_fetch_regions`] instead of looping.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-10000000".parse()?;
    ///
    /// // One counter per task, in genomic order.
    /// let per_task = reader.par_query_fold(&region, || 0u64, |n, _rec| {
    ///     *n += 1;
    ///     Ok(())
    /// })?;
    /// let total: u64 = per_task.iter().sum();
    /// # let _ = total;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_query_fold<T, Init, F>(
        &self,
        region: &Region,
        init: Init,
        f: F,
    ) -> io::Result<Vec<T>>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        F: Fn(&mut T, RecordRef<'_>) -> io::Result<()> + Sync,
    {
        self.par_fetch_regions(std::slice::from_ref(region), |_task, stream| {
            let mut acc = init();
            stream.for_each_raw_record(|_orig_idx, raw, _rec| {
                let rec = RecordRef::new(raw).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "truncated BAM record")
                })?;
                f(&mut acc, rec)
            })?;
            Ok(acc)
        })
    }

    /// Filters and maps matching records overlapping `region` in parallel, returning kept items
    /// in deterministic genomic order.
    ///
    /// # Performance
    ///
    /// Intended for a single large region. For many small regions or VCF batches, pass `&[Region]`
    /// once to [`Self::par_fetch_regions`] instead of calling this in a loop.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-10000000".parse()?;
    ///
    /// let starts = reader.par_query_filter_map(&region, |rec| Ok(rec.alignment_start().transpose()?))?;
    /// # let _ = starts;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_query_filter_map<T, F>(&self, region: &Region, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(RecordRef<'_>) -> io::Result<Option<T>> + Sync,
    {
        let parts = self.par_query_fold(region, Vec::new, |acc, rec| {
            if let Some(item) = f(rec)? {
                acc.push(item);
            }
            Ok(())
        })?;
        Ok(flatten_window_vecs(parts))
    }

    /// Folds matching records overlapping `region` per task in parallel and reduces task
    /// accumulators in deterministic genomic order into a single `T` (returns `init()` if empty).
    ///
    /// # Performance
    ///
    /// Intended for a single large region. For many small regions or VCF batches, pass `&[Region]`
    /// once to [`Self::par_fetch_regions`] instead of calling this in a loop.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-10000000".parse()?;
    ///
    /// let n = reader.par_query_reduce(&region, || 0u64, |n, _rec| { *n += 1; Ok(()) }, |a, b| a + b)?;
    /// # let _ = n;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_query_reduce<T, Init, Fold, Reduce>(
        &self,
        region: &Region,
        init: Init,
        fold: Fold,
        reduce: Reduce,
    ) -> io::Result<T>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        Fold: Fn(&mut T, RecordRef<'_>) -> io::Result<()> + Sync,
        Reduce: FnMut(T, T) -> T,
    {
        let parts = self.par_query_fold(region, &init, fold)?;
        Ok(parts.into_iter().reduce(reduce).unwrap_or_else(init))
    }

    /// Computes per-base CIGAR-aware read depth (`M`, `=`, `X` ops; `D`/`N` skipped) across
    /// byte-balanced windows in parallel, reusing one `Vec<u32>` buffer per Rayon worker thread.
    ///
    /// Honors the reader's configured [`RecordFilter`] (to match `noodles_util::alignment::iter::Depth`
    /// / `samtools depth`, exclude `UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE`).
    /// Placed-unmapped reads that carry a CIGAR are counted unless `UNMAPPED` is excluded (a pileup
    /// always skips them). `CG:B,I` long CIGARs are honoured.
    ///
    /// Applies no [`PileupConfig::max_depth`] cap and no base-quality filter: every read that the
    /// filter accepts counts, so where a pileup drops reads this depth is higher than
    /// [`PileupColumn::aligned_depth`]. A window with no index data is not passed to `f`.
    ///
    /// A window cut short by cancellation is not passed to `f` (and has no entry in the result).
    ///
    /// # Regions and order
    ///
    /// Overlapping or touching `regions` are merged, so every column is visited once. The results come in
    /// the order of the contigs in the header and then by position, not in the order of `regions`.
    /// A region is clamped to its contig: a read that overhangs the end of the contig (for example on a
    /// circular chrM) gives no column past it.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions = ["chr20:1-1000000".parse()?, "chr21:1-1000000".parse()?];
    ///
    /// // `depths[i]` is the depth at `window.emit_range().0 + i`.
    /// let totals: Vec<u64> = reader.par_depth_windows(Some(&regions[..]), |_window, depths| {
    ///     Ok(depths.iter().map(|&d| u64::from(d)).sum())
    /// })?;
    /// # let _ = totals;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_depth_windows<T, F>(&self, regions: Option<&[Region]>, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(&WindowTask, &[u32]) -> io::Result<T> + Sync,
    {
        let parts =
            self.par_windows_with(regions, Vec::new, |scratch: &mut Vec<u32>, task, stream| {
                let (start, end) = task.emit_range();
                let fetch_end_bp = task.fetch_interval.end().map_or(end, |p| p.get());
                scratch.clear();
                scratch.resize(task.emit_len(), 0);
                let cancelled = stream_task_raw_bytes(
                    stream.stream,
                    task.reference_sequence_id,
                    fetch_end_bp,
                    &task.bgzf_chunks,
                    |raw, align_start_bp| {
                        accumulate_raw_depth_diff(raw, align_start_bp, start, end, scratch)?;
                        Ok(true)
                    },
                )?;
                if cancelled {
                    // Reads are missing: never hand a partly accumulated window to `f`.
                    return Ok(None);
                }
                finalize_depth_diff(scratch);
                f(task, scratch).map(Some)
            })?;
        Ok(parts.into_iter().flatten().collect())
    }

    /// Computes per-base CIGAR-aware read depth (`M`, `=`, `X` ops; `D`/`N` skipped) over a single
    /// `region` in parallel, returning a dense `Vec<u32>` indexed by `pos - region_start`.
    ///
    /// Honors the reader's configured [`RecordFilter`] (to match `noodles_util::alignment::iter::Depth`
    /// / `samtools depth`, exclude `UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE`).
    /// Placed-unmapped reads that carry a CIGAR are counted unless `UNMAPPED` is excluded (a pileup
    /// always skips them). `CG:B,I` long CIGARs are honoured.
    ///
    /// Applies no [`PileupConfig::max_depth`] cap and no base-quality filter: every read that the
    /// filter accepts counts, so where a pileup drops reads this depth is higher than
    /// [`PileupColumn::aligned_depth`].
    ///
    /// A `region` that starts beyond its contig gives an empty `Vec`; an end past the contig is
    /// clamped. Windows not computed because of cancellation are all zero, and so is the whole
    /// result if the token was already cancelled before the call (one zero per base).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RecordFilter};
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// // The reads that `samtools depth` counts by default.
    /// let reader = ParallelReader::builder("sample.bam")
    ///     .filter(RecordFilter::all().exclude_flags(
    ///         Flags::UNMAPPED | Flags::SECONDARY | Flags::QC_FAIL | Flags::DUPLICATE,
    ///     ))
    ///     .build()?;
    /// let region = "chr20:1000-2000".parse()?;
    ///
    /// let depths = reader.par_depth(&region)?; // 1001 values
    /// let depth_at_1500 = depths[1500 - 1000];
    /// # let _ = depth_at_1500;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_depth(&self, region: &Region) -> io::Result<Vec<u32>> {
        let index = self.require_index()?;
        let Some((_ref_id, start, end)) =
            crate::planner::resolve_closed_region(&self.header, region)?
        else {
            // The region starts beyond its contig: no position of it exists.
            return Ok(Vec::new());
        };
        let region_start = start.get();
        let total_len = end.get() - region_start + 1;
        let mut out = vec![0u32; total_len];
        if self.cancel_token.is_cancelled() {
            // No window is computed: all zero, as for windows a cancel cuts during the run.
            return Ok(out);
        }

        self.source.advise_sequential();
        let (mut windows, _) = self.install(|| {
            plan_windows_all(
                &self.header,
                index,
                Some(std::slice::from_ref(region)),
                self.plan_config,
                false,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        if windows.is_empty() {
            return Ok(out);
        }
        windows.sort_unstable_by_key(|w| w.window_index);

        let mut work: Vec<(WindowTask, &mut [u32])> = Vec::with_capacity(windows.len());
        let mut rest = out.as_mut_slice();
        let mut cursor = region_start;
        for task in windows {
            let (win_start, win_end) = task.emit_range();
            let gap = win_start.saturating_sub(cursor);
            if gap > 0 {
                let (_, after_gap) = rest.split_at_mut(gap);
                rest = after_gap;
                cursor += gap;
            }
            let len = win_end - win_start + 1;
            let (slice, after) = rest.split_at_mut(len);
            rest = after;
            cursor += len;
            work.push((task, slice));
        }

        work.sort_by(|a, b| {
            b.0.estimated_comp_bytes
                .cmp(&a.0.estimated_comp_bytes)
                .then_with(|| a.0.window_index.cmp(&b.0.window_index))
        });

        let call_cancel = CancelToken::new();
        self.install(|| {
            work.into_par_iter().with_max_len(1).try_for_each_init(
                || Option::<BlockStream>::None,
                |stream_opt, (task, slice)| -> io::Result<()> {
                    if self.cancel_token.is_cancelled() || call_cancel.is_cancelled() {
                        return Ok(());
                    }
                    if stream_opt.is_none() {
                        *stream_opt = Some(self.checkout_stream(Some(&call_cancel))?);
                    }
                    let stream = stream_opt.as_mut().expect("checked-out stream present");
                    let (win_start, win_end) = task.emit_range();
                    let fetch_end_bp = task.fetch_interval.end().map_or(win_end, |p| p.get());
                    match stream_task_raw_bytes(
                        stream,
                        task.reference_sequence_id,
                        fetch_end_bp,
                        &task.bgzf_chunks,
                        |raw, align_start_bp| {
                            accumulate_raw_depth_diff(
                                raw,
                                align_start_bp,
                                win_start,
                                win_end,
                                slice,
                            )?;
                            Ok(true)
                        },
                    ) {
                        Ok(false) => finalize_depth_diff(slice),
                        // Cut short by cancellation: the window holds raw difference markers;
                        // leave it all zero like a window that never started.
                        Ok(true) => slice.fill(0),
                        Err(e) => {
                            call_cancel.cancel();
                            return Err(e);
                        }
                    }
                    Ok(())
                },
            )
        })?;

        Ok(out)
    }

    /// Returns a fluent parallel pileup query over a single `region`, inheriting [`Self::pileup_config`].
    ///
    /// # Performance
    ///
    /// Intended for a single large region. For many small regions or batched VCF windows, do **not**
    /// call this in a loop — pass `&[Region]` once to [`Self::pileup_regions`] /
    /// [`Self::par_pileup_windows`], or use [`Self::par_fetch_regions`] if you skip non-target gap bases.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1000-2000".parse()?;
    ///
    /// // One value per column, in genomic order.
    /// let depths: Vec<(usize, usize)> = reader
    ///     .pileup(&region)
    ///     .map(|col| Ok((col.pos(), col.depth())))?;
    /// # let _ = depths;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// See [`PileupQuery`] for the other ways to run it, and for which pileup call to use.
    #[inline]
    pub fn pileup<'a>(&'a self, region: &'a Region) -> PileupQuery<'a> {
        self.pileup_regions(std::slice::from_ref(region))
    }

    /// Returns a fluent parallel pileup query over arbitrary `regions`, inheriting [`Self::pileup_config`].
    ///
    /// # Performance
    ///
    /// Non-touching intervals are planned as separate windows. For clustered VCF sites (e.g.
    /// `chr1:100`, `chr1:103`), group nearby sites into `2–10 kb` batch intervals first to avoid
    /// re-inflating shared BGZF blocks. If you only need counts at target sites (skipping gap
    /// coordinates), [`Self::par_fetch_regions`] is typically `3–4×` faster on deep exons.
    ///
    /// # Order
    ///
    /// Results of several regions follow the order described at [`Self::par_pileup_windows`]
    /// (*Regions and order*): header contig order, not the order of `regions`.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:1000-2000".parse()?, "chr21:1-500".parse()?];
    ///
    /// // The columns of all regions, in the order of the header (not the order of `regions`).
    /// let depths = reader.pileup_regions(&regions).map(|col| Ok((col.reference_sequence_id(), col.pos(), col.depth())))?;
    /// # let _ = depths;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub fn pileup_regions<'a>(&'a self, regions: &'a [Region]) -> PileupQuery<'a> {
        PileupQuery {
            reader: self,
            regions,
            config: self.pileup_config,
        }
    }

    /// Visits per-base `pysam`-style [`PileupColumn`]s over a single `region` in parallel across
    /// byte-weighted windows using [`Self::pileup_config`] (defaults to [`PileupConfig::default`]).
    ///
    /// Honors the reader's configured [`RecordFilter`] (to match `samtools` / `pysam` defaults,
    /// exclude `UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE`).
    ///
    /// # Performance
    ///
    /// Intended for a single large region. For many small regions or VCF batches, do **not** call
    /// this in a loop — pass `&[Region]` once to [`Self::par_pileup_windows`], or use
    /// [`Self::par_fetch_regions`] when skipping gap coordinates.
    ///
    /// # Equivalent call
    ///
    /// Same as `self.pileup(region).for_each(f)`. After a [`CancelToken`] fires it returns `Ok`
    /// with the complete windows only, which are not always a prefix; see *Cancellation* at
    /// [`Self::par_pileup_windows`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::atomic::{AtomicU64, Ordering};
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1000-2000".parse()?;
    /// let bases = AtomicU64::new(0);
    ///
    /// reader.par_pileup(&region, |col| {
    ///     bases.fetch_add(col.depth() as u64, Ordering::Relaxed);
    ///     Ok(())
    /// })?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup<F>(&self, region: &Region, f: F) -> io::Result<()>
    where
        F: Fn(PileupColumn<'_>) -> io::Result<()> + Sync,
    {
        self.pileup(region).for_each(f)
    }

    /// Like [`Self::par_pileup`], with explicit [`PileupConfig`] (`max_depth`, `min_base_quality`,
    /// `skip_empty`). For multiple small regions/batches, prefer [`Self::par_pileup_windows`].
    ///
    /// # Equivalent call
    ///
    /// Same as `self.pileup(region).config(config).for_each(f)`. After a [`CancelToken`] fires it
    /// returns `Ok` with the complete windows only, which are not always a prefix; see
    /// *Cancellation* at [`Self::par_pileup_windows`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::atomic::{AtomicU64, Ordering};
    /// use noodles_bam_par::{ParallelReader, PileupConfig};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1000-2000".parse()?;
    /// let bases = AtomicU64::new(0);
    ///
    /// reader.par_pileup_with(&region, PileupConfig::default().with_min_base_quality(20), |col| {
    ///     bases.fetch_add(col.depth() as u64, Ordering::Relaxed);
    ///     Ok(())
    /// })?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup_with<F>(&self, region: &Region, config: PileupConfig, f: F) -> io::Result<()>
    where
        F: Fn(PileupColumn<'_>) -> io::Result<()> + Sync,
    {
        self.pileup(region).config(config).for_each(f)
    }

    /// Maps every emitted [`PileupColumn`] in `region` to `T` in parallel using
    /// [`Self::pileup_config`], returning results in strict genomic order. For multiple small
    /// regions/batches, prefer [`Self::par_pileup_windows`].
    ///
    /// # Equivalent call
    ///
    /// Same as `self.pileup(region).map(f)`. After a [`CancelToken`] fires it returns `Ok` with the
    /// complete windows only, which are not always a prefix; see *Cancellation* at
    /// [`Self::par_pileup_windows`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1000-2000".parse()?;
    ///
    /// let depths: Vec<usize> = reader.par_pileup_map(&region, |col| Ok(col.depth()))?;
    /// # let _ = depths;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup_map<T, F>(&self, region: &Region, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(PileupColumn<'_>) -> io::Result<T> + Sync,
    {
        self.pileup(region).map(f)
    }

    /// Filters and maps emitted [`PileupColumn`]s in `region` in parallel using
    /// [`Self::pileup_config`], keeping only `Some(T)` values in strict genomic order without
    /// allocating for skipped columns. For multiple small regions/batches, prefer [`Self::par_pileup_windows`].
    ///
    /// # Equivalent call
    ///
    /// Same as `self.pileup(region).filter_map(f)`. After a [`CancelToken`] fires it returns `Ok`
    /// with the complete windows only, which are not always a prefix; see *Cancellation* at
    /// [`Self::par_pileup_windows`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1000-2000".parse()?;
    ///
    /// // The positions that have at least 30 reads.
    /// let deep: Vec<usize> = reader.par_pileup_filter_map(&region, |col| {
    ///     Ok((col.depth() >= 30).then(|| col.pos()))
    /// })?;
    /// # let _ = deep;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup_filter_map<T, F>(&self, region: &Region, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(PileupColumn<'_>) -> io::Result<Option<T>> + Sync,
    {
        self.pileup(region).filter_map(f)
    }

    /// Folds [`PileupColumn`]s per window in parallel using [`Self::pileup_config`] and reduces
    /// window accumulators deterministically in genomic order into a single `T` (returns `init()`
    /// if no windows match). For multiple small regions/batches, prefer [`Self::par_pileup_windows`].
    ///
    /// # Equivalent call
    ///
    /// Same as `self.pileup(region).reduce(init, fold, reduce)`. After a [`CancelToken`] fires it
    /// returns `Ok` with the complete windows only, which are not always a prefix; see
    /// *Cancellation* at [`Self::par_pileup_windows`]. Only the accumulators of the complete
    /// windows are reduced.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1000-2000".parse()?;
    ///
    /// let total_depth: u64 = reader.par_pileup_reduce(
    ///     &region,
    ///     || 0u64,
    ///     |acc, col| {
    ///         *acc += col.depth() as u64;
    ///         Ok(())
    ///     },
    ///     |a, b| a + b,
    /// )?;
    /// # let _ = total_depth;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_pileup_reduce<T, Init, Fold, Reduce>(
        &self,
        region: &Region,
        init: Init,
        fold: Fold,
        reduce: Reduce,
    ) -> io::Result<T>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        Fold: Fn(&mut T, PileupColumn<'_>) -> io::Result<()> + Sync,
        Reduce: FnMut(T, T) -> T,
    {
        self.pileup(region).reduce(init, fold, reduce)
    }

    /// Streams per-base [`PileupColumn`]s across byte-balanced windows in parallel, reusing one
    /// per-thread pileup buffer pool and returning per-window accumulators in deterministic genomic order.
    ///
    /// # `max_depth` and window boundaries
    ///
    /// Columns follow `htslib` exactly, see [`PileupConfig::max_depth`]: they do not depend on how
    /// the windows are cut. Internal byte-balanced window boundaries are placed `1024` bp inside an
    /// index leaf (`leaf start + 1024`) rather than on the leaf start, so the `&WindowTask` handed
    /// to `f` can have `emit_interval` / `fetch_interval` starts that differ from
    /// [`plan_windows`](Self::plan_windows) by that offset. Starts of user regions and cuts by
    /// [`PlanConfig::max_window_bp`] are never moved.
    ///
    /// # Cancellation
    ///
    /// After a [`CancelToken`] fires the call returns `Ok` with an incomplete result: the
    /// columns already handed to `f` are exact (never built from the reads read so far only),
    /// and a window cut short is dropped from the returned `Vec` instead of returned partly
    /// filled.
    ///
    /// # Performance
    ///
    /// Non-touching intervals in `regions` are planned as separate windows. For clustered VCF sites
    /// (e.g. `chr1:100`, `chr1:103`), pre-batch nearby sites into `2–10 kb` intervals first to
    /// avoid re-inflating shared BGZF blocks. If you only need counts at specific sites (skipping
    /// gap bases), [`Self::par_fetch_regions`] avoids `RawRecord` copies and gap-base stepping
    /// (`~3–4×` faster on deep exons).
    ///
    /// # Regions and order
    ///
    /// Overlapping or identical `regions` are merged into one fetch, so every column is visited
    /// once. Regions that only touch (`1-1000` and `1001-2000`) are separate fetches for
    /// [`PileupConfig::max_depth`], and their columns are visited once each. The results come in
    /// the order of the contigs in the header and then by position, not in the order of `regions`.
    /// A region is clamped to its contig: a read that overhangs the end of the contig (for example on a
    /// circular chrM) gives no column past it.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PileupConfig};
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:1-1000000".parse()?, "chr21:1-1000000".parse()?];
    ///
    /// // One `Vec` per window, in genomic order. `task` is the window of the column.
    /// let per_window: Vec<Vec<(usize, usize)>> = reader.par_pileup_windows(
    ///     Some(&regions[..]),
    ///     PileupConfig::default(),
    ///     Vec::new,
    ///     |acc, _task, col| {
    ///         acc.push((col.pos(), col.depth()));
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
        F: Fn(&mut T, &WindowTask, PileupColumn<'_>) -> io::Result<()> + Sync,
    {
        let index = self.require_index()?;
        if self.cancel_token.is_cancelled() {
            return Ok(Vec::new());
        }
        self.source.advise_sequential();
        let (windows, single_prefix, segs) = self.install(|| {
            plan_windows_for_pileup_segs(
                &self.header,
                index,
                regions,
                self.plan_config,
                !config.skip_empty,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        let call_cancel = CancelToken::new();
        let admit_ctx = AdmitCtx::new(index, self.excludes_unmapped(), self.progress.as_deref());
        let mut results = self.run_pooled_tasks(
            windows.len(),
            single_prefix,
            &|| (),
            true,
            &call_cancel,
            |_, engine_opt, stream, i| {
                let task = &windows[i];
                let mut acc = init();
                let engine = engine_opt.expect("pileup engine pooled");
                let complete = engine.run_window(
                    task,
                    &segs[task.window_index],
                    stream,
                    config,
                    &admit_ctx,
                    |col| f(&mut acc, task, col),
                )?;
                // A window cut short by cancellation is dropped, not returned partly filled.
                Ok((task.window_index, complete.then_some(acc)))
            },
        )?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().filter_map(|(_, v)| v).collect())
    }

    /// Like [`Self::par_pileup_windows`], keeping **one** reusable accumulator `T` per Rayon
    /// worker thread across all windows processed by that thread (returned in worker order).
    ///
    /// Initializing once per thread (`<= n_threads` accumulators total instead of one per window)
    /// lets callers reuse heap buffers inside `T` across windows and eliminates per-task cross-thread
    /// allocations and drops.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PileupConfig};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // One counter per worker thread (`None`: all reference sequences). Merge them yourself.
    /// let per_thread: Vec<u64> = reader.par_pileup_windows_fold(
    ///     None,
    ///     PileupConfig::default(),
    ///     || 0u64,
    ///     |n, _task, col| {
    ///         *n += col.depth() as u64;
    ///         Ok(())
    ///     },
    /// )?;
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
        F: Fn(&mut T, &WindowTask, PileupColumn<'_>) -> io::Result<()> + Sync,
    {
        let index = self.require_index()?;
        if self.cancel_token.is_cancelled() {
            return Ok(Vec::new());
        }
        self.source.advise_sequential();
        let (windows, single_prefix, segs) = self.install(|| {
            plan_windows_for_pileup_segs(
                &self.header,
                index,
                regions,
                self.plan_config,
                !config.skip_empty,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        let call_cancel = CancelToken::new();
        let admit_ctx = AdmitCtx::new(index, self.excludes_unmapped(), self.progress.as_deref());
        self.run_pooled_workers(
            windows.len(),
            single_prefix,
            &init,
            true,
            &call_cancel,
            |acc, engine_opt, stream, i| {
                let task = &windows[i];
                let engine = engine_opt.expect("pileup engine pooled");
                engine
                    .run_window(
                        task,
                        &segs[task.window_index],
                        stream,
                        config,
                        &admit_ctx,
                        |col| f(acc, task, col),
                    )
                    .map(drop)
            },
            std::convert::identity,
        )
    }

    /// Streams per-base [`PileupColumn`]s only at the requested target `sites` in parallel,
    /// grouping nearby sites into tasks (only sites of one index leaf, 16 kb for a BAI, share a
    /// task) and jumping directly across gap coordinates.
    ///
    /// Overlapping or identical input intervals in `sites` are merged into strictly disjoint spans
    /// so every covered coordinate is visited at most once, and results are returned in
    /// deterministic genomic order.
    ///
    /// Columns follow `rust-htslib`'s `fetch` + `pileup`, see [`PileupConfig::max_depth`]: every
    /// site is a fetch of its own, and each emitted column is the column an `htslib` pileup
    /// iterator over the reads of that site yields, however the sites are batched into tasks
    /// ([`PlanConfig::with_max_targets_per_task`], [`PlanConfig::with_target_chunk_bytes`]),
    /// whatever the thread count or [`IoMode`]. A site never needs a re-read
    /// ([`Progress::pileup_restarts`]); only a long interval that is split across tasks can. As in
    /// the window mode, internal byte-balanced splits of long multi-leaf sites are placed `1024`
    /// bp inside an index leaf, so [`Self::plan_sites`] (which reports the unsnapped plan) can
    /// differ from the tasks actually run for such sites.
    ///
    /// After a [`CancelToken`] fires the call returns `Ok` with an incomplete result: the columns
    /// already handed to `f` are exact, and a task cut short is dropped from the returned `Vec`
    /// (see [`Self::par_pileup_windows`]).
    ///
    /// Note that records rejected by the reader's pushed-down [`RecordFilter`] never enter
    /// `PileupEngine`, so with `config.skip_empty = true` (default) a site covered only by
    /// filtered-out reads emits no [`PileupColumn`]. Keep only `Flags::UNMAPPED` on [`RecordFilter`]
    /// if empty columns must be preserved for sites covered solely by filtered reads.
    ///
    /// # Performance
    ///
    /// Unlike [`Self::par_pileup_windows`], callers can pass raw clustered VCF coordinates directly
    /// without manual batching: nearby sites sharing BGZF blocks inflate once, non-overlapping reads
    /// are skipped without copying [`crate::RawRecord`]s, and `PileupEngine` jumps straight from one
    /// target position to the next without stepping intervening gap bases.
    ///
    /// # Order
    ///
    /// Overlapping or identical `sites` are merged into one fetch, so every column is visited
    /// once. Sites that only touch (`chr1:100` and `chr1:101`) are separate fetches for
    /// [`PileupConfig::max_depth`], and their columns are visited once each. The results come in
    /// the order of the contigs in the header and then by position, not in the order of `sites`.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PileupConfig};
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// // A VCF site is one base: `chr:pos-pos` (`chr:pos` alone runs to the contig end).
    /// let sites: Vec<Region> = vec!["chr20:100000-100000".parse()?, "chr20:250000-250000".parse()?];
    ///
    /// // One `Vec` per task, in genomic order; only the columns at `sites` are visited.
    /// let per_task = reader.par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |acc, col| {
    ///     acc.push((col.pos(), col.depth()));
    ///     Ok(())
    /// })?;
    /// let columns: Vec<(usize, usize)> = per_task.into_iter().flatten().collect();
    /// # let _ = columns;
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
        F: Fn(&mut T, PileupColumn<'_>) -> io::Result<()> + Sync,
    {
        let index = self.require_index()?;
        if self.cancel_token.is_cancelled() || sites.is_empty() {
            return Ok(Vec::new());
        }
        self.source.advise_random();
        let (tasks, single_prefix, _) = self.install(|| {
            plan_sites_for_pileup(
                &self.header,
                index,
                sites,
                self.plan_config,
                self.excludes_unmapped(),
                !config.skip_empty,
                self.adaptive_min_tasks(),
            )
        })?;
        let call_cancel = CancelToken::new();
        let admit_ctx = AdmitCtx::new(index, self.excludes_unmapped(), self.progress.as_deref());
        let mut results = self.run_pooled_tasks(
            tasks.len(),
            single_prefix,
            &|| (),
            true,
            &call_cancel,
            |_, engine_opt, stream, i| {
                let task = &tasks[i];
                let mut acc = init();
                let engine = engine_opt.expect("pileup engine pooled");
                let complete =
                    engine.run_region_task_sites(task, stream, config, &admit_ctx, |col| {
                        f(&mut acc, col)
                    })?;
                // A task cut short by cancellation is dropped, not returned partly filled.
                Ok((task.task_index, complete.then_some(acc)))
            },
        )?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().filter_map(|(_, v)| v).collect())
    }

    /// Like [`Self::par_pileup_sites`], keeping **one** reusable accumulator `T` per Rayon worker
    /// thread across all site tasks claimed by that thread (returned in worker order).
    ///
    /// Ideal for high-thread N-BAM cohorts or downstream reductions (maps/reducers) that reuse
    /// per-worker scratch buffers (e.g., `Vec<u8>` sequence buffers for
    /// [`crate::PileupSegment::decode_sequence_into`]) without allocating and dropping one output
    /// `Vec` per task across threads.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PileupConfig};
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let sites: Vec<Region> = vec!["chr20:100000-100000".parse()?, "chr20:250000-250000".parse()?];
    ///
    /// let per_thread = reader.par_pileup_sites_fold(&sites, PileupConfig::default(), || 0u64, |n, col| {
    ///     *n += col.depth() as u64;
    ///     Ok(())
    /// })?;
    /// let total: u64 = per_thread.iter().sum();
    /// # let _ = total;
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
        F: Fn(&mut T, PileupColumn<'_>) -> io::Result<()> + Sync,
    {
        let index = self.require_index()?;
        if self.cancel_token.is_cancelled() || sites.is_empty() {
            return Ok(Vec::new());
        }
        self.source.advise_random();
        let (tasks, single_prefix, _) = self.install(|| {
            plan_sites_for_pileup(
                &self.header,
                index,
                sites,
                self.plan_config,
                self.excludes_unmapped(),
                !config.skip_empty,
                self.adaptive_min_tasks(),
            )
        })?;
        let call_cancel = CancelToken::new();
        let admit_ctx = AdmitCtx::new(index, self.excludes_unmapped(), self.progress.as_deref());
        self.run_pooled_workers(
            tasks.len(),
            single_prefix,
            &init,
            true,
            &call_cancel,
            |acc, engine_opt, stream, i| {
                let task = &tasks[i];
                let engine = engine_opt.expect("pileup engine pooled");
                engine
                    .run_region_task_sites(task, stream, config, &admit_ctx, |col| f(acc, col))
                    .map(drop)
            },
            std::convert::identity,
        )
    }

    /// Streams whole-file chunks in parallel and delivers outputs to `consumer(chunk_idx, item)`
    /// in **strict file order** while buffering at most `max_in_flight` results.
    ///
    /// `producer` runs on the Rayon pool; `consumer` runs on the calling thread (so it needs no
    /// `Send` bound and may itself use the reader's pool without risking a deadlock).
    ///
    /// # Memory
    ///
    /// A result can be as large as the records of its chunk. A chunk has about
    /// [`PlanConfig::target_chunk_bytes`] compressed (default 4 MiB), in a large file without an
    /// index up to 8 MiB, but not more because of the length of the file (up to 512 GiB). A smaller
    /// `max_in_flight` limits the memory further. Without an index the whole file is searched for
    /// the starts of its chunks before the first of them is read.
    ///
    /// # Cancellation
    ///
    /// When the reader's [`CancelToken`] is cancelled the call stops early and still returns
    /// `Ok(())`: `consumer` has then received a strict prefix `0, 1, ..., k` of the chunk results,
    /// never a partial or out-of-order one. Callers that must tell a complete run from a cancelled
    /// one should check [`CancelToken::is_cancelled`] afterwards (the writer-style APIs
    /// [`Self::par_filter_to_writer`] / [`Self::par_query_to_writer`] instead return
    /// [`io::ErrorKind::Interrupted`]). The first error from `producer` or `consumer` cancels the
    /// remaining work and is returned.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// let mut total = 0u64;
    /// reader.par_chunks_ordered(
    ///     16, // at most 16 results are buffered
    ///     || (),
    ///     |_state, stream| {
    ///         let mut n = 0u64;
    ///         stream.for_each_record(|_rec| {
    ///             n += 1;
    ///             Ok(())
    ///         })?;
    ///         Ok(n)
    ///     },
    ///     |_chunk_index, n| {
    ///         total += n; // on this thread, in file order
    ///         Ok(())
    ///     },
    /// )?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_chunks_ordered<S, T, Init, Prod, Cons>(
        &self,
        max_in_flight: usize,
        init: Init,
        producer: Prod,
        consumer: Cons,
    ) -> io::Result<()>
    where
        T: Send,
        Init: Fn() -> S + Sync,
        Prod: Fn(&mut S, &mut ChunkStream<'_>) -> io::Result<T> + Sync,
        Cons: FnMut(usize, T) -> io::Result<()>,
    {
        self.par_chunks_ordered_checked(max_in_flight, init, producer, consumer)
            .map(|_| ())
    }

    /// [`Self::par_chunks_ordered`] reporting whether every chunk was consumed (`Ok(false)`: the
    /// run was cut short by cancellation).
    fn par_chunks_ordered_checked<S, T, Init, Prod, Cons>(
        &self,
        max_in_flight: usize,
        init: Init,
        producer: Prod,
        consumer: Cons,
    ) -> io::Result<bool>
    where
        T: Send,
        Init: Fn() -> S + Sync,
        Prod: Fn(&mut S, &mut ChunkStream<'_>) -> io::Result<T> + Sync,
        Cons: FnMut(usize, T) -> io::Result<()>,
    {
        self.source.advise_sequential();
        let watch = CancelWatch::new([&self.cancel_token]);
        let mut chunks = self.plan_file_chunks(ChunkResults::Ordered, &self.cancel_token)?;
        if watch.tripped() {
            // Planning observed the cancellation and may have produced a truncated plan.
            return Ok(false);
        }
        chunks.sort_unstable_by_key(|c| c.chunk_index);
        let call_cancel = CancelToken::new();

        run_ordered_bounded_checked(
            self.pool.as_deref(),
            &chunks,
            max_in_flight,
            &call_cancel,
            || watch.tripped(),
            || {
                self.checkout_stream(Some(&call_cancel))
                    .map(|stream| (init(), stream))
            },
            |(state, stream), chunk| {
                let mut cs = ChunkStream {
                    stream,
                    chunk: *chunk,
                };
                producer(state, &mut cs)
            },
            consumer,
        )
    }

    /// Streams matching `(task_index, item)` results across coalesced `regions` to `consumer` in
    /// deterministic planning order while buffering at most `max_in_flight` results.
    ///
    /// `producer` runs on the Rayon pool; `consumer` runs on the calling thread.
    ///
    /// # Cancellation
    ///
    /// Like [`Self::par_chunks_ordered`]: a cancelled [`CancelToken`] ends the call early with
    /// `Ok(())` after `consumer` has received a strict prefix of the results (no gaps, no partial
    /// items). The first error from `producer` or `consumer` is returned.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:1-1000000".parse()?, "chr21:1-1000000".parse()?];
    ///
    /// reader.par_fetch_regions_ordered(
    ///     &regions,
    ///     16,
    ///     || (),
    ///     |_state, _task, stream| {
    ///         let mut n = 0u64;
    ///         stream.for_each_record(|_region_index, _rec| {
    ///             n += 1;
    ///             Ok(())
    ///         })?;
    ///         Ok(n)
    ///     },
    ///     |task_index, n| {
    ///         println!("task {task_index}: {n} records"); // in task order
    ///         Ok(())
    ///     },
    /// )?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_fetch_regions_ordered<S, T, Init, Prod, Cons>(
        &self,
        regions: &[Region],
        max_in_flight: usize,
        init: Init,
        producer: Prod,
        consumer: Cons,
    ) -> io::Result<()>
    where
        T: Send,
        Init: Fn() -> S + Sync,
        Prod: Fn(&mut S, &RegionTask, &mut RegionRecordStream<'_>) -> io::Result<T> + Sync,
        Cons: FnMut(usize, T) -> io::Result<()>,
    {
        self.par_fetch_regions_ordered_checked(regions, max_in_flight, init, producer, consumer)
            .map(|_| ())
    }

    /// [`Self::par_fetch_regions_ordered`] reporting whether every task was consumed (`Ok(false)`:
    /// cut short by cancellation).
    fn par_fetch_regions_ordered_checked<S, T, Init, Prod, Cons>(
        &self,
        regions: &[Region],
        max_in_flight: usize,
        init: Init,
        producer: Prod,
        mut consumer: Cons,
    ) -> io::Result<bool>
    where
        T: Send,
        Init: Fn() -> S + Sync,
        Prod: Fn(&mut S, &RegionTask, &mut RegionRecordStream<'_>) -> io::Result<T> + Sync,
        Cons: FnMut(usize, T) -> io::Result<()>,
    {
        let index = self.require_index()?;
        if regions.is_empty() {
            return Ok(true);
        }
        let watch = CancelWatch::new([&self.cancel_token]);
        if self.cancel_token.is_cancelled() {
            return Ok(false);
        }
        self.source.advise_random();
        let (mut tasks, _) = self.install(|| {
            plan_regions_with_filter(
                &self.header,
                index,
                regions,
                self.plan_config,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        if watch.tripped() {
            return Ok(false);
        }
        tasks.sort_unstable_by_key(|t| t.task_index);
        let call_cancel = CancelToken::new();

        run_ordered_bounded_checked(
            self.pool.as_deref(),
            &tasks,
            max_in_flight,
            &call_cancel,
            || watch.tripped(),
            || {
                self.checkout_stream(Some(&call_cancel))
                    .map(|stream| (init(), stream))
            },
            |(state, stream), task| {
                let mut rs = RegionRecordStream { stream, task };
                producer(state, task, &mut rs)
            },
            |idx, item| consumer(tasks[idx].task_index, item),
        )
    }

    /// Streams bounded-memory ordered tasks across a single `region` (convenience wrapper over
    /// [`Self::par_fetch_regions_ordered`]).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-10000000".parse()?;
    ///
    /// reader.par_query_ordered(
    ///     &region,
    ///     16,
    ///     || (),
    ///     |_state, _task, stream| {
    ///         let mut n = 0u64;
    ///         stream.for_each_record(|_region_index, _rec| {
    ///             n += 1;
    ///             Ok(())
    ///         })?;
    ///         Ok(n)
    ///     },
    ///     |_task_index, n| {
    ///         println!("{n} records"); // in genomic order
    ///         Ok(())
    ///     },
    /// )?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_query_ordered<S, T, Init, Prod, Cons>(
        &self,
        region: &Region,
        max_in_flight: usize,
        init: Init,
        producer: Prod,
        consumer: Cons,
    ) -> io::Result<()>
    where
        T: Send,
        Init: Fn() -> S + Sync,
        Prod: Fn(&mut S, &RegionTask, &mut RegionRecordStream<'_>) -> io::Result<T> + Sync,
        Cons: FnMut(usize, T) -> io::Result<()>,
    {
        self.par_fetch_regions_ordered(
            std::slice::from_ref(region),
            max_in_flight,
            init,
            producer,
            consumer,
        )
    }

    /// Filters all records matching this reader's [`RecordFilter`] and user `predicate` in parallel
    /// (inflating, filtering, and BGZF-deflating across workers), writing valid BGZF blocks into
    /// `writer` in strict file order and returning the number of kept records.
    ///
    /// Call `writer.write_header(reader.header())` before invoking this method, and call
    /// `writer.finish()` or `writer.try_finish()` when finished writing to `writer`.
    ///
    /// The compressed output of up to two chunks per thread (at least 8) waits in memory for its
    /// turn (see [`Self::par_chunks_ordered`] for the size of a chunk).
    ///
    /// # Block pass-through
    ///
    /// An input BGZF block whose whole payload is written (every record with bytes in it is
    /// kept, so the output holds it contiguously and in order; records may straddle block
    /// edges) is copied verbatim instead of being deflated again. Every block is still
    /// inflated and CRC-checked, and only blocks of 16 KiB to 65,280 bytes are copied (never
    /// empty blocks or the EOF marker; nothing is copied if this reader was built with
    /// `verify_crc(false)`). Trade-offs: copied blocks keep the **input's** compression level
    /// and block size instead of the writer's, and each end of a copied run adds a short block
    /// (the pending bytes are flushed before a copy), as does each chunk end as before. Use
    /// [`ParallelWriterBuilder::recompress`](crate::ParallelWriterBuilder::recompress)`(true)` to
    /// recompress everything at the writer's level; the decoded records are identical either
    /// way. [`ParallelWriter::copied_blocks`] reports how many blocks were copied.
    ///
    /// # Errors and cancellation
    ///
    /// The output is only complete when this returns `Ok`. If the reader's [`CancelToken`] is
    /// cancelled (before or during the call) this returns [`io::ErrorKind::Interrupted`] instead of
    /// the number of records written so far. On that, on any input error (CRC, malformed record,
    /// I/O) and on a `predicate` error, `writer` is marked failed: further writes and
    /// [`ParallelWriter::finish`] return an error and dropping it does **not** append the BGZF EOF
    /// marker, so a truncated file is never mistaken for a complete BAM.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, ParallelWriter, RecordFilter};
    ///
    /// let reader = ParallelReader::builder("in.bam")
    ///     .filter(RecordFilter::mapped_primary())
    ///     .build()?;
    ///
    /// let mut writer = ParallelWriter::from_path("out.bam")?;
    /// writer.write_header(reader.header())?;
    /// let kept = reader.par_filter_to_writer(&mut writer, |rec| Ok(rec.sequence().len() >= 50))?;
    /// writer.finish()?;
    /// println!("{kept} records kept");
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_filter_to_writer<W: io::Write + Send, F>(
        &self,
        writer: &mut ParallelWriter<W>,
        predicate: F,
    ) -> io::Result<u64>
    where
        F: Fn(RecordRef<'_>) -> io::Result<bool> + Sync,
    {
        writer.flush()?;
        let comp_lvl = parse_compression_level(writer.compression_level())?;
        let max_in_flight = (self.pool_num_threads() * 2).max(8);
        let pass = writer.passthrough_enabled() && self.verify_crc;
        let level = writer.compression_level();
        let bufs = Arc::new(BufPool::new(max_in_flight + self.pool_num_threads() + 2));
        let mut total_kept = 0u64;
        let mut total_copied = 0u64;

        let completed = fail_writer_on_panic(writer, |writer| {
            self.par_chunks_ordered_checked(
                max_in_flight,
                || BamBlockPacker::new(level, comp_lvl, pass, Arc::clone(&bufs)),
                |packer, stream| {
                    let mut kept = 0u64;
                    let mut comp_out = packer.begin_chunk();
                    if pass {
                        stream.for_each_raw_record_ext(|raw, rec, ext| {
                            if predicate(rec)? {
                                kept += 1;
                                packer.keep(raw, ext, &mut comp_out)?;
                            }
                            Ok(())
                        })?;
                    } else {
                        stream.for_each_raw_record(|raw, rec| {
                            if predicate(rec)? {
                                kept += 1;
                                packer.push_raw(raw, &mut comp_out)?;
                            }
                            Ok(())
                        })?;
                    }
                    let copied = packer.finish_chunk(&mut comp_out)?;
                    Ok((kept, comp_out, copied))
                },
                |_, (kept, comp_out, copied)| {
                    total_kept = total_kept.saturating_add(kept);
                    total_copied = total_copied.saturating_add(copied);
                    let res = writer.write_compressed_bytes(&comp_out);
                    bufs.give(comp_out);
                    res
                },
            )
        });
        writer.add_copied_blocks(total_copied);
        finish_writer_call(writer, completed, total_kept)
    }

    /// Extracts all deduplicated records overlapping `regions` and matching [`RecordFilter`] +
    /// `predicate`, performing inflate, overlap checks, and BGZF deflate in parallel per worker and
    /// writing blocks in strict genomic order into `writer`.
    ///
    /// Returns the total number of written records. Overlapping or adjacent `regions` are merged
    /// cleanly so every matching record is written **at most once**. Call
    /// `writer.write_header(reader.header())` before and `writer.finish()` / `writer.try_finish()`
    /// after writing.
    ///
    /// Input BGZF blocks whose whole payload is output contiguously (a run of consecutive kept
    /// records, e.g. the interior of a big region or a whole contig) are copied verbatim, not
    /// re-deflated; a record skipped by the predicate, the filter or the de-duplication ends the
    /// run. See [`Self::par_filter_to_writer`] (*Block pass-through*) for the details and
    /// trade-offs, and
    /// [`ParallelWriterBuilder::recompress`](crate::ParallelWriterBuilder::recompress) to turn it
    /// off.
    ///
    /// # Errors and cancellation
    ///
    /// Same contract as [`Self::par_filter_to_writer`]: a cancelled [`CancelToken`] yields
    /// [`io::ErrorKind::Interrupted`] (not a partial count), and cancellation, input errors and
    /// `predicate` errors mark `writer` failed so no EOF marker is ever appended to the truncated
    /// output. Invalid `regions` (unknown contig, ...) are rejected before anything is written and
    /// leave `writer` usable.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, ParallelWriter};
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("in.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:1-1000000".parse()?, "chr21:1-1000000".parse()?];
    ///
    /// let mut writer = ParallelWriter::from_path("out.bam")?;
    /// writer.write_header(reader.header())?;
    /// let n = reader.par_query_to_writer(&regions, &mut writer, |_rec| Ok(true))?;
    /// writer.finish()?;
    /// # let _ = n;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_query_to_writer<W: io::Write + Send, F>(
        &self,
        regions: &[Region],
        writer: &mut ParallelWriter<W>,
        predicate: F,
    ) -> io::Result<u64>
    where
        F: Fn(RecordRef<'_>) -> io::Result<bool> + Sync,
    {
        let _ = self.require_index()?;
        if regions.is_empty() {
            if self.cancel_token.is_cancelled() {
                writer.mark_failed();
                return Err(interrupted_err());
            }
            return Ok(0);
        }

        let mut spans: Vec<(usize, usize, usize)> = Vec::with_capacity(regions.len());
        for region in regions {
            // A region that starts beyond its contig selects no record: skipped.
            if let Some((ref_id, start, end)) = resolve_closed_region(&self.header, region)? {
                spans.push((ref_id, start.get(), end.get()));
            }
        }
        if spans.is_empty() {
            if self.cancel_token.is_cancelled() {
                writer.mark_failed();
                return Err(interrupted_err());
            }
            return Ok(0);
        }
        spans.sort_unstable();

        let mut merged_regions: Vec<Region> = Vec::with_capacity(spans.len());
        let mut prev_end_for_target: Vec<usize> = Vec::with_capacity(spans.len());
        let ref_seqs = self.header.reference_sequences();
        let mut cur: Option<(usize, usize, usize)> = None;
        let mut last_contig_end: Option<(usize, usize)> = None;

        for (ref_id, start, end) in spans {
            match &mut cur {
                Some((c_ref, _, c_end)) if *c_ref == ref_id && start <= *c_end + 1 => {
                    *c_end = (*c_end).max(end);
                }
                _ => {
                    if let Some((p_ref, p_start, p_end)) = cur.take() {
                        push_merged_region(
                            ref_seqs,
                            p_ref,
                            p_start,
                            p_end,
                            &mut last_contig_end,
                            &mut merged_regions,
                            &mut prev_end_for_target,
                        )?;
                    }
                    cur = Some((ref_id, start, end));
                }
            }
        }
        if let Some((p_ref, p_start, p_end)) = cur {
            push_merged_region(
                ref_seqs,
                p_ref,
                p_start,
                p_end,
                &mut last_contig_end,
                &mut merged_regions,
                &mut prev_end_for_target,
            )?;
        }

        if self.cancel_token.is_cancelled() {
            writer.mark_failed();
            return Err(interrupted_err());
        }
        writer.flush()?;
        let comp_lvl = parse_compression_level(writer.compression_level())?;
        let max_in_flight = (self.pool_num_threads() * 2).max(8);
        let pass = writer.passthrough_enabled() && self.verify_crc;
        let level = writer.compression_level();
        let bufs = Arc::new(BufPool::new(max_in_flight + self.pool_num_threads() + 2));
        let mut total_kept = 0u64;
        let mut total_copied = 0u64;

        let completed = fail_writer_on_panic(writer, |writer| {
            self.par_fetch_regions_ordered_checked(
                &merged_regions,
                max_in_flight,
                || BamBlockPacker::new(level, comp_lvl, pass, Arc::clone(&bufs)),
                |packer, _task, stream| {
                    let mut kept = 0u64;
                    let mut comp_out = packer.begin_chunk();
                    // Whether the record was already written for an earlier target is
                    // decided from its start position (see `prev_end_for_target`).
                    let skip_dup = |orig_idx: usize, raw: &[u8]| {
                        let prev_end = prev_end_for_target[orig_idx];
                        prev_end > 0 && {
                            let raw_pos = i32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]);
                            raw_pos >= 0 && (raw_pos as usize + 1) <= prev_end
                        }
                    };
                    if pass {
                        stream.for_each_raw_record_ext(|orig_idx, raw, _rec, ext| {
                            if !skip_dup(orig_idx, raw) && predicate(raw_ref(raw)?)? {
                                kept += 1;
                                packer.keep(raw, ext, &mut comp_out)?;
                            }
                            Ok(())
                        })?;
                    } else {
                        stream.for_each_raw_record(|orig_idx, raw, _rec| {
                            if !skip_dup(orig_idx, raw) && predicate(raw_ref(raw)?)? {
                                kept += 1;
                                packer.push_raw(raw, &mut comp_out)?;
                            }
                            Ok(())
                        })?;
                    }
                    let copied = packer.finish_chunk(&mut comp_out)?;
                    Ok((kept, comp_out, copied))
                },
                |_, (kept, comp_out, copied)| {
                    total_kept = total_kept.saturating_add(kept);
                    total_copied = total_copied.saturating_add(copied);
                    let res = writer.write_compressed_bytes(&comp_out);
                    bufs.give(comp_out);
                    res
                },
            )
        });
        writer.add_copied_blocks(total_copied);
        finish_writer_call(writer, completed, total_kept)
    }

    /// Returns a pull-based iterator yielding owned [`RawRecord`]s across the whole file in strict
    /// file order, decoding chunks in parallel ahead of the consumer with bounded
    /// memory (see [`ParallelRawRecords`] for the pipeline and its in-flight bound; zero leaked
    /// background threads if dropped early).
    ///
    /// Without an index this reads nothing from the file: the first records are read when they are
    /// asked for.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // `RawRecord`s are cheaper to make than `bam::Record`s.
    /// for result in reader.raw_records()? {
    ///     let record = result?;
    ///     let _bytes = record.as_bytes();
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// An error while planning the chunks of the index. The iterator yields the errors described
    /// at [`ParallelRawRecords`].
    pub fn raw_records(&self) -> io::Result<ParallelRawRecords<'_>> {
        ParallelRawRecords::new(self)
    }

    /// Returns a pull-based iterator yielding owned [`noodles_bam::Record`]s across the whole file
    /// in strict file order, decoding chunks in parallel ahead of the consumer (zero leaked threads
    /// if dropped early).
    ///
    /// # Errors
    ///
    /// The errors of [`Self::raw_records`].
    #[deprecated(since = "0.1.0", note = "Use `ParallelReader::records` instead.")]
    pub fn bam_records(&self) -> io::Result<ParallelBamRecords<'_>> {
        Ok(ParallelBamRecords::new(self.raw_records()?))
    }

    /// Returns an iterator over every record of the file in file order, like the deprecated
    /// `bam_records` but without the `?`: an error while planning the chunks of the index is the
    /// first item of the iterator, and the iterator then ends.
    ///
    /// It has the name and the items of the `records()` of `noodles-bam`. The records are
    /// decoded in parallel ahead of the consumer, with bounded memory. For heavy work per
    /// record see [`Self::par_records`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    ///
    /// for result in fast.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The iterator yields the errors described at [`ParallelRawRecords`], and the error of
    /// planning the chunks as its first item.
    pub fn records(&self) -> ParallelBamRecords<'_> {
        ParallelBamRecords::new(match self.raw_records() {
            Ok(raw) => raw,
            Err(e) => ParallelRawRecords::failed(self, e),
        })
    }

    /// Returns a rayon [`ParallelIterator`] over every record of the file that the reader's
    /// filter accepts, for work that costs more than reading the record.
    ///
    /// It runs on the reader's own pool (the pool of the calling context if the reader has none).
    /// `collect` returns the records in file order, and `any`, `find_any`, `try_for_each` and
    /// an error stop the reading early. It is the iterator of [`ParRecords`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::io;
    /// use noodles_bam_par::ParallelReader;
    /// use rayon::prelude::*;
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    ///
    /// let lengths: Vec<usize> = fast
    ///     .par_records()
    ///     .map(|result| Ok(result?.sequence().len()))
    ///     .collect::<io::Result<_>>()?;
    /// # Ok::<_, io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// This does not fail: an error while planning the chunks of the index is the first item. A cancelled
    /// [`CancelToken`] gives [`io::ErrorKind::Interrupted`] items, never a short result without
    /// an error. See [`ParRecords`] for the rest.
    pub fn par_records(&self) -> ParRecords<'_> {
        ParRecords::whole_file(self)
    }

    /// Returns the records that intersect `region`, in file order, with the records and order of
    /// [`noodles_bam::io::Reader::query`], limited by the reader's filter.
    ///
    /// The reader is only borrowed, so queries can run at the same time. A region that is one
    /// small task is read on the calling thread, so a tiny query does not wait for the pool.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    /// let region = "sq0:8-13".parse()?;
    ///
    /// for result in fast.query(&region)?.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `NotFound` if the reader has no index, `InvalidInput` if `region` names a reference
    /// sequence that is not in the header or its interval is reversed. A region that starts
    /// beyond the end of its reference sequence selects nothing.
    ///
    /// Reading the records gives the errors described at [`ParallelRawRecords`]. For a broken
    /// record in an undamaged BGZF block they differ from those of `noodles-bam`:
    ///
    /// - A record that is too short for its own fields is `InvalidData`, not `UnexpectedEof`. It
    ///   is not checked if the reader's filter drops it.
    /// - A record whose reference sequence ID is not in the header is `InvalidData`, as in
    ///   htslib. `noodles-bam` leaves it out and goes on.
    /// - A record that starts in the region can be returned with an invalid CIGAR operation in
    ///   it. For a region with bounds, `noodles-bam` fails.
    pub fn query(&self, region: &Region) -> io::Result<Query<'_>> {
        Query::new(self, region)
    }

    /// Returns the unmapped records at the end of the file, like
    /// [`noodles_bam::io::Reader::query_unmapped`]: it starts at the last position of the index
    /// (the first record if the index has none) and returns every record flagged as unmapped,
    /// also one that has a position, if the reader's filter accepts it.
    ///
    /// This is not [`Self::par_unmapped`], which returns only the records without a reference
    /// sequence.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    ///
    /// for result in fast.query_unmapped()? {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `NotFound` if the reader has no index, `UnexpectedEof` if the file ends before the last
    /// position of the index (it was cut, or the index is of another file). For such a cut file,
    /// `noodles-bam` gives `InvalidInput` or no records and no error, depending on the position.
    ///
    /// The iterator yields the errors described at [`ParallelRawRecords`]. A mapped record is
    /// passed over by its flag: if it is too short for its own fields, that is not an error, where
    /// `noodles-bam` fails.
    pub fn query_unmapped(&self) -> io::Result<ParallelBamRecords<'_>> {
        let index = self.require_index()?;
        let mut filter = self.filter;
        let jobs = if filter.exclude_flags & Flags::UNMAPPED.bits() != 0 {
            // The filter drops every unmapped record.
            FileJobs::Chunks(Vec::new())
        } else {
            filter.include_flags |= Flags::UNMAPPED.bits();
            let start = index
                .last_first_record_start_position()
                .map_or(self.header_end, |p| p.max(self.header_end));
            plan_pull_tail(self, start)?
        };
        Ok(ParallelBamRecords::new(ParallelRawRecords::for_file(
            self, jobs, filter,
        )))
    }

    /// Fetches arbitrary BED/genomic regions using coalesced, byte-balanced `.bai`/`.csi` scheduling
    /// and zero-allocation [`crate::RecordRefExt::alignment_end_fast`].
    ///
    /// # Performance
    ///
    /// Preferred API for BED intervals and sparse/batched VCF-site genotyping. Coalesces nearby
    /// intervals within [`PlanConfig::merge_gap_bytes`] into a single BGZF sweep with zero-copy
    /// [`RecordRef`] callbacks. A task never takes a region shorter than an index leaf that starts
    /// in a leaf the task does not reach unless it touches the task's last region, so it does not
    /// stream the file between distant short regions. On high-depth hotspot exons, pre-batching clustered sites into
    /// `2–10 kb` regions prevents per-site task splitting and lets one CIGAR walk score every site
    /// in the batch.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:100000-101000".parse()?, "chr21:5000-6000".parse()?];
    ///
    /// // One value per task, sorted by contig and start. A task can cover several regions:
    /// // `for_each_record` passes the index of the region in `regions`.
    /// let per_task: Vec<u64> = reader.par_fetch_regions(&regions, |_task, stream| {
    ///     let mut n = 0u64;
    ///     stream.for_each_record(|_region_index, _rec| {
    ///         n += 1;
    ///         Ok(())
    ///     })?;
    ///     Ok(n)
    /// })?;
    /// # let _ = per_task;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_fetch_regions<T, F>(&self, regions: &[Region], f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(&RegionTask, &mut RegionRecordStream<'_>) -> io::Result<T> + Sync,
    {
        self.par_fetch_regions_with(regions, || (), |_, task, rs| f(task, rs))
    }

    /// Like [`Self::par_fetch_regions`], keeping one reusable worker-local state `S` per Rayon thread.
    ///
    /// See [`Self::par_fetch_regions`] for pre-batching notes on clustered VCF sites in deep exons.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RecordRefExt};
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:100000-101000".parse()?];
    ///
    /// // `Vec::new` makes one scratch buffer per thread.
    /// let gc = reader.par_fetch_regions_with(&regions, Vec::new, |seq: &mut Vec<u8>, _task, stream| {
    ///     let mut n = 0u64;
    ///     stream.for_each_record(|_region_index, rec| {
    ///         rec.decode_sequence_into(seq);
    ///         n += seq.iter().filter(|&&b| b == b'G' || b == b'C').count() as u64;
    ///         Ok(())
    ///     })?;
    ///     Ok(n)
    /// })?;
    /// # let _ = gc;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_fetch_regions_with<S, T, Init, F>(
        &self,
        regions: &[Region],
        init: Init,
        f: F,
    ) -> io::Result<Vec<T>>
    where
        S: Send,
        T: Send,
        Init: Fn() -> S + Sync,
        F: Fn(&mut S, &RegionTask, &mut RegionRecordStream<'_>) -> io::Result<T> + Sync,
    {
        let index = self.require_index()?;
        self.source.advise_random();
        let (tasks, single_prefix) = self.install(|| {
            plan_regions_with_filter(
                &self.header,
                index,
                regions,
                self.plan_config,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        let call_cancel = CancelToken::new();
        let mut results = self.run_pooled_tasks(
            tasks.len(),
            single_prefix,
            &init,
            false,
            &call_cancel,
            |state, _, stream, i| {
                let task = &tasks[i];
                let mut rs = RegionRecordStream { stream, task };
                let val = f(state, task, &mut rs)?;
                Ok((task.task_index, val))
            },
        )?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Like [`Self::par_fetch_regions`], keeping **one** reusable accumulator `T` per Rayon
    /// worker thread across all [`RegionTask`]s claimed by that thread (returned in worker order).
    ///
    /// Initializing once per thread (`<= n_threads` accumulators total instead of one per region
    /// task) avoids per-task heap allocations and cross-thread drops when collecting alignments or
    /// variant counts across thousands of targets.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:100000-101000".parse()?, "chr21:5000-6000".parse()?];
    ///
    /// // One counter per worker thread, in no fixed order.
    /// let per_thread = reader.par_fetch_regions_fold(&regions, || 0u64, |n, _task, stream| {
    ///     stream.for_each_record(|_region_index, _rec| {
    ///         *n += 1;
    ///         Ok(())
    ///     })
    /// })?;
    /// let total: u64 = per_thread.iter().sum();
    /// # let _ = total;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn par_fetch_regions_fold<T, Init, F>(
        &self,
        regions: &[Region],
        init: Init,
        f: F,
    ) -> io::Result<Vec<T>>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        F: Fn(&mut T, &RegionTask, &mut RegionRecordStream<'_>) -> io::Result<()> + Sync,
    {
        let index = self.require_index()?;
        if self.cancel_token.is_cancelled() || regions.is_empty() {
            return Ok(Vec::new());
        }
        self.source.advise_random();
        let (tasks, single_prefix) = self.install(|| {
            plan_regions_with_filter(
                &self.header,
                index,
                regions,
                self.plan_config,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        let call_cancel = CancelToken::new();
        self.run_pooled_workers(
            tasks.len(),
            single_prefix,
            &init,
            false,
            &call_cancel,
            |acc, _, stream, i| {
                let task = &tasks[i];
                let mut rs = RegionRecordStream { stream, task };
                f(acc, task, &mut rs)
            },
            std::convert::identity,
        )
    }

    /// Dispatches byte-balanced `(emit_interval, fetch_interval)` windows across `regions`
    /// (or the entire genome when `None`) with zero-allocation [`crate::RecordRefExt::alignment_end_fast`].
    ///
    /// Workers receive reads overlapping `task.fetch_interval` (`emit_interval ± halo_bp`) and
    /// should clip output to the disjoint 1-based `task.emit_interval` (`start..=end`).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // Count each read once: in the window where it starts. `None` is all reference sequences.
    /// let per_window: Vec<u64> = reader.par_windows(None, |task, stream| {
    ///     let (start, end) = task.emit_range();
    ///     let mut n = 0u64;
    ///     stream.for_each_record(|rec| {
    ///         if let Some(pos) = rec.alignment_start().transpose()? {
    ///             n += u64::from((start..=end).contains(&pos.get()));
    ///         }
    ///         Ok(())
    ///     })?;
    ///     Ok(n)
    /// })?;
    /// # let _ = per_window;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_windows<T, F>(&self, regions: Option<&[Region]>, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(&WindowTask, &mut WindowRecordStream<'_>) -> io::Result<T> + Sync,
    {
        self.par_windows_with(regions, || (), |_, task, ws| f(task, ws))
    }

    /// Like [`Self::par_windows`], creating one reusable worker-local state `S` via `init` per
    /// Rayon thread (e.g. `Vec::new` indexed by `scratch[pos - start]`).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RecordRefExt};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // One scratch `Vec` per thread, resized for each window.
    /// let covered: Vec<usize> = reader.par_windows_with(None, Vec::new, |depth: &mut Vec<u32>, task, stream| {
    ///     let (start, end) = task.emit_range();
    ///     depth.clear();
    ///     depth.resize(task.emit_len(), 0);
    ///     stream.for_each_record(|rec| {
    ///         if let (Some(s), Some(e)) = (rec.alignment_start().transpose()?, rec.alignment_end_fast().transpose()?) {
    ///             for pos in s.get().max(start)..=e.get().min(end) {
    ///                 depth[pos - start] += 1;
    ///             }
    ///         }
    ///         Ok(())
    ///     })?;
    ///     Ok(depth.iter().filter(|&&d| d > 0).count())
    /// })?;
    /// # let _ = covered;
    /// # Ok::<_, std::io::Error>(())
    /// ```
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
        F: Fn(&mut S, &WindowTask, &mut WindowRecordStream<'_>) -> io::Result<T> + Sync,
    {
        let index = self.require_index()?;
        if self.cancel_token.is_cancelled() {
            return Ok(Vec::new());
        }
        self.source.advise_sequential();
        let (windows, single_prefix) = self.install(|| {
            plan_windows_all(
                &self.header,
                index,
                regions,
                self.plan_config,
                false,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        let call_cancel = CancelToken::new();
        let mut results = self.run_pooled_tasks(
            windows.len(),
            single_prefix,
            &init,
            false,
            &call_cancel,
            |state, _, stream, i| {
                let task = &windows[i];
                let mut ws = WindowRecordStream { stream, task };
                let val = f(state, task, &mut ws)?;
                Ok((task.window_index, val))
            },
        )?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Streams byte-balanced genomic windows in parallel while delivering outputs to
    /// `consumer(window_index, item)` in strict genomic order with bounded memory (`<= max_in_flight`).
    ///
    /// Pairs [`Self::par_windows_with`]'s disjoint `emit_interval` / reusable `init` state with
    /// ordered backpressure for streaming writers.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// reader.par_windows_ordered(
    ///     None,
    ///     16,
    ///     || (),
    ///     |_state, task, stream| {
    ///         let mut n = 0u64;
    ///         stream.for_each_record(|_rec| {
    ///             n += 1;
    ///             Ok(())
    ///         })?;
    ///         Ok((task.emit_range(), n))
    ///     },
    ///     |_window_index, (range, n)| {
    ///         println!("{range:?}: {n} records"); // in genomic order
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
        Prod: Fn(&mut S, &WindowTask, &mut WindowRecordStream<'_>) -> io::Result<T> + Sync,
        Cons: FnMut(usize, T) -> io::Result<()>,
    {
        let index = self.require_index()?;
        let watch = CancelWatch::new([&self.cancel_token]);
        if self.cancel_token.is_cancelled() {
            return Ok(());
        }
        self.source.advise_sequential();
        let (mut windows, _) = self.install(|| {
            plan_windows_all(
                &self.header,
                index,
                regions,
                self.plan_config,
                false,
                self.excludes_unmapped(),
                self.adaptive_min_tasks(),
            )
        })?;
        windows.sort_unstable_by_key(|w| w.window_index);
        let call_cancel = CancelToken::new();

        run_ordered_bounded(
            self.pool.as_deref(),
            &windows,
            max_in_flight,
            &call_cancel,
            || watch.tripped(),
            || {
                self.checkout_stream(Some(&call_cancel))
                    .map(|stream| (init(), stream))
            },
            |(state, stream), task| {
                let mut ws = WindowRecordStream { stream, task };
                producer(state, task, &mut ws)
            },
            consumer,
        )
    }

    /// Streams all unplaced unmapped (`ref_id == None`) records at the tail of an indexed BAM
    /// in parallel across all threads (using index metadata + speculative record sync on large tails).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // The records with no reference sequence, at the end of the file.
    /// let per_chunk: Vec<u64> = reader.par_unmapped(|_chunk_index, stream| {
    ///     let mut n = 0u64;
    ///     stream.for_each_record(|_rec| {
    ///         n += 1;
    ///         Ok(())
    ///     })?;
    ///     Ok(n)
    /// })?;
    /// let unmapped: u64 = per_chunk.iter().sum();
    /// # let _ = unmapped;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `NotFound` if the reader has no index, `UnexpectedEof` if the file ends before the position
    /// where the index has the end of the placed records (the file was cut, or the index is of
    /// another file), the errors of reading the records, and those of `f`.
    pub fn par_unmapped<T, F>(&self, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(usize, &mut ChunkStream<'_>) -> io::Result<T> + Sync,
    {
        self.par_unmapped_with(|| (), |_, idx, cs| f(idx, cs))
    }

    /// Like [`Self::par_unmapped`] (see there for the errors), keeping reusable per-worker state
    /// `S`.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RecordRefExt};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// // `Vec::new` makes one scratch buffer per thread; every chunk of that thread reuses it.
    /// let per_chunk = reader.par_unmapped_with(Vec::new, |seq: &mut Vec<u8>, _chunk_index, stream| {
    ///     let mut bases = 0u64;
    ///     stream.for_each_record(|rec| {
    ///         rec.decode_sequence_into(seq);
    ///         bases += seq.len() as u64;
    ///         Ok(())
    ///     })?;
    ///     Ok(bases)
    /// })?;
    /// # let _ = per_chunk;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn par_unmapped_with<S, T, Init, F>(&self, init: Init, f: F) -> io::Result<Vec<T>>
    where
        S: Send,
        T: Send,
        Init: Fn() -> S + Sync,
        F: Fn(&mut S, usize, &mut ChunkStream<'_>) -> io::Result<T> + Sync,
    {
        let index = self.require_index()?;
        self.source.advise_sequential();

        let start_vpos = find_unmapped_start_vpos(self.header_end, index);
        let eof_vpos = tail_end(self.file_len, start_vpos)?;
        if start_vpos == eof_vpos {
            return Ok(Vec::new());
        }

        let chunks = self.install(|| {
            plan_unindexed_range(
                &self.header,
                start_vpos,
                eof_vpos,
                &self.source,
                self.verify_crc,
                self.plan_config,
                ChunkResults::Kept,
                Some(&self.cancel_token),
            )
        })?;

        // Push `ref_id == -1` filter directly into the C-header check, combining cleanly with user filter.
        let mut unmapped_filter = self.filter;
        if let Some(prev) = unmapped_filter.ref_id
            && prev != -1
        {
            return Ok(Vec::new());
        }
        unmapped_filter.ref_id = Some(-1);

        let call_cancel = CancelToken::new();
        let mut results = self.run_pooled_tasks(
            chunks.len(),
            chunks.len(),
            &init,
            false,
            &call_cancel,
            |state, _, stream, i| {
                stream.set_filter(unmapped_filter);
                let chunk = chunks[i];
                let mut cs = ChunkStream { stream, chunk };
                let val = f(state, chunk.chunk_index, &mut cs)?;
                Ok((chunk.chunk_index, val))
            },
        )?;

        results.sort_unstable_by_key(|(idx, _)| *idx);
        Ok(results.into_iter().map(|(_, v)| v).collect())
    }

    /// Plans the tasks that read `region` for [`Self::query`] (see there for the errors): at
    /// most [`PULL_TARGET_BYTES`] compressed each, in file order. The flag is `true` for a region
    /// without bounds (a whole reference sequence), which also returns records that have the
    /// reference sequence but no position, as `noodles-bam` does.
    pub(crate) fn plan_query(&self, region: &Region) -> io::Result<(Vec<RegionTask>, bool)> {
        let index = self.require_index()?;
        let plan = |target: u64| {
            let cfg = PlanConfig {
                target_chunk_bytes: target,
                ..self.plan_config
            };
            plan_regions_with_filter(
                &self.header,
                index,
                std::slice::from_ref(region),
                cfg,
                self.excludes_unmapped(),
                None,
            )
            .map(|(tasks, _)| tasks)
        };
        let target = self.plan_config.target_chunk_bytes.min(PULL_TARGET_BYTES);
        let mut tasks = plan(target)?;

        // A region of a few hundred KiB is one task at this target, and the pool cannot inflate
        // the next part while the caller reads the first. If the target was not set by the
        // caller, cut such a region into about two tasks per thread (not below 64 KiB each).
        let threads = self.pool_num_threads();
        let default_target = PlanConfig::default().target_chunk_bytes;
        if threads > 1 && self.plan_config.target_chunk_bytes == default_target {
            let total: u64 = tasks.iter().map(|t| t.estimated_comp_bytes).sum();
            let want = (threads * 2) as u64;
            if total > INLINE_SPAN_BYTES && (tasks.len() as u64) < want {
                let finer = (total / want).max(MIN_QUERY_TASK_BYTES);
                if finer < target {
                    tasks = plan(finer)?;
                }
            }
        }
        tasks.sort_unstable_by_key(|t| t.task_index);
        let interval = region.interval();
        let unbounded = interval.start().is_none() && interval.end().is_none();
        Ok((tasks, unbounded))
    }

    fn require_index(&self) -> io::Result<&BamIndex> {
        self.index.as_deref().ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::NotFound,
                "this call needs a .bai or .csi index and the reader has none: create one with \
                 `samtools index`, or pass it with `ParallelReaderBuilder::index(...)` (or \
                 `ParallelReader::from_source`)",
            )
        })
    }

    /// A [`PullFactory`] reading with this reader's filter and settings.
    pub(crate) fn pull_factory(&self, unplaced: bool, call_cancel: CancelToken) -> PullFactory {
        PullFactory::new(self, self.filter, unplaced, call_cancel, 0)
    }

    /// Runs `op` on this reader's pool (or in the current context if it has none).
    pub(crate) fn install_pool<R, F>(&self, op: F) -> R
    where
        F: FnOnce() -> R + Send,
        R: Send,
    {
        self.install(op)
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
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
///
/// let sizes = reader.par_map_chunks(|index, stream| {
///     let chunk = stream.chunk(); // `ByteChunk`: where this chunk is in the file
///     let mut n = 0u64;
///     stream.for_each_record(|_rec| {
///         n += 1;
///         Ok(())
///     })?;
///     Ok((index, chunk.estimated_comp_bytes, n))
/// })?;
/// # let _ = sizes;
/// # Ok::<_, std::io::Error>(())
/// ```
pub struct ChunkStream<'a> {
    stream: &'a mut BlockStream,
    chunk: ByteChunk,
}

impl fmt::Debug for ChunkStream<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ChunkStream")
            .field("chunk", &self.chunk)
            .finish_non_exhaustive()
    }
}

impl ChunkStream<'_> {
    /// Returns metadata for the active [`ByteChunk`].
    ///
    /// See the example on [`ChunkStream`].
    pub fn chunk(&self) -> ByteChunk {
        self.chunk
    }

    /// Streams every [`RecordRef`] in this chunk matching the reader's filter to `f`.
    ///
    /// See the example on [`ChunkStream`].
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record(|_, rec| f(rec))
    }

    /// Streams every matching record in this chunk, passing both the raw binary bytes
    /// (for 1-copy [`RawRecord`]) and zero-copy [`RecordRef`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RawRecord};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// let copies = reader.par_map_chunks(|_chunk_index, stream| {
    ///     let mut kept = Vec::new();
    ///     stream.for_each_raw_record(|raw, rec| {
    ///         if rec.flags().is_reverse_complemented() {
    ///             kept.push(RawRecord::from_raw_bytes(raw)?); // one copy of the record
    ///         }
    ///         Ok(())
    ///     })?;
    ///     Ok(kept)
    /// })?;
    /// # let _ = copies;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn for_each_raw_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(&[u8], RecordRef<'_>) -> io::Result<()>,
    {
        self.stream
            .stream_raw_while(self.chunk.start, self.chunk.end, |raw, rec| {
                f(raw, rec)?;
                Ok(true)
            })?;
        self.stream.check_chunk_end(self.chunk.end)
    }

    /// [`Self::for_each_raw_record`] that also passes each record's block-level extent.
    pub(crate) fn for_each_raw_record_ext<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(&[u8], RecordRef<'_>, &RecExt<'_>) -> io::Result<()>,
    {
        let chunk = self.chunk;
        self.stream.stream_raw_ext_while::<true, _>(
            chunk.start,
            chunk.end,
            chunk.end.compressed(),
            |raw, ext| {
                let rec = RecordRef::new(raw).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "BAM record shorter than 32 bytes",
                    )
                })?;
                f(raw, rec, ext)?;
                Ok(true)
            },
        )?;
        self.stream.check_chunk_end(chunk.end)
    }
}

/// Streaming handle for a coalesced [`RegionTask`].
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
/// // A record is passed once for each region that it overlaps; `region_index` indexes `regions`.
/// let hits = reader.par_fetch_regions(&regions, |_task, stream| {
///     let mut hits = Vec::new();
///     stream.for_each_record(|region_index, rec| {
///         hits.push((region_index, rec.alignment_start().transpose()?));
///         Ok(())
///     })?;
///     Ok(hits)
/// })?;
/// # let _ = hits;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
pub struct RegionRecordStream<'a> {
    stream: &'a mut BlockStream,
    task: &'a RegionTask,
}

impl fmt::Debug for RegionRecordStream<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("RegionRecordStream")
            .field("task", &self.task)
            .finish_non_exhaustive()
    }
}

impl RegionRecordStream<'_> {
    /// Streams matching `(original_region_index, &RecordRef<'_>)` hits for this task.
    ///
    /// See the example on [`RegionRecordStream`].
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(usize, &RecordRef<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record(|orig_idx, _, rec| f(orig_idx, rec))
    }

    /// Like [`Self::for_each_record`], passing raw binary record bytes as well.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RawRecord};
    /// use noodles_core::Region;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let regions: Vec<Region> = vec!["chr20:100-200".parse()?];
    ///
    /// let copies = reader.par_fetch_regions(&regions, |_task, stream| {
    ///     let mut kept = Vec::new();
    ///     stream.for_each_raw_record(|_region_index, raw, _rec| {
    ///         kept.push(RawRecord::from_raw_bytes(raw)?);
    ///         Ok(())
    ///     })?;
    ///     Ok(kept)
    /// })?;
    /// # let _ = copies;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn for_each_raw_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(usize, &[u8], &RecordRef<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record_impl::<false, _>(|idx, raw, rec, _| f(idx, raw, rec))
    }

    /// [`Self::for_each_raw_record`] that also passes each hit's block-level extent.
    pub(crate) fn for_each_raw_record_ext<F>(&mut self, f: F) -> io::Result<()>
    where
        F: FnMut(usize, &[u8], &RecordRef<'_>, &RecExt<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record_impl::<true, _>(f)
    }

    fn for_each_raw_record_impl<const EXT: bool, F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(usize, &[u8], &RecordRef<'_>, &RecExt<'_>) -> io::Result<()>,
    {
        self.scan_impl::<EXT, _>(false, |idx, raw, rec, ext| {
            f(idx, raw, rec, ext)?;
            Ok(true)
        })
    }

    /// The scan behind every `for_each_*` of this stream. `f` returns `Ok(false)` to stop it.
    ///
    /// With `unplaced`, a record that has this task's reference sequence but no position is
    /// passed to `f` (with the index of the first target) when the first target is not a
    /// de-duplicated tile; a region of a whole reference sequence returns such records in stock
    /// `noodles-bam` (see `query::intersects`). Without it they are skipped, as they always were.
    fn scan_impl<const EXT: bool, F>(&mut self, unplaced: bool, mut f: F) -> io::Result<()>
    where
        F: FnMut(usize, &[u8], &RecordRef<'_>, &RecExt<'_>) -> io::Result<bool>,
    {
        let task = self.task;
        if task.targets.is_empty() {
            return Ok(());
        }
        let emit_unplaced = unplaced && task.targets[0].dedup_start.is_none();
        let monotonic_ends = task.targets.windows(2).all(|w| w[0].end <= w[1].end);
        let mut cursor_idx = 0usize;
        let mut active_targets: Vec<usize> = Vec::new();
        let mut next_target = 0usize;
        let reference_count = self.stream.reference_count();

        for (chunk_idx, bgzf_chunk) in task.bgzf_chunks.iter().enumerate() {
            let chunk_hint_c = chunk_readahead_hint(&task.bgzf_chunks, chunk_idx);
            let keep_going = self.stream.stream_raw_ext_while::<EXT, _>(
                bgzf_chunk.start(),
                bgzf_chunk.end(),
                chunk_hint_c,
                |raw, ext| {
                    let rec = RecordRef::new(raw).ok_or_else(|| {
                        io::Error::new(
                            io::ErrorKind::InvalidData,
                            "BAM record shorter than 32 bytes",
                        )
                    })?;
                    let (rec_ref, align_start_opt) = parse_raw_ref_and_pos(raw)?;
                    let Some(rec_ref) = rec_ref else {
                        return Ok(false);
                    };
                    if rec_ref < task.reference_sequence_id {
                        return Ok(true);
                    }
                    if rec_ref > task.reference_sequence_id {
                        check_later_contig(rec_ref, reference_count)?;
                        return Ok(false);
                    }

                    let Some(align_start_bp) = align_start_opt else {
                        if emit_unplaced && !f(task.targets[0].original_index, raw, &rec, ext)? {
                            return Ok(false);
                        }
                        return Ok(true);
                    };

                    if align_start_bp > task.max_target_end.get() {
                        return Ok(false);
                    }

                    if monotonic_ends {
                        while cursor_idx < task.targets.len()
                            && task.targets[cursor_idx].end.get() < align_start_bp
                        {
                            cursor_idx += 1;
                        }
                        if cursor_idx >= task.targets.len() {
                            return Ok(false);
                        }

                        let cur_target = &task.targets[cursor_idx];
                        if cursor_idx + 1 == task.targets.len()
                            && align_start_bp >= cur_target.start.get()
                        {
                            if align_start_bp <= cur_target.end.get()
                                && cur_target
                                    .dedup_start
                                    .is_none_or(|d| align_start_bp >= d.get())
                                && !f(cur_target.original_index, raw, &rec, ext)?
                            {
                                return Ok(false);
                            }
                            return Ok(true);
                        }

                        let align_end_bp = match alignment_span_fast_raw(raw)? {
                            Some(span) => {
                                align_start_bp.checked_add(span - 1).ok_or_else(|| {
                                    io::Error::new(
                                        io::ErrorKind::InvalidData,
                                        "alignment end position overflow",
                                    )
                                })?
                            }
                            None => align_start_bp,
                        };

                        for t in &task.targets[cursor_idx..] {
                            if t.start.get() > align_end_bp {
                                break;
                            }
                            if align_end_bp >= t.start.get()
                                && align_start_bp <= t.end.get()
                                && t.dedup_start.is_none_or(|d| align_start_bp >= d.get())
                                && !f(t.original_index, raw, &rec, ext)?
                            {
                                return Ok(false);
                            }
                        }

                        return Ok(true);
                    }

                    let align_end_bp = match alignment_span_fast_raw(raw)? {
                        Some(span) => align_start_bp.checked_add(span - 1).ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                "alignment end position overflow",
                            )
                        })?,
                        None => align_start_bp,
                    };

                    active_targets.retain(|&idx| task.targets[idx].end.get() >= align_start_bp);
                    while next_target < task.targets.len()
                        && task.targets[next_target].start.get() <= align_end_bp
                    {
                        if task.targets[next_target].end.get() >= align_start_bp {
                            active_targets.push(next_target);
                        }
                        next_target += 1;
                    }
                    if active_targets.is_empty() && next_target >= task.targets.len() {
                        return Ok(false);
                    }
                    for &idx in &active_targets {
                        let t = &task.targets[idx];
                        if t.start.get() > align_end_bp {
                            break;
                        }
                        if t.dedup_start.is_none_or(|d| align_start_bp >= d.get())
                            && !f(t.original_index, raw, &rec, ext)?
                        {
                            return Ok(false);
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
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
///
/// // The stream passes the reads of the fetch interval; clip to `task.emit_range()`.
/// let per_window = reader.par_windows(None, |task, stream| {
///     let (start, end) = task.emit_range();
///     let mut n = 0u64;
///     stream.for_each_record(|rec| {
///         if let Some(pos) = rec.alignment_start().transpose()? {
///             n += u64::from((start..=end).contains(&pos.get()));
///         }
///         Ok(())
///     })?;
///     Ok(n)
/// })?;
/// # let _ = per_window;
/// # Ok::<_, std::io::Error>(())
/// ```
pub struct WindowRecordStream<'a> {
    stream: &'a mut BlockStream,
    task: &'a WindowTask,
}

impl fmt::Debug for WindowRecordStream<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("WindowRecordStream")
            .field("task", &self.task)
            .finish_non_exhaustive()
    }
}

impl WindowRecordStream<'_> {
    /// Streams every matching [`RecordRef`] on `task.reference_sequence_id` intersecting
    /// `task.fetch_interval` in coordinate order.
    ///
    /// See the example on [`WindowRecordStream`].
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record(|_, rec| f(rec))
    }

    /// Like [`Self::for_each_record`], passing raw binary record bytes as well.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    ///
    /// let bytes = reader.par_windows(None, |_task, stream| {
    ///     let mut bytes = 0usize;
    ///     stream.for_each_raw_record(|raw, _rec| {
    ///         bytes += raw.len();
    ///         Ok(())
    ///     })?;
    ///     Ok(bytes)
    /// })?;
    /// # let _ = bytes;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn for_each_raw_record<F>(&mut self, f: F) -> io::Result<()>
    where
        F: FnMut(&[u8], RecordRef<'_>) -> io::Result<()>,
    {
        let task = self.task;
        let fetch_start = task.fetch_interval.start().unwrap_or(Position::MIN);
        let fetch_end = task.fetch_interval.end().unwrap_or(Position::MAX);
        stream_interval_records(
            self.stream,
            task.reference_sequence_id,
            fetch_start,
            fetch_end,
            &task.bgzf_chunks,
            f,
        )
    }
}

#[inline(always)]
pub(crate) fn parse_raw_ref_and_pos(raw: &[u8]) -> io::Result<(Option<usize>, Option<usize>)> {
    debug_assert!(raw.len() >= 32);
    let raw_ref = i32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]);
    let ref_id = if raw_ref == -1 {
        None
    } else if raw_ref < -1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BAM reference sequence ID {raw_ref}"),
        ));
    } else {
        Some(raw_ref as usize)
    };

    let raw_pos = i32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]);
    let align_start_bp = if raw_pos == -1 {
        None
    } else if raw_pos < -1 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BAM alignment start position {raw_pos}"),
        ));
    } else {
        let bp = (raw_pos as usize).checked_add(1).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM alignment start overflow")
        })?;
        Some(bp)
    };

    Ok((ref_id, align_start_bp))
}

/// Checks the contig number of a record that sorts after the contig of a region scan, and so ends
/// the scan.
///
/// A number that the header does not have says nothing about the order of the file: more records
/// of the region may follow, so ending there would lose them. It is an error, as in htslib
/// (`sam_read1_bam`, which its region iterator uses).
#[cold]
#[inline(never)]
pub(crate) fn check_later_contig(rec_ref: usize, reference_count: usize) -> io::Result<()> {
    if rec_ref < reference_count {
        return Ok(());
    }
    Err(io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "invalid BAM reference sequence ID {rec_ref}: the header has {reference_count} \
             reference sequences"
        ),
    ))
}

#[inline]
pub(crate) fn chunk_readahead_hint(bgzf_chunks: &[Chunk], idx: usize) -> u64 {
    let start_c = bgzf_chunks[idx].start().compressed();
    let mut hint_end = bgzf_chunks[idx].end().compressed();
    let cap = start_c.saturating_add(COMP_READAHEAD_BYTES as u64);
    for next in &bgzf_chunks[idx + 1..] {
        if next.start().compressed().saturating_sub(hint_end) > SMALL_SEEK_READAHEAD_BYTES as u64
            || next.end().compressed() > cap
        {
            break;
        }
        hint_end = hint_end.max(next.end().compressed());
    }
    hint_end
}

/// Streams the records of one task to `f` (`false` from `f` stops the stream early).
///
/// Returns `true` iff the stream was cut short by cancellation, i.e. `f` did not see all the
/// records of the task. A stop requested by `f` or by the task's end is `false`.
pub(crate) fn stream_task_raw_bytes<F>(
    stream: &mut BlockStream,
    ref_id: usize,
    max_end_bp: usize,
    bgzf_chunks: &[Chunk],
    mut f: F,
) -> io::Result<bool>
where
    F: FnMut(&[u8], usize) -> io::Result<bool>,
{
    let reference_count = stream.reference_count();
    for (idx, bgzf_chunk) in bgzf_chunks.iter().enumerate() {
        let hint_c = chunk_readahead_hint(bgzf_chunks, idx);
        let keep_going = stream.stream_raw_bytes_while_with_hint(
            bgzf_chunk.start(),
            bgzf_chunk.end(),
            hint_c,
            |raw| {
                let (rec_ref, align_start_opt) = parse_raw_ref_and_pos(raw)?;
                let Some(rec_ref) = rec_ref else {
                    return Ok(false);
                };
                if rec_ref < ref_id {
                    return Ok(true);
                }
                if rec_ref > ref_id {
                    check_later_contig(rec_ref, reference_count)?;
                    return Ok(false);
                }

                let Some(align_start_bp) = align_start_opt else {
                    return Ok(true);
                };
                if align_start_bp > max_end_bp {
                    return Ok(false);
                }

                f(raw, align_start_bp)
            },
        )?;

        if !keep_going {
            return Ok(stream.last_scan_cancelled());
        }
    }

    Ok(false)
}

pub(crate) fn stream_interval_records<F>(
    stream: &mut BlockStream,
    ref_id: usize,
    fetch_start: Position,
    fetch_end: Position,
    bgzf_chunks: &[Chunk],
    mut f: F,
) -> io::Result<()>
where
    F: FnMut(&[u8], RecordRef<'_>) -> io::Result<()>,
{
    let fetch_start_bp = fetch_start.get();
    let fetch_end_bp = fetch_end.get();
    stream_task_raw_bytes(
        stream,
        ref_id,
        fetch_end_bp,
        bgzf_chunks,
        |raw, align_start_bp| {
            if align_start_bp < fetch_start_bp {
                let Some(span) = alignment_span_fast_raw(raw)? else {
                    return Ok(true);
                };
                let align_end_bp = align_start_bp.checked_add(span - 1).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "alignment end position overflow",
                    )
                })?;
                if align_end_bp < fetch_start_bp {
                    return Ok(true);
                }
            }
            let rec = RecordRef::new(raw).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM record shorter than 32 bytes",
                )
            })?;
            f(raw, rec)?;
            Ok(true)
        },
    )
    .map(|_| ())
}

/// Discovers and loads an associated `.bai` or `.csi` index (`<bam>.bai`, `.bai`, `<bam>.csi`, `.csi`).
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::discover_associated_index;
///
/// // Looks for `sample.bam.bai`, `sample.bai`, `sample.bam.csi` and `sample.csi`, in this order.
/// match discover_associated_index("sample.bam")? {
///     Some(index) => println!("found an index: {}", matches!(index, noodles_bam_par::Index::Bai(_))),
///     None => println!("no index"),
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
pub fn discover_associated_index<P: AsRef<Path>>(bam_path: P) -> io::Result<Option<BamIndex>> {
    let bam_path = bam_path.as_ref();
    let bai_added = bam_path.with_added_extension("bai");
    if bai_added.exists() {
        return bai::fs::read(bai_added).map(BamIndex::Bai).map(Some);
    }
    let bai_replaced = bam_path.with_extension("bai");
    if bai_replaced.exists() {
        return bai::fs::read(bai_replaced).map(BamIndex::Bai).map(Some);
    }
    let csi_added = bam_path.with_added_extension("csi");
    if csi_added.exists() {
        return csi::fs::read(csi_added).map(BamIndex::Csi).map(Some);
    }
    let csi_replaced = bam_path.with_extension("csi");
    if csi_replaced.exists() {
        return csi::fs::read(csi_replaced).map(BamIndex::Csi).map(Some);
    }
    Ok(None)
}

#[inline(always)]
fn add_depth_interval_diff(
    depths: &mut [u32],
    ref_pos: usize,
    op_len: usize,
    start: usize,
    end: usize,
) {
    if op_len == 0 || depths.is_empty() {
        return;
    }
    let op_end = ref_pos.saturating_add(op_len - 1);
    if op_end >= start {
        let lo = ref_pos.max(start) - start;
        let hi = op_end.min(end) - start;
        depths[lo] = depths[lo].wrapping_add(1);
        if hi + 1 < depths.len() {
            depths[hi + 1] = depths[hi + 1].wrapping_sub(1);
        }
    }
}

/// Accumulates interval `+1` / `-1` difference markers directly into `depths` for CIGAR depth ops.
#[inline]
pub(crate) fn accumulate_raw_depth_diff(
    raw: &[u8],
    align_start_bp: usize,
    start: usize,
    end: usize,
    depths: &mut [u32],
) -> io::Result<()> {
    if raw.len() < 32 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BAM record shorter than 32 bytes",
        ));
    }
    let l_read_name = usize::from(raw[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
    if n_cigar_op == 0 {
        return Ok(());
    }
    let cigar_start = 32 + l_read_name;
    let stored_bytes = raw
        .get(cigar_start..cigar_start + n_cigar_op * 4)
        .ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "invalid BAM CIGAR byte length")
        })?;

    if n_cigar_op == 1 {
        let word = u32::from_le_bytes([
            stored_bytes[0],
            stored_bytes[1],
            stored_bytes[2],
            stored_bytes[3],
        ]);
        let code = word & 0x0F;
        if code > 8 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM CIGAR op code {code}"),
            ));
        }
        // A lone `l_seq S` may be a `CG` placeholder (htslib resolves any `n_cigar >= 1`); every
        // other single op is final and handled without touching the aux block.
        if code != 4 {
            if align_start_bp <= end && matches!(code, 0 | 7 | 8) {
                add_depth_interval_diff(depths, align_start_bp, (word >> 4) as usize, start, end);
            }
            return Ok(());
        }
    }

    // Walk the CIGAR htslib walks: `effective_cigar` returns after one compare (the stored
    // CIGAR) unless the first op is `l_seq S`, in which case it may return the `CG` payload.
    let eff = crate::ext::effective_cigar(raw)?;
    if n_cigar_op == 1 && !eff.from_cg {
        return Ok(());
    }
    let cigar_bytes = &raw[eff.off..eff.off + eff.n_ops as usize * 4];

    let (chunks, remainder) = cigar_bytes.as_chunks::<4>();
    debug_assert!(remainder.is_empty());

    // A zero-length `M`/`D`/`N`/`=`/`X` op changes which op htslib reports at the columns after
    // it (`resolve_cigar2`): rare, replayed column by column.
    if chunks.iter().any(|c| {
        let w = u32::from_le_bytes(*c);
        w >> 4 == 0 && matches!(w & 0x0F, 0 | 2 | 3 | 7 | 8)
    }) {
        return accumulate_zero_len_depth_diff(chunks, align_start_bp, start, end, depths);
    }

    let mut ref_pos = align_start_bp;
    for &chunk in chunks {
        let word = u32::from_le_bytes(chunk);
        let code = word & 0x0F;
        if code > 8 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM CIGAR op code {code}"),
            ));
        }
        if ref_pos > end {
            break;
        }
        let op_len = (word >> 4) as usize;
        match code {
            // M, =, X consume reference and contribute read depth.
            0 | 7 | 8 => {
                add_depth_interval_diff(depths, ref_pos, op_len, start, end);
                ref_pos = ref_pos.saturating_add(op_len);
            }
            // D, N consume reference without contributing read depth (`samtools depth` parity).
            2 | 3 => {
                ref_pos = ref_pos.saturating_add(op_len);
            }
            _ => {}
        }
    }

    Ok(())
}

/// [`accumulate_raw_depth_diff`] for a CIGAR with a zero-length `M`/`D`/`N`/`=`/`X` op: replays
/// htslib's `resolve_cigar2` per column (one op jump per column, `ops` that do not consume the
/// reference are skipped) and counts the columns whose reported op is `M`/`=`/`X`.
fn accumulate_zero_len_depth_diff(
    ops: &[[u8; 4]],
    align_start_bp: usize,
    start: usize,
    end: usize,
    depths: &mut [u32],
) -> io::Result<()> {
    let mut ref_ops: Vec<(u32, usize)> = Vec::with_capacity(ops.len());
    for &chunk in ops {
        let word = u32::from_le_bytes(chunk);
        let code = word & 0x0F;
        if code > 8 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM CIGAR op code {code}"),
            ));
        }
        if matches!(code, 0 | 2 | 3 | 7 | 8) {
            ref_ops.push((code, (word >> 4) as usize));
        }
    }
    let span: usize = ref_ops.iter().map(|&(_, l)| l).sum();
    let read_end = align_start_bp.saturating_add(span); // exclusive; zero span: no column
    let last_col = end.min(read_end.saturating_sub(1));
    let (mut k, mut x, mut last) = (0usize, align_start_bp, align_start_bp);
    let mut run: Option<usize> = None;
    let mut flush = |run_start: usize, run_end: usize| {
        add_depth_interval_diff(depths, run_start, run_end - run_start, start, end);
    };
    for t in align_start_bp..=last_col {
        let due = (last + 1).max(x + ref_ops[k].1);
        if due <= t {
            x += ref_ops[k].1;
            k += 1;
            last = due;
            if k >= ref_ops.len() {
                break;
            }
        }
        let counted = matches!(ref_ops[k].0, 0 | 7 | 8);
        match (counted, run) {
            (true, None) if t >= start => run = Some(t),
            (false, Some(r)) => {
                flush(r, t);
                run = None;
            }
            _ => {}
        }
    }
    if let Some(r) = run {
        flush(r, last_col + 1);
    }
    Ok(())
}

/// Converts in-place wrapping difference markers in `depths` into final per-base read counts.
#[inline]
pub(crate) fn finalize_depth_diff(depths: &mut [u32]) {
    let mut running: u32 = 0;
    for d in depths.iter_mut() {
        running = running.wrapping_add(*d);
        *d = running;
    }
}

/// Fluent builder-style handle returned by [`ParallelReader::pileup`] and
/// [`ParallelReader::pileup_regions`].
///
/// # Which pileup API
///
/// | You want | Use |
/// |---|---|
/// | Columns of one region | `reader.pileup(&region).map(..)` / `.for_each(..)` / `.reduce(..)` |
/// | Many regions | [`reader.pileup_regions(&regions)`](ParallelReader::pileup_regions) |
/// | Only some sites (VCF) | [`par_pileup_sites`](ParallelReader::par_pileup_sites) / [`par_pileup_sites_fold`](ParallelReader::par_pileup_sites_fold) |
/// | Your own windows, per-window state | [`par_pileup_windows`](ParallelReader::par_pileup_windows) / [`par_pileup_windows_fold`](ParallelReader::par_pileup_windows_fold) |
/// | Depth only | [`par_depth`](ParallelReader::par_depth) |
/// | Tumor/normal, cohorts | `MultiBamReader::par_pileup*` ([`MultiBamReader`](crate::MultiBamReader)) |
///
/// Every call here runs [`par_pileup_windows`](ParallelReader::par_pileup_windows) underneath, so
/// the order of the results (header contig order for several regions), the clamping of a region to
/// its contig (no column past the contig end, also for reads that overhang it) and the cancel
/// behavior (the complete windows only) are the ones described there. [`PileupConfig::max_depth`]
/// is applied per region, as `fetch(region)` + `pileup()` do in `rust-htslib`: overlapping or
/// identical regions are one fetch, regions that only touch are separate fetches.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let region = "chr20:1-1000000".parse()?;
///
/// // Columns with at least 30 reads and bases of quality 20 or more, in genomic order.
/// let deep = reader
///     .pileup(&region)
///     .min_base_quality(20)
///     .skip_empty(true)
///     .filter_map(|col| Ok((col.depth() >= 30).then(|| col.pos())))?;
/// # let _ = deep;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
#[must_use = "a pileup query reads nothing until it is run"]
#[derive(Clone, Copy, Debug)]
pub struct PileupQuery<'a> {
    reader: &'a ParallelReader,
    regions: &'a [Region],
    config: PileupConfig,
}

impl<'a> PileupQuery<'a> {
    /// Overrides the [`PileupConfig`] for this query.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, PileupConfig};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-1000".parse()?;
    ///
    /// let config = PileupConfig::default().with_min_base_quality(20).with_skip_empty(false);
    /// let depths = reader.pileup(&region).config(config).map(|col| Ok(col.depth()))?;
    /// # let _ = depths;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub const fn config(mut self, config: PileupConfig) -> Self {
        self.config = config;
        self
    }

    /// Sets [`PileupConfig::max_depth`] for this query.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-1000".parse()?;
    ///
    /// // htslib's rule: at most 250 reads are admitted per start position (see `PileupConfig`).
    /// let depths = reader.pileup(&region).max_depth(250).map(|col| Ok(col.depth()))?;
    /// # let _ = depths;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    #[inline]
    pub const fn max_depth(mut self, max_depth: usize) -> Self {
        self.config.max_depth = max_depth;
        self
    }

    /// Sets [`PileupConfig::min_base_quality`] for this query.
    ///
    /// See the example on [`PileupQuery`].
    #[inline]
    pub const fn min_base_quality(mut self, min_base_quality: u8) -> Self {
        self.config.min_base_quality = min_base_quality;
        self
    }

    /// Sets [`PileupConfig::skip_empty`] for this query.
    ///
    /// See the example on [`PileupQuery`].
    #[inline]
    pub const fn skip_empty(mut self, skip_empty: bool) -> Self {
        self.config.skip_empty = skip_empty;
        self
    }

    /// Visits every emitted [`PileupColumn`] in parallel across byte-weighted windows.
    ///
    /// Same as [`ParallelReader::par_pileup`] with this query's config. After a [`CancelToken`]
    /// fires it returns `Ok` with the complete windows only, which are not always a prefix; see
    /// *Cancellation* at [`ParallelReader::par_pileup_windows`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::atomic::{AtomicU64, Ordering};
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-1000000".parse()?;
    /// let bases = AtomicU64::new(0);
    ///
    /// // The closure runs on every thread, in no fixed order. Same as `par_pileup`.
    /// reader.pileup(&region).for_each(|col| {
    ///     bases.fetch_add(col.depth() as u64, Ordering::Relaxed);
    ///     Ok(())
    /// })?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn for_each<F>(self, f: F) -> io::Result<()>
    where
        F: Fn(PileupColumn<'_>) -> io::Result<()> + Sync,
    {
        let _ = self.reader.par_pileup_windows(
            Some(self.regions),
            self.config,
            || (),
            |_, _task, col| f(col),
        )?;
        Ok(())
    }

    /// Maps every emitted [`PileupColumn`] to `T` in parallel, returning results in strict genomic order.
    ///
    /// Same as [`ParallelReader::par_pileup_map`] with this query's config. After a [`CancelToken`]
    /// fires it returns `Ok` with the complete windows only, which are not always a prefix; see
    /// *Cancellation* at [`ParallelReader::par_pileup_windows`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-1000000".parse()?;
    ///
    /// // One value per column, in genomic order. Same as `par_pileup_map`.
    /// let columns: Vec<(usize, usize)> = reader
    ///     .pileup(&region)
    ///     .map(|col| Ok((col.pos(), col.depth())))?;
    /// # let _ = columns;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn map<T, F>(self, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(PileupColumn<'_>) -> io::Result<T> + Sync,
    {
        self.filter_map(|col| f(col).map(Some))
    }

    /// Filters and maps emitted [`PileupColumn`]s in parallel, keeping only `Some(T)` in strict genomic order.
    ///
    /// Same as [`ParallelReader::par_pileup_filter_map`] with this query's config. After a
    /// [`CancelToken`] fires it returns `Ok` with the complete windows only, which are not always a
    /// prefix; see *Cancellation* at [`ParallelReader::par_pileup_windows`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-1000000".parse()?;
    ///
    /// // Same as `par_pileup_filter_map`.
    /// let deep: Vec<usize> = reader
    ///     .pileup(&region)
    ///     .filter_map(|col| Ok((col.depth() >= 30).then(|| col.pos())))?;
    /// # let _ = deep;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn filter_map<T, F>(self, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        F: Fn(PileupColumn<'_>) -> io::Result<Option<T>> + Sync,
    {
        let parts = self.windows(Vec::new, |acc, _task, col| {
            if let Some(item) = f(col)? {
                acc.push(item);
            }
            Ok(())
        })?;
        Ok(flatten_window_vecs(parts))
    }

    /// Folds [`PileupColumn`]s per window in parallel and reduces window accumulators in strict
    /// genomic order into a single `T` (returns `init()` if no windows match).
    ///
    /// Same as [`ParallelReader::par_pileup_reduce`] with this query's config. After a
    /// [`CancelToken`] fires it returns `Ok` with the complete windows only, which are not always a
    /// prefix; see *Cancellation* at [`ParallelReader::par_pileup_windows`]. Only the accumulators
    /// of the complete windows are reduced.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-1000000".parse()?;
    ///
    /// // Same as `par_pileup_reduce`.
    /// let total_depth: u64 = reader.pileup(&region).reduce(
    ///     || 0u64,
    ///     |acc, col| {
    ///         *acc += col.depth() as u64;
    ///         Ok(())
    ///     },
    ///     |a, b| a + b,
    /// )?;
    /// # let _ = total_depth;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn reduce<T, Init, Fold, Reduce>(
        self,
        init: Init,
        fold: Fold,
        reduce: Reduce,
    ) -> io::Result<T>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        Fold: Fn(&mut T, PileupColumn<'_>) -> io::Result<()> + Sync,
        Reduce: FnMut(T, T) -> T,
    {
        let parts = self.windows(&init, |acc, _task, col| fold(acc, col))?;
        Ok(parts.into_iter().reduce(reduce).unwrap_or_else(init))
    }

    /// Streams [`PileupColumn`]s across byte-balanced windows reusing per-window accumulators.
    ///
    /// One value per window, as [`ParallelReader::par_pileup_windows`] returns them. After a
    /// [`CancelToken`] fires it returns `Ok` with the complete windows only, which are not always a
    /// prefix; see *Cancellation* at [`ParallelReader::par_pileup_windows`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let region = "chr20:1-1000000".parse()?;
    ///
    /// // One `Vec` per window, in genomic order. `task` is the window that holds the column.
    /// let per_window: Vec<Vec<usize>> = reader.pileup(&region).windows(Vec::new, |acc, task, col| {
    ///     if col.depth() > 0 {
    ///         acc.push(col.pos() - task.emit_range().0);
    ///     }
    ///     Ok(())
    /// })?;
    /// # let _ = per_window;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn windows<T, Init, F>(self, init: Init, f: F) -> io::Result<Vec<T>>
    where
        T: Send,
        Init: Fn() -> T + Sync,
        F: Fn(&mut T, &WindowTask, PileupColumn<'_>) -> io::Result<()> + Sync,
    {
        self.reader
            .par_pileup_windows(Some(self.regions), self.config, init, f)
    }
}

#[inline]
pub(crate) fn flatten_window_vecs<T>(parts: Vec<Vec<T>>) -> Vec<T> {
    let total: usize = parts.iter().map(Vec::len).sum();
    let mut out = Vec::with_capacity(total);
    for mut part in parts {
        out.append(&mut part);
    }
    out
}

fn push_merged_region(
    ref_seqs: &noodles_sam::header::ReferenceSequences,
    ref_id: usize,
    start: usize,
    end: usize,
    last_contig_end: &mut Option<(usize, usize)>,
    merged_regions: &mut Vec<Region>,
    prev_end_for_target: &mut Vec<usize>,
) -> io::Result<()> {
    let (name, _) = ref_seqs.get_index(ref_id).ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("missing reference sequence entry for index {ref_id}"),
        )
    })?;
    let s_pos =
        Position::try_from(start).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    let e_pos =
        Position::try_from(end).map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, e))?;
    let prev_end = match *last_contig_end {
        Some((prev_ref, prev_e)) if prev_ref == ref_id => prev_e,
        _ => 0,
    };
    *last_contig_end = Some((ref_id, end));
    merged_regions.push(Region::new(name.clone(), s_pos..=e_pos));
    prev_end_for_target.push(prev_end);
    Ok(())
}

#[inline]
fn raw_ref(raw: &[u8]) -> io::Result<RecordRef<'_>> {
    RecordRef::new(raw)
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "truncated BAM record"))
}

fn interrupted_err() -> io::Error {
    io::Error::new(
        io::ErrorKind::Interrupted,
        "operation cancelled; the output written so far is incomplete",
    )
}

/// Maps the outcome of an ordered writer run to the public result: only a fully consumed run is
/// `Ok`; cancellation becomes `Interrupted`. Any other outcome leaves `writer` failed so that
/// `Drop` never seals a truncated stream with an EOF marker.
fn finish_writer_call<W: io::Write>(
    writer: &mut ParallelWriter<W>,
    completed: io::Result<bool>,
    total_kept: u64,
) -> io::Result<u64> {
    match completed {
        Ok(true) => Ok(total_kept),
        Ok(false) => {
            writer.mark_failed();
            Err(interrupted_err())
        }
        Err(e) => {
            writer.mark_failed();
            Err(e)
        }
    }
}

/// Runs `f`; if it unwinds (a panicking predicate, producer or sink), marks `writer` failed before
/// resuming the unwind, so the output is never sealed with a BGZF EOF marker by a later drop or
/// `try_finish` of a writer whose owner caught the panic.
fn fail_writer_on_panic<W: io::Write, R>(
    writer: &mut ParallelWriter<W>,
    f: impl FnOnce(&mut ParallelWriter<W>) -> R,
) -> R {
    match std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(&mut *writer))) {
        Ok(r) => r,
        Err(payload) => {
            writer.mark_failed();
            std::panic::resume_unwind(payload)
        }
    }
}

/// Record `(start, end)` ranges inside a chunk slab.
type RangeVec = Vec<(usize, usize)>;

/// One message of a pull-iterator job: the records of a part of the job, or the last records
/// of the job together with how it ended.
struct ChunkBatch {
    slab: Vec<u8>,
    ranges: Vec<(usize, usize)>,
    /// At the end of a job of a file without an index: the ranges that it covered, and the records
    /// that it read, also those that the filter dropped.
    size: Option<(usize, u64)>,
    /// Whether the job goes on (a part) or how it ended (the last message of the job).
    end: ChunkEnd,
}

enum ChunkEnd {
    /// A part of a region job: more messages of the same job follow, the last one carries the
    /// end state.
    More,
    /// Every record of the job was produced.
    Complete,
    /// The scan was cancelled part-way (the records produced so far are incomplete).
    Cancelled,
    /// The scan failed; `slab`/`ranges` hold the valid records before the failure.
    Failed(io::Error),
}

/// Jobs kept in flight per pool thread by the pull iterators (see [`ParallelRawRecords`]).
const PULL_JOBS_PER_THREAD: usize = 1;

/// Largest compressed span a pull-iterator job reads, unless no record boundary can be proven
/// inside it. Planned chunks and region tasks beyond it (oversized index chunks are planned in at
/// most 512 pieces, so they grow with the file) are split lazily when dispatched.
const PULL_PIECE_BYTES: u64 = 8 * 1024 * 1024;

/// Target compressed size of the jobs of a pull iterator (whole file or region). Without an index
/// it is the size of a range, and a job is one or more of them.
const PULL_TARGET_BYTES: u64 = 512 * 1024;

/// Largest compressed size of a job of several ranges ([`JobSizer`]), and of the jobs that
/// `par_records()` reads a file without an index in, up to 2 GiB.
const MAX_GROWN_JOB_BYTES: u64 = 4 * 1024 * 1024;

/// Jobs per thread of `par_records()` on a file without an index, if they get neither smaller than
/// [`PULL_TARGET_BYTES`] nor larger than [`MAX_GROWN_JOB_BYTES`] that way.
const PAR_FILE_JOBS_PER_THREAD: u64 = 8;

/// Smallest compressed size [`ParallelReader::query`] cuts a mid-size region into, and up to which
/// a long file raises a smaller [`PlanConfig::target_chunk_bytes`] of a pull iterator.
const MIN_QUERY_TASK_BYTES: u64 = 64 * 1024;

/// Record bytes after which a region job hands over its first part (see [`ParallelRawRecords`]).
/// The parts that follow double in size up to [`MAX_PART_BYTES`].
const FIRST_PART_BYTES: usize = 64 * 1024;

/// Record bytes a job that is not yet the front one collects before it asks again whether its
/// turn has come.
const RECHECK_PART_BYTES: usize = 32 * 1024;

/// Largest record bytes of a part of a region job (a part also ends after the record that
/// crosses the limit, so a part can be larger by one record).
pub(crate) const MAX_PART_BYTES: usize = 1024 * 1024;

/// Most capacity of one recycled buffer that is kept (a buffer that grew beyond it, for a job
/// with huge records, is freed). The jobs grow their buffers to a few MiB, unless they are pieces
/// of [`PULL_PIECE_BYTES`].
const FREE_BUF_BYTES: usize = 32 * 1024 * 1024;

/// One job of the pull pipeline: the records of a file chunk, or the hits of a region task.
#[derive(Clone, Debug)]
pub(crate) enum PullJob {
    /// Every record of a byte chunk.
    Chunk(ByteChunk),
    /// The records of a range of a file, or of its end, that is read without an index.
    Unindexed(UnindexedJob),
    /// The records of a region task that overlap its targets.
    Region(RegionTask),
}

impl PullJob {
    fn estimated_comp_bytes(&self) -> u64 {
        match self {
            Self::Chunk(c) => c.estimated_comp_bytes,
            Self::Unindexed(j) => j.estimated_comp_bytes(),
            Self::Region(t) => t.estimated_comp_bytes,
        }
    }
}

/// How [`scan_job`] ended.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum ScanEnd {
    /// Every record of the job was passed on (a region scan also ends here at the end of its
    /// region).
    Done,
    /// The callback asked to stop.
    Stopped,
    /// The scan saw a cancellation: the records passed on so far are incomplete.
    Cancelled,
}

/// Streams the records of `job` to `f` (`Ok(false)` from `f` stops the scan).
///
/// `unplaced` is for region jobs: a record with the task's reference sequence but no position
/// is passed on too (see [`RegionRecordStream`]).
///
/// A scan that stops before the end of its range is not necessarily a cancelled one: a region
/// scan also stops at the end of the region, and `f` may stop it. [`BlockStream::last_scan_cancelled`]
/// tells the cancellation apart, and it is read from the stream itself, so a token that was
/// reset in the meantime cannot hide it.
pub(crate) fn scan_job<F>(
    stream: &mut BlockStream,
    job: &PullJob,
    unplaced: bool,
    mut f: F,
) -> io::Result<ScanEnd>
where
    F: FnMut(&[u8]) -> io::Result<bool>,
{
    let mut stopped = false;
    match job {
        PullJob::Chunk(chunk) => {
            stream.stream_raw_bytes_while_with_hint(
                chunk.start,
                chunk.end,
                chunk.end.compressed(),
                |raw| {
                    let go = f(raw)?;
                    stopped |= !go;
                    Ok(go)
                },
            )?;
            stream.check_chunk_end(chunk.end)?;
        }
        PullJob::Unindexed(job) => return job.run(stream, f),
        PullJob::Region(task) => {
            let mut region = RegionRecordStream { stream, task };
            region.scan_impl::<false, _>(unplaced, |_, raw, _, _| {
                let go = f(raw)?;
                stopped |= !go;
                Ok(go)
            })?;
        }
    }
    Ok(if stream.last_scan_cancelled() {
        ScanEnd::Cancelled
    } else if stopped {
        ScanEnd::Stopped
    } else {
        ScanEnd::Done
    })
}

/// Everything a pull-iterator job needs, all cheap to share (`'static`, `Send + Sync`).
pub(crate) struct PullFactory {
    source: BlockSource,
    verify_crc: bool,
    filter: RecordFilter,
    /// The number of contigs in the header.
    reference_count: usize,
    cancel: CancelToken,
    call_cancel: CancelToken,
    progress: Option<Arc<Progress>>,
    /// Region jobs also return records that have the task's reference sequence but no position.
    unplaced: bool,
    /// Recycled `(slab, ranges)` buffer pairs, shared by the jobs and the consumer.
    free: Mutex<Vec<(Vec<u8>, RangeVec)>>,
    /// Most buffer pairs kept in `free`.
    free_cap: usize,
    /// Sequence number of the job the consumer serves (or waits for) now; only the jobs up to it
    /// hand over parts.
    front: AtomicUsize,
    /// Messages sent as non-final parts of a job.
    #[cfg(test)]
    parts_sent: Arc<AtomicUsize>,
}

impl PullFactory {
    fn new(
        reader: &ParallelReader,
        filter: RecordFilter,
        unplaced: bool,
        call_cancel: CancelToken,
        free_cap: usize,
    ) -> Self {
        Self {
            free: Mutex::new(Vec::new()),
            free_cap,
            front: AtomicUsize::new(0),
            #[cfg(test)]
            parts_sent: Arc::new(AtomicUsize::new(0)),
            source: reader.source.clone(),
            verify_crc: reader.verify_crc,
            filter,
            reference_count: reader.header.reference_sequences().len(),
            cancel: reader.cancel_token.clone(),
            call_cancel,
            progress: reader.progress.clone(),
            unplaced,
        }
    }

    /// A stream of the thread-local pool over this factory's source.
    pub(crate) fn stream(&self) -> io::Result<BlockStream> {
        BlockStream::checkout_from_tls(
            self.source.clone(),
            self.verify_crc,
            self.filter,
            self.reference_count,
            Some(self.cancel.clone()),
            Some(self.call_cancel.clone()),
            self.progress.clone(),
        )
    }

    /// Whether the reader's own token is cancelled.
    #[inline]
    pub(crate) fn is_cancelled(&self) -> bool {
        self.cancel.is_cancelled()
    }

    /// Whether region jobs also return records without a position.
    #[inline]
    pub(crate) fn unplaced(&self) -> bool {
        self.unplaced
    }

    /// Whether the job with sequence number `seq` is the one the consumer serves, or an earlier
    /// one.
    #[inline]
    fn is_front(&self, seq: usize) -> bool {
        self.front.load(Ordering::Relaxed) >= seq
    }

    /// A recycled buffer pair, or empty ones.
    fn take_buffers(&self) -> (Vec<u8>, RangeVec) {
        let mut free = self.free.lock().unwrap_or_else(PoisonError::into_inner);
        let (mut slab, mut ranges) = free.pop().unwrap_or_default();
        slab.clear();
        ranges.clear();
        (slab, ranges)
    }

    /// Keeps a buffer pair for reuse (at most `free_cap` pairs, none that is oversized).
    fn give_buffers(&self, slab: Vec<u8>, ranges: RangeVec) {
        if slab.capacity() == 0 || slab.capacity() > FREE_BUF_BYTES {
            return;
        }
        let mut free = self.free.lock().unwrap_or_else(PoisonError::into_inner);
        if free.len() < self.free_cap {
            free.push((slab, ranges));
        }
    }

    /// Streams the records of `job` into `out` (called on a pool worker, or inline).
    ///
    /// With `parts` (the channel of the job, the size of its first part and its sequence number),
    /// a job that the consumer serves (see [`Self::front`]) hands over its records in parts:
    /// whenever `out` holds that many record bytes it is sent as a
    /// [`ChunkEnd::More`] message and `out` starts afresh, and the size doubles up to
    /// [`MAX_PART_BYTES`]. What is left, and how the job ended, stays in `out` for the caller to
    /// send as the last message. A send that fails (the consumer is gone) stops the scan.
    fn run_job(
        &self,
        job: PullJob,
        out: &mut ChunkBatch,
        parts: Option<(&mpsc::Sender<JobResult<ChunkBatch>>, usize, usize)>,
    ) {
        if self.call_cancel.is_cancelled() {
            // The iterator was dropped or already failed: skip the work.
            out.end = ChunkEnd::Cancelled;
            return;
        }
        let mut stream = match self.stream() {
            Ok(s) => s,
            Err(e) => {
                out.end = ChunkEnd::Failed(e);
                return;
            }
        };
        // A job that is the front one already only needs room for its first part.
        let front_now = parts.is_some_and(|(_, _, seq)| self.is_front(seq));
        out.slab.reserve(match parts {
            Some((_, first, _)) if front_now => first.min(MAX_PART_BYTES) + 16 * 1024,
            _ => (job.estimated_comp_bytes() as usize)
                .saturating_mul(2)
                .min(4 * 1024 * 1024),
        });
        let read_before = stream.records_read();
        let res = match parts {
            // A job that sends one message: nothing but the copy per record.
            None => scan_job(&mut stream, &job, self.unplaced, |raw| {
                let s = out.slab.len();
                out.slab.extend_from_slice(raw);
                out.ranges.push((s, out.slab.len()));
                Ok(true)
            }),
            Some((tx, first, seq)) => {
                let mut part_size = first.max(1);
                let mut part_limit = part_size;
                scan_job(&mut stream, &job, self.unplaced, |raw| {
                    let s = out.slab.len();
                    out.slab.extend_from_slice(raw);
                    out.ranges.push((s, out.slab.len()));
                    if out.slab.len() < part_limit {
                        return Ok(true);
                    }
                    // Only the job the consumer is serving gains from handing over parts: a
                    // later job sends its one message when it is done (it asks again after a
                    // few more records, in case its turn has come meanwhile).
                    if !self.is_front(seq) {
                        part_limit = out.slab.len() + RECHECK_PART_BYTES;
                        return Ok(true);
                    }
                    part_size = part_size.saturating_mul(2).min(MAX_PART_BYTES);
                    part_limit = part_size;
                    let (mut slab, ranges) = self.take_buffers();
                    slab.reserve(part_size + 16 * 1024);
                    let part = ChunkBatch {
                        slab: std::mem::replace(&mut out.slab, slab),
                        ranges: std::mem::replace(&mut out.ranges, ranges),
                        size: None,
                        end: ChunkEnd::More,
                    };
                    #[cfg(test)]
                    self.parts_sent.fetch_add(1, Ordering::Relaxed);
                    // A send that fails means the consumer is gone: stop the scan.
                    Ok(tx.send(Ok(part)).is_ok())
                })
            }
        };
        if let PullJob::Unindexed(job) = &job {
            out.size = Some((job.ranges(), stream.records_read() - read_before));
        }
        out.end = match res {
            Ok(ScanEnd::Done | ScanEnd::Stopped) => ChunkEnd::Complete,
            Ok(ScanEnd::Cancelled) => ChunkEnd::Cancelled,
            Err(e) => ChunkEnd::Failed(e),
        };
    }
}

/// Runs `job` on this thread and sends its result through `tx`, as `spawn_catching` does for a
/// pool job (a panic is carried back through the channel).
fn run_inline_catching<T, F>(tx: mpsc::Sender<JobResult<T>>, job: F)
where
    F: FnOnce() -> T,
{
    let result = std::panic::catch_unwind(std::panic::AssertUnwindSafe(job));
    let _ = tx.send(result);
}

/// The jobs of a read of the whole file, or of its end.
pub(crate) enum FileJobs {
    /// The chunks of an index, in file order.
    Chunks(Vec<ByteChunk>),
    /// Ranges whose jobs find their first records themselves.
    Unindexed(Arc<UnindexedJobs>),
}

/// Who runs the jobs of a file read. It decides how a file without an index is cut.
#[derive(Clone, Copy, Debug)]
pub(crate) enum FileJobsFor {
    /// A pull iterator: it keeps the records of a job per thread in memory, and returns the first
    /// record when the first job is done. The jobs start small and grow with the records.
    Iterator,
    /// `par_records()`: it hands every record on at once, so larger jobs only leave the threads
    /// less even work at the end.
    ParRecords,
}

impl FileJobs {
    /// The jobs from `start` on, found without an index.
    fn unindexed(
        reader: &ParallelReader,
        start: VirtualPosition,
        end: VirtualPosition,
        jobs_for: FileJobsFor,
    ) -> Self {
        let span = end
            .compressed()
            .min(reader.file_len)
            .saturating_sub(start.compressed());
        let target = reader.plan_config.target_chunk_bytes;
        let size = match jobs_for {
            FileJobsFor::Iterator => {
                range_bytes(span, target.min(PULL_TARGET_BYTES), MIN_QUERY_TASK_BYTES)
            }
            FileJobsFor::ParRecords => {
                let jobs = PAR_FILE_JOBS_PER_THREAD * reader.pool_num_threads() as u64;
                let even = span
                    .div_ceil(jobs)
                    .clamp(PULL_TARGET_BYTES, MAX_GROWN_JOB_BYTES);
                range_bytes(span, target.min(even), PULL_PIECE_BYTES)
            }
        };
        Self::Unindexed(Arc::new(UnindexedJobs::new(
            &reader.header,
            start,
            end,
            reader.file_len,
            size,
            target.min(MAX_GROWN_JOB_BYTES),
        )))
    }

    /// The jobs for `par_records()`: every range is a job.
    pub(crate) fn into_pull_jobs(self) -> Vec<PullJob> {
        match self {
            Self::Chunks(chunks) => chunks.into_iter().map(PullJob::Chunk).collect(),
            Self::Unindexed(jobs) => (0..jobs.len())
                .map(|k| PullJob::Unindexed(UnindexedJob::new(&jobs, k, 1)))
                .collect(),
        }
    }
}

/// The jobs of the whole file: with an index chunks of about [`PULL_TARGET_BYTES`] compressed, without
/// one as `jobs_for` says. Without an index this reads nothing.
pub(crate) fn plan_pull_file(
    reader: &ParallelReader,
    jobs_for: FileJobsFor,
    call_cancel: &CancelToken,
) -> io::Result<FileJobs> {
    let Some(index) = &reader.index else {
        let eof_c = reader.file_len.min((1u64 << 48) - 1);
        let eof_vpos = VirtualPosition::new(eof_c, 0).unwrap_or(VirtualPosition::MAX);
        return Ok(FileJobs::unindexed(
            reader,
            reader.header_end,
            eof_vpos,
            jobs_for,
        ));
    };
    let cfg = PlanConfig {
        target_chunk_bytes: reader.plan_config.target_chunk_bytes.min(PULL_TARGET_BYTES),
        ..reader.plan_config
    };
    let mut chunks = reader.install(|| {
        plan_whole_file_with_tail_sync(
            &reader.header,
            reader.header_end,
            &reader.source,
            index,
            reader.verify_crc,
            cfg,
            ChunkResults::Kept,
            Some(call_cancel),
        )
    })?;
    chunks.sort_unstable_by_key(|c| c.chunk_index);
    Ok(FileJobs::Chunks(chunks))
}

/// The end of the file, for a read from `start` to there.
///
/// Fails with `UnexpectedEof` if `start`, a position of the index, lies past it: the file was cut
/// before the records that the read is for. A `start` at the end is valid: a file that has no
/// such records and no BGZF end marker.
fn tail_end(file_len: u64, start: VirtualPosition) -> io::Result<VirtualPosition> {
    let eof_c = file_len.min((1u64 << 48) - 1);
    let end = VirtualPosition::new(eof_c, 0).unwrap_or(VirtualPosition::MAX);
    if start > end {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!(
                "the unmapped reads start at compressed offset {}, beyond the {file_len}-byte file \
                 (truncated BAM or stale index?)",
                start.compressed()
            ),
        ));
    }
    Ok(end)
}

/// The jobs of a pull iterator over the end of the file, from `start` on. Fails if `start` lies past
/// the end ([`tail_end`]).
fn plan_pull_tail(reader: &ParallelReader, start: VirtualPosition) -> io::Result<FileJobs> {
    let end = tail_end(reader.file_len, start)?;
    Ok(FileJobs::unindexed(
        reader,
        start,
        end,
        FileJobsFor::Iterator,
    ))
}

/// Pull-based bounded-memory iterator yielding owned [`RawRecord`]s in strict file order,
/// inflating and filtering chunks in parallel ahead of the consumer.
///
/// It is returned by [`ParallelReader::raw_records`] (the whole file) and by
/// [`Query::raw_records`](crate::Query::raw_records) (one region).
///
/// # Pipeline and memory
///
/// Up to `read_ahead = max(pool_threads, 2)` jobs (a file chunk, or a region task) are kept in
/// flight as owned jobs on the reader's pool (or the global pool), so the pool keeps inflating
/// while the caller consumes (measured: a window of one job per thread is optimal; deeper
/// windows only add cache pressure and slow the consumer). Each job fills its own buffer; records
/// are served straight from that buffer (there is no second copy) and buffers are recycled
/// through a free list shared by the jobs and the consumer (at most `2 * (read_ahead + 1)` pairs
/// are kept, none whose buffer grew beyond 32 MiB). Resident memory is therefore bounded by about
/// `read_ahead` buffers (in-flight plus the one being consumed), i.e. roughly `read_ahead` times
/// the uncompressed size of one job (a few MiB for jobs of 512 KiB compressed), independent of the
/// file size: planned chunks and tasks larger than about 8 MiB compressed (oversized index chunks)
/// are cut into pieces of that size as they are dispatched, each piece boundary synchronized to a
/// record start. A region that is one small task (up to 128 KiB compressed) is read on the calling
/// thread, without the pool.
///
/// Without an index the file is cut at fixed offsets, 512 KiB compressed apart, and each job first
/// searches for the record start after its offset. It keeps the blocks that it inflated for that
/// (up to about 5 MiB) and reads its records from them. Records that no job can claim this way,
/// because the search found no start or a later one, are read by the job before or after.
///
/// The first jobs of a file without an index read 512 KiB each. The later ones read as much as 64
/// records take, going by the records returned so far, and 4 MiB at most (or
/// [`PlanConfig::target_chunk_bytes`], if that is less): long reads need larger jobs, because the
/// blocks around a job's first record are inflated twice. With 12 threads, reading a file took about
/// 65 MB of memory with short reads, 60 MB with reads of 10-30 kb and 170 MB with reads of
/// 280-300 kb, whatever the size of the file. Only files of more than 128 GiB get larger ranges.
///
/// A file chunk sends its records in one message when it is done. A region job whose turn has
/// come (it is the one being consumed, or an earlier job is) hands its records over in parts, so
/// the caller can start on them before the whole job is inflated: the first part after about
/// 64 KiB of record bytes, then parts of doubling size up to 1 MiB, and a last message with the
/// rest and how the job ended. The parts of a job together never hold more than its one buffer
/// would; a job that is not yet at the front still sends one message. The parts of a job arrive
/// in order, so the order, error and cancellation contract below is the same for both.
///
/// The iterator may be driven from a worker thread of its own pool (for example within
/// `pool.install`, even on a 1-thread pool): while waiting it keeps executing pool work instead
/// of blocking. Dropping the iterator never waits: in-flight jobs are told to stop early and
/// their results are discarded.
///
/// # Errors and cancellation
///
/// Records are delivered in exact file order. If a job fails (CRC mismatch, malformed record,
/// I/O error) every record that precedes the failure in file order is still delivered first,
/// then the error is returned exactly once and the iterator yields `None` forever. When the
/// reader's [`CancelToken`] is cancelled the iterator stops delivering immediately: it returns
/// [`io::ErrorKind::Interrupted`] once (never a partial or gappy batch) and then `None` forever.
/// Cancelling after the last record was delivered is a clean end of iteration; a cancel before
/// that, also one that arrives while the first jobs are dispatched, is never a clean end. A new
/// iterator created after [`CancelToken::reset`] starts from the beginning.
///
/// A record that runs past the start of the next chunk of the file is [`io::ErrorKind::InvalidData`]
/// after the records up to and including it: its size field or the index is wrong, or the chunk
/// start was found by a search and is wrong ([crate docs](crate#errors-and-cancellation)). Region
/// iterators ([`Query`]) don't check this.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
///
/// for result in reader.raw_records()? {
///     let record = result?; // a `RawRecord`
///     let _flags = record.as_record_ref().flags();
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
#[must_use = "iterators are lazy and do nothing unless consumed"]
pub struct ParallelRawRecords<'a> {
    reader: &'a ParallelReader,
    factory: Arc<PullFactory>,
    /// The jobs of a file read (none for regions).
    file: FileJobs,
    /// Index of the next planned chunk or range of `file` to dispatch.
    next_chunk_idx: usize,
    /// Chooses how many ranges of `file` the next job covers.
    sizer: JobSizer,
    /// Unsplit remainder of the planned chunk being dispatched piece by piece.
    rest: Option<(VirtualPosition, VirtualPosition)>,
    /// The region tasks still to dispatch (a source has chunks or tasks, never both).
    tasks: VecDeque<RegionTask>,
    /// Unsplit remainder of the task being dispatched piece by piece.
    rest_task: Option<RegionTask>,
    /// Run the jobs on the calling thread (a region that is one small task).
    inline: bool,
    /// Compressed size above which a planned chunk or task is split into pieces.
    piece_bytes: u64,
    /// Finds the cut points between pieces (created on first use).
    splitter: Option<PieceSplitter>,
    /// Sequence number of the next dispatched piece.
    next_piece_idx: usize,
    /// Record bytes of the first part of a region job.
    first_part_bytes: usize,
    /// Number of jobs dispatched so far (the sequence number of the next one).
    dispatched: usize,
    /// Number of jobs the consumer has started to serve.
    served: usize,
    /// Largest slab (uncompressed record bytes of one job, all its parts together) seen so far.
    #[cfg(test)]
    max_slab_len: usize,
    /// Record bytes of the job being served that were received so far.
    #[cfg(test)]
    cur_job_bytes: usize,
    /// Maximum number of jobs in flight (the `read_ahead`).
    read_ahead: usize,
    /// Dispatched jobs, oldest (next in file order) first.
    inflight: VecDeque<mpsc::Receiver<JobResult<ChunkBatch>>>,
    /// The job being served, while its last message has not arrived yet.
    current: Option<mpsc::Receiver<JobResult<ChunkBatch>>>,
    /// Slab and record ranges of the message currently being served.
    slab: Vec<u8>,
    ranges: RangeVec,
    range_idx: usize,
    call_cancel: CancelToken,
    /// Error to report once the records before it have been delivered.
    pending_err: Option<io::Error>,
    /// Set after the error / cancellation was reported or the end was reached.
    finished: bool,
}

impl fmt::Debug for ParallelRawRecords<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParallelRawRecords").finish_non_exhaustive()
    }
}

impl<'a> ParallelRawRecords<'a> {
    /// The iterator over the whole file.
    fn new(reader: &'a ParallelReader) -> io::Result<Self> {
        reader.source.advise_sequential();
        let call_cancel = CancelToken::new();
        let file = plan_pull_file(reader, FileJobsFor::Iterator, &call_cancel)?;
        Ok(Self::with_jobs(
            reader,
            reader.filter,
            false,
            call_cancel,
            file,
            VecDeque::new(),
        ))
    }

    /// The iterator over region `tasks` (in the order given). With `unplaced`, records that have
    /// the reference sequence of a task but no position are returned too.
    pub(crate) fn for_tasks(
        reader: &'a ParallelReader,
        tasks: Vec<RegionTask>,
        unplaced: bool,
    ) -> Self {
        reader.source.advise_random();
        let tasks: VecDeque<RegionTask> = tasks
            .into_iter()
            .filter(|t| !t.targets.is_empty() && !t.bgzf_chunks.is_empty())
            .collect();
        let mut it = Self::with_jobs(
            reader,
            reader.filter,
            unplaced,
            CancelToken::new(),
            FileJobs::Chunks(Vec::new()),
            tasks,
        );
        it.inline = it.tasks.len() == 1
            && it
                .tasks
                .front()
                .is_some_and(|t| t.estimated_comp_bytes <= INLINE_SPAN_BYTES);
        it
    }

    /// The iterator over the records of `file` that `filter` accepts.
    fn for_file(reader: &'a ParallelReader, file: FileJobs, filter: RecordFilter) -> Self {
        reader.source.advise_sequential();
        Self::with_jobs(
            reader,
            filter,
            false,
            CancelToken::new(),
            file,
            VecDeque::new(),
        )
    }

    /// An iterator that delivers `err` as its first item, then ends. For a setup error that
    /// cannot be returned up front.
    pub(crate) fn failed(reader: &'a ParallelReader, err: io::Error) -> Self {
        let mut it = Self::with_jobs(
            reader,
            reader.filter,
            false,
            CancelToken::new(),
            FileJobs::Chunks(Vec::new()),
            VecDeque::new(),
        );
        it.pending_err = Some(err);
        it
    }

    fn with_jobs(
        reader: &'a ParallelReader,
        filter: RecordFilter,
        unplaced: bool,
        call_cancel: CancelToken,
        file: FileJobs,
        tasks: VecDeque<RegionTask>,
    ) -> Self {
        let read_ahead = (reader.pool_num_threads() * PULL_JOBS_PER_THREAD).max(2);
        Self {
            reader,
            factory: Arc::new(PullFactory::new(
                reader,
                filter,
                unplaced,
                call_cancel.clone(),
                2 * (read_ahead + 1),
            )),
            file,
            next_chunk_idx: 0,
            sizer: JobSizer::default(),
            rest: None,
            tasks,
            rest_task: None,
            inline: false,
            piece_bytes: PULL_PIECE_BYTES,
            splitter: None,
            next_piece_idx: 0,
            first_part_bytes: FIRST_PART_BYTES,
            dispatched: 0,
            served: 0,
            #[cfg(test)]
            max_slab_len: 0,
            #[cfg(test)]
            cur_job_bytes: 0,
            read_ahead,
            inflight: VecDeque::with_capacity(read_ahead),
            current: None,
            slab: Vec::new(),
            ranges: Vec::new(),
            range_idx: 0,
            call_cancel,
            pending_err: None,
            finished: false,
        }
    }

    #[inline]
    fn is_cancelled(&self) -> bool {
        self.reader.cancel_token.is_cancelled()
    }

    /// Test override of the piece size (call before the first record is pulled).
    #[cfg(test)]
    pub(crate) fn set_piece_bytes(&mut self, bytes: u64) {
        self.piece_bytes = bytes;
        if let FileJobs::Unindexed(jobs) = &mut self.file {
            *jobs = Arc::new(jobs.with_max_size(bytes));
        }
    }

    /// Test override of the record bytes of the first part of a region job (call before the
    /// first record is pulled).
    #[cfg(test)]
    pub(crate) fn set_first_part_bytes(&mut self, bytes: usize) {
        self.first_part_bytes = bytes;
    }

    /// Largest uncompressed slab (record bytes of one job, all its parts together) served so far.
    #[cfg(test)]
    pub(crate) fn max_slab_len(&self) -> usize {
        self.max_slab_len
    }

    /// Number of jobs dispatched so far.
    #[cfg(test)]
    pub(crate) fn jobs_dispatched(&self) -> usize {
        self.dispatched
    }

    /// Number of non-final parts the jobs have sent so far.
    #[cfg(test)]
    pub(crate) fn parts_sent(&self) -> usize {
        self.factory.parts_sent.load(Ordering::Relaxed)
    }

    /// The counter behind [`Self::parts_sent`].
    #[cfg(test)]
    pub(crate) fn parts_counter(&self) -> Arc<AtomicUsize> {
        Arc::clone(&self.factory.parts_sent)
    }

    /// Number of recycled buffer pairs and the most that are kept.
    #[cfg(test)]
    pub(crate) fn free_buffers(&self) -> (usize, usize) {
        let free = self
            .factory
            .free
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        (free.len(), self.factory.free_cap)
    }

    /// Ends the iteration for good: nothing more is delivered, nothing stays in flight, and the
    /// in-flight jobs are told to stop early.
    fn poison(&mut self) {
        self.finished = true;
        self.pending_err = None;
        self.call_cancel.cancel();
        self.inflight.clear();
        self.current = None;
        self.slab.clear();
        self.ranges.clear();
        self.range_idx = 0;
    }

    /// Ends the iteration with `err` (reported once by the caller) and tells in-flight jobs to
    /// stop early.
    fn fail<T>(&mut self, err: io::Error) -> io::Result<T> {
        self.poison();
        Err(err)
    }

    fn has_undispatched(&self) -> bool {
        let file_jobs = match &self.file {
            FileJobs::Chunks(chunks) => chunks.len(),
            FileJobs::Unindexed(jobs) => jobs.len(),
        };
        self.rest.is_some()
            || self.next_chunk_idx < file_jobs
            || self.rest_task.is_some()
            || !self.tasks.is_empty()
    }

    /// Takes the next job in file order.
    fn next_job(&mut self) -> Option<PullJob> {
        if self.rest_task.is_some() || !self.tasks.is_empty() {
            return self.next_task_piece().map(PullJob::Region);
        }
        if let FileJobs::Unindexed(jobs) = &self.file {
            let k = self.next_chunk_idx;
            if k >= jobs.len() {
                return None;
            }
            let job = UnindexedJob::new(jobs, k, self.sizer.next(jobs.max_ranges()));
            self.next_chunk_idx += job.ranges();
            return Some(PullJob::Unindexed(job));
        }
        self.next_piece().map(PullJob::Chunk)
    }

    /// Takes the next job's range in file order. A planned chunk larger than `piece_bytes` is
    /// handed out one record-aligned piece at a time (cut when dispatched, so planning stays cheap
    /// and the buffers of the in-flight jobs stay bounded whatever the file size). If no cut can
    /// be proven (or reading the source fails, which the job then reports in order) the remainder
    /// is dispatched as one piece.
    fn next_piece(&mut self) -> Option<ByteChunk> {
        let (start, end) = match self.rest.take() {
            Some(range) => range,
            None => {
                let FileJobs::Chunks(chunks) = &self.file else {
                    return None;
                };
                let c = *chunks.get(self.next_chunk_idx)?;
                self.next_chunk_idx += 1;
                (c.start, c.end)
            }
        };
        let span = end.compressed().saturating_sub(start.compressed());
        let mut piece_end = end;
        if span > self.piece_bytes {
            let reader = self.reader;
            let splitter = self
                .splitter
                .get_or_insert_with(|| PieceSplitter::new(&reader.header));
            if let Ok(Some(cut)) = splitter.cut(&reader.source, start, end, self.piece_bytes) {
                piece_end = cut;
                self.rest = Some((cut, end));
            }
        }
        let chunk_index = self.next_piece_idx;
        self.next_piece_idx += 1;
        Some(ByteChunk {
            chunk_index,
            start,
            end: piece_end,
            estimated_comp_bytes: piece_end
                .compressed()
                .saturating_sub(start.compressed())
                .max(1),
        })
    }

    /// Takes the next region task in file order, or the next piece of one that is larger than
    /// `piece_bytes`. A piece keeps the targets of its task and gets a prefix of its BGZF chunks
    /// (a chunk bigger than `piece_bytes` is cut at a record start, like [`Self::next_piece`]
    /// does), so every piece scans as the task would, and a record is returned by one piece only.
    fn next_task_piece(&mut self) -> Option<RegionTask> {
        let task = match self.rest_task.take() {
            Some(t) => t,
            None => self.tasks.pop_front()?,
        };
        if task.estimated_comp_bytes <= self.piece_bytes {
            return Some(task);
        }

        let mut taken: Vec<Chunk> = Vec::new();
        let mut taken_bytes = 0u64;
        let mut rest: Vec<Chunk> = task.bgzf_chunks.clone();
        let mut consumed = 0usize;
        while consumed < rest.len() {
            let chunk = rest[consumed];
            let span = chunk
                .end()
                .compressed()
                .saturating_sub(chunk.start().compressed());
            if taken.is_empty() && span > self.piece_bytes {
                let reader = self.reader;
                let splitter = self
                    .splitter
                    .get_or_insert_with(|| PieceSplitter::new(&reader.header));
                if let Ok(Some(cut)) =
                    splitter.cut(&reader.source, chunk.start(), chunk.end(), self.piece_bytes)
                {
                    taken.push(Chunk::new(chunk.start(), cut));
                    taken_bytes = cut
                        .compressed()
                        .saturating_sub(chunk.start().compressed())
                        .max(1);
                    rest[consumed] = Chunk::new(cut, chunk.end());
                    break;
                }
                // No cut can be proven: the whole chunk is one piece.
                taken.push(chunk);
                taken_bytes = span.max(1);
                consumed += 1;
                break;
            }
            if taken_bytes.saturating_add(span) > self.piece_bytes && !taken.is_empty() {
                break;
            }
            taken.push(chunk);
            taken_bytes = taken_bytes.saturating_add(span);
            consumed += 1;
        }

        let remaining: Vec<Chunk> = rest.split_off(consumed);
        if !remaining.is_empty() {
            self.rest_task = Some(RegionTask {
                task_index: task.task_index,
                reference_sequence_id: task.reference_sequence_id,
                targets: task.targets.clone(),
                max_target_end: task.max_target_end,
                estimated_comp_bytes: sum_chunk_comp_bytes(&remaining),
                bgzf_chunks: remaining,
            });
        }
        Some(RegionTask {
            estimated_comp_bytes: taken_bytes,
            bgzf_chunks: taken,
            ..task
        })
    }

    /// Dispatches jobs until `read_ahead` are in flight.
    fn fill_inflight(&mut self) {
        while self.inflight.len() < self.read_ahead
            && self.has_undispatched()
            && !self.is_cancelled()
        {
            let Some(job) = self.next_job() else {
                break;
            };
            let (slab, ranges) = self.factory.take_buffers();
            let factory = Arc::clone(&self.factory);
            let (tx, rx) = mpsc::channel();
            // A region job hands over its records in parts, so the consumer can start on the
            // front job before all of it is inflated. A file chunk sends one message.
            let part_tx = match &job {
                PullJob::Region(_) if !self.inline => {
                    Some((tx.clone(), self.first_part_bytes, self.dispatched))
                }
                _ => None,
            };
            let work = move || {
                let mut out = ChunkBatch {
                    slab,
                    ranges,
                    size: None,
                    end: ChunkEnd::Complete,
                };
                let parts = part_tx.as_ref().map(|(tx, first, seq)| (tx, *first, *seq));
                factory.run_job(job, &mut out, parts);
                out
            };
            if self.inline {
                run_inline_catching(tx, work);
            } else {
                // A panic in the job (a crate bug or a panicking `ReadAt` source) is carried
                // back through the channel and re-raised by `stage_next_chunk`; a bare `spawn`
                // would abort the process through Rayon's panic handler.
                spawn_catching(self.reader.pool.as_deref(), tx, work);
            }
            self.inflight.push_back(rx);
            self.dispatched += 1;
        }
    }

    /// Moves the (exhausted) current buffers to the free list.
    fn recycle_current(&mut self) {
        self.factory.give_buffers(
            std::mem::take(&mut self.slab),
            std::mem::take(&mut self.ranges),
        );
        self.range_idx = 0;
    }

    /// Waits for the next message of the job being served and stages its records.
    ///
    /// A job sends its records in one or more messages; the last one carries how the job ended.
    /// A failed job stages its valid prefix and defers the error until those records were
    /// delivered (later jobs are never delivered). A cancelled job is discarded together
    /// with everything after it (`Interrupted`), so no partial or gappy output is ever served;
    /// what its earlier messages delivered is an exact prefix.
    ///
    /// A panic that happened inside the job is re-raised here (as with a scoped
    /// `par_iter`), after the iterator was poisoned: a later call yields `None` instead of
    /// waiting on a job that will never arrive. The messages the job sent before the panic were
    /// delivered first.
    fn stage_next_chunk(&mut self) -> io::Result<()> {
        let Some(rx) = self.current.as_ref() else {
            return Ok(());
        };
        let batch = match wait_pool_job(self.reader.pool.as_deref(), rx) {
            Some(Ok(batch)) => batch,
            Some(Err(payload)) => {
                self.poison();
                std::panic::resume_unwind(payload)
            }
            None => return Err(io::Error::other("BAM chunk worker terminated unexpectedly")),
        };
        match batch.end {
            ChunkEnd::More => {}
            ChunkEnd::Complete => self.current = None,
            ChunkEnd::Failed(e) => {
                self.current = None;
                self.pending_err = Some(e);
            }
            ChunkEnd::Cancelled => {
                // Keep the buffers for recycling but serve nothing.
                self.current = None;
                self.factory.give_buffers(batch.slab, batch.ranges);
                self.pending_err = Some(interrupted_err());
                return Ok(());
            }
        }
        if let Some((ranges, records)) = batch.size {
            self.sizer.add(ranges, records);
        }
        #[cfg(test)]
        {
            self.cur_job_bytes += batch.slab.len();
            self.max_slab_len = self.max_slab_len.max(self.cur_job_bytes);
        }
        self.slab = batch.slab;
        self.ranges = batch.ranges;
        self.range_idx = 0;
        Ok(())
    }

    /// The next record of the iterator, as a slice of the buffer being served.
    #[inline(always)]
    fn next_raw_slice(&mut self) -> io::Result<Option<&[u8]>> {
        if self.range_idx >= self.ranges.len() && !self.refill()? {
            return Ok(None);
        }
        if self.is_cancelled() {
            return self.fail(interrupted_err());
        }
        let (s, e) = self.ranges[self.range_idx];
        self.range_idx += 1;
        Ok(Some(&self.slab[s..e]))
    }

    /// Stages the next records when the buffer being served is used up: returns `Ok(true)` when
    /// there are records to serve, `Ok(false)` at the end, and the error (once) that ends the
    /// iteration. The path of a message, not of a record.
    #[cold]
    #[inline(never)]
    fn refill(&mut self) -> io::Result<bool> {
        loop {
            if self.finished {
                return Ok(false);
            }
            if self.range_idx < self.ranges.len() {
                return Ok(true);
            }
            if let Some(e) = self.pending_err.take() {
                return self.fail(e);
            }
            if self.current.is_none() && self.inflight.is_empty() && !self.has_undispatched() {
                self.finished = true;
                return Ok(false);
            }
            if self.is_cancelled() {
                return self.fail(interrupted_err());
            }
            self.recycle_current();
            if self.current.is_none() {
                self.fill_inflight();
                let Some(rx) = self.inflight.pop_front() else {
                    // `fill_inflight` dispatched nothing although jobs are left: a cancel
                    // landed after the check above (it checks the token again). That is not an
                    // end, so the caller gets `Interrupted`, not a silent `None`.
                    if self.is_cancelled() || self.has_undispatched() {
                        return self.fail(interrupted_err());
                    }
                    self.finished = true;
                    return Ok(false);
                };
                self.current = Some(rx);
                // The jobs dispatched up to this one hand over parts from now on.
                self.factory.front.store(self.served, Ordering::Relaxed);
                self.served += 1;
                #[cfg(test)]
                {
                    self.cur_job_bytes = 0;
                }
                // Refill the slot just freed before blocking so the pool never starves.
                self.fill_inflight();
            }
            if let Err(e) = self.stage_next_chunk() {
                return self.fail(e);
            }
        }
    }

    /// Pulls the next matching validated record into `dst` (reusing `dst`'s allocation) and
    /// returns its block size (the length of the record without its 4-byte length prefix, as
    /// `noodles_bam::io::Reader::read_record` does), or 0 at the end.
    ///
    /// # Errors
    ///
    /// See [the type docs](Self) for the error and cancellation contract.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RawRecord};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let mut records = reader.raw_records()?;
    /// let mut record = RawRecord::default(); // one buffer, reused
    ///
    /// while records.read_raw_record(&mut record)? != 0 {
    ///     // ...
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_raw_record(&mut self, dst: &mut RawRecord) -> io::Result<usize> {
        let Some(slice) = self.next_raw_slice()? else {
            return Ok(0);
        };
        dst.copy_from_validated_slice(slice);
        Ok(slice.len())
    }

    /// Pulls the next matching validated record into `dst`. Returns `Ok(false)` at the end.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::read_raw_record`].
    #[deprecated(
        since = "0.1.0",
        note = "Use `ParallelRawRecords::read_raw_record` instead."
    )]
    pub fn next_into(&mut self, dst: &mut RawRecord) -> io::Result<bool> {
        self.read_raw_record(dst).map(|n| n != 0)
    }
}

impl Drop for ParallelRawRecords<'_> {
    fn drop(&mut self) {
        // In-flight jobs notice this at their next block and finish without delivering.
        self.call_cancel.cancel();
    }
}

impl Iterator for ParallelRawRecords<'_> {
    type Item = io::Result<RawRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.next_raw_slice() {
            Ok(Some(slice)) => Some(Ok(RawRecord::from_validated_slice(slice))),
            Ok(None) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

/// Pull-based bounded-memory iterator yielding owned [`noodles_bam::Record`]s in strict file
/// order, decoding chunks in parallel ahead of the consumer (zero leaked threads on early drop).
///
/// It is returned by [`ParallelReader::records`],
/// [`ParallelReader::query_unmapped`] and [`Query::records`](crate::Query::records).
///
/// Errors, cancellation, memory bound and pool re-entrancy behave exactly like
/// [`ParallelRawRecords`]: the exact file-order prefix is delivered, then one `Err`
/// (`Interrupted` on cancellation), then `None` forever.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, bam};
///
/// let reader = ParallelReader::open("sample.bam")?;
///
/// // As an iterator (`reader.records()` and `reader.query(..)?.records()` return it):
/// for result in reader.records().take(10) {
///     let record = result?;
///     // ...
/// }
///
/// // Or into one record that is reused, as `noodles_bam::io::Reader::read_record`:
/// let mut records = reader.records();
/// let mut record = bam::Record::default();
/// while records.read_record(&mut record)? != 0 {
///     // ...
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
#[must_use = "iterators are lazy and do nothing unless consumed"]
pub struct ParallelBamRecords<'a> {
    inner: ParallelRawRecords<'a>,
    decoder: BamRecordDecoder,
}

impl fmt::Debug for ParallelBamRecords<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParallelBamRecords").finish_non_exhaustive()
    }
}

impl<'a> ParallelBamRecords<'a> {
    pub(crate) fn new(inner: ParallelRawRecords<'a>) -> Self {
        Self {
            inner,
            decoder: BamRecordDecoder::default(),
        }
    }

    /// The raw records of the iterator, from the record it has reached.
    pub(crate) fn into_raw(self) -> ParallelRawRecords<'a> {
        self.inner
    }

    /// Number of non-final parts the jobs have sent so far.
    #[cfg(test)]
    pub(crate) fn parts_sent(&self) -> usize {
        self.inner.parts_sent()
    }

    /// The counter behind [`Self::parts_sent`].
    #[cfg(test)]
    pub(crate) fn parts_counter(&self) -> Arc<AtomicUsize> {
        self.inner.parts_counter()
    }

    /// Pulls the next matching record into `dst` (reusing `dst`'s buffer; no allocation per
    /// record once `dst` has grown to the largest record) and returns its block size (the length
    /// of the record without its 4-byte length prefix, as `noodles_bam::io::Reader::read_record`
    /// does), or 0 at the end.
    ///
    /// # Errors
    ///
    /// See [`ParallelRawRecords`] for the error and cancellation contract.
    ///
    /// See the example on [`ParallelBamRecords`].
    pub fn read_record(&mut self, dst: &mut bam::Record) -> io::Result<usize> {
        let Some(slice) = self.inner.next_raw_slice()? else {
            return Ok(0);
        };
        let len = slice.len();
        self.decoder.decode_into(slice, dst)?;
        Ok(len)
    }

    /// Pulls the next matching record into `dst`. Returns `Ok(false)` at the end.
    ///
    /// # Errors
    ///
    /// The errors of [`Self::read_record`].
    #[deprecated(
        since = "0.1.0",
        note = "Use `ParallelBamRecords::read_record` instead."
    )]
    pub fn next_into(&mut self, dst: &mut bam::Record) -> io::Result<bool> {
        self.read_record(dst).map(|n| n != 0)
    }

    /// Pulls the next matching record into `dst` as a [`RawRecord`] (reusing its buffer) and
    /// returns its block size, or 0 at the end.
    pub(crate) fn read_raw_record(&mut self, dst: &mut RawRecord) -> io::Result<usize> {
        self.inner.read_raw_record(dst)
    }
}

impl Iterator for ParallelBamRecords<'_> {
    type Item = io::Result<bam::Record>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.inner.next_raw_slice() {
            Ok(Some(slice)) => Some(self.decoder.decode_owned(slice)),
            Ok(None) => None,
            Err(e) => Some(Err(e)),
        }
    }
}
