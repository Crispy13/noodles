//! Parallel BGZF block compression and BAM writer with zero-decode raw record passthrough.

use std::{
    cell::RefCell,
    collections::VecDeque,
    fmt,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    sync::{Arc, Mutex, PoisonError, mpsc},
};

use libdeflater::{CompressionLvl, Compressor, Crc};
use noodles_bam::{self as bam, Record};
use noodles_sam::{self as sam, alignment::io::Write as _};
use rayon::prelude::*;

use crate::block_stream::MAX_BGZF_BLOCK_SIZE;
use crate::stream_reader::{JobResult, PanicPayload, spawn_catching, wait_pool_job};

/// Maximum uncompressed bytes staged into a single BGZF block (`65,280` bytes),
/// ensuring header (`18B`) + worst-case level-0 DEFLATE payload + trailer (`8B`) fits in `64 KiB`.
pub(crate) const MAX_BGZF_UNCOMPRESSED_SIZE: usize = 65_280;
const BGZF_HEADER_SIZE: usize = 18;
const BGZF_TRAILER_SIZE: usize = 8;

/// Standard 28-byte empty BGZF end-of-file marker block.
pub(crate) const BGZF_EOF: [u8; 28] = [
    0x1f, 0x8b, // ID1, ID2
    0x08, // CM = DEFLATE
    0x04, // FLG = FEXTRA
    0x00, 0x00, 0x00, 0x00, // MTIME = 0
    0x00, // XFL = 0
    0xff, // OS = 255 (unknown)
    0x06, 0x00, // XLEN = 6
    b'B', b'C', // SI1, SI2
    0x02, 0x00, // SLEN = 2
    0x1b, 0x00, // BSIZE = 27
    0x03, 0x00, // empty fixed DEFLATE stream
    0x00, 0x00, 0x00, 0x00, // CRC32 = 0
    0x00, 0x00, 0x00, 0x00, // ISIZE = 0
];

#[inline]
pub(crate) fn parse_compression_level(level: u32) -> io::Result<CompressionLvl> {
    if level > 12 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid BGZF compression level {level} (expected 0..=12)"),
        ));
    }
    CompressionLvl::new(level as i32).map_err(|e| {
        io::Error::new(
            io::ErrorKind::InvalidInput,
            format!("invalid BGZF compression level {level}: {e:?}"),
        )
    })
}

/// Compresses `src` into `dst[BGZF_HEADER_SIZE..]` (`dst.len() >= HEADER + bound + TRAILER`).
#[inline]
fn compress_payload_with_lvl0_fallback(
    compressor: &mut Compressor,
    src: &[u8],
    dst: &mut Vec<u8>,
    bound: usize,
) -> io::Result<usize> {
    let c_len = compressor
        .deflate_compress(src, &mut dst[BGZF_HEADER_SIZE..BGZF_HEADER_SIZE + bound])
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, format!("deflate error: {e:?}")))?;
    if BGZF_HEADER_SIZE + c_len + BGZF_TRAILER_SIZE <= MAX_BGZF_BLOCK_SIZE {
        return Ok(c_len);
    }

    // Incompressible payload overflowed at higher level: fall back to level 0 stored blocks.
    let mut lvl0 = Compressor::new(CompressionLvl::new(0).expect("level 0 valid"));
    let lvl0_bound = lvl0.deflate_compress_bound(src.len());
    let needed = BGZF_HEADER_SIZE + lvl0_bound + BGZF_TRAILER_SIZE;
    if dst.len() < needed {
        dst.resize(needed, 0);
    }
    let fallback_len = lvl0
        .deflate_compress(
            src,
            &mut dst[BGZF_HEADER_SIZE..BGZF_HEADER_SIZE + lvl0_bound],
        )
        .map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("deflate level-0 fallback error: {e:?}"),
            )
        })?;
    if BGZF_HEADER_SIZE + fallback_len + BGZF_TRAILER_SIZE > MAX_BGZF_BLOCK_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "compressed BGZF block exceeds 65,536 bytes",
        ));
    }
    Ok(fallback_len)
}

/// Compresses `src` (`src.len() <= MAX_BGZF_UNCOMPRESSED_SIZE`) into one complete BGZF frame at
/// the start of `dst` and returns the frame length.
///
/// `dst` is only ever grown, never shrunk or zero-filled per call: keep reusing one buffer and
/// slice it with the returned length.
pub(crate) fn compress_bgzf_block(
    compressor: &mut Compressor,
    src: &[u8],
    dst: &mut Vec<u8>,
) -> io::Result<usize> {
    if src.is_empty() {
        if dst.len() < BGZF_EOF.len() {
            dst.resize(BGZF_EOF.len(), 0);
        }
        dst[..BGZF_EOF.len()].copy_from_slice(&BGZF_EOF);
        return Ok(BGZF_EOF.len());
    }
    if src.len() > MAX_BGZF_UNCOMPRESSED_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            format!(
                "BGZF uncompressed block size {} exceeds {MAX_BGZF_UNCOMPRESSED_SIZE}",
                src.len()
            ),
        ));
    }

    let bound = compressor.deflate_compress_bound(src.len());
    let needed = BGZF_HEADER_SIZE + bound + BGZF_TRAILER_SIZE;
    if dst.len() < needed {
        dst.resize(needed, 0);
    }

    // Write 18-byte BGZF header directly into dst[..18]; patch BSIZE once deflate finishes.
    dst[..BGZF_HEADER_SIZE].copy_from_slice(&[
        0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, b'B', b'C', 0x02,
        0x00, 0x00, 0x00,
    ]);

    let c_len = compress_payload_with_lvl0_fallback(compressor, src, dst, bound)?;
    let total = BGZF_HEADER_SIZE + c_len + BGZF_TRAILER_SIZE;
    let bsize = u16::try_from(total - 1)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "BGZF BSIZE overflow"))?;
    dst[16..18].copy_from_slice(&bsize.to_le_bytes());

    let mut crc = Crc::new();
    crc.update(src);
    let trailer_off = BGZF_HEADER_SIZE + c_len;
    dst[trailer_off..trailer_off + 4].copy_from_slice(&crc.sum().to_le_bytes());
    dst[trailer_off + 4..total].copy_from_slice(&(src.len() as u32).to_le_bytes());
    Ok(total)
}

/// Compresses an arbitrarily sized `src` slice into `MAX_BGZF_UNCOMPRESSED_SIZE` BGZF blocks
/// and appends them sequentially into `out`.
#[cfg(test)]
pub(crate) fn compress_bgzf_slices(
    compressor: &mut Compressor,
    src: &[u8],
    block_scratch: &mut Vec<u8>,
    out: &mut Vec<u8>,
) -> io::Result<()> {
    for chunk in src.chunks(MAX_BGZF_UNCOMPRESSED_SIZE) {
        let n = compress_bgzf_block(compressor, chunk, block_scratch)?;
        out.extend_from_slice(&block_scratch[..n]);
    }
    Ok(())
}

thread_local! {
    /// Idle `libdeflate` compressors of this thread, keyed by compression level.
    static COMPRESSORS: RefCell<Vec<(u32, Compressor)>> = const { RefCell::new(Vec::new()) };
}

/// Idle compressors cached per thread (one per distinct level in use).
const MAX_CACHED_COMPRESSORS: usize = 4;

/// Runs `f` with this thread's cached `libdeflate` compressor for `level` (creating it on first
/// use) instead of building one per Rayon split. The compressor is taken out of the cache while
/// `f` runs, so a re-entrant call just creates a second one.
pub(crate) fn with_compressor<R>(
    level: u32,
    lvl: CompressionLvl,
    f: impl FnOnce(&mut Compressor) -> R,
) -> R {
    let cached = COMPRESSORS
        .try_with(|cell| {
            let mut v = cell.borrow_mut();
            let i = v.iter().position(|(l, _)| *l == level)?;
            Some(v.swap_remove(i).1)
        })
        .ok()
        .flatten();
    let mut compressor = cached.unwrap_or_else(|| Compressor::new(lvl));
    let out = f(&mut compressor);
    let _ = COMPRESSORS.try_with(|cell| {
        let mut v = cell.borrow_mut();
        if v.len() < MAX_CACHED_COMPRESSORS {
            v.push((level, compressor));
        }
    });
    out
}

/// Staged blocks (uncompressed buffers) and their frame buffers while compressed by one pool job.
struct BatchDone {
    /// The uncompressed block buffers (returned for recycling).
    src: Vec<Vec<u8>>,
    /// One full-length frame buffer per block; `frames[i][..lens[i]]` is the BGZF frame.
    frames: Vec<Vec<u8>>,
    lens: Vec<usize>,
    /// First compression error, if any.
    err: Option<io::Error>,
}

/// Test hooks: a staged block containing one of these byte strings makes its batch job panic or
/// fail (fault injection for the writer's failure latching).
#[cfg(test)]
pub(crate) const TEST_PANIC_MARK: &[u8] = b"~~bam-par-test-panic-in-batch~~";
#[cfg(test)]
pub(crate) const TEST_ERR_MARK: &[u8] = b"~~bam-par-test-error-in-batch~~";

/// Compresses every block of one batch (an owned pool job; runs on a pool worker): in order on
/// this thread with one compressor when `serial`, else split across the pool.
fn compress_batch(
    src: Vec<Vec<u8>>,
    mut frames: Vec<Vec<u8>>,
    level: u32,
    lvl: CompressionLvl,
    serial: bool,
) -> BatchDone {
    #[cfg(test)]
    let injected = {
        let has = |m: &[u8]| src.iter().any(|b| b.windows(m.len()).any(|w| w == m));
        assert!(!has(TEST_PANIC_MARK), "injected batch panic");
        has(TEST_ERR_MARK)
    };
    let mut lens = vec![0usize; src.len()];
    let res = if serial {
        with_compressor(level, lvl, |c| {
            src.iter()
                .zip(frames.iter_mut())
                .zip(lens.iter_mut())
                .try_for_each(|((s, d), l)| compress_bgzf_block(c, s, d).map(|n| *l = n))
        })
    } else {
        src.par_iter()
            .zip(frames.par_iter_mut())
            .zip(lens.par_iter_mut())
            .try_for_each(|((s, d), l)| {
                with_compressor(level, lvl, |c| compress_bgzf_block(c, s, d)).map(|n| *l = n)
            })
    };
    #[cfg(test)]
    let res = if injected {
        Err(io::Error::other("injected compression error"))
    } else {
        res
    };
    BatchDone {
        src,
        frames,
        lens,
        err: res.err(),
    }
}

/// Why a writer operation failed: an I/O or compression error, or a panic caught in a pool job
/// (re-raised on the caller's thread by [`Failure::raise`], except from `Drop`).
enum Failure {
    Io(io::Error),
    Panic(PanicPayload),
}

impl From<io::Error> for Failure {
    fn from(e: io::Error) -> Self {
        Self::Io(e)
    }
}

impl Failure {
    fn raise(self) -> io::Error {
        match self {
            Self::Io(e) => e,
            Self::Panic(payload) => std::panic::resume_unwind(payload),
        }
    }
}

/// Default `batch_blocks`: uncompressed blocks per compression batch.
const DEFAULT_BATCH_BLOCKS: usize = 4;
/// Blocks a writer keeps in flight (queued or compressing on the pool): this many per pool
/// thread, at least [`MIN_INFLIGHT_BLOCKS`]. Before round 16 this was the default, 4 batches of
/// `max(2 x threads, 16)` blocks, so memory in flight is unchanged.
const INFLIGHT_BLOCKS_PER_THREAD: usize = 8;
const MIN_INFLIGHT_BLOCKS: usize = 64;
/// A writer always allows at least this many batches in flight (large explicit `batch_blocks`).
const MIN_INFLIGHT_BATCHES: usize = 4;

/// How many batches of `batch_blocks` blocks a writer on a pool of `n_threads` keeps in flight:
/// enough for its block budget (see [`INFLIGHT_BLOCKS_PER_THREAD`]), at least
/// [`MIN_INFLIGHT_BATCHES`].
fn max_inflight_batches(n_threads: usize, batch_blocks: usize) -> usize {
    n_threads
        .saturating_mul(INFLIGHT_BLOCKS_PER_THREAD)
        .max(MIN_INFLIGHT_BLOCKS)
        .div_ceil(batch_blocks.max(1))
        .max(MIN_INFLIGHT_BATCHES)
}

/// Builder for configuring a [`ParallelWriter`].
///
/// # Examples
///
/// ```
/// use noodles_bam_par::ParallelWriterBuilder;
///
/// let writer = ParallelWriterBuilder::new()
///     .compression_level(4)
///     .threads(2)
///     .build(Vec::new())?; // any `std::io::Write`; `build_from_path` for a file
/// assert_eq!(writer.compression_level(), 4);
/// # Ok::<_, std::io::Error>(())
/// ```
#[must_use = "a builder does nothing until it is built"]
#[derive(Clone, Debug)]
pub struct ParallelWriterBuilder {
    compression_level: u32,
    threads: Option<usize>,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
    batch_blocks: Option<usize>,
    recompress: bool,
}

impl Default for ParallelWriterBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl ParallelWriterBuilder {
    /// Creates a new [`ParallelWriterBuilder`] with compression level `6`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriterBuilder;
    ///
    /// let writer = ParallelWriterBuilder::new().build(Vec::new())?;
    /// assert_eq!(writer.compression_level(), 6);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn new() -> Self {
        Self {
            compression_level: 6,
            threads: None,
            thread_pool: None,
            batch_blocks: None,
            recompress: false,
        }
    }

    /// Sets the `libdeflate` compression level (`0..=12`, default `6`).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriterBuilder;
    ///
    /// let writer = ParallelWriterBuilder::new().compression_level(1).build(Vec::new())?; // fast
    /// assert_eq!(writer.compression_level(), 1);
    ///
    /// // A level above 12 is rejected when the writer is built.
    /// assert!(ParallelWriterBuilder::new().compression_level(13).build(Vec::new()).is_err());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn compression_level(mut self, level: u32) -> Self {
        self.compression_level = level;
        self
    }

    /// Creates a private Rayon thread pool with `threads` workers for this writer
    /// (uses the global Rayon pool if neither `threads` nor `thread_pool` is set).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriterBuilder;
    ///
    /// let writer = ParallelWriterBuilder::new().threads(4).build(Vec::new())?; // a private pool
    /// # let _ = writer;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads.max(1));
        self.thread_pool = None;
        self
    }

    /// Attaches a caller-managed shared [`rayon::ThreadPool`] to this writer.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::sync::Arc;
    /// use noodles_bam_par::{ParallelWriterBuilder, rayon::ThreadPoolBuilder};
    ///
    /// // Share one pool with a reader (`ParallelReaderBuilder::thread_pool`) or other writers.
    /// let pool = Arc::new(ThreadPoolBuilder::new().num_threads(4).build().unwrap());
    /// let writer = ParallelWriterBuilder::new().thread_pool(pool).build(Vec::new())?;
    /// # let _ = writer;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.thread_pool = Some(pool);
        self.threads = None;
        self
    }

    /// Sets how many `65,280`-byte uncompressed blocks are staged per compression batch
    /// (default `4`). Batches are compressed in the background while the caller keeps encoding:
    /// up to `max(ceil(max(8 * pool_threads, 64) / batch_blocks), 4)` of them at once, which keeps
    /// about `max(8 * pool_threads, 64)` blocks in flight. Each batch is compressed on one pool
    /// thread when at least as many batches as pool threads can be in flight, as stock
    /// `bgzf::io::MultithreadedWriter` and htslib compress each block on one thread; with fewer
    /// (a large `batch_blocks`), each batch is split across the pool. The output bytes do not
    /// depend on this setting.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriterBuilder;
    ///
    /// // 32 blocks of 65,280 bytes are compressed per batch.
    /// let writer = ParallelWriterBuilder::new().batch_blocks(32).build(Vec::new())?;
    /// # let _ = writer;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn batch_blocks(mut self, batch_blocks: usize) -> Self {
        self.batch_blocks = Some(batch_blocks.max(1));
        self
    }

    /// Controls how [`ParallelReader::par_filter_to_writer`](crate::ParallelReader::par_filter_to_writer)
    /// and [`ParallelReader::par_query_to_writer`](crate::ParallelReader::par_query_to_writer)
    /// emit input BGZF blocks (default `false`).
    ///
    /// With `false` (the default), an input block whose whole uncompressed payload is written,
    /// contiguously and in order, is copied verbatim to the output instead of being
    /// inflated-then-deflated again: it is still inflated and CRC-checked, only the deflate is
    /// skipped. That makes "subset / keep almost everything" jobs much cheaper. Trade-offs: copied
    /// blocks keep the **input's** compression level and block size rather than this writer's
    /// [`compression_level`](Self::compression_level), and the output gets one short block at each
    /// edge of a copied run. Input blocks smaller than 16 KiB and empty blocks are never copied,
    /// and copying is off when the reader has CRC verification disabled.
    ///
    /// Set `true` to always recompress every record at this writer's level (the output then does
    /// not depend on how the input was blocked).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, ParallelWriterBuilder};
    ///
    /// let reader = ParallelReader::open("in.bam")?;
    /// // Deflate every block at this writer's level, never copy input blocks.
    /// let mut writer = ParallelWriterBuilder::new().recompress(true).build_from_path("out.bam")?;
    /// writer.write_header(reader.header())?;
    /// reader.par_filter_to_writer(&mut writer, |_rec| Ok(true))?;
    /// assert_eq!(writer.copied_blocks(), 0); // no input block was copied
    /// writer.finish()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn recompress(mut self, recompress: bool) -> Self {
        self.recompress = recompress;
        self
    }

    /// Builds a [`ParallelWriter`] wrapping `writer`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriterBuilder;
    ///
    /// let mut writer = ParallelWriterBuilder::new().build(Vec::new())?;
    /// writer.write_header(&noodles_sam::Header::default())?;
    /// let bytes: Vec<u8> = writer.finish()?;
    /// assert!(!bytes.is_empty());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn build<W: Write>(self, writer: W) -> io::Result<ParallelWriter<W>> {
        let compression_lvl = parse_compression_level(self.compression_level)?;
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
        let n_threads = pool
            .as_deref()
            .map_or_else(
                rayon::current_num_threads,
                rayon::ThreadPool::current_num_threads,
            )
            .max(1);
        let batch_blocks = self.batch_blocks.unwrap_or(DEFAULT_BATCH_BLOCKS);
        let max_inflight = max_inflight_batches(n_threads, batch_blocks);
        // With a batch per pool thread in flight, each batch compresses on one thread; fewer
        // batches than threads still need the split to keep the pool busy.
        let serial_compress = max_inflight >= n_threads;

        Ok(ParallelWriter {
            inner: Some(writer),
            compression_level: self.compression_level,
            compression_lvl,
            pool,
            batch_blocks,
            max_inflight,
            serial_compress,
            recompress: self.recompress,
            staging: Vec::with_capacity(MAX_BGZF_UNCOMPRESSED_SIZE),
            pending: Vec::with_capacity(batch_blocks),
            inflight: Mutex::new(VecDeque::with_capacity(max_inflight)),
            free_uncomp: Vec::new(),
            free_frames: Vec::new(),
            encoder: bam::io::Writer::from(Vec::with_capacity(1024)),
            bytes_written: 0,
            copied_blocks: 0,
            #[cfg(test)]
            peak_inflight: 0,
            finished: false,
            failed: false,
        })
    }

    /// Opens/creates a buffered file at `path` and wraps it in a [`ParallelWriter`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelWriterBuilder;
    ///
    /// let mut writer = ParallelWriterBuilder::new()
    ///     .compression_level(9)
    ///     .build_from_path("out.bam")?;
    /// writer.write_header(&noodles_sam::Header::default())?;
    /// writer.finish()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn build_from_path<P: AsRef<Path>>(
        self,
        path: P,
    ) -> io::Result<ParallelWriter<BufWriter<File>>> {
        let file = File::create(path)?;
        self.build(BufWriter::with_capacity(256 * 1024, file))
    }
}

/// Multi-threaded BGZF-compressing BAM writer powered by `libdeflate` and Rayon.
///
/// Supports both [`noodles_sam::alignment::io::Write`] / [`Self::write_record`] and zero-decode raw
/// passthrough via [`Self::write_raw_record`], staging uncompressed BAM records into `65,280`-byte
/// blocks. Full batches of blocks are compressed on the Rayon pool in the background (about
/// `max(8 x pool threads, 64)` blocks in flight, memory bounded; see
/// [`ParallelWriterBuilder::batch_blocks`]) while the caller keeps encoding; finished batches are
/// written to the sink strictly in submission order, on the caller's thread only, so the sink
/// needs no `Send` bound.
///
/// Because compression and sink I/O are pipelined, a write error (or a compression failure or
/// panic in a background batch) can surface on a later call instead of the call that staged the
/// data, or on [`Self::flush`] / [`Self::try_finish`] / [`Self::finish`]; the first error latches
/// and nothing is written to the sink after it. [`Self::bytes_written`] and [`Self::get_ref`] only
/// reflect batches already handed to the sink; [`Self::flush`] waits for all of them.
///
/// Call [`Self::finish`] to write the EOF marker and observe errors. Dropping an unfinished writer
/// still writes the EOF marker on a best-effort basis (errors are ignored), unless the sink already
/// failed: after any I/O error from the underlying writer, every further write returns an error
/// and nothing more is sent to the sink. The same applies after
/// [`ParallelReader::par_filter_to_writer`](crate::ParallelReader::par_filter_to_writer) or
/// [`ParallelReader::par_query_to_writer`](crate::ParallelReader::par_query_to_writer) fail or are
/// cancelled: the truncated output is never sealed with an EOF marker.
///
/// # Examples
///
/// ```
/// use noodles_bam as bam;
/// use noodles_bam_par::ParallelWriter;
/// use noodles_sam as sam;
///
/// let header = sam::Header::default();
/// let mut writer = ParallelWriter::new(Vec::new());
/// writer.write_header(&header)?;
/// writer.write_record(&header, &bam::Record::default())?;
/// let bytes = writer.finish()?;
/// assert!(bytes.len() > 28);
/// # Ok::<_, std::io::Error>(())
/// ```
pub struct ParallelWriter<W: Write> {
    inner: Option<W>,
    compression_level: u32,
    compression_lvl: CompressionLvl,
    pool: Option<Arc<rayon::ThreadPool>>,
    batch_blocks: usize,
    /// Batches in flight at most (see [`ParallelWriterBuilder::batch_blocks`]).
    max_inflight: usize,
    /// Whether each batch is compressed on one pool thread (else split across the pool).
    serial_compress: bool,
    recompress: bool,
    staging: Vec<u8>,
    /// Full uncompressed blocks not yet submitted as a batch.
    pending: Vec<Vec<u8>>,
    /// Receivers of the batches being compressed, oldest first. A `Mutex` (only ever accessed
    /// through `get_mut`) keeps the writer `Sync` whenever `W` is.
    inflight: Mutex<VecDeque<mpsc::Receiver<JobResult<BatchDone>>>>,
    /// Recycled block and frame buffers, at most [`Self::recycled_buffers`] of each.
    free_uncomp: Vec<Vec<u8>>,
    free_frames: Vec<Vec<u8>>,
    /// Reused for every encoded record, so its internal buffer is allocated once.
    encoder: bam::io::Writer<Vec<u8>>,
    bytes_written: u64,
    copied_blocks: u64,
    #[cfg(test)]
    peak_inflight: usize,
    finished: bool,
    /// Set once the sink returned an I/O error (its position is then unknown), or a background
    /// batch failed or panicked: nothing further (including the `Drop` finalizer) may be written.
    failed: bool,
}

impl<W: Write> fmt::Debug for ParallelWriter<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParallelWriter")
            .field("compression_level", &self.compression_level)
            .field("batch_blocks", &self.batch_blocks)
            .field("max_inflight_batches", &self.max_inflight)
            .field("bytes_written", &self.bytes_written)
            .field("finished", &self.finished)
            .finish_non_exhaustive()
    }
}

impl ParallelWriter<BufWriter<File>> {
    /// Creates a new buffered [`ParallelWriter`] writing to `path` with default compression level `6`.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelWriter;
    ///
    /// let mut writer = ParallelWriter::from_path("out.bam")?;
    /// writer.write_header(&noodles_sam::Header::default())?;
    /// writer.finish()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_path<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        ParallelWriterBuilder::new().build_from_path(path)
    }
}

impl ParallelWriter<Vec<u8>> {
    /// Returns a [`ParallelWriterBuilder`] for custom compression level, threads, and batch size.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    ///
    /// let writer = ParallelWriter::builder().compression_level(3).build(Vec::new())?;
    /// assert_eq!(writer.compression_level(), 3);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn builder() -> ParallelWriterBuilder {
        ParallelWriterBuilder::new()
    }
}

impl<W: Write> ParallelWriter<W> {
    /// Creates a new [`ParallelWriter`] around `writer` using compression level `6`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    ///
    /// let writer = ParallelWriter::new(Vec::new()); // level 6
    /// assert_eq!(writer.compression_level(), 6);
    /// ```
    pub fn new(writer: W) -> Self {
        ParallelWriterBuilder::new()
            .build(writer)
            .expect("default compression level 6 is always valid")
    }

    /// Returns the configured `libdeflate` compression level (`0..=12`).
    ///
    /// See [`ParallelWriterBuilder::compression_level`].
    #[inline]
    pub fn compression_level(&self) -> u32 {
        self.compression_level
    }

    /// Returns the number of compressed bytes handed to the underlying sink so far (batches still
    /// being compressed are not counted until [`Self::flush`] or a later write collects them).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    ///
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&noodles_sam::Header::default())?; // flushes the header block
    /// assert!(writer.bytes_written() > 0);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    #[inline]
    pub fn bytes_written(&self) -> u64 {
        self.bytes_written
    }

    /// Returns how many input BGZF blocks [`ParallelReader::par_filter_to_writer`] and
    /// [`ParallelReader::par_query_to_writer`] copied verbatim into this writer so far
    /// (see [`ParallelWriterBuilder::recompress`]).
    ///
    /// [`ParallelReader::par_filter_to_writer`]: crate::ParallelReader::par_filter_to_writer
    /// [`ParallelReader::par_query_to_writer`]: crate::ParallelReader::par_query_to_writer
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, ParallelWriter};
    ///
    /// let reader = ParallelReader::open("in.bam")?;
    /// let mut writer = ParallelWriter::from_path("out.bam")?;
    /// writer.write_header(reader.header())?;
    /// reader.par_filter_to_writer(&mut writer, |_rec| Ok(true))?;
    /// println!("{} input blocks copied without deflating", writer.copied_blocks());
    /// writer.finish()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    #[inline]
    pub fn copied_blocks(&self) -> u64 {
        self.copied_blocks
    }

    #[cfg(test)]
    pub(crate) fn peak_inflight(&self) -> usize {
        self.peak_inflight
    }

    /// `(batch_blocks, batches in flight at most, each batch compressed on one pool thread)`.
    #[cfg(test)]
    pub(crate) fn batch_shape(&self) -> (usize, usize, bool) {
        (self.batch_blocks, self.max_inflight, self.serial_compress)
    }

    /// How many block buffers (and as many frame buffers) are kept for reuse: one per block that
    /// can be in flight, so a writer in steady state allocates none.
    fn recycled_buffers(&self) -> usize {
        self.max_inflight.saturating_mul(self.batch_blocks)
    }

    /// Whether the producers may copy input blocks verbatim (see
    /// [`ParallelWriterBuilder::recompress`]).
    #[inline]
    pub(crate) fn passthrough_enabled(&self) -> bool {
        !self.recompress
    }

    #[inline]
    pub(crate) fn add_copied_blocks(&mut self, n: u64) {
        self.copied_blocks = self.copied_blocks.saturating_add(n);
    }

    /// Returns a shared reference to the underlying writer.
    ///
    /// # Panics
    ///
    /// Panics if called after [`Self::finish`].
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    ///
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&noodles_sam::Header::default())?;
    /// assert!(!writer.get_ref().is_empty()); // the header block reached the sink
    /// # Ok::<_, std::io::Error>(())
    /// ```
    #[inline]
    pub fn get_ref(&self) -> &W {
        self.inner
            .as_ref()
            .expect("ParallelWriter already finished")
    }

    #[inline]
    fn ensure_not_finished(&mut self) -> io::Result<()> {
        if self.finished || self.inner.is_none() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "cannot write to finished ParallelWriter",
            ));
        }
        if self.failed {
            return Err(io::Error::other(
                "ParallelWriter sink failed earlier; the output is incomplete",
            ));
        }
        Ok(())
    }

    #[inline]
    fn inflight(&mut self) -> &mut VecDeque<mpsc::Receiver<JobResult<BatchDone>>> {
        self.inflight
            .get_mut()
            .unwrap_or_else(PoisonError::into_inner)
    }

    /// Latches the failure and abandons the batches in flight (their jobs own their buffers and
    /// just finish; nothing from them is ever written).
    fn fail(&mut self) {
        self.failed = true;
        self.inflight().clear();
    }

    fn take_staging(&mut self) -> Vec<u8> {
        let next_buf = self
            .free_uncomp
            .pop()
            .unwrap_or_else(|| Vec::with_capacity(MAX_BGZF_UNCOMPRESSED_SIZE));
        std::mem::replace(&mut self.staging, next_buf)
    }

    fn push_staging_block(&mut self) -> io::Result<()> {
        if self.staging.is_empty() {
            return Ok(());
        }
        let full = self.take_staging();
        self.pending.push(full);
        if self.pending.len() >= self.batch_blocks {
            self.submit_pending().map_err(Failure::raise)?;
        }
        Ok(())
    }

    fn stage_uncompressed(&mut self, mut bytes: &[u8]) -> io::Result<()> {
        while !bytes.is_empty() {
            let room = MAX_BGZF_UNCOMPRESSED_SIZE - self.staging.len();
            if room == 0 {
                self.push_staging_block()?;
                continue;
            }
            let take = bytes.len().min(room);
            self.staging.extend_from_slice(&bytes[..take]);
            bytes = &bytes[take..];
            if self.staging.len() == MAX_BGZF_UNCOMPRESSED_SIZE {
                self.push_staging_block()?;
            }
        }
        Ok(())
    }

    /// Spawns the staged blocks as one owned compression job (compressed on one pool thread, or
    /// split across the pool; see [`ParallelWriterBuilder::batch_blocks`]). First makes room
    /// (writing the oldest finished batch, waiting for it if needed) when the writer's maximum of
    /// batches are already in flight, then writes whatever has already finished without blocking.
    fn submit_pending(&mut self) -> Result<(), Failure> {
        if self.pending.is_empty() {
            return Ok(());
        }
        while self.inflight().len() >= self.max_inflight {
            self.write_oldest()?;
        }
        let src = std::mem::replace(&mut self.pending, Vec::with_capacity(self.batch_blocks));
        let frames: Vec<Vec<u8>> = (0..src.len())
            .map(|_| self.free_frames.pop().unwrap_or_default())
            .collect();
        let (level, lvl, serial) = (
            self.compression_level,
            self.compression_lvl,
            self.serial_compress,
        );
        let (tx, rx) = mpsc::channel();
        spawn_catching(self.pool.as_deref(), tx, move || {
            compress_batch(src, frames, level, lvl, serial)
        });
        self.inflight().push_back(rx);
        #[cfg(test)]
        {
            let n = self.inflight().len();
            self.peak_inflight = self.peak_inflight.max(n);
        }
        self.write_ready()
    }

    /// Writes every already-finished batch at the head of the queue (never blocks).
    fn write_ready(&mut self) -> Result<(), Failure> {
        loop {
            let polled = match self.inflight().front() {
                None => return Ok(()),
                Some(rx) => rx.try_recv(),
            };
            let result = match polled {
                Ok(result) => Some(result),
                Err(mpsc::TryRecvError::Empty) => return Ok(()),
                Err(mpsc::TryRecvError::Disconnected) => None,
            };
            self.inflight().pop_front();
            self.accept(result)?;
        }
    }

    /// Waits for the oldest batch and writes it.
    fn write_oldest(&mut self) -> Result<(), Failure> {
        let Some(rx) = self.inflight().pop_front() else {
            return Ok(());
        };
        let result = wait_pool_job(self.pool.as_deref(), &rx);
        self.accept(result)
    }

    /// Waits for and writes every batch in flight, in order.
    fn drain_all(&mut self) -> Result<(), Failure> {
        while !self.inflight().is_empty() {
            self.write_oldest()?;
        }
        Ok(())
    }

    /// Handles the outcome of the oldest batch: write its frames, or latch the failure.
    fn accept(&mut self, result: Option<JobResult<BatchDone>>) -> Result<(), Failure> {
        let done = match result {
            Some(Ok(done)) => done,
            Some(Err(payload)) => {
                self.fail();
                return Err(Failure::Panic(payload));
            }
            None => {
                self.fail();
                return Err(
                    io::Error::other("BGZF compression worker terminated unexpectedly").into(),
                );
            }
        };
        if let Some(e) = done.err {
            self.fail();
            return Err(e.into());
        }
        let Some(writer) = self.inner.as_mut() else {
            self.fail();
            return Err(io::Error::other("ParallelWriter missing underlying sink").into());
        };
        let BatchDone {
            src, frames, lens, ..
        } = done;
        for (frame, &len) in frames.iter().zip(&lens) {
            if let Err(e) = writer.write_all(&frame[..len]) {
                self.fail();
                return Err(e.into());
            }
            self.bytes_written = self.bytes_written.saturating_add(len as u64);
        }
        let keep = self.recycled_buffers();
        for mut buf in src {
            buf.clear();
            if self.free_uncomp.len() < keep {
                self.free_uncomp.push(buf);
            }
        }
        for buf in frames {
            if self.free_frames.len() < keep {
                self.free_frames.push(buf);
            }
        }
        Ok(())
    }

    /// Submits everything staged, waits for all batches in flight and flushes the sink.
    fn flush_inner(&mut self) -> Result<(), Failure> {
        if !self.staging.is_empty() {
            let partial = self.take_staging();
            self.pending.push(partial);
        }
        self.submit_pending()?;
        self.drain_all()?;
        if let Some(writer) = self.inner.as_mut()
            && let Err(e) = writer.flush()
        {
            self.fail();
            return Err(e.into());
        }
        Ok(())
    }

    /// Writes the BAM binary header (`BAM\x01` magic + SAM header text + binary reference sequence
    /// dictionary) and flushes it cleanly to a BGZF block boundary.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    /// use noodles_sam as sam;
    ///
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&sam::Header::default())?; // once, before any record
    /// let bytes = writer.finish()?;
    /// assert_eq!(&bytes[..2], &[0x1f, 0x8b]); // BGZF (gzip) magic
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn write_header(&mut self, header: &sam::Header) -> io::Result<()> {
        self.ensure_not_finished()?;
        self.encode_and_stage(|enc| enc.write_header(header))?;
        self.flush()
    }

    /// Writes a raw BAM record payload (`refID..aux`, `block_size` omitted — matching
    /// [`noodles_bam::RecordRef`] and [`crate::RawRecord`]) directly with zero decode/re-encode.
    ///
    /// Only the length is checked (`>= 32` bytes); the caller must supply a well-formed record.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{ParallelWriter, RawRecord};
    /// use noodles_sam as sam;
    ///
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&sam::Header::default())?;
    ///
    /// // The bytes of a record without its 4-byte length: from a `RawRecord`, `RecordRef` or `par_*` stream.
    /// let raw = RawRecord::default();
    /// writer.write_raw_record(raw.as_bytes())?;
    /// writer.finish()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn write_raw_record(&mut self, raw: &[u8]) -> io::Result<()> {
        self.ensure_not_finished()?;
        if raw.len() < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("raw BAM record shorter than 32 bytes ({})", raw.len()),
            ));
        }
        let block_size = u32::try_from(raw.len()).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "raw BAM record exceeds u32::MAX",
            )
        })?;
        self.stage_uncompressed(&block_size.to_le_bytes())?;
        self.stage_uncompressed(raw)
    }

    /// Writes an owned [`noodles_bam::Record`] encoded against `header`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&header)?;
    /// writer.write_record(&header, &noodles_bam::Record::default())?;
    /// writer.finish()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn write_record(&mut self, header: &sam::Header, record: &Record) -> io::Result<()> {
        self.write_alignment_record(header, record)
    }

    /// Encodes and writes any [`noodles_sam::alignment::Record`].
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    /// use noodles_sam::{self as sam, alignment::RecordBuf};
    ///
    /// let header = sam::Header::default();
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&header)?;
    /// writer.write_alignment_record(&header, &RecordBuf::default())?; // any alignment record
    /// writer.finish()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn write_alignment_record(
        &mut self,
        header: &sam::Header,
        record: &dyn sam::alignment::Record,
    ) -> io::Result<()> {
        self.ensure_not_finished()?;
        self.encode_and_stage(|enc| enc.write_alignment_record(header, record))
    }

    /// Encodes into the reused buffer, then stages the result (nothing is staged if `f` fails).
    fn encode_and_stage(
        &mut self,
        f: impl FnOnce(&mut bam::io::Writer<Vec<u8>>) -> io::Result<()>,
    ) -> io::Result<()> {
        let mut enc = std::mem::replace(&mut self.encoder, bam::io::Writer::from(Vec::new()));
        enc.get_mut().clear();
        let res = f(&mut enc).and_then(|()| self.stage_uncompressed(enc.get_ref()));
        self.encoder = enc;
        res
    }

    /// Flushes any staged uncompressed records (waiting for every batch in flight, in order), then
    /// writes pre-compressed BGZF block bytes directly to the underlying sink.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    ///
    /// // Bytes that are already BGZF blocks (for example copied from another file) go to the sink as they are.
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_compressed_bytes(&[])?;
    /// assert_eq!(writer.bytes_written(), 0);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn write_compressed_bytes(&mut self, bgzf_bytes: &[u8]) -> io::Result<()> {
        self.ensure_not_finished()?;
        if !self.staging.is_empty() || !self.pending.is_empty() || !self.inflight().is_empty() {
            self.flush()?;
        }
        if !bgzf_bytes.is_empty() {
            let writer = self
                .inner
                .as_mut()
                .ok_or_else(|| io::Error::other("ParallelWriter missing underlying sink"))?;
            if let Err(e) = writer.write_all(bgzf_bytes) {
                self.failed = true;
                return Err(e);
            }
            self.bytes_written = self.bytes_written.saturating_add(bgzf_bytes.len() as u64);
        }
        Ok(())
    }

    /// Marks this writer failed after an error that left the output incomplete (cancelled or failed
    /// parallel producers): further writes return an error, `finish` fails, and `Drop` does not
    /// append the BGZF EOF marker. Uses the same latch as a sink I/O error.
    pub(crate) fn mark_failed(&mut self) {
        self.fail();
    }

    /// Compresses all staged records, waits for every batch in flight and flushes them (in order)
    /// to the underlying writer.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&header)?;
    /// writer.write_record(&header, &noodles_bam::Record::default())?;
    /// writer.flush()?; // compress and write what is staged
    /// assert!(writer.bytes_written() > 0);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn flush(&mut self) -> io::Result<()> {
        self.ensure_not_finished()?;
        self.flush_inner().map_err(Failure::raise)
    }

    fn try_finish_inner(&mut self) -> Result<(), Failure> {
        if self.finished {
            return Ok(());
        }
        self.ensure_not_finished()?;
        self.flush_inner()?;
        let writer = self
            .inner
            .as_mut()
            .ok_or_else(|| io::Error::other("ParallelWriter missing underlying sink"))?;
        if let Err(e) = writer.write_all(&BGZF_EOF).and_then(|()| writer.flush()) {
            self.fail();
            return Err(e.into());
        }
        self.bytes_written = self.bytes_written.saturating_add(BGZF_EOF.len() as u64);
        self.finished = true;
        Ok(())
    }

    /// Flushes all staged records and appends the 28-byte BGZF EOF marker (idempotent).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    ///
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&noodles_sam::Header::default())?;
    /// writer.try_finish()?; // writes the EOF marker
    /// writer.try_finish()?; // does nothing the second time
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn try_finish(&mut self) -> io::Result<()> {
        self.try_finish_inner().map_err(Failure::raise)
    }

    /// Finishes the BAM stream (writing the BGZF EOF marker) and returns the underlying writer.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::ParallelWriter;
    ///
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&noodles_sam::Header::default())?;
    /// let bytes: Vec<u8> = writer.finish()?; // the sink, with the EOF marker written
    /// assert_eq!(&bytes[bytes.len() - 28..][..4], &[0x1f, 0x8b, 0x08, 0x04]); // the 28-byte EOF block
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn finish(mut self) -> io::Result<W> {
        self.try_finish()?;
        self.inner
            .take()
            .ok_or_else(|| io::Error::other("ParallelWriter missing underlying sink"))
    }
}

impl<W: Write> sam::alignment::io::Write for ParallelWriter<W> {
    fn write_alignment_header(&mut self, header: &sam::Header) -> io::Result<()> {
        self.write_header(header)
    }

    fn write_alignment_record(
        &mut self,
        header: &sam::Header,
        record: &dyn sam::alignment::Record,
    ) -> io::Result<()> {
        ParallelWriter::write_alignment_record(self, header, record)
    }

    fn finish(&mut self, _: &sam::Header) -> io::Result<()> {
        self.try_finish()
    }
}

impl<W: Write> Drop for ParallelWriter<W> {
    fn drop(&mut self) {
        // While unwinding the output is incomplete: never seal it with an EOF marker. A panic
        // payload from a background batch is dropped here rather than re-raised.
        if !self.finished && !self.failed && self.inner.is_some() && !std::thread::panicking() {
            let _ = self.try_finish_inner();
        }
    }
}
