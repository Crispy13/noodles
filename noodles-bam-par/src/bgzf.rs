//! A BGZF reader that inflates blocks on a thread pool.
//!
//! [`Reader`] is a drop-in for [`noodles_bgzf::io::Reader`]. It reads the compressed frames in
//! order on the calling thread and inflates (and checks the CRC32 of) the next blocks in the
//! background, so it works for any [`std::io::Read`], also a pipe. With a seekable source it
//! can be searched by virtual position, which is what region queries need.
//!
//! Plug it into [`noodles_bam::io::Reader`] with `From`, or use [`crate::io::Reader`], which
//! does that for you.
//!
//! # Examples
//!
//! ```
//! use std::io::{Read, Write};
//!
//! use noodles_bam_par::bgzf;
//! use noodles_bgzf as stock;
//!
//! let mut writer = stock::io::Writer::new(Vec::new());
//! writer.write_all(b"noodles")?;
//! let data = writer.finish()?;
//!
//! let mut reader = bgzf::Reader::new(&data[..]);
//! let mut buf = Vec::new();
//! reader.read_to_end(&mut buf)?;
//! assert_eq!(buf, b"noodles");
//! # Ok::<_, std::io::Error>(())
//! ```

use std::{
    collections::VecDeque,
    fmt,
    fs::File,
    io::{self, BufRead, BufReader, Read, Seek, SeekFrom},
    mem,
    panic::{AssertUnwindSafe, catch_unwind, resume_unwind},
    path::Path,
    sync::{
        Arc, Mutex, MutexGuard, PoisonError,
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
};

use noodles_bgzf::{self as bgzf, VirtualPosition, gzi};
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;

use crate::stream_reader::{
    Bufs, Done, FrameMeta, InFlight, JobResult, inflate_batch_inline, inflate_batch_serial,
    read_bgzf_frame_ahead, spawn_catching, wait_pool_job,
};

/// The largest `ISIZE` of a BGZF block.
const MAX_BLOCK_ISIZE: usize = 65_536;
/// The largest BGZF frame (`BSIZE` is 16 bits wide).
const MAX_FRAME_BYTES: usize = 65_536;
/// Compressed bytes per batch just after opening or seeking.
const INIT_BATCH_BYTES: usize = 64 * 1024;
/// The most compressed bytes in one batch.
const MAX_BATCH_BYTES: usize = 512 * 1024;
/// Compressed bytes in flight per pool thread by default: stock `MultithreadedReader` keeps
/// `2 x workers` batches of 128 KiB.
const INFLIGHT_BYTES_PER_THREAD: usize = 256 * 1024;
/// The least compressed bytes in one batch when the end of the range is known.
const MIN_HINT_BATCH_BYTES: usize = 32 * 1024;
/// The most inflated bytes in one batch (bounds the memory of tiny, highly compressed blocks).
const MAX_BATCH_OUT_BYTES: usize = 4 * 1024 * 1024;
/// Buffer of the compressed input, so that a frame does not need two `read` calls (also in
/// `StreamReader`). Larger pieces gain little on a file, and nothing on a pipe, which holds 64 KiB.
/// A batch of at least this size is read without the buffer, which saves a copy.
pub(crate) const INPUT_BUF_BYTES: usize = 64 * 1024;
/// A known range up to this many compressed bytes is inflated on the calling thread.
pub(crate) const INLINE_SPAN_BYTES: u64 = 128 * 1024;
/// A batch of a short range ends at this many compressed and inflated bytes, so that it fits into
/// a slot. BAM data seldom gets there: 32 KiB of it inflate to about 180 KiB.
const SLOT_BATCH_BYTES: usize = 256 * 1024;
/// The most data (compressed and inflated) of short ranges that is kept for the next query.
const KEPT_BYTES: usize = 4 * 1024 * 1024;
/// The most batches that are kept, so that small ones don't take up many slots.
const KEPT_BATCHES: usize = 24;
/// The deepest default read-ahead, in batches (as `StreamReader`'s).
const MAX_DEPTH_CAP: usize = 256;

/// The default read-ahead, in batches, of a reader on a pool of `n_threads`:
/// [`INFLIGHT_BYTES_PER_THREAD`] per thread in batches of [`MAX_BATCH_BYTES`], at least 2 and at
/// most [`MAX_DEPTH_CAP`].
pub(crate) fn default_read_ahead_batches(n_threads: usize) -> usize {
    (n_threads.saturating_mul(INFLIGHT_BYTES_PER_THREAD) / MAX_BATCH_BYTES).clamp(2, MAX_DEPTH_CAP)
}

/// The chunks of the latest region query, shared with the index that produced them.
///
/// A seek to the start of one of them tells the reader how far it may read ahead, and a new query
/// which of the blocks it has kept are still needed.
#[derive(Debug, Default)]
pub(crate) struct Hints {
    query: Mutex<Query>,
}

#[derive(Debug, Default)]
struct Query {
    /// Counts the queries.
    id: u64,
    chunks: Vec<Chunk>,
}

impl Hints {
    fn query(&self) -> MutexGuard<'_, Query> {
        self.query.lock().unwrap_or_else(PoisonError::into_inner)
    }

    pub(crate) fn set(&self, chunks: Vec<Chunk>) {
        let mut query = self.query();
        query.id += 1;
        query.chunks = chunks;
    }

    /// The end of the chunk that starts at `start`, if there is one.
    fn end_of(&self, start: VirtualPosition) -> Option<VirtualPosition> {
        let chunks = &self.query().chunks;
        chunks
            .binary_search_by_key(&start, |c| c.start())
            .ok()
            .map(|i| chunks[i].end())
    }
}

/// A BGZF reader builder.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::bgzf;
///
/// let reader = bgzf::Builder::default()
///     .threads(2)
///     .verify_crc(true)
///     .build_from_reader(std::io::empty())?;
/// # Ok::<_, std::io::Error>(())
/// ```
#[must_use = "a builder does nothing until it is built"]
#[derive(Clone, Debug)]
pub struct Builder {
    threads: Option<usize>,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
    verify_crc: bool,
    read_ahead_batches: Option<usize>,
}

impl Default for Builder {
    fn default() -> Self {
        Self {
            threads: None,
            thread_pool: None,
            verify_crc: true,
            read_ahead_batches: None,
        }
    }
}

impl Builder {
    /// Creates a private thread pool with `threads` workers for this reader.
    ///
    /// Without `threads` or [`Self::thread_pool`] the reader uses the current Rayon pool, which
    /// is the global pool unless the reader is used inside `ThreadPool::install`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::bgzf;
    ///
    /// let reader = bgzf::Builder::default().threads(2).build_from_reader(std::io::empty())?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads.max(1));
        self.thread_pool = None;
        self
    }

    /// Uses a shared thread pool.
    ///
    /// The reader may be used from a worker of this pool: it then runs pool jobs while it
    /// waits, instead of blocking.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::sync::Arc;
    /// use noodles_bam_par::{bgzf, rayon::ThreadPoolBuilder};
    ///
    /// let pool = Arc::new(ThreadPoolBuilder::new().num_threads(2).build().unwrap());
    /// let reader = bgzf::Builder::default().thread_pool(pool).build_from_reader(std::io::empty())?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.thread_pool = Some(pool);
        self.threads = None;
        self
    }

    /// Turns the CRC32 check of every block on or off (default: on).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::bgzf;
    ///
    /// let reader = bgzf::Builder::default().verify_crc(true).build_from_reader(std::io::empty())?; // the default
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn verify_crc(mut self, verify: bool) -> Self {
        self.verify_crc = verify;
        self
    }

    /// Sets the most batches of blocks that are read, inflated or waiting ahead of the caller.
    ///
    /// Each batch holds up to 512 KiB of compressed data, plus at most one block. The default
    /// keeps about 256 KiB of compressed data in flight per pool thread, as
    /// `noodles_bgzf::io::MultithreadedReader` does: half the thread count of the pool, at least 2
    /// and at most 256 batches. The reader starts with one small batch after opening and after
    /// every seek, and grows to this limit as the data is used. A region query starts at this
    /// limit: the compressed span of each chunk is split into twice this many batches, of
    /// 32 KiB to 512 KiB each.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::bgzf;
    ///
    /// let reader = bgzf::Builder::default().read_ahead_batches(4).build_from_reader(std::io::empty())?;
    /// # let _ = reader;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_ahead_batches(mut self, n: usize) -> Self {
        self.read_ahead_batches = Some(n.max(1));
        self
    }

    /// Builds a reader of the file at `src`.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::bgzf;
    /// let reader = bgzf::Builder::default().build_from_path("example.gz")?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns the error of opening the file or of creating the thread pool.
    pub fn build_from_path<P>(self, src: P) -> io::Result<Reader<File>>
    where
        P: AsRef<Path>,
    {
        let file = File::open(src)?;
        self.build_from_reader(file)
    }

    /// Builds a reader of `reader`.
    ///
    /// # Errors
    ///
    /// Returns an error if the private thread pool cannot be created.
    ///
    /// # Examples
    ///
    /// ```
    /// use std::io::Read;
    /// use noodles_bam_par::bgzf;
    ///
    /// // A BGZF stream of an empty file: only the EOF block.
    /// let eof = [
    ///     0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43, 0x02, 0x00,
    ///     0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
    /// ];
    /// let mut reader = bgzf::Builder::default().build_from_reader(&eof[..])?;
    /// let mut data = Vec::new();
    /// reader.read_to_end(&mut data)?;
    /// assert!(data.is_empty());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn build_from_reader<R>(self, reader: R) -> io::Result<Reader<R>>
    where
        R: Read,
    {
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
        let max_depth = self
            .read_ahead_batches
            .unwrap_or_else(|| default_read_ahead_batches(n_threads));

        Ok(Reader {
            inner: Input::new(reader),
            pipe: Pipeline::new(pool, self.verify_crc, max_depth),
        })
    }
}

/// A BGZF reader.
///
/// The reader implements [`std::io::Read`], [`std::io::BufRead`] and the BGZF traits
/// ([`noodles_bgzf::io::Read`], [`noodles_bgzf::io::BufRead`] and, for a seekable source,
/// [`noodles_bgzf::io::Seek`]), like [`noodles_bgzf::io::Reader`]. It returns the same bytes and
/// the same [virtual positions](Reader::virtual_position).
///
/// The calling thread reads the compressed blocks in order. The blocks are inflated and
/// checked in groups on a Rayon pool (the current one, or the one set with [`Builder`]), each
/// group on one pool thread, while the caller uses the data before. The read-ahead is small
/// after opening and after a seek, and grows as the data is used. By default it grows to about
/// 256 KiB of compressed data per pool thread, as `noodles_bgzf::io::MultithreadedReader` keeps
/// (see [`Builder::read_ahead_batches`]).
///
/// [`BufRead::fill_buf`] returns at most the rest of one block, so virtual positions stay exact.
///
/// The compressed source is read in pieces of up to 512 KiB, so it doesn't need a
/// [`std::io::BufReader`] of its own, and it is read ahead of the caller: [`Reader::get_mut`] and
/// [`Reader::into_inner`] give a source at an unspecified position.
///
/// # Queries of nearby regions
///
/// An index bin covers at least 16 kb, so queries of nearby regions read the same blocks. The
/// reader keeps blocks of the latest region query, and the next query uses those that it needs
/// again and releases the others. It keeps at most 4 MiB, compressed and inflated data together,
/// and only blocks of short ranges: up to 64 KiB of compressed data for each batch of
/// [`Builder::read_ahead_batches`], which is 384 KiB with the default on 12 threads. The memory
/// stays with the reader for later queries. Reading without a query keeps nothing.
///
/// This needs a reader that knows the ranges of a query: one that [`crate::io::Reader::new`],
/// [`crate::io::Reader::from_bgzf`] or [`crate::io::IndexedReader`] has made or taken. If the
/// source changes while it is read, change it through [`Reader::get_mut`]: the next seek then
/// drops the kept blocks.
///
/// # Errors
///
/// The data before a damaged block is delivered first, then the error (`InvalidData` for a bad
/// header, size or CRC32, `UnexpectedEof` for a truncated block). Three cases differ from
/// `noodles_bgzf::io::Reader`:
///
/// - A file that ends inside the header of a block is an error here, where stock reports a clean
///   end.
/// - Bytes that do not start with the BGZF magic are `InvalidData` here, also where their size
///   field runs past the end of the file (after a seek to an offset inside a block, or with
///   garbage after the last block). Stock reads the size field first and reports
///   `UnexpectedEof` there.
/// - A block that inflates to fewer bytes than its `ISIZE` field says is `InvalidData` here.
///   Stock does not check the length. It computes the CRC32 over the missing bytes too, as they
///   were in its buffer before, and accepts the block if they happen to be the right ones.
///
/// After an error the reader reports the end of the data (it does not repeat the error) until
/// the next seek.
///
/// A panic in a pool job is raised again by the call that waits for it.
///
/// # Examples
///
/// ```
/// use std::io::{Read, Write};
///
/// use noodles_bam_par::bgzf;
/// use noodles_bgzf as stock;
///
/// let mut writer = stock::io::Writer::new(Vec::new());
/// writer.write_all(b"noodles")?;
/// let data = writer.finish()?;
///
/// let mut reader = bgzf::Reader::new(&data[..]);
/// let mut buf = Vec::new();
/// reader.read_to_end(&mut buf)?;
/// assert_eq!(buf, b"noodles");
/// # Ok::<_, std::io::Error>(())
/// ```
pub struct Reader<R> {
    inner: Input<R>,
    pipe: Pipeline,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("position", &(self.pipe.blk_pos + self.pipe.blk_size))
            .field("verify_crc", &self.pipe.verify_crc)
            .field("max_depth", &self.pipe.max_depth)
            .finish_non_exhaustive()
    }
}

impl<R> Reader<R> {
    /// Returns a reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::bgzf;
    /// let reader = bgzf::Reader::new(io::empty());
    /// let _inner = reader.get_ref();
    /// ```
    pub fn get_ref(&self) -> &R {
        self.inner.source.get_ref()
    }

    /// Returns a mutable reference to the underlying reader.
    ///
    /// The source may change through it, so the next seek reads its blocks again, also those that
    /// were [kept](Reader#queries-of-nearby-regions).
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::bgzf;
    /// let mut reader = bgzf::Reader::new(io::empty());
    /// let _inner = reader.get_mut();
    /// ```
    pub fn get_mut(&mut self) -> &mut R {
        // The caller may change the source: a seek must read the blocks again.
        self.pipe.same_block_ok = false;
        self.inner.source.get_mut()
    }

    /// Unwraps and returns the underlying reader.
    ///
    /// Compressed bytes that were read ahead are lost.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::bgzf;
    /// let reader = bgzf::Reader::new(io::empty());
    /// let _inner = reader.into_inner();
    /// ```
    pub fn into_inner(self) -> R {
        self.inner.source.into_inner()
    }

    /// The chunk ends that a region query handed to this reader.
    pub(crate) fn hints(&self) -> Arc<Hints> {
        Arc::clone(&self.pipe.hints)
    }

    /// The pool, if the reader has its own (or a shared) one.
    pub(crate) fn pool(&self) -> Option<&Arc<rayon::ThreadPool>> {
        self.pipe.pool.as_ref()
    }

    /// Whether the CRC32 of every block is checked.
    pub(crate) fn verifies_crc(&self) -> bool {
        self.pipe.verify_crc
    }

    /// The read-ahead limits: batches in flight and compressed bytes per batch, at most.
    #[cfg(test)]
    pub(crate) fn read_ahead_shape(&self) -> (usize, usize) {
        (self.pipe.max_depth, MAX_BATCH_BYTES)
    }

    /// The most compressed bytes that were queued at once.
    #[cfg(test)]
    pub(crate) fn peak_inflight_bytes(&self) -> u64 {
        self.pipe.peak_inflight_bytes
    }

    /// The data of the batches that are kept for the next query.
    #[cfg(test)]
    pub(crate) fn kept_bytes(&self) -> usize {
        self.pipe.kept.iter().map(data_bytes).sum()
    }

    /// The slots created so far.
    #[cfg(test)]
    pub(crate) fn created_slots(&self) -> usize {
        self.pipe.created_slots
    }

    /// Sets the reader up for a known range of `span` compressed bytes from offset 0 (as a
    /// region query does) and returns the compressed bytes per batch it picks. The reader is not
    /// read afterwards.
    #[cfg(test)]
    pub(crate) fn known_range_batch_bytes(&mut self, span: u64) -> usize {
        let end = VirtualPosition::new(span, 0).expect("span below 2^48");
        self.pipe.restart(0, Some(end));
        self.pipe.batch_bytes
    }
}

impl<R> Reader<R>
where
    R: Read,
{
    /// Creates a BGZF reader.
    ///
    /// It uses the current Rayon pool and checks the CRC32 of every block. Use [`Builder`] for
    /// other settings.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::bgzf;
    /// let reader = bgzf::Reader::new(io::empty());
    /// ```
    pub fn new(inner: R) -> Self {
        Self {
            inner: Input::new(inner),
            pipe: Pipeline::new(
                None,
                true,
                default_read_ahead_batches(rayon::current_num_threads()),
            ),
        }
    }

    /// Returns the current position of the stream.
    ///
    /// This is the compressed offset of the end of the block read last, like
    /// [`noodles_bgzf::io::Reader::position`].
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::bgzf;
    /// let reader = bgzf::Reader::new(io::empty());
    /// assert_eq!(reader.position(), 0);
    /// ```
    pub fn position(&self) -> u64 {
        self.pipe.blk_pos + self.pipe.blk_size
    }

    /// Returns the current virtual position of the stream.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::bgzf;
    /// use noodles_bgzf::VirtualPosition;
    /// let reader = bgzf::Reader::new(io::empty());
    /// assert_eq!(reader.virtual_position(), VirtualPosition::from(0));
    /// ```
    pub fn virtual_position(&self) -> VirtualPosition {
        self.pipe.virtual_position()
    }
}

impl<R> Reader<R>
where
    R: Read + Seek,
{
    /// Seeks the stream to the given virtual position.
    ///
    /// The block at the compressed position is read and inflated now, and the cursor moves to the
    /// uncompressed position, like [`noodles_bgzf::io::Reader::seek`]. A block that is loaded or
    /// [kept](Reader#queries-of-nearby-regions) is not read again. Read-ahead that was queued
    /// before is dropped.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::bgzf;
    /// use noodles_bgzf::VirtualPosition;
    /// let mut reader = bgzf::Reader::new(io::Cursor::new(Vec::new()));
    /// reader.seek(VirtualPosition::MIN)?;
    /// # Ok::<(), io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The error of seeking the source, of reading the block (see [`Reader`]), or
    /// `InvalidInput` if the uncompressed position is past the end of the block.
    pub fn seek(&mut self, pos: VirtualPosition) -> io::Result<VirtualPosition> {
        let (cpos, upos) = pos.into();

        // Seeking inside the block that is loaded (region queries do this for every chunk of a
        // small region) needs no new read: the block is the same bytes.
        if self.pipe.same_block_ok
            && !self.pipe.failed
            && self.pipe.blk_size != 0
            && self.pipe.blk_pos == cpos
        {
            if usize::from(upos) <= self.pipe.data_len {
                self.pipe.cursor = usize::from(upos);
                // The read-ahead goes on from where it is, but to the end of the new range.
                if let Some(end) = self.pipe.hints.end_of(pos) {
                    self.pipe.set_range_end(end);
                }
                return Ok(pos);
            }
            // As after the read of the block: the cursor is at its start.
            self.pipe.cursor = 0;
            return Err(io::Error::from(io::ErrorKind::InvalidInput));
        }

        let hint = self.pipe.hints.end_of(pos);
        self.pipe.restart(cpos, hint);

        // Behind the kept batches that are used again, if there are any.
        if let Err(e) = self.inner.seek(self.pipe.next_c) {
            self.pipe.failed = true;
            return Err(e);
        }

        if let Err(e) = self.pipe.load_next_block(&mut self.inner) {
            self.pipe.blk_pos = cpos;
            return Err(e);
        }

        if usize::from(upos) <= self.pipe.data_len {
            self.pipe.cursor = usize::from(upos);
            Ok(pos)
        } else {
            Err(io::Error::from(io::ErrorKind::InvalidInput))
        }
    }

    /// Seeks the stream to the given uncompressed position.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::bgzf;
    /// use noodles_bgzf::gzi;
    ///
    /// let mut reader = bgzf::Reader::new(io::Cursor::new(Vec::new()));
    ///
    /// let index = gzi::Index::default();
    /// reader.seek_by_uncompressed_position(&index, 0)?;
    /// # Ok::<_, io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The errors of [`Reader::seek`], or the error of the index lookup.
    pub fn seek_by_uncompressed_position(
        &mut self,
        index: &gzi::Index,
        pos: u64,
    ) -> io::Result<u64> {
        let virtual_position = index.query(pos)?;
        self.seek(virtual_position)?;
        Ok(pos)
    }
}

impl<R> Read for Reader<R>
where
    R: Read,
{
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let Self { inner, pipe } = self;
        if pipe.cursor >= pipe.data_len {
            pipe.load_next_block(inner)?;
        }
        let src = pipe.available();
        let n = src.len().min(buf.len());
        buf[..n].copy_from_slice(&src[..n]);
        pipe.cursor += n;
        Ok(n)
    }

    fn read_exact(&mut self, mut buf: &mut [u8]) -> io::Result<()> {
        let Self { inner, pipe } = self;
        loop {
            let src = pipe.available();
            if buf.len() <= src.len() {
                buf.copy_from_slice(&src[..buf.len()]);
                pipe.cursor += buf.len();
                return Ok(());
            }
            let n = src.len();
            buf[..n].copy_from_slice(src);
            buf = &mut buf[n..];
            pipe.cursor += n;
            if !pipe.load_next_block(inner)? {
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    "failed to fill whole buffer",
                ));
            }
        }
    }
}

impl<R> BufRead for Reader<R>
where
    R: Read,
{
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        let Self { inner, pipe } = self;
        if pipe.cursor >= pipe.data_len {
            pipe.load_next_block(inner)?;
        }
        Ok(pipe.available())
    }

    fn consume(&mut self, amt: usize) {
        self.pipe.cursor = (self.pipe.cursor + amt).min(self.pipe.data_len);
    }
}

impl<R> bgzf::io::Read for Reader<R>
where
    R: Read,
{
    fn virtual_position(&self) -> VirtualPosition {
        self.pipe.virtual_position()
    }
}

impl<R> bgzf::io::BufRead for Reader<R> where R: Read {}

impl<R> bgzf::io::Seek for Reader<R>
where
    R: Read + Seek,
{
    fn seek_to_virtual_position(&mut self, pos: VirtualPosition) -> io::Result<VirtualPosition> {
        self.seek(pos)
    }

    /// Seeks to an uncompressed position with a GZI index.
    ///
    /// Only [`SeekFrom::Start`] is supported. `noodles_bgzf::io::Reader` panics for the other
    /// variants; this returns `Unsupported`.
    fn seek_with_index(&mut self, index: &gzi::Index, pos: SeekFrom) -> io::Result<u64> {
        match pos {
            SeekFrom::Start(pos) => self.seek_by_uncompressed_position(index, pos),
            _ => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "only SeekFrom::Start is supported",
            )),
        }
    }
}

/// The compressed input of a [`Reader`].
struct Input<R> {
    source: BufReader<R>,
    /// Bytes that were read for a batch and not used by it. They come before those of `source`.
    rest: Vec<u8>,
    /// How many bytes of `rest` were read since.
    rest_pos: usize,
}

impl<R> Input<R>
where
    R: Read,
{
    fn new(source: R) -> Self {
        Self {
            source: BufReader::with_capacity(INPUT_BUF_BYTES, source),
            rest: Vec::new(),
            rest_pos: 0,
        }
    }

    /// How many bytes to ask for at once, for a batch of `n` bytes: all of them, as a read that is
    /// at least as large as the buffer goes straight into the batch. 0 (only what the next frame
    /// needs) for a smaller batch, and while there are unused bytes: a batch that can end early
    /// would take and give back most of them again and again.
    fn read_ahead(&self, n: usize) -> usize {
        if n >= INPUT_BUF_BYTES && self.rest_pos == self.rest.len() {
            n
        } else {
            0
        }
    }

    /// Takes back the end of what was read last. There are no unused bytes from before, as
    /// [`Self::read_ahead`] allows no larger read while there are.
    fn unread(&mut self, unused: &[u8]) {
        debug_assert!(unused.is_empty() || self.rest_pos == self.rest.len());
        if !unused.is_empty() {
            self.rest.clear();
            self.rest.extend_from_slice(unused);
            self.rest_pos = 0;
        }
    }
}

impl<R> Input<R>
where
    R: Read + Seek,
{
    fn seek(&mut self, pos: u64) -> io::Result<u64> {
        self.rest.clear();
        self.rest_pos = 0;
        self.source.seek(SeekFrom::Start(pos))
    }
}

impl<R> Read for Input<R>
where
    R: Read,
{
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let rest = &self.rest[self.rest_pos..];
        if rest.is_empty() {
            return self.source.read(buf);
        }
        let n = rest.len().min(buf.len());
        buf[..n].copy_from_slice(&rest[..n]);
        self.rest_pos += n;
        Ok(n)
    }
}

/// A batch in the queue.
enum Queued {
    /// A batch that a job inflates or has inflated.
    Job {
        inf: InFlight,
        /// Its buffers are a slot.
        slot: bool,
    },
    /// A kept batch that is used again, from its frame `first` on.
    Kept { bufs: Bufs, first: usize },
}

/// The compressed offset (exclusive) up to which frames start that a range ending at `end` needs:
/// a frame at the end offset is only needed if the range reaches into it.
fn frames_end(end: VirtualPosition) -> u64 {
    end.compressed() + u64::from(end.uncompressed() > 0)
}

/// The compressed and inflated bytes of a batch.
fn data_bytes(bufs: &Bufs) -> usize {
    let inflated = bufs.frames.last().map_or(0, |f| f.out_start + f.out_len);
    bufs.raw_len + inflated
}

/// Whether a query with these chunks reads a frame of the batch.
fn is_needed(bufs: &Bufs, chunks: &[Chunk]) -> bool {
    let (Some(first), Some(last)) = (bufs.frames.first(), bufs.frames.last()) else {
        return false;
    };
    chunks
        .iter()
        .any(|c| c.start().compressed() <= last.coffset && first.coffset < frames_end(c.end()))
}

/// Everything of a reader that does not depend on the source type.
struct Pipeline {
    pool: Option<Arc<rayon::ThreadPool>>,
    verify_crc: bool,
    max_depth: usize,
    hints: Arc<Hints>,

    /// Compressed offset of the next frame to read from the source.
    next_c: u64,
    /// No frame is left to read: end of data, or a frame error (in `pending_err`).
    source_done: bool,
    /// The error of reading a frame, with the offset of that frame. It follows every batch that
    /// was submitted before it.
    pending_err: Option<(u64, io::Error)>,
    /// Compressed offset (exclusive) where read-ahead stops: the end of a known range.
    limit: u64,

    /// Read-ahead: compressed bytes per batch and batches in flight. Both grow with use, up to
    /// `MAX_BATCH_BYTES` and `max_depth`; a known range starts at `max_depth`.
    batch_bytes: usize,
    depth: usize,
    popped: usize,

    /// A `Mutex` that is only used through `get_mut`: it keeps the reader `Sync` where `R` is.
    inflight: Mutex<VecDeque<Queued>>,
    /// Set when the queued jobs are stale (a seek, a failure, the drop of the reader).
    stop: Arc<AtomicBool>,
    free: Vec<Bufs>,
    /// Buffers for the batches of short ranges. They have a fixed size and are never dropped, so
    /// reading many short ranges allocates nothing. There are at most `KEPT_BATCHES` and those in
    /// flight, as new ones are only created when none is free.
    slots: Vec<Bufs>,
    /// The first used batches of short ranges of the current query. Every frame of them was
    /// inflated and checked. A seek to one of the frames uses them again, as queries of nearby
    /// regions read the same blocks. The next query releases those that it does not need.
    kept: Vec<Bufs>,
    /// The query that `kept` was last checked against.
    query_id: u64,

    /// The batch being consumed, whether its buffers are a slot, the number of its frames that are
    /// usable, the next frame to load, and the error that follows the usable frames.
    cur: Bufs,
    cur_slot: bool,
    cur_ok: usize,
    cur_next: usize,
    cur_err: Option<(u64, io::Error)>,

    /// The block being consumed, like `noodles_bgzf`'s `Block`: its compressed offset and size
    /// (0 at the end of the data), and its data `cur.out[data_off..data_off + data_len]` with a
    /// cursor into it.
    blk_pos: u64,
    blk_size: u64,
    data_off: usize,
    data_len: usize,
    cursor: usize,

    /// After an error: the reader reports the end of the data until the next seek.
    failed: bool,
    /// The known range is small: its batches are inflated on the calling thread, which costs
    /// less than handing them to the pool.
    inline: bool,
    /// The loaded block and the kept batches can be reused by a seek (cleared by `get_mut`).
    same_block_ok: bool,
    /// The most compressed bytes queued at once (tests).
    #[cfg(test)]
    peak_inflight_bytes: u64,
    /// The slots created so far (tests).
    #[cfg(test)]
    created_slots: usize,
}

impl Drop for Pipeline {
    fn drop(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
    }
}

impl Pipeline {
    fn new(pool: Option<Arc<rayon::ThreadPool>>, verify_crc: bool, max_depth: usize) -> Self {
        Self {
            pool,
            verify_crc,
            max_depth,
            hints: Arc::default(),
            next_c: 0,
            source_done: false,
            pending_err: None,
            limit: u64::MAX,
            batch_bytes: INIT_BATCH_BYTES,
            depth: 1,
            popped: 0,
            inflight: Mutex::new(VecDeque::new()),
            stop: Arc::new(AtomicBool::new(false)),
            free: Vec::new(),
            slots: Vec::new(),
            kept: Vec::new(),
            query_id: 0,
            cur: Bufs::default(),
            cur_slot: false,
            cur_ok: 0,
            cur_next: 0,
            cur_err: None,
            blk_pos: 0,
            blk_size: 0,
            data_off: 0,
            data_len: 0,
            cursor: 0,
            failed: false,
            same_block_ok: true,
            inline: false,
            #[cfg(test)]
            peak_inflight_bytes: 0,
            #[cfg(test)]
            created_slots: 0,
        }
    }

    fn queue(&mut self) -> &mut VecDeque<Queued> {
        self.inflight
            .get_mut()
            .unwrap_or_else(PoisonError::into_inner)
    }

    /// Queues a submitted batch.
    fn push_inflight(&mut self, inf: InFlight, slot: bool) {
        self.queue().push_back(Queued::Job { inf, slot });
        #[cfg(test)]
        {
            let bytes = |q: &Queued| match q {
                Queued::Job { inf, .. } => inf.comp_bytes,
                Queued::Kept { .. } => 0,
            };
            let queued: u64 = self.queue().iter().map(bytes).sum();
            self.peak_inflight_bytes = self.peak_inflight_bytes.max(queued);
        }
    }

    fn virtual_position(&self) -> VirtualPosition {
        let (c, u) = if self.cursor < self.data_len {
            (self.blk_pos, self.cursor as u16)
        } else {
            (self.blk_pos + self.blk_size, 0)
        };
        VirtualPosition::new(c, u).unwrap_or(VirtualPosition::MAX)
    }

    /// The unread rest of the current block.
    #[inline]
    fn available(&self) -> &[u8] {
        &self.cur.out[self.data_off + self.cursor..self.data_off + self.data_len]
    }

    /// Drops queued work: its jobs are told to stop and their results are never looked at.
    fn cancel_queued(&mut self) {
        self.stop.store(true, Ordering::Relaxed);
        self.stop = Arc::new(AtomicBool::new(false));
        for queued in mem::take(self.queue()) {
            if let Queued::Kept { bufs, .. } = queued {
                self.keep(bufs);
            }
        }
    }

    /// Sets the pipeline up to read from the compressed offset `cpos`, with an optional known
    /// end of the range to read. The source must then be moved to `next_c`, which is after
    /// `cpos` if kept batches cover the start of the range.
    fn restart(&mut self, cpos: u64, range_end: Option<VirtualPosition>) {
        self.cancel_queued();
        self.retire_cur();
        self.release_kept();
        self.cur_ok = 0;
        self.cur_next = 0;
        self.cur_err = None;
        self.pending_err = None;
        self.source_done = false;
        self.failed = false;
        self.same_block_ok = true;
        self.inline = false;
        self.next_c = cpos;
        self.blk_pos = cpos;
        self.blk_size = 0;
        self.data_off = 0;
        self.data_len = 0;
        self.cursor = 0;
        self.popped = 0;
        self.limit = u64::MAX;
        self.batch_bytes = INIT_BATCH_BYTES;
        self.depth = 1;

        // An end in front of the start is ignored.
        let range_end = range_end.filter(|e| (e.compressed(), e.uncompressed()) > (cpos, 0));
        self.queue_kept(range_end.map_or(u64::MAX, frames_end));
        if let Some(end) = range_end {
            self.set_range_end(end);
        }
    }

    /// Queues the kept batches that follow each other from `next_c` on, up to the compressed
    /// offset `end`, and moves `next_c` behind them.
    fn queue_kept(&mut self, end: u64) {
        while self.next_c < end {
            let at = self.next_c;
            let found = self.kept.iter().enumerate().find_map(|(i, bufs)| {
                let first = bufs.frames.binary_search_by_key(&at, |f| f.coffset).ok()?;
                Some((i, first))
            });
            let Some((i, first)) = found else { break };
            let bufs = self.kept.remove(i);
            let last = &bufs.frames[bufs.frames.len() - 1];
            self.next_c = last.coffset + last.raw_len as u64;
            self.queue().push_back(Queued::Kept { bufs, first });
        }
    }

    /// Sets the known end of the range to read: from the next frame on, read-ahead has its full
    /// depth at once, but does not go past `end`. If that was read already, nothing more is read
    /// until the caller reads on.
    fn set_range_end(&mut self, end: VirtualPosition) {
        let span = frames_end(end).saturating_sub(self.next_c);
        self.limit = self.next_c + span;
        self.inline = span <= INLINE_SPAN_BYTES;
        self.depth = self.max_depth;
        self.popped = 0;
        let span = usize::try_from(span).unwrap_or(usize::MAX);
        self.batch_bytes =
            (span / (2 * self.max_depth)).clamp(MIN_HINT_BATCH_BYTES, MAX_BATCH_BYTES);
    }

    fn recycle(&mut self, bufs: Bufs) {
        if bufs.raw.capacity() != 0 && self.free.len() < self.max_depth + 2 {
            self.free.push(bufs);
        }
    }

    /// Takes a free slot, or creates one.
    fn slot(&mut self) -> Bufs {
        self.slots.pop().unwrap_or_else(|| {
            #[cfg(test)]
            {
                self.created_slots += 1;
            }
            // Room for the last block of a batch on top.
            Bufs {
                raw: Vec::with_capacity(MIN_HINT_BATCH_BYTES + MAX_FRAME_BYTES),
                out: Vec::with_capacity(SLOT_BATCH_BYTES + MAX_BLOCK_ISIZE),
                ..Bufs::default()
            }
        })
    }

    /// Puts the used current batch away. It must be called before `cur_ok` is reset.
    fn retire_cur(&mut self) {
        let bufs = mem::take(&mut self.cur);
        if !mem::take(&mut self.cur_slot) {
            self.recycle(bufs);
        } else if self.cur_ok == bufs.frames.len() {
            self.keep(bufs);
        } else {
            // A frame is damaged: the next query must find that again.
            self.slots.push(bufs);
        }
    }

    /// Keeps a batch of a short range, all of whose frames are good, if there is room. If a query
    /// reads more than that, its first batches are the ones to keep: the next query starts there.
    fn keep(&mut self, bufs: Bufs) {
        let kept: usize = self.kept.iter().map(data_bytes).sum();
        if self.kept.len() < KEPT_BATCHES && kept + data_bytes(&bufs) <= KEPT_BYTES {
            self.kept.push(bufs);
        } else {
            self.slots.push(bufs);
        }
    }

    /// Releases the kept batches that a new query does not need, and all of them if the source may
    /// have changed since they were read.
    fn release_kept(&mut self) {
        let hints = Arc::clone(&self.hints);
        let query = hints.query();
        let is_new = mem::replace(&mut self.query_id, query.id) != query.id;
        if !self.same_block_ok {
            self.slots.append(&mut self.kept);
        } else if is_new {
            let released = self
                .kept
                .extract_if(.., |bufs| !is_needed(bufs, &query.chunks));
            self.slots.extend(released);
        }
    }

    /// Ends the reader's use of its data for good (until the next seek).
    fn poison(&mut self) {
        self.cancel_queued();
        self.failed = true;
        self.source_done = true;
        self.pending_err = None;
        self.cur_err = None;
        self.cur_ok = 0;
        self.cur_next = 0;
        self.data_off = 0;
        self.data_len = 0;
        self.cursor = 0;
        self.blk_pos += self.blk_size;
        self.blk_size = 0;
    }

    /// Fails at the frame at compressed offset `at`: the position is that offset, and the reader
    /// reports the end of the data from now on. Returns the error for the caller to return.
    fn fail_at(&mut self, at: u64, e: io::Error) -> io::Error {
        self.poison();
        self.blk_pos = at;
        e
    }

    /// Moves to the next block that has data, like `noodles_bgzf`'s `read_nonempty_block`: empty
    /// blocks are skipped. Returns `Ok(false)` at the end of the data.
    fn load_next_block<R: Read>(&mut self, inner: &mut Input<R>) -> io::Result<bool> {
        if self.failed {
            return Ok(false);
        }
        loop {
            while self.cur_next < self.cur_ok {
                let f = self.cur.frames[self.cur_next];
                self.cur_next += 1;
                self.blk_pos = f.coffset;
                self.blk_size = f.raw_len as u64;
                self.data_off = f.out_start;
                self.data_len = f.out_len;
                self.cursor = 0;
                if f.out_len > 0 {
                    return Ok(true);
                }
            }
            if let Some((at, e)) = self.cur_err.take() {
                return Err(self.fail_at(at, e));
            }
            if !self.next_batch(inner)? {
                self.blk_pos += self.blk_size;
                self.blk_size = 0;
                self.data_off = 0;
                self.data_len = 0;
                self.cursor = 0;
                return Ok(false);
            }
        }
    }

    /// Takes the next inflated batch as the current one. Returns `Ok(false)` if there is none.
    fn next_batch<R: Read>(&mut self, inner: &mut Input<R>) -> io::Result<bool> {
        self.retire_cur();
        self.cur_ok = 0;
        self.cur_next = 0;

        loop {
            self.fill_inflight(inner);
            let Some(queued) = self.queue().pop_front() else {
                if self.limit != u64::MAX && !self.source_done {
                    // The range end was only a hint, and the caller reads on.
                    self.limit = u64::MAX;
                    self.inline = false;
                    continue;
                }
                if let Some((at, e)) = self.pending_err.take() {
                    return Err(self.fail_at(at, e));
                }
                return Ok(false);
            };

            let (inf, slot) = match queued {
                Queued::Job { inf, slot } => (inf, slot),
                Queued::Kept { bufs, first } => {
                    self.cur_ok = bufs.frames.len();
                    self.cur_next = first;
                    self.cur_slot = true;
                    self.cur = bufs;
                    return Ok(true);
                }
            };

            // Read-ahead grows once the caller has used a few batches.
            self.popped += 1;
            if self.popped > 2 {
                self.batch_bytes = (self.batch_bytes * 2).min(MAX_BATCH_BYTES);
                self.depth = (self.depth * 2).min(self.max_depth);
            }
            // Refill before waiting, so that reading and inflating overlap.
            self.fill_inflight(inner);

            let done = match self.wait(&inf) {
                Ok(d) => d,
                Err(e) => {
                    let at = self.blk_pos + self.blk_size;
                    return Err(self.fail_at(at, e));
                }
            };
            let Done { bufs, result } = done;
            self.cur_slot = slot;
            match result {
                Ok(()) => self.cur_ok = bufs.frames.len(),
                Err(failure) => {
                    // Only the frames before the failing one are usable; nothing after it may
                    // be delivered.
                    self.cur_ok = failure.ok_frames;
                    let at = bufs.frames[failure.ok_frames].coffset;
                    self.cancel_queued();
                    self.source_done = true;
                    self.pending_err = None;
                    self.cur_err = Some((at, failure.err));
                }
            }
            self.cur = bufs;
            return Ok(true);
        }
    }

    /// Waits for the batch behind `inf`. A panic of the job is raised again here, after the
    /// reader was poisoned.
    fn wait(&mut self, inf: &InFlight) -> io::Result<Done> {
        match wait_pool_job(self.pool.as_deref(), &inf.rx) {
            Some(Ok(done)) => Ok(done),
            Some(Err(payload)) => {
                self.poison();
                resume_unwind(payload)
            }
            None => Err(io::Error::other(
                "BGZF inflate worker terminated unexpectedly",
            )),
        }
    }

    /// Reads frames and submits batches until `depth` batches are in flight.
    ///
    /// A panic of the source's `read` is raised again after the reader was poisoned (the frame
    /// stream cannot be resumed).
    fn fill_inflight<R: Read>(&mut self, inner: &mut Input<R>) {
        if let Err(payload) = catch_unwind(AssertUnwindSafe(|| self.fill_inflight_inner(inner))) {
            self.poison();
            resume_unwind(payload);
        }
    }

    fn fill_inflight_inner<R: Read>(&mut self, inner: &mut Input<R>) {
        while self.queue().len() < self.depth && !self.source_done && self.next_c < self.limit {
            // A range with batches of the least size is short.
            let slot = self.limit != u64::MAX && self.batch_bytes == MIN_HINT_BATCH_BYTES;
            let mut bufs = if slot {
                self.slot()
            } else {
                self.free.pop().unwrap_or_default()
            };
            bufs.raw_len = 0;
            bufs.frames.clear();
            let mut out_total = 0usize;
            // `raw[..filled]` holds data: the frames of the batch, and what was read ahead of them.
            let mut filled = 0usize;
            let left = usize::try_from(self.limit - self.next_c).unwrap_or(usize::MAX);
            let ahead = inner.read_ahead(self.batch_bytes.min(left));
            if ahead > 0 {
                // Room for the end of the last frame on top.
                let room = ahead + MAX_FRAME_BYTES;
                bufs.raw.reserve_exact(room.saturating_sub(bufs.raw.len()));
            }

            while bufs.raw_len < self.batch_bytes
                && out_total < MAX_BATCH_OUT_BYTES
                && !(slot && bufs.raw_len + out_total >= SLOT_BATCH_BYTES)
                && self.next_c < self.limit
            {
                let coffset = self.next_c;
                let start = bufs.raw_len;
                match read_bgzf_frame_ahead(
                    inner,
                    &mut bufs.raw,
                    start,
                    &mut filled,
                    ahead,
                    coffset,
                ) {
                    Ok(Some(flen)) => {
                        let t = &bufs.raw[start + flen - 4..start + flen];
                        let isize = u32::from_le_bytes([t[0], t[1], t[2], t[3]]) as usize;
                        if isize > MAX_BLOCK_ISIZE {
                            self.pending_err = Some((
                                coffset,
                                io::Error::new(
                                    io::ErrorKind::InvalidData,
                                    format!("invalid BGZF ISIZE {isize} at offset {coffset}"),
                                ),
                            ));
                            self.source_done = true;
                            break;
                        }
                        bufs.frames.push(FrameMeta {
                            raw_start: start,
                            raw_len: flen,
                            coffset,
                            out_start: out_total,
                            out_len: isize,
                        });
                        bufs.raw_len += flen;
                        out_total += isize;
                        self.next_c += flen as u64;
                    }
                    Ok(None) => {
                        self.source_done = true;
                        break;
                    }
                    Err(e) => {
                        self.pending_err = Some((coffset, e));
                        self.source_done = true;
                        break;
                    }
                }
            }

            // The batch can end early, at its limit of inflated data.
            if !self.source_done && filled > bufs.raw_len {
                inner.unread(&bufs.raw[bufs.raw_len..filled]);
            }

            if bufs.frames.is_empty() {
                if slot {
                    self.slots.push(bufs);
                } else {
                    self.free.push(bufs);
                }
                break;
            }

            let (tx, rx) = mpsc::channel::<JobResult<Done>>();
            let verify_crc = self.verify_crc;
            if self.inline {
                let result = inflate_batch_inline(&mut bufs, verify_crc);
                let (comp_bytes, n_frames) = (bufs.raw_len as u64, bufs.frames.len() as u64);
                let _ = tx.send(Ok(Done { bufs, result }));
                self.push_inflight(
                    InFlight {
                        rx,
                        comp_bytes,
                        uncomp_bytes: out_total as u64,
                        n_frames,
                    },
                    slot,
                );
                continue;
            }
            let stop = Arc::clone(&self.stop);
            let comp_bytes = bufs.raw_len as u64;
            let n_frames = bufs.frames.len() as u64;
            // A panic in the job is carried back through the channel and raised again by `wait`.
            spawn_catching(self.pool.as_deref(), tx, move || {
                let mut bufs = bufs;
                if stop.load(Ordering::Relaxed) {
                    return Done {
                        bufs,
                        result: Ok(()),
                    };
                }
                let result = inflate_batch_serial(&mut bufs, verify_crc);
                Done { bufs, result }
            });
            self.push_inflight(
                InFlight {
                    rx,
                    comp_bytes,
                    uncomp_bytes: out_total as u64,
                    n_frames,
                },
                slot,
            );
        }
    }
}
