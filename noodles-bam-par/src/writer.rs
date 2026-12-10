//! Parallel BGZF block compression and BAM writer with zero-decode raw record passthrough.

use std::{
    fmt,
    fs::File,
    io::{self, BufWriter, Write},
    path::Path,
    sync::Arc,
};

use libdeflater::{CompressionLvl, Compressor, Crc};
use noodles_bam::{self as bam, Record};
use noodles_sam::{self as sam, alignment::io::Write as _};
use rayon::prelude::*;

use crate::block_stream::MAX_BGZF_BLOCK_SIZE;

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

/// Compresses `src` (`src.len() <= MAX_BGZF_UNCOMPRESSED_SIZE`) into one complete BGZF frame in `dst`.
pub(crate) fn compress_bgzf_block(
    compressor: &mut Compressor,
    src: &[u8],
    dst: &mut Vec<u8>,
) -> io::Result<()> {
    if src.is_empty() {
        dst.clear();
        dst.extend_from_slice(&BGZF_EOF);
        return Ok(());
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
    dst.truncate(total);
    Ok(())
}

/// Compresses an arbitrarily sized `src` slice into `MAX_BGZF_UNCOMPRESSED_SIZE` BGZF blocks
/// and appends them sequentially into `out`.
pub(crate) fn compress_bgzf_slices(
    compressor: &mut Compressor,
    src: &[u8],
    block_scratch: &mut Vec<u8>,
    out: &mut Vec<u8>,
) -> io::Result<()> {
    for chunk in src.chunks(MAX_BGZF_UNCOMPRESSED_SIZE) {
        compress_bgzf_block(compressor, chunk, block_scratch)?;
        out.extend_from_slice(block_scratch);
    }
    Ok(())
}

/// Builder for configuring a [`ParallelWriter`].
#[derive(Clone, Debug)]
pub struct ParallelWriterBuilder {
    compression_level: u32,
    threads: Option<usize>,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
    batch_blocks: Option<usize>,
}

impl Default for ParallelWriterBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl ParallelWriterBuilder {
    /// Creates a new [`ParallelWriterBuilder`] with compression level `6`.
    pub fn new() -> Self {
        Self {
            compression_level: 6,
            threads: None,
            thread_pool: None,
            batch_blocks: None,
        }
    }

    /// Sets the `libdeflate` compression level (`0..=12`, default `6`).
    pub fn compression_level(mut self, level: u32) -> Self {
        self.compression_level = level;
        self
    }

    /// Creates a private Rayon thread pool with `threads` workers for this writer
    /// (uses the global Rayon pool if neither `threads` nor `thread_pool` is set).
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads.max(1));
        self.thread_pool = None;
        self
    }

    /// Attaches a caller-managed shared [`rayon::ThreadPool`] to this writer.
    pub fn thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.thread_pool = Some(pool);
        self.threads = None;
        self
    }

    /// Sets how many `65,280`-byte uncompressed blocks are staged before parallel compression
    /// (defaults to `max(pool_threads * 2, 16)`).
    pub fn batch_blocks(mut self, batch_blocks: usize) -> Self {
        self.batch_blocks = Some(batch_blocks.max(1));
        self
    }

    /// Builds a [`ParallelWriter`] wrapping `writer`.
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
        let batch_blocks = self.batch_blocks.unwrap_or_else(|| (n_threads * 2).max(16));

        Ok(ParallelWriter {
            inner: Some(writer),
            compression_level: self.compression_level,
            compression_lvl,
            pool,
            batch_blocks,
            staging: Vec::with_capacity(MAX_BGZF_UNCOMPRESSED_SIZE),
            pending: Vec::with_capacity(batch_blocks),
            compressed: Vec::with_capacity(batch_blocks),
            free_uncomp: Vec::with_capacity(batch_blocks),
            record_scratch: Vec::with_capacity(1024),
            bytes_written: 0,
            finished: false,
            failed: false,
        })
    }

    /// Opens/creates a buffered file at `path` and wraps it in a [`ParallelWriter`].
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
/// blocks and compressing batches in parallel while writing blocks strictly in submission order.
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
    staging: Vec<u8>,
    pending: Vec<Vec<u8>>,
    compressed: Vec<Vec<u8>>,
    free_uncomp: Vec<Vec<u8>>,
    record_scratch: Vec<u8>,
    bytes_written: u64,
    finished: bool,
    /// Set once the sink returned an I/O error: its position is then unknown, so nothing further
    /// (including the `Drop` finalizer) may be written to it.
    failed: bool,
}

impl<W: Write> fmt::Debug for ParallelWriter<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParallelWriter")
            .field("compression_level", &self.compression_level)
            .field("batch_blocks", &self.batch_blocks)
            .field("bytes_written", &self.bytes_written)
            .field("finished", &self.finished)
            .finish_non_exhaustive()
    }
}

impl ParallelWriter<BufWriter<File>> {
    /// Creates a new buffered [`ParallelWriter`] writing to `path` with default compression level `6`.
    pub fn from_path<P: AsRef<Path>>(path: P) -> io::Result<Self> {
        ParallelWriterBuilder::new().build_from_path(path)
    }
}

impl ParallelWriter<Vec<u8>> {
    /// Returns a [`ParallelWriterBuilder`] for custom compression level, threads, and batch size.
    pub fn builder() -> ParallelWriterBuilder {
        ParallelWriterBuilder::new()
    }
}

impl<W: Write> ParallelWriter<W> {
    /// Creates a new [`ParallelWriter`] around `writer` using compression level `6`.
    pub fn new(writer: W) -> Self {
        ParallelWriterBuilder::new()
            .build(writer)
            .expect("default compression level 6 is always valid")
    }

    /// Returns the configured `libdeflate` compression level (`0..=12`).
    #[inline]
    pub fn compression_level(&self) -> u32 {
        self.compression_level
    }

    /// Returns the total number of compressed bytes written to the underlying sink so far.
    #[inline]
    pub fn bytes_written(&self) -> u64 {
        self.bytes_written
    }

    /// Returns a shared reference to the underlying writer.
    ///
    /// # Panics
    ///
    /// Panics if called after [`Self::finish`].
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

    fn push_staging_block(&mut self) -> io::Result<()> {
        if self.staging.is_empty() {
            return Ok(());
        }
        let next_buf = self
            .free_uncomp
            .pop()
            .unwrap_or_else(|| Vec::with_capacity(MAX_BGZF_UNCOMPRESSED_SIZE));
        let full = std::mem::replace(&mut self.staging, next_buf);
        self.pending.push(full);
        if self.pending.len() >= self.batch_blocks {
            self.flush_pending_batch()?;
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

    fn flush_pending_batch(&mut self) -> io::Result<()> {
        if self.pending.is_empty() {
            return Ok(());
        }
        let n = self.pending.len();
        while self.compressed.len() < n {
            self.compressed
                .push(Vec::with_capacity(MAX_BGZF_BLOCK_SIZE));
        }
        let lvl = self.compression_lvl;
        let pending = &self.pending;
        let compressed = &mut self.compressed[..n];
        let mut work = || {
            pending
                .par_iter()
                .zip(compressed.par_iter_mut())
                .try_for_each_init(
                    || Compressor::new(lvl),
                    |comp, (src, dst)| compress_bgzf_block(comp, src, dst),
                )
        };
        match self.pool.as_deref() {
            Some(pool) => pool.install(work)?,
            None => work()?,
        }

        let writer = self
            .inner
            .as_mut()
            .ok_or_else(|| io::Error::other("ParallelWriter missing underlying sink"))?;
        for blk in &self.compressed[..n] {
            if let Err(e) = writer.write_all(blk) {
                self.failed = true;
                return Err(e);
            }
            self.bytes_written = self.bytes_written.saturating_add(blk.len() as u64);
        }

        for mut buf in self.pending.drain(..) {
            buf.clear();
            if self.free_uncomp.len() < self.batch_blocks {
                self.free_uncomp.push(buf);
            }
        }
        Ok(())
    }

    /// Writes the BAM binary header (`BAM\x01` magic + SAM header text + binary reference sequence
    /// dictionary) and flushes it cleanly to a BGZF block boundary.
    pub fn write_header(&mut self, header: &sam::Header) -> io::Result<()> {
        self.ensure_not_finished()?;
        self.record_scratch.clear();
        let mut inner = bam::io::Writer::from(&mut self.record_scratch);
        inner.write_header(header)?;
        let header_bytes = std::mem::take(&mut self.record_scratch);
        let res = self.stage_uncompressed(&header_bytes);
        self.record_scratch = header_bytes;
        self.record_scratch.clear();
        res?;
        self.flush()
    }

    /// Writes a raw BAM record payload (`refID..aux`, `block_size` omitted — matching
    /// [`noodles_bam::RecordRef`] and [`crate::RawRecord`]) directly with zero decode/re-encode.
    ///
    /// Only the length is checked (`>= 32` bytes); the caller must supply a well-formed record.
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
    pub fn write_record(&mut self, header: &sam::Header, record: &Record) -> io::Result<()> {
        self.write_alignment_record(header, record)
    }

    /// Encodes and writes any [`noodles_sam::alignment::Record`].
    pub fn write_alignment_record(
        &mut self,
        header: &sam::Header,
        record: &dyn sam::alignment::Record,
    ) -> io::Result<()> {
        self.ensure_not_finished()?;
        self.record_scratch.clear();
        let mut inner = bam::io::Writer::from(&mut self.record_scratch);
        inner.write_alignment_record(header, record)?;
        let rec_bytes = std::mem::take(&mut self.record_scratch);
        let res = self.stage_uncompressed(&rec_bytes);
        self.record_scratch = rec_bytes;
        self.record_scratch.clear();
        res
    }

    /// Flushes any staged uncompressed records, then writes pre-compressed BGZF block bytes
    /// directly to the underlying sink.
    pub fn write_compressed_bytes(&mut self, bgzf_bytes: &[u8]) -> io::Result<()> {
        self.ensure_not_finished()?;
        if !self.staging.is_empty() || !self.pending.is_empty() {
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
        self.failed = true;
    }

    /// Compresses all staged records in parallel and flushes them to the underlying writer.
    pub fn flush(&mut self) -> io::Result<()> {
        self.ensure_not_finished()?;
        if !self.staging.is_empty() {
            let next_buf = self
                .free_uncomp
                .pop()
                .unwrap_or_else(|| Vec::with_capacity(MAX_BGZF_UNCOMPRESSED_SIZE));
            let partial = std::mem::replace(&mut self.staging, next_buf);
            self.pending.push(partial);
        }
        self.flush_pending_batch()?;
        if let Some(writer) = self.inner.as_mut()
            && let Err(e) = writer.flush()
        {
            self.failed = true;
            return Err(e);
        }
        Ok(())
    }

    /// Flushes all staged records and appends the 28-byte BGZF EOF marker (idempotent).
    pub fn try_finish(&mut self) -> io::Result<()> {
        if self.finished {
            return Ok(());
        }
        self.flush()?;
        let writer = self
            .inner
            .as_mut()
            .ok_or_else(|| io::Error::other("ParallelWriter missing underlying sink"))?;
        if let Err(e) = writer.write_all(&BGZF_EOF).and_then(|()| writer.flush()) {
            self.failed = true;
            return Err(e);
        }
        self.bytes_written = self.bytes_written.saturating_add(BGZF_EOF.len() as u64);
        self.finished = true;
        Ok(())
    }

    /// Finishes the BAM stream (writing the BGZF EOF marker) and returns the underlying writer.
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
        // While unwinding the output is incomplete: never seal it with an EOF marker.
        if !self.finished && !self.failed && self.inner.is_some() && !std::thread::panicking() {
            let _ = self.try_finish();
        }
    }
}
