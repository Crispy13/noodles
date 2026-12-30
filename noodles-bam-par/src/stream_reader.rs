//! Pipelined parallel BGZF decompression and record streaming over unseekable `std::io::Read`
//! streams (such as `stdin`, Unix pipes, sockets, and compressed byte buffers).

use std::{
    any::Any,
    cell::RefCell,
    collections::VecDeque,
    fmt,
    io::{self, BufReader, Read},
    panic::{AssertUnwindSafe, catch_unwind, resume_unwind},
    sync::{
        Arc, Mutex, PoisonError,
        atomic::{AtomicUsize, Ordering},
        mpsc,
    },
    time::Duration,
};

use libdeflater::Decompressor;
use noodles_bam::{self as bam, Record, RecordRef};
use noodles_sam as sam;
use rayon::prelude::*;

use crate::{
    RawRecord,
    bgzf::INPUT_BUF_BYTES,
    block_stream::{
        MAX_BGZF_BLOCK_SIZE, MAX_SANE_BAM_RECORD_SIZE, MIN_BAM_RECORD_SIZE, inflate_bgzf_slice,
        validate_bam_record_bounds_ge32,
    },
    filter::RecordFilter,
    progress::{CancelToken, Progress},
    raw_record::BamRecordDecoder,
};

const BGZF_HEADER_MIN_LEN: usize = 18;

/// Ensures `buf.len() >= n` (zero-filling only on growth, so recycled buffers never re-zero).
#[inline]
pub(crate) fn ensure_len(buf: &mut Vec<u8>, n: usize) {
    if buf.len() < n {
        buf.resize(n, 0);
    }
}

/// Reads from `reader` until `dst[..need]` is filled or the data ends, growing `dst` on demand.
/// `dst[..*filled]` is filled already. If something is missing, the source is asked for everything
/// up to `ahead`, where that is more.
fn fill_to<R: Read>(
    reader: &mut R,
    dst: &mut Vec<u8>,
    filled: &mut usize,
    need: usize,
    ahead: usize,
) -> io::Result<()> {
    if *filled >= need {
        return Ok(());
    }
    let end = need.max(ahead);
    ensure_len(dst, end);
    while *filled < need {
        let buf = &mut dst[*filled..end];
        match reader.read(buf) {
            Ok(0) => break,
            Ok(n) => {
                // A `BufReader` passes large reads on without checking this.
                assert!(n <= buf.len(), "the source read more than it was asked for");
                *filled += n;
            }
            Err(e) if e.kind() == io::ErrorKind::Interrupted => {}
            Err(e) => return Err(e),
        }
    }
    Ok(())
}

/// Reads the next complete raw BGZF member frame from `reader` into `dst[base..]`, growing `dst`
/// on demand (bytes of `dst` past the frame are left untouched).
///
/// Returns `Ok(Some(frame_len))` if a block was read, or `Ok(None)` on clean EOF at a block
/// boundary.
fn read_bgzf_frame_into<R: Read>(
    reader: &mut R,
    dst: &mut Vec<u8>,
    base: usize,
    coffset: u64,
) -> io::Result<Option<usize>> {
    read_bgzf_frame_ahead(reader, dst, base, &mut { base }, 0, coffset)
}

/// Like [`read_bgzf_frame_into`], where `dst[base..*filled]` already holds the next bytes: a part
/// of the frame, or the frame and bytes after it. The source is only read if a part of the frame is
/// missing, and is then asked for everything up to `dst[..ahead]` (nothing more than the frame if
/// that is less). Moves `filled` to the end of what was read.
pub(crate) fn read_bgzf_frame_ahead<R: Read>(
    reader: &mut R,
    dst: &mut Vec<u8>,
    base: usize,
    filled: &mut usize,
    ahead: usize,
    coffset: u64,
) -> io::Result<Option<usize>> {
    fill_to(reader, dst, filled, base + BGZF_HEADER_MIN_LEN, ahead)?;
    let head_got = *filled - base;
    if head_got == 0 {
        return Ok(None);
    }
    if head_got < BGZF_HEADER_MIN_LEN {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("truncated BGZF header at offset {coffset}"),
        ));
    }
    let head = &dst[base..base + BGZF_HEADER_MIN_LEN];
    if head[0] != 0x1f || head[1] != 0x8b || head[2] != 0x08 || head[3] != 0x04 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF header at offset {coffset}"),
        ));
    }

    let xlen = usize::from(u16::from_le_bytes([head[10], head[11]]));
    let extra_end = 12usize + xlen;
    if extra_end + 8 > MAX_BGZF_BLOCK_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF XLEN {xlen} at offset {coffset}"),
        ));
    }

    let cut_off = || io::Error::new(io::ErrorKind::UnexpectedEof, "failed to fill whole buffer");
    fill_to(reader, dst, filled, base + extra_end, ahead)?;
    if *filled < base + extra_end {
        return Err(cut_off());
    }

    let f = &dst[base..];
    let mut bsize: Option<usize> = None;
    if xlen == 6 && f[12] == b'B' && f[13] == b'C' && f[14] == 2 && f[15] == 0 {
        bsize = Some(usize::from(u16::from_le_bytes([f[16], f[17]])));
    } else {
        let mut epos = 12usize;
        while epos + 4 <= extra_end {
            let si1 = f[epos];
            let si2 = f[epos + 1];
            let slen = usize::from(u16::from_le_bytes([f[epos + 2], f[epos + 3]]));
            if si1 == b'B' && si2 == b'C' && slen == 2 && epos + 6 <= extra_end {
                bsize = Some(usize::from(u16::from_le_bytes([f[epos + 4], f[epos + 5]])));
                break;
            }
            epos += 4 + slen;
        }
    }

    let block_total = bsize.ok_or_else(|| {
        io::Error::new(
            io::ErrorKind::InvalidData,
            format!("BGZF block missing BC subfield at offset {coffset}"),
        )
    })? + 1;

    if block_total < extra_end + 8 || block_total > MAX_BGZF_BLOCK_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF BSIZE {block_total} at offset {coffset}"),
        ));
    }

    fill_to(reader, dst, filled, base + block_total, ahead)?;
    if *filled < base + block_total {
        return Err(cut_off());
    }
    Ok(Some(block_total))
}

/// One-block-at-a-time adapter used exclusively to parse the BAM header from `R`, preserving any
/// trailing uncompressed record bytes in that final header block into `StreamReader`.
struct HeaderBlockAdapter<'a, R: Read> {
    reader: &'a mut R,
    verify_crc: bool,
    decomp: Decompressor,
    frame_buf: Vec<u8>,
    uncomp_buf: Vec<u8>,
    pos: usize,
    len: usize,
    stream_coffset: u64,
    blocks_read: u64,
    uncomp_bytes: u64,
}

impl<'a, R: Read> HeaderBlockAdapter<'a, R> {
    fn new(reader: &'a mut R, verify_crc: bool) -> Self {
        Self {
            reader,
            verify_crc,
            decomp: Decompressor::new(),
            frame_buf: Vec::with_capacity(MAX_BGZF_BLOCK_SIZE),
            uncomp_buf: vec![0u8; MAX_BGZF_BLOCK_SIZE],
            pos: 0,
            len: 0,
            stream_coffset: 0,
            blocks_read: 0,
            uncomp_bytes: 0,
        }
    }

    fn into_remaining(self) -> (Vec<u8>, u64, u64, u64) {
        (
            self.uncomp_buf[self.pos..self.len].to_vec(),
            self.stream_coffset,
            self.blocks_read,
            self.uncomp_bytes,
        )
    }
}

impl<R: Read> Read for HeaderBlockAdapter<'_, R> {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if buf.is_empty() {
            return Ok(0);
        }
        while self.pos == self.len {
            let Some(flen) =
                read_bgzf_frame_into(self.reader, &mut self.frame_buf, 0, self.stream_coffset)?
            else {
                return Ok(0);
            };
            let (bt, isize) = inflate_bgzf_slice(
                &self.frame_buf[..flen],
                self.stream_coffset,
                &mut self.decomp,
                &mut self.uncomp_buf,
                self.verify_crc,
            )?;
            self.stream_coffset = self.stream_coffset.saturating_add(bt as u64);
            self.blocks_read = self.blocks_read.saturating_add(1);
            self.uncomp_bytes = self.uncomp_bytes.saturating_add(isize as u64);
            self.pos = 0;
            self.len = isize;
        }
        let avail = self.len - self.pos;
        let take = avail.min(buf.len());
        buf[..take].copy_from_slice(&self.uncomp_buf[self.pos..self.pos + take]);
        self.pos += take;
        Ok(take)
    }
}

/// Default `batch_blocks`: BGZF blocks per batch.
const DEFAULT_BATCH_BLOCKS: usize = 4;
/// Default `read_ahead` is `pool_threads * DEFAULT_READ_AHEAD_PER_THREAD`, at most
/// [`MAX_DEFAULT_READ_AHEAD`].
const DEFAULT_READ_AHEAD_PER_THREAD: usize = 2;
/// Upper bound of the default `read_ahead`, so a large pool cannot ask for unbounded memory.
const MAX_DEFAULT_READ_AHEAD: usize = 256;

thread_local! {
    static DECOMPRESSOR: RefCell<Decompressor> = RefCell::new(Decompressor::new());
}

/// Location of one raw BGZF frame inside [`Bufs::raw`] and of its inflated bytes inside
/// [`Bufs::out`].
#[derive(Clone, Copy, Debug)]
pub(crate) struct FrameMeta {
    pub(crate) raw_start: usize,
    pub(crate) raw_len: usize,
    pub(crate) coffset: u64,
    pub(crate) out_start: usize,
    /// Uncompressed size, taken from the BGZF trailer `ISIZE` (already bounds-checked).
    pub(crate) out_len: usize,
}

/// Buffers that travel `reader -> worker job -> reader -> free list`.
#[derive(Default)]
pub(crate) struct Bufs {
    /// Contiguous raw frames. `raw.len()` is a high-water mark; the valid prefix is `raw_len`.
    pub(crate) raw: Vec<u8>,
    pub(crate) raw_len: usize,
    /// Contiguous inflated blocks. `out.len()` is a high-water mark; the valid prefix is the
    /// batch's total uncompressed size.
    pub(crate) out: Vec<u8>,
    pub(crate) frames: Vec<FrameMeta>,
}

/// Completed (or failed) batch sent back from a worker job.
pub(crate) struct Done {
    pub(crate) bufs: Bufs,
    pub(crate) result: Result<(), BatchFailure>,
}

/// A batch whose frame `ok_frames` is the first one that failed to inflate; the frames before it
/// were inflated and verified.
pub(crate) struct BatchFailure {
    pub(crate) ok_frames: usize,
    pub(crate) err: io::Error,
}

/// Bookkeeping for a submitted batch.
pub(crate) struct InFlight {
    pub(crate) rx: mpsc::Receiver<JobResult<Done>>,
    pub(crate) comp_bytes: u64,
    pub(crate) uncomp_bytes: u64,
    pub(crate) n_frames: u64,
}

/// Fault injection for the panic-propagation tests.
#[cfg(test)]
pub(crate) mod test_hooks {
    use std::{
        cell::RefCell,
        sync::{
            Arc,
            atomic::{AtomicUsize, Ordering},
        },
    };

    thread_local! {
        /// `(calls, k)`: the `k`-th (0-based) `inflate_batch` call on a thread carrying this hook
        /// panics. Installed on the worker threads of a private pool through its `start_handler`.
        static INFLATE_PANIC: RefCell<Option<(Arc<AtomicUsize>, usize)>> =
            const { RefCell::new(None) };
    }

    /// Arms the calling thread: the pool-wide `calls` counter hits `k` on the panicking call.
    pub(crate) fn arm_inflate_panic(calls: Arc<AtomicUsize>, k: usize) {
        INFLATE_PANIC.with(|c| *c.borrow_mut() = Some((calls, k)));
    }

    pub(super) fn maybe_panic_in_inflate() {
        let hook = INFLATE_PANIC.with(|c| c.borrow().clone());
        if let Some((calls, k)) = hook
            && calls.fetch_add(1, Ordering::SeqCst) == k
        {
            panic!("injected inflate_batch panic");
        }
    }
}

/// Inflates frame `f` of `raw` into `dst` (exactly `f.out_len` bytes), verifying CRC32 (if
/// requested) and the trailer `ISIZE`.
fn inflate_frame(
    raw: &[u8],
    f: &FrameMeta,
    dst: &mut [u8],
    verify_crc: bool,
) -> Result<(), io::Error> {
    let frame = &raw[f.raw_start..f.raw_start + f.raw_len];
    DECOMPRESSOR
        .with(|d| inflate_bgzf_slice(frame, f.coffset, &mut d.borrow_mut(), dst, verify_crc))
        .and_then(|(_bt, isize)| {
            if isize == f.out_len {
                Ok(())
            } else {
                Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "BGZF ISIZE mismatch at offset {}: expected {}, got {isize}",
                        f.coffset, f.out_len
                    ),
                ))
            }
        })
}

/// Inflates every frame of `bufs` in parallel, each straight into its own disjoint sub-slice of
/// `bufs.out`, verifying CRC32 (if requested) and the trailer `ISIZE`.
///
/// On failure the frames before the first failing one are still valid ([`BatchFailure`]), so the
/// records they hold can be delivered ahead of the error.
pub(crate) fn inflate_batch(bufs: &mut Bufs, verify_crc: bool) -> Result<(), BatchFailure> {
    #[cfg(test)]
    test_hooks::maybe_panic_in_inflate();
    let total = bufs.frames.last().map_or(0, |f| f.out_start + f.out_len);
    ensure_len(&mut bufs.out, total);

    let raw: &[u8] = &bufs.raw[..bufs.raw_len];
    let frames: &[FrameMeta] = &bufs.frames;

    // Safe disjoint output windows: successive `split_at_mut` over the output buffer.
    let mut slices: Vec<&mut [u8]> = Vec::with_capacity(frames.len());
    let mut rest: &mut [u8] = &mut bufs.out[..total];
    for f in frames {
        let (head, tail) = std::mem::take(&mut rest).split_at_mut(f.out_len);
        slices.push(head);
        rest = tail;
    }

    // Lowest failing frame index so far: later frames need not be inflated, earlier ones always are.
    let first_bad = AtomicUsize::new(usize::MAX);
    let failure: Mutex<Option<(usize, io::Error)>> = Mutex::new(None);
    slices
        .into_par_iter()
        .zip(frames.par_iter())
        .enumerate()
        .for_each(|(i, (dst, f))| {
            if i > first_bad.load(Ordering::Relaxed) {
                return;
            }
            if let Err(e) = inflate_frame(raw, f, dst, verify_crc) {
                first_bad.fetch_min(i, Ordering::Relaxed);
                let mut slot = failure.lock().unwrap_or_else(PoisonError::into_inner);
                if slot.as_ref().is_none_or(|(j, _)| i < *j) {
                    *slot = Some((i, e));
                }
            }
        });
    match failure.into_inner().unwrap_or_else(PoisonError::into_inner) {
        None => Ok(()),
        Some((ok_frames, err)) => Err(BatchFailure { ok_frames, err }),
    }
}

/// [`inflate_batch`] without its split: the frames one after another on this thread, in a pool
/// job that inflates one batch while other jobs inflate the next ones (`bgzf::Reader`, and
/// `StreamReader` with a batch per pool thread in flight). A split per frame would wake most of
/// the pool for every batch.
pub(crate) fn inflate_batch_serial(bufs: &mut Bufs, verify_crc: bool) -> Result<(), BatchFailure> {
    #[cfg(test)]
    test_hooks::maybe_panic_in_inflate();
    inflate_batch_inline(bufs, verify_crc)
}

/// [`inflate_batch`] on the calling thread, without the pool (for a batch of a frame or two).
pub(crate) fn inflate_batch_inline(bufs: &mut Bufs, verify_crc: bool) -> Result<(), BatchFailure> {
    let total = bufs.frames.last().map_or(0, |f| f.out_start + f.out_len);
    ensure_len(&mut bufs.out, total);
    let raw: &[u8] = &bufs.raw[..bufs.raw_len];
    for (i, f) in bufs.frames.iter().enumerate() {
        let dst = &mut bufs.out[f.out_start..f.out_start + f.out_len];
        inflate_frame(raw, f, dst, verify_crc).map_err(|err| BatchFailure { ok_frames: i, err })?;
    }
    Ok(())
}

/// Scans complete BAM records in `buf[off..]`, pushing the `(start, end)` of every record that
/// passes `filter` into `ranges`. Returns `(stop_offset, passed, filtered)`; `buf[stop_offset..]`
/// is an incomplete trailing record (possibly empty).
fn scan_records(
    buf: &[u8],
    mut off: usize,
    filter: RecordFilter,
    ranges: &mut Vec<(usize, usize)>,
) -> io::Result<(usize, u64, u64)> {
    let check_filter = !filter.is_noop();
    let total_len = buf.len();
    let mut passed = 0u64;
    let mut filtered = 0u64;

    while total_len - off >= 4 {
        let bs = u32::from_le_bytes([buf[off], buf[off + 1], buf[off + 2], buf[off + 3]]) as usize;
        if bs > MAX_SANE_BAM_RECORD_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM record block_size {bs}"),
            ));
        }
        let rec_start = off + 4;
        let Some(rec_end) = rec_start.checked_add(bs) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record size overflow",
            ));
        };
        if rec_end > total_len {
            break;
        }
        if bs < MIN_BAM_RECORD_SIZE {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BAM record length {bs} smaller than 32-byte header"),
            ));
        }
        let rec_slice = &buf[rec_start..rec_end];
        if check_filter && !filter.matches_raw_head_unchecked_len(rec_slice) {
            filtered += 1;
        } else {
            validate_bam_record_bounds_ge32(rec_slice)?;
            passed += 1;
            ranges.push((rec_start, rec_end));
        }
        off = rec_end;
    }
    Ok((off, passed, filtered))
}

/// Appends bytes from `buf[*off..]` to `partial` (the beginning of a record, including its 4-byte
/// `block_size`) until the record is complete. Returns `Ok(true)` once `partial` holds exactly one
/// full record, or `Ok(false)` if `buf` ran out first.
fn complete_partial(partial: &mut Vec<u8>, buf: &[u8], off: &mut usize) -> io::Result<bool> {
    if partial.len() < 4 {
        let take = (4 - partial.len()).min(buf.len() - *off);
        partial.extend_from_slice(&buf[*off..*off + take]);
        *off += take;
        if partial.len() < 4 {
            return Ok(false);
        }
    }
    let bs = u32::from_le_bytes([partial[0], partial[1], partial[2], partial[3]]) as usize;
    if bs > MAX_SANE_BAM_RECORD_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BAM record block_size {bs}"),
        ));
    }
    let total = 4 + bs;
    if partial.len() < total {
        let take = (total - partial.len()).min(buf.len() - *off);
        // Bounded: a corrupt `block_size` must not reserve hundreds of MiB up front.
        partial.reserve((total - partial.len()).min(1 << 20));
        partial.extend_from_slice(&buf[*off..*off + take]);
        *off += take;
        if partial.len() < total {
            return Ok(false);
        }
    }
    if bs < MIN_BAM_RECORD_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("BAM record length {bs} smaller than 32-byte header"),
        ));
    }
    Ok(true)
}

/// Payload of a panic caught inside an owned pool job (see [`spawn_catching`]).
pub(crate) type PanicPayload = Box<dyn Any + Send + 'static>;

/// Result delivered by a job spawned with [`spawn_catching`].
pub(crate) type JobResult<T> = Result<T, PanicPayload>;

/// Spawns `job` as an owned (`'static`) job on `pool` (or the global Rayon pool when `None`) and
/// sends its result through `tx`.
///
/// A panic inside `job` is caught and delivered as `Err(payload)` instead of reaching Rayon's
/// `panic_handler` (which aborts the whole process unless the pool installed one). The receiving
/// side must re-raise it with [`resume_unwind`], so the caller observes the original panic just
/// as it would from a scoped `par_iter`. A closed channel (receiver dropped) is ignored.
pub(crate) fn spawn_catching<T, F>(
    pool: Option<&rayon::ThreadPool>,
    tx: mpsc::Sender<JobResult<T>>,
    job: F,
) where
    T: Send + 'static,
    F: FnOnce() -> T + Send + 'static,
{
    let run = move || {
        let result = catch_unwind(AssertUnwindSafe(job));
        let _ = tx.send(result);
    };
    match pool {
        Some(pool) => pool.spawn(run),
        None => rayon::spawn(run),
    }
}

/// Waits for the result of a job spawned on `pool` (or on the current/global Rayon pool when
/// `None`). Returns `None` if the job was lost (its sender dropped without sending).
///
/// When this thread is a worker of the pool that runs the job, it keeps executing pool work
/// instead of blocking (a blocking `recv` could wait on a job that needs this very thread).
pub(crate) fn wait_pool_job<T>(
    pool: Option<&rayon::ThreadPool>,
    rx: &mpsc::Receiver<T>,
) -> Option<T> {
    let on_worker = match pool {
        Some(pool) => pool.current_thread_index().is_some(),
        None => rayon::current_thread_index().is_some(),
    };
    if !on_worker {
        return rx.recv().ok();
    }
    let mut idle_spins = 0u32;
    loop {
        match rx.try_recv() {
            Ok(done) => return Some(done),
            Err(mpsc::TryRecvError::Disconnected) => return None,
            Err(mpsc::TryRecvError::Empty) => {}
        }
        if matches!(rayon::yield_now(), Some(rayon::Yield::Executed)) {
            idle_spins = 0;
        } else {
            idle_spins = idle_spins.saturating_add(1);
            if idle_spins < 64 {
                std::thread::yield_now();
            } else {
                std::thread::sleep(Duration::from_micros(20));
            }
        }
    }
}

/// Builder for configuring a [`StreamReader`].
///
/// # Examples
///
/// ```
/// use noodles_bam_par::{RecordFilter, StreamReader};
/// # use noodles_bam_par::ParallelWriter;
/// # let header = noodles_sam::Header::default();
/// # let mut writer = ParallelWriter::new(Vec::new());
/// # writer.write_header(&header)?;
/// # let bytes = writer.finish()?;
///
/// let stream = StreamReader::builder()
///     .filter(RecordFilter::mapped_primary())
///     .threads(2)
///     .read_ahead_batches(4)
///     .build(&bytes[..])?; // any `std::io::Read`
/// assert!(stream.header().reference_sequences().is_empty());
/// # Ok::<_, std::io::Error>(())
/// ```
#[must_use = "a builder does nothing until it is built"]
#[derive(Clone, Debug)]
pub struct StreamReaderBuilder {
    verify_crc: bool,
    filter: RecordFilter,
    batch_blocks: Option<usize>,
    read_ahead: Option<usize>,
    threads: Option<usize>,
    thread_pool: Option<Arc<rayon::ThreadPool>>,
    cancel_token: Option<CancelToken>,
    progress: Option<Arc<Progress>>,
}

impl Default for StreamReaderBuilder {
    fn default() -> Self {
        Self::new()
    }
}

impl StreamReaderBuilder {
    /// Creates a [`StreamReaderBuilder`] with CRC32 verification enabled (`true`).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::StreamReaderBuilder;
    ///
    /// let builder = StreamReaderBuilder::new(); // the same as `StreamReader::builder()`
    /// # let _ = builder;
    /// ```
    pub fn new() -> Self {
        Self {
            verify_crc: true,
            filter: RecordFilter::all(),
            batch_blocks: None,
            read_ahead: None,
            threads: None,
            thread_pool: None,
            cancel_token: None,
            progress: None,
        }
    }

    /// Enables or disables BGZF CRC32 verification (default: `true`).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::StreamReader;
    ///
    /// // The default is `true`.
    /// let stream = StreamReader::builder().verify_crc(false).build(std::io::stdin().lock())?;
    /// # let _ = stream;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn verify_crc(mut self, verify: bool) -> Self {
        self.verify_crc = verify;
        self
    }

    /// Sets the 32-byte raw header [`RecordFilter`] pushed into batch decoding.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{RecordFilter, StreamReader};
    ///
    /// let stream = StreamReader::builder()
    ///     .filter(RecordFilter::mapped_primary().min_mapq(20))
    ///     .build(std::io::stdin().lock())?;
    /// # let _ = stream;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn filter(mut self, filter: RecordFilter) -> Self {
        self.filter = filter;
        self
    }

    /// Sets how many raw BGZF blocks are packaged into each decompression batch (defaults to 4).
    ///
    /// With a slow live source, smaller batches also return records earlier (see
    /// [`StreamReaderBuilder::read_ahead_batches`]).
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::StreamReader;
    ///
    /// let stream = StreamReader::builder().batch_blocks(64).build(std::io::stdin().lock())?;
    /// # let _ = stream;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn batch_blocks(mut self, batch_blocks: usize) -> Self {
        self.batch_blocks = Some(batch_blocks.max(1));
        self
    }

    /// Sets how many batches may be in flight (read, queued or being inflated) ahead of the
    /// consumer (defaults to `2 * pool_threads`, at most 256; clamped to at least 1).
    ///
    /// Larger values overlap more stream I/O, inflation and consumer work at the cost of
    /// `read_ahead + 1` batches of buffer memory. With at least as many batches in flight as
    /// pool threads, each batch is inflated on one pool thread; with fewer, each batch is split
    /// across the pool so that it stays busy.
    ///
    /// The records of a batch are returned only when the source has delivered the next `n` batches
    /// too, or has ended. If the source is slow, such as a program that is still writing, records
    /// therefore come late: with the defaults and 12 pool threads after about 100 blocks, or 1.2 MB
    /// of compressed data, which takes 1.2 s at 1 MB/s. Smaller values here and in
    /// [`StreamReaderBuilder::batch_blocks`] shorten this delay.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::StreamReader;
    ///
    /// let stream = StreamReader::builder().read_ahead_batches(6).build(std::io::stdin().lock())?;
    /// # let _ = stream;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_ahead_batches(mut self, n: usize) -> Self {
        self.read_ahead = Some(n.max(1));
        self
    }

    /// Creates a private Rayon thread pool with `threads` workers for this reader.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::StreamReader;
    ///
    /// let stream = StreamReader::builder().threads(4).build(std::io::stdin().lock())?;
    /// # let _ = stream;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads.max(1));
        self.thread_pool = None;
        self
    }

    /// Attaches a caller-managed shared [`rayon::ThreadPool`] to this reader.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use noodles_bam_par::{StreamReader, rayon::ThreadPoolBuilder};
    ///
    /// let pool = Arc::new(ThreadPoolBuilder::new().num_threads(4).build().unwrap());
    /// let stream = StreamReader::builder().thread_pool(pool).build(std::io::stdin().lock())?;
    /// # let _ = stream;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.thread_pool = Some(pool);
        self.threads = None;
        self
    }

    /// Attaches a cooperative [`CancelToken`].
    ///
    /// While it is cancelled, `read_record`, `read_raw_record` and every `for_each_*` return
    /// [`io::ErrorKind::Interrupted`] (the iterators yield it once and then end), unless the end of
    /// the stream was reached and every record delivered. Nothing is lost: after
    /// [`CancelToken::reset`] reading continues with the record that was next. A cancel never
    /// hides damage: before that clean end is reported, the empty blocks still in flight (the
    /// BGZF EOF block) are inflated and CRC32-checked, and a failure is returned as the error of
    /// that call.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{CancelToken, StreamReader};
    ///
    /// let token = CancelToken::new();
    /// let mut stream = StreamReader::builder()
    ///     .cancel_token(token.clone())
    ///     .build(std::io::stdin().lock())?;
    ///
    /// // Call `token.cancel()` from another thread; the next read returns `Interrupted`.
    /// stream.for_each_record(|_rec| Ok(()))?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn cancel_token(mut self, token: CancelToken) -> Self {
        self.cancel_token = Some(token);
        self
    }

    /// Attaches a shared [`Progress`] counter.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{Progress, StreamReader};
    ///
    /// let progress = Progress::new();
    /// let mut stream = StreamReader::builder()
    ///     .progress(progress.clone())
    ///     .build(std::io::stdin().lock())?;
    /// stream.for_each_record(|_rec| Ok(()))?;
    /// println!("{} records", progress.snapshot().records_passed);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn progress(mut self, progress: Arc<Progress>) -> Self {
        self.progress = Some(progress);
        self
    }

    /// Reads the BAM header from `reader` and constructs a pipelined [`StreamReader`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::StreamReader;
    ///
    /// let stream = StreamReader::builder().threads(2).build(std::io::stdin().lock())?;
    /// println!("{} reference sequences", stream.header().reference_sequences().len());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn build<R: Read>(self, mut reader: R) -> io::Result<StreamReader<R>> {
        let mut adapter = HeaderBlockAdapter::new(&mut reader, self.verify_crc);
        let mut bam_reader = bam::io::Reader::from(&mut adapter);
        let header = bam_reader.read_header()?;
        let (tail_buf, stream_coffset, hdr_blocks, hdr_uncomp) = adapter.into_remaining();

        if let Some(p) = &self.progress
            && hdr_blocks > 0
        {
            p.add_batch(stream_coffset, hdr_uncomp, hdr_blocks, 0, 0, 0);
        }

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
        let read_ahead = self.read_ahead.unwrap_or_else(|| {
            (n_threads * DEFAULT_READ_AHEAD_PER_THREAD).min(MAX_DEFAULT_READ_AHEAD)
        });
        // With a batch per pool thread in flight, each batch inflates on one thread; fewer
        // batches than threads still need the split to keep the pool busy.
        let serial_inflate = read_ahead >= n_threads;

        // Any complete records already inflated together with the header seed a pseudo-batch.
        let head_tail = (!tail_buf.is_empty()).then_some(tail_buf);

        Ok(StreamReader {
            // After the header, so that making a reader takes nothing else from the source.
            inner: BufReader::with_capacity(INPUT_BUF_BYTES, reader),
            header,
            verify_crc: self.verify_crc,
            filter: self.filter,
            batch_blocks,
            read_ahead,
            serial_inflate,
            pool,
            cancel: self.cancel_token,
            progress: self.progress,
            inflight: VecDeque::with_capacity(read_ahead),
            free: Vec::new(),
            cur: Bufs::default(),
            head_tail,
            partial: Vec::new(),
            stitch: Vec::new(),
            stitch_ready: false,
            record_ranges: Vec::with_capacity(4096),
            record_cursor: 0,
            stream_coffset,
            read_done: false,
            pending_err: None,
            finished: false,
            decoder: BamRecordDecoder::default(),
        })
    }
}

/// Pipelined multi-threaded BGZF streaming BAM reader for unseekable [`std::io::Read`] sources
/// (`stdin`, Unix pipes, sockets, compressed buffers).
///
/// The caller's thread reads raw BGZF frames sequentially (so `R` need not be `Send`) and packages
/// `batch_blocks` frames at a time into owned jobs that are spawned on the reader's Rayon pool
/// (or the global pool). Each job inflates and CRC32-verifies its blocks directly into one
/// contiguous buffer: on one pool thread when at least as many batches as pool threads are in
/// flight (as with the defaults), so that a batch does not wake the whole pool, and split across
/// the pool otherwise. Up to `read_ahead` batches stay in flight, so stream I/O, inflation and
/// the consumer's own work overlap; results are consumed in strict stream order. Records are
/// scanned in place, cross-batch records are stitched through a small side buffer, the
/// [`RecordFilter`] is applied, and records are yielded via either zero-copy callbacks or pull
/// iterators.
///
/// Defaults: `batch_blocks = 4` and `read_ahead = min(pool_threads * 2, 256)`
/// (see [`StreamReaderBuilder::batch_blocks`] and [`StreamReaderBuilder::read_ahead_batches`]).
///
/// The source is read through a buffer of 64 KiB, so it doesn't need a [`std::io::BufReader`] of
/// its own.
///
/// It is safe to drive a `StreamReader` from inside a worker thread of its own pool (for example
/// within `pool.install`): the reader then keeps executing pool work while waiting instead of
/// blocking. Dropping a `StreamReader` never waits for in-flight batches.
///
/// # Examples
///
/// A BAM from `stdin`, a pipe or a socket (any `std::io::Read`), with no index and no seek:
///
/// ```no_run
/// use noodles_bam_par::StreamReader;
///
/// let mut stream = StreamReader::new(std::io::stdin().lock())?;
/// let mut n = 0u64;
/// stream.for_each_record(|_rec| {
///     n += 1;
///     Ok(())
/// })?;
/// # Ok::<_, std::io::Error>(())
/// ```
///
/// The same on bytes in memory, which runs as a test:
///
/// ```
/// use noodles_bam_par::{ParallelWriter, StreamReader};
/// use noodles_sam as sam;
///
/// let header = sam::Header::default();
/// let mut writer = ParallelWriter::new(Vec::new());
/// writer.write_header(&header)?;
/// writer.write_record(&header, &noodles_bam::Record::default())?;
/// let bytes = writer.finish()?;
///
/// let mut stream = StreamReader::new(&bytes[..])?;
/// let mut n = 0;
/// stream.for_each_record(|_rec| {
///     n += 1;
///     Ok(())
/// })?;
/// assert_eq!(n, 1);
/// # Ok::<_, std::io::Error>(())
/// ```
pub struct StreamReader<R: Read> {
    /// Collects the two reads per frame (its header, then the rest) into few large ones.
    inner: BufReader<R>,
    header: sam::Header,
    verify_crc: bool,
    filter: RecordFilter,
    batch_blocks: usize,
    read_ahead: usize,
    /// Each batch is inflated on one pool thread ([`inflate_batch_serial`]) when at least as
    /// many batches as pool threads are in flight, else split across the pool
    /// ([`inflate_batch`]).
    serial_inflate: bool,
    pool: Option<Arc<rayon::ThreadPool>>,
    cancel: Option<CancelToken>,
    progress: Option<Arc<Progress>>,
    /// Submitted batches, oldest first.
    inflight: VecDeque<InFlight>,
    /// Recycled buffer sets.
    free: Vec<Bufs>,
    /// Buffers of the batch currently being consumed (`record_ranges` index into `cur.out`).
    cur: Bufs,
    /// Records inflated together with the header, delivered before any later batch.
    head_tail: Option<Vec<u8>>,
    /// Incomplete record (starting with its 4-byte `block_size`) at the end of the stream so far.
    partial: Vec<u8>,
    /// A completed cross-batch record (with 4-byte prefix) that passed the filter.
    stitch: Vec<u8>,
    stitch_ready: bool,
    record_ranges: Vec<(usize, usize)>,
    record_cursor: usize,
    stream_coffset: u64,
    read_done: bool,
    /// Frame read error deferred until all earlier batches have been delivered.
    pending_err: Option<io::Error>,
    /// Set after an error: the reader yields no further records.
    finished: bool,
    /// Allocation-free decoder behind [`Self::read_record`] and [`Self::records`].
    decoder: BamRecordDecoder,
}

#[cfg(test)]
impl<R: Read> StreamReader<R> {
    /// `(batch_blocks, read_ahead, serial_inflate)` as chosen by the builder.
    pub(crate) fn batch_shape(&self) -> (usize, usize, bool) {
        (self.batch_blocks, self.read_ahead, self.serial_inflate)
    }
}

impl<R: Read> fmt::Debug for StreamReader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("StreamReader")
            .field("verify_crc", &self.verify_crc)
            .field("filter", &self.filter)
            .field("batch_blocks", &self.batch_blocks)
            .field("read_ahead", &self.read_ahead)
            .field("stream_coffset", &self.stream_coffset)
            .field("eof_reached", &self.read_done)
            .finish_non_exhaustive()
    }
}

impl StreamReader<std::io::Empty> {
    /// Returns a [`StreamReaderBuilder`] for custom CRC32, filter, thread pool, and batch sizing.
    ///
    /// See the example on [`StreamReaderBuilder`].
    pub fn builder() -> StreamReaderBuilder {
        StreamReaderBuilder::new()
    }
}

impl<R: Read> StreamReader<R> {
    /// Wraps any [`std::io::Read`] BAM stream, reads its header, and enables parallel batch inflate
    /// with CRC32 verification enabled (`true`).
    ///
    /// See the example on [`StreamReader`].
    pub fn new(reader: R) -> io::Result<Self> {
        StreamReaderBuilder::new().build(reader)
    }

    /// Returns the parsed SAM header.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{ParallelWriter, StreamReader};
    /// use noodles_sam as sam;
    ///
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&sam::Header::default())?;
    /// let bytes = writer.finish()?;
    ///
    /// let stream = StreamReader::new(&bytes[..])?;
    /// assert!(stream.header().reference_sequences().is_empty());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    #[inline]
    pub fn header(&self) -> &sam::Header {
        &self.header
    }

    /// Consumes the reader and returns the underlying stream.
    ///
    /// The reader reads ahead of the records it returns, and compressed bytes that were read ahead
    /// are lost, so the stream is at an unspecified position. Only if no record was asked for yet,
    /// it is at the first block after the ones that hold the header.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{ParallelWriter, StreamReader};
    /// use noodles_sam as sam;
    ///
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&sam::Header::default())?;
    /// let bytes = writer.finish()?;
    ///
    /// let stream = StreamReader::new(&bytes[..])?;
    /// let _source: &[u8] = stream.into_inner(); // the `Read` that was given to `new`
    /// # Ok::<_, std::io::Error>(())
    /// ```
    #[inline]
    pub fn into_inner(self) -> R {
        self.inner.into_inner()
    }

    /// Whether a completed cross-batch record waits to be delivered.
    #[cfg(test)]
    pub(crate) fn stitch_pending(&self) -> bool {
        self.stitch_ready
    }

    #[inline]
    fn is_cancelled(&self) -> bool {
        self.cancel.as_ref().is_some_and(CancelToken::is_cancelled)
    }

    /// Reads frames and submits batches until `read_ahead` batches are in flight.
    ///
    /// A panic raised by the source's `read` is propagated to the caller after poisoning the
    /// reader (the half-read frame stream cannot be resumed).
    fn fill_inflight(&mut self) {
        if let Err(payload) = catch_unwind(AssertUnwindSafe(|| self.fill_inflight_inner())) {
            self.poison();
            resume_unwind(payload);
        }
    }

    fn fill_inflight_inner(&mut self) {
        while self.inflight.len() < self.read_ahead && !self.read_done && !self.is_cancelled() {
            let mut bufs = self.free.pop().unwrap_or_default();
            bufs.raw_len = 0;
            bufs.frames.clear();
            let mut comp_bytes = 0u64;
            let mut out_total = 0usize;

            while bufs.frames.len() < self.batch_blocks {
                let coffset = self.stream_coffset;
                match read_bgzf_frame_into(&mut self.inner, &mut bufs.raw, bufs.raw_len, coffset) {
                    Ok(Some(flen)) => {
                        let start = bufs.raw_len;
                        let t = &bufs.raw[start + flen - 4..start + flen];
                        let isize = u32::from_le_bytes([t[0], t[1], t[2], t[3]]) as usize;
                        if isize > MAX_BGZF_BLOCK_SIZE {
                            self.pending_err = Some(io::Error::new(
                                io::ErrorKind::InvalidData,
                                format!("BGZF ISIZE {isize} exceeds 64 KiB limit"),
                            ));
                            self.read_done = true;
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
                        self.stream_coffset = self.stream_coffset.saturating_add(flen as u64);
                        comp_bytes += flen as u64;
                    }
                    Ok(None) => {
                        self.read_done = true;
                        break;
                    }
                    Err(e) => {
                        self.pending_err = Some(e);
                        self.read_done = true;
                        break;
                    }
                }
            }

            if bufs.frames.is_empty() {
                self.free.push(bufs);
                break;
            }

            let n_frames = bufs.frames.len() as u64;
            let (tx, rx) = mpsc::channel();
            let verify_crc = self.verify_crc;
            let serial = self.serial_inflate;
            // A panic in the job is carried back through the channel and re-raised by
            // `advance` (a bare `spawn` would abort the process through Rayon's panic handler).
            spawn_catching(self.pool.as_deref(), tx, move || {
                let mut bufs = bufs;
                let result = if serial {
                    inflate_batch_serial(&mut bufs, verify_crc)
                } else {
                    inflate_batch(&mut bufs, verify_crc)
                };
                Done { bufs, result }
            });
            self.inflight.push_back(InFlight {
                rx,
                comp_bytes,
                uncomp_bytes: out_total as u64,
                n_frames,
            });
        }
    }

    /// Waits for the batch behind `rx` (see [`wait_pool_job`]).
    ///
    /// A panic that happened inside the job is re-raised here, after the reader was poisoned
    /// (finished, nothing in flight), so a later call returns "end of stream" instead of waiting
    /// on a batch that will never arrive.
    fn wait_done(&mut self, rx: &mpsc::Receiver<JobResult<Done>>) -> io::Result<Done> {
        match wait_pool_job(self.pool.as_deref(), rx) {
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

    #[inline]
    fn has_record(&self) -> bool {
        self.stitch_ready || self.record_cursor < self.record_ranges.len()
    }

    /// Ends the stream for good: no further records are yielded and nothing stays in flight.
    fn poison(&mut self) {
        self.finished = true;
        self.read_done = true;
        self.pending_err = None;
        self.inflight.clear();
        self.stitch_ready = false;
        self.record_ranges.clear();
        self.record_cursor = 0;
    }

    fn fail<T>(&mut self, e: io::Error) -> io::Result<T> {
        self.poison();
        Err(e)
    }

    /// Whether the stream is at its end and nothing is left to deliver: the end of the source was
    /// seen, every batch with data was delivered, nothing is deferred, and no record is cut off.
    /// (A batch in flight that holds no data, such as the final BGZF EOF block, does not count
    /// here, but it is not yet known to be intact: [`Self::cancelled_ready`] checks it before it
    /// reports the end.) A reader that has not seen the end yet cannot know that no record
    /// follows.
    fn at_clean_end(&self) -> bool {
        self.read_done
            && !self.has_record()
            && self.inflight.iter().all(|b| b.uncomp_bytes == 0)
            && self.head_tail.is_none()
            && self.pending_err.is_none()
            && self.partial.is_empty()
    }

    /// Waits for the batches in flight that hold no data (an empty block, such as the BGZF EOF
    /// marker, whose inflate and CRC32 check may still fail) and checks their results. The first
    /// failure is returned (the reader is then finished, as after any stream error); the batches
    /// are only dropped once they are known to be intact. They need no source I/O, so waiting
    /// takes nothing from the stream, and [`wait_pool_job`] keeps a worker of the reader's own
    /// pool executing pool work meanwhile.
    fn verify_empty_batches(&mut self) -> io::Result<()> {
        while let Some(inf) = self.inflight.pop_front() {
            let done = match self.wait_done(&inf.rx) {
                Ok(d) => d,
                Err(e) => return self.fail(e),
            };
            let Done { bufs, result } = done;
            if let Err(BatchFailure { err, .. }) = result {
                return self.fail(err);
            }
            self.free.push(bufs);
        }
        Ok(())
    }

    /// The state of a cancelled reader that is asked for a record: `Ok(false)` when the stream has
    /// ended (a cancel after the last record is a clean end), else `Interrupted`. Nothing is taken
    /// from the stream, so reading continues without loss after [`CancelToken::reset`].
    ///
    /// A cancel never hides damage: before the end is reported, the empty batches still in flight
    /// (the EOF block) are waited for and checked, and a failed one is the error of the call (once,
    /// as any stream error).
    #[cold]
    #[inline(never)]
    fn cancelled_ready(&mut self) -> io::Result<bool> {
        if !self.has_record() && (self.finished || self.at_clean_end()) {
            self.verify_empty_batches()?;
            self.finished = true;
            return Ok(false);
        }
        Err(cancelled_err())
    }

    /// Whether a record is ready to be taken: `Ok(false)` at the end of the stream, an error if
    /// the stream failed or the reader is cancelled.
    #[inline]
    fn record_ready(&mut self) -> io::Result<bool> {
        if self.is_cancelled() {
            return self.cancelled_ready();
        }
        Ok(self.has_record() || self.advance()?)
    }

    /// Ensures at least one record is available. Returns `Ok(false)` at the end of the stream and
    /// `Interrupted` if the reader is cancelled before the end.
    fn advance(&mut self) -> io::Result<bool> {
        loop {
            if self.has_record() {
                return Ok(true);
            }
            if self.finished {
                return Ok(false);
            }
            if self.is_cancelled() {
                return self.cancelled_ready();
            }

            // Return the exhausted batch's buffers to the free list.
            if self.cur.raw.capacity() != 0 || self.cur.out.capacity() != 0 {
                self.free.push(std::mem::take(&mut self.cur));
            }
            self.record_ranges.clear();
            self.record_cursor = 0;

            if let Some(tail) = self.head_tail.take() {
                let total = tail.len();
                let bufs = Bufs {
                    out: tail,
                    ..Bufs::default()
                };
                if let Err(e) = self.ingest(bufs, total, (0, 0, 0)) {
                    self.defer_error(e)?;
                }
                continue;
            }

            if self.inflight.is_empty() {
                self.fill_inflight();
            }
            let Some(inf) = self.inflight.pop_front() else {
                if !self.read_done {
                    // Nothing could be submitted: cancellation arrived while refilling (nothing
                    // was taken from the stream, so reading goes on after a reset).
                    return self.cancelled_ready();
                }
                if let Some(e) = self.pending_err.take() {
                    return self.fail(e);
                }
                if !self.partial.is_empty() {
                    return self.fail(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "truncated BAM record at end of stream",
                    ));
                }
                self.finished = true;
                return Ok(false);
            };
            // Refill before blocking so reading, inflating and consuming overlap.
            self.fill_inflight();

            let done = match self.wait_done(&inf.rx) {
                Ok(d) => d,
                Err(e) => return self.fail(e),
            };
            let (total, meta, failure) = match done.result {
                Ok(()) => (
                    inf.uncomp_bytes as usize,
                    (inf.comp_bytes, inf.uncomp_bytes, inf.n_frames),
                    None,
                ),
                // Only the frames before the failing one are usable.
                Err(BatchFailure { ok_frames, err }) => {
                    let good = &done.bufs.frames[..ok_frames];
                    let total = good.last().map_or(0, |f| f.out_start + f.out_len);
                    (total, (0, 0, 0), Some(err))
                }
            };
            let ingested = self.ingest(done.bufs, total, meta);
            // An error inside the usable frames precedes the inflate failure in file order.
            if let Some(e) = ingested.err().or(failure) {
                self.defer_error(e)?;
            }
        }
    }

    /// Reports `e` once the records of the current batch that precede it have been delivered:
    /// returns `Ok(())` if there are such records (the error is raised by a later `advance`,
    /// nothing after it is read), else fails immediately (returning `Err(e)`).
    fn defer_error(&mut self, e: io::Error) -> io::Result<()> {
        if !self.has_record() {
            return self.fail(e);
        }
        self.pending_err = Some(e);
        self.read_done = true;
        self.inflight.clear();
        self.head_tail = None;
        self.partial.clear();
        Ok(())
    }

    /// Takes ownership of an inflated batch (`bufs.out[..total]`), completes any record carried
    /// over from earlier batches, and scans the remaining records in place.
    fn ingest(&mut self, bufs: Bufs, total: usize, meta: (u64, u64, u64)) -> io::Result<()> {
        self.cur = bufs;
        let buf = &self.cur.out[..total];
        let filter = self.filter;
        let mut off = 0usize;
        let mut passed = 0u64;
        let mut filtered = 0u64;

        if !self.partial.is_empty() {
            if !complete_partial(&mut self.partial, buf, &mut off)? {
                // The record is larger than everything seen so far; more batches are needed.
                self.add_progress(meta, 0, 0);
                return Ok(());
            }
            let rec = &self.partial[4..];
            if !filter.is_noop() && !filter.matches_raw_head_unchecked_len(rec) {
                filtered += 1;
                self.partial.clear();
            } else {
                validate_bam_record_bounds_ge32(rec)?;
                passed += 1;
                std::mem::swap(&mut self.partial, &mut self.stitch);
                self.partial.clear();
                self.stitch_ready = true;
            }
        }

        let (stop, p, f) = scan_records(buf, off, filter, &mut self.record_ranges)?;
        passed += p;
        filtered += f;
        if stop < total {
            self.partial.extend_from_slice(&buf[stop..]);
        }
        self.add_progress(meta, passed, filtered);
        Ok(())
    }

    #[inline]
    fn add_progress(&self, (comp, uncomp, blocks): (u64, u64, u64), passed: u64, filtered: u64) {
        if let Some(p) = &self.progress
            && (comp | uncomp | blocks | passed | filtered) != 0
        {
            p.add_batch(comp, uncomp, blocks, 0, passed, filtered);
        }
    }

    /// Streams every matching record in strict file order, passing both raw validated BAM bytes
    /// (for 1-copy [`RawRecord`] or zero-decode forwarding) and zero-copy [`RecordRef`].
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{ParallelWriter, RawRecord, StreamReader};
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&header)?;
    /// writer.write_record(&header, &noodles_bam::Record::default())?;
    /// let bytes = writer.finish()?;
    ///
    /// let mut stream = StreamReader::new(&bytes[..])?;
    /// let mut copies = Vec::new();
    /// stream.for_each_raw_record(|raw, _rec| {
    ///     copies.push(RawRecord::from_raw_bytes(raw)?); // one copy, of the bytes
    ///     Ok(())
    /// })?;
    /// assert_eq!(copies.len(), 1);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn for_each_raw_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(&[u8], RecordRef<'_>) -> io::Result<()>,
    {
        loop {
            if self.stitch_ready {
                if self.is_cancelled() {
                    return Err(cancelled_err());
                }
                self.stitch_ready = false;
                let raw = &self.stitch[4..];
                let rec = RecordRef::new(raw).ok_or_else(short_record_err)?;
                f(raw, rec)?;
            }
            while self.record_cursor < self.record_ranges.len() {
                if self.is_cancelled() {
                    return Err(cancelled_err());
                }
                let (s, e) = self.record_ranges[self.record_cursor];
                self.record_cursor += 1;
                let raw = &self.cur.out[s..e];
                let rec = RecordRef::new(raw).ok_or_else(short_record_err)?;
                f(raw, rec)?;
            }
            if !self.advance()? {
                break;
            }
        }
        Ok(())
    }

    /// Streams every matching [`RecordRef`] in strict file order.
    ///
    /// See the example on [`StreamReader`].
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record(|_, rec| f(rec))
    }

    /// Takes the next staged record (caller checked `has_record`). Disjoint field borrows let the
    /// slice coexist with a mutable borrow of `self.decoder`.
    #[inline]
    fn take_validated<'b>(
        stitch_ready: &mut bool,
        stitch: &'b [u8],
        record_cursor: &mut usize,
        record_ranges: &[(usize, usize)],
        out: &'b [u8],
    ) -> &'b [u8] {
        if *stitch_ready {
            *stitch_ready = false;
            return &stitch[4..];
        }
        let (s, e) = record_ranges[*record_cursor];
        *record_cursor += 1;
        &out[s..e]
    }

    #[inline]
    fn next_validated_slice(&mut self) -> io::Result<Option<&[u8]>> {
        if !self.record_ready()? {
            return Ok(None);
        }
        if self.stitch_ready {
            self.stitch_ready = false;
            return Ok(Some(&self.stitch[4..]));
        }
        let (s, e) = self.record_ranges[self.record_cursor];
        self.record_cursor += 1;
        Ok(Some(&self.cur.out[s..e]))
    }

    /// Pulls the next matching validated BAM record into `dst` (reusing `dst`'s allocation) and
    /// returns its block size (the length of the record without its 4-byte length prefix, as
    /// `noodles_bam::io::Reader::read_record` does), or 0 at the end of the stream.
    ///
    /// # Errors
    ///
    /// A damaged or truncated stream (the records before the damage are returned first, then the
    /// error once, then 0) and a failing source. While the reader's [`CancelToken`] is cancelled
    /// the error is [`io::ErrorKind::Interrupted`] on every call, and nothing is lost: after
    /// [`CancelToken::reset`] reading continues with the record that was next. A cancel after the
    /// last record was delivered is a clean end (0), unless the empty blocks that follow it (the
    /// EOF block) are damaged: that error is returned once instead.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{ParallelWriter, RawRecord, StreamReader};
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&header)?;
    /// writer.write_record(&header, &noodles_bam::Record::default())?;
    /// let bytes = writer.finish()?;
    ///
    /// let mut stream = StreamReader::new(&bytes[..])?;
    /// let mut record = RawRecord::default(); // reused
    /// let mut n = 0;
    /// while stream.read_raw_record(&mut record)? != 0 {
    ///     n += 1;
    /// }
    /// assert_eq!(n, 1);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_raw_record(&mut self, dst: &mut RawRecord) -> io::Result<usize> {
        let Some(slice) = self.next_validated_slice()? else {
            return Ok(0);
        };
        dst.copy_from_validated_slice(slice);
        Ok(slice.len())
    }

    /// Pulls the next matching record into `dst` (reusing `dst`'s buffer) and returns its block
    /// size (the length of the record without its 4-byte length prefix, as
    /// `noodles_bam::io::Reader::read_record` does), or 0 at the end of the stream.
    ///
    /// # Errors
    ///
    /// The same as [`Self::read_raw_record`], and a record that cannot be decoded.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{ParallelWriter, StreamReader, bam};
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&header)?;
    /// writer.write_record(&header, &bam::Record::default())?;
    /// let bytes = writer.finish()?;
    ///
    /// let mut stream = StreamReader::new(&bytes[..])?;
    /// let mut record = bam::Record::default(); // reused, as with `noodles_bam::io::Reader::read_record`
    /// let mut n = 0;
    /// while stream.read_record(&mut record)? != 0 {
    ///     n += 1;
    /// }
    /// assert_eq!(n, 1);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_record(&mut self, dst: &mut Record) -> io::Result<usize> {
        if !self.record_ready()? {
            return Ok(0);
        }
        let slice = Self::take_validated(
            &mut self.stitch_ready,
            &self.stitch,
            &mut self.record_cursor,
            &self.record_ranges,
            &self.cur.out,
        );
        let len = slice.len();
        self.decoder.decode_into(slice, dst)?;
        Ok(len)
    }

    /// Pulls the next matching validated BAM record into `dst`. Returns `Ok(false)` at the end of
    /// the stream.
    ///
    /// # Errors
    ///
    /// As [`Self::read_raw_record`]: a cancelled reader returns `Interrupted`, not `Ok(false)`.
    #[deprecated(since = "0.1.0", note = "Use `StreamReader::read_raw_record` instead.")]
    pub fn next_raw_record_into(&mut self, dst: &mut RawRecord) -> io::Result<bool> {
        self.read_raw_record(dst).map(|n| n != 0)
    }

    /// Pulls the next matching record into `dst`. Returns `Ok(false)` at the end of the stream.
    ///
    /// # Errors
    ///
    /// As [`Self::read_record`]: a cancelled reader returns `Interrupted`, not `Ok(false)`.
    #[deprecated(since = "0.1.0", note = "Use `StreamReader::read_record` instead.")]
    pub fn next_bam_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        self.read_record(dst).map(|n| n != 0)
    }

    /// Pulls the next matching record as a freshly owned, exactly sized [`Record`].
    fn next_owned_bam_record(&mut self) -> io::Result<Option<Record>> {
        if !self.record_ready()? {
            return Ok(None);
        }
        let slice = Self::take_validated(
            &mut self.stitch_ready,
            &self.stitch,
            &mut self.record_cursor,
            &self.record_ranges,
            &self.cur.out,
        );
        self.decoder.decode_owned(slice).map(Some)
    }

    /// Returns a pull-based iterator over owned [`RawRecord`]s.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{ParallelWriter, StreamReader};
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&header)?;
    /// writer.write_record(&header, &noodles_bam::Record::default())?;
    /// let bytes = writer.finish()?;
    ///
    /// let mut stream = StreamReader::new(&bytes[..])?;
    /// let mut n = 0;
    /// for result in stream.raw_records() {
    ///     let _record = result?; // a `RawRecord`
    ///     n += 1;
    /// }
    /// assert_eq!(n, 1);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn raw_records(&mut self) -> StreamRawRecords<'_, R> {
        StreamRawRecords {
            reader: self,
            ended: false,
        }
    }

    /// Returns a pull-based iterator over owned [`noodles_bam::Record`]s.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{ParallelWriter, StreamReader};
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    /// let mut writer = ParallelWriter::new(Vec::new());
    /// writer.write_header(&header)?;
    /// writer.write_record(&header, &noodles_bam::Record::default())?;
    /// let bytes = writer.finish()?;
    ///
    /// let mut stream = StreamReader::new(&bytes[..])?;
    /// let records = stream.records().collect::<Result<Vec<_>, _>>()?;
    /// assert_eq!(records.len(), 1);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn records(&mut self) -> StreamBamRecords<'_, R> {
        StreamBamRecords {
            reader: self,
            ended: false,
        }
    }
}

/// Iterator over owned [`RawRecord`]s produced by [`StreamReader::raw_records`].
///
/// If the reader's [`CancelToken`] is cancelled, the iterator yields an
/// [`io::ErrorKind::Interrupted`] error once and then ends for good; a new iterator after
/// [`CancelToken::reset`] continues with the next record.
///
/// See [`StreamReader::raw_records`].
#[must_use = "iterators are lazy and do nothing unless consumed"]
pub struct StreamRawRecords<'a, R: Read> {
    reader: &'a mut StreamReader<R>,
    /// The cancellation was reported.
    ended: bool,
}

impl<R: Read> fmt::Debug for StreamRawRecords<'_, R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("StreamRawRecords")
            .field("reader", &self.reader)
            .field("ended", &self.ended)
            .finish()
    }
}

impl<R: Read> Iterator for StreamRawRecords<'_, R> {
    type Item = io::Result<RawRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.ended {
            return None;
        }
        match self.reader.next_validated_slice() {
            Ok(Some(slice)) => Some(Ok(RawRecord::from_validated_slice(slice))),
            Ok(None) => None,
            Err(e) => {
                self.ended = e.kind() == io::ErrorKind::Interrupted;
                Some(Err(e))
            }
        }
    }
}

/// Iterator over owned [`noodles_bam::Record`]s produced by [`StreamReader::records`].
///
/// If the reader's [`CancelToken`] is cancelled, the iterator yields an
/// [`io::ErrorKind::Interrupted`] error once and then ends for good; a new iterator after
/// [`CancelToken::reset`] continues with the next record.
///
/// See [`StreamReader::records`].
#[must_use = "iterators are lazy and do nothing unless consumed"]
pub struct StreamBamRecords<'a, R: Read> {
    reader: &'a mut StreamReader<R>,
    /// The cancellation was reported.
    ended: bool,
}

impl<R: Read> fmt::Debug for StreamBamRecords<'_, R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("StreamBamRecords")
            .field("reader", &self.reader)
            .field("ended", &self.ended)
            .finish()
    }
}

impl<R: Read> Iterator for StreamBamRecords<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        if self.ended {
            return None;
        }
        match self.reader.next_owned_bam_record() {
            Ok(Some(rec)) => Some(Ok(rec)),
            Ok(None) => None,
            Err(e) => {
                self.ended = e.kind() == io::ErrorKind::Interrupted;
                Some(Err(e))
            }
        }
    }
}

/// The error of a cancelled reader.
#[cold]
fn cancelled_err() -> io::Error {
    io::Error::new(
        io::ErrorKind::Interrupted,
        "the stream reader was cancelled (reset the cancel token to continue)",
    )
}

#[cold]
fn short_record_err() -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        "BAM record shorter than 32 bytes",
    )
}
