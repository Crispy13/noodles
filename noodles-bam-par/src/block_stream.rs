//! Zero-copy per-worker BGZF block streamer (`Pread` and optional Unix `Mmap`).

use std::{
    cell::RefCell,
    fs::File,
    io,
    sync::{
        Arc,
        atomic::{AtomicU64, Ordering},
    },
};

use libdeflater::{Crc, Decompressor};
use noodles_bam::RecordRef;
use noodles_bgzf::VirtualPosition;

use crate::{
    RawRecord,
    filter::RecordFilter,
    progress::{CancelToken, Progress},
};

pub(crate) const COMP_READAHEAD_BYTES: usize = 256 * 1024;
pub(crate) const SMALL_SEEK_READAHEAD_BYTES: usize = 32 * 1024;
pub(crate) const MAX_BGZF_BLOCK_SIZE: usize = 65_536;
pub(crate) const MIN_BAM_RECORD_SIZE: usize = 32;
pub(crate) const MAX_SANE_BAM_RECORD_SIZE: usize = 512 * 1024 * 1024;
const BLOCK_CACHE_SLOTS: usize = 4;
const PROGRESS_FLUSH_BLOCKS: u64 = 16;
const MAX_THREAD_LOCAL_STREAMS: usize = 32;

static NEXT_SOURCE_ID: AtomicU64 = AtomicU64::new(1);

/// Compressed file I/O strategy used by [`BlockStream`] and [`ParallelReader`](crate::ParallelReader).
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum IoMode {
    /// Positional read-at syscalls (`pread` on Unix) into a bounded (64–256 KiB) read-ahead buffer.
    /// Safe against concurrent file truncation and works on all filesystems.
    #[default]
    Pread,
    /// Read-only memory map (`mmap` + `madvise` on Unix; falls back to [`IoMode::Pread`] on non-Unix).
    /// Zero `pread` copies, opt-in for stable local files that will not be truncated while open.
    Mmap,
}

#[cfg(unix)]
#[derive(Debug)]
pub(crate) struct MappedFile {
    ptr: *mut libc::c_void,
    len: usize,
}

#[cfg(unix)]
unsafe impl Send for MappedFile {}
#[cfg(unix)]
unsafe impl Sync for MappedFile {}

#[cfg(unix)]
impl MappedFile {
    pub(crate) fn new(file: &File, file_len: u64) -> io::Result<Self> {
        use std::os::unix::io::AsRawFd;

        if file_len == 0 {
            return Ok(Self {
                ptr: std::ptr::null_mut(),
                len: 0,
            });
        }
        let len = usize::try_from(file_len).map_err(|_| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                "file size exceeds address space for mmap",
            )
        })?;
        // SAFETY: read-only private mapping of `file` over `[0..len)`.
        let ptr = unsafe {
            libc::mmap(
                std::ptr::null_mut(),
                len,
                libc::PROT_READ,
                libc::MAP_PRIVATE,
                file.as_raw_fd(),
                0,
            )
        };
        if ptr == libc::MAP_FAILED {
            return Err(io::Error::last_os_error());
        }
        Ok(Self { ptr, len })
    }

    #[inline(always)]
    pub(crate) fn as_slice(&self) -> &[u8] {
        if self.len == 0 {
            return &[];
        }
        // SAFETY: mapping covers `self.len` readable bytes for lifetime of `self`.
        unsafe { std::slice::from_raw_parts(self.ptr as *const u8, self.len) }
    }

    pub(crate) fn advise_sequential(&self) {
        if self.len > 0 {
            // SAFETY: advisory hint on valid mapping.
            unsafe {
                libc::madvise(self.ptr, self.len, libc::MADV_SEQUENTIAL);
            }
        }
    }

    pub(crate) fn advise_random(&self) {
        if self.len > 0 {
            // SAFETY: advisory hint on valid mapping.
            unsafe {
                libc::madvise(self.ptr, self.len, libc::MADV_RANDOM);
            }
        }
    }
}

#[cfg(unix)]
impl Drop for MappedFile {
    fn drop(&mut self) {
        if self.len > 0 && !self.ptr.is_null() {
            // SAFETY: unmaps the exact `mmap` allocation.
            unsafe {
                libc::munmap(self.ptr, self.len);
            }
        }
    }
}

/// Shared backing store for compressed BAM bytes (`File` or `MappedFile`).
#[derive(Clone, Debug)]
pub(crate) enum BlockSource {
    File {
        source_id: u64,
        file: Arc<File>,
        file_len: u64,
    },
    #[cfg(unix)]
    Mmap {
        source_id: u64,
        mapped: Arc<MappedFile>,
        file_len: u64,
    },
}

impl BlockSource {
    pub(crate) fn open(file: Arc<File>, file_len: u64, mode: IoMode) -> io::Result<Self> {
        let source_id = NEXT_SOURCE_ID.fetch_add(1, Ordering::Relaxed);
        match mode {
            IoMode::Pread => Ok(Self::File {
                source_id,
                file,
                file_len,
            }),
            IoMode::Mmap => {
                #[cfg(unix)]
                {
                    let mapped = Arc::new(MappedFile::new(&file, file_len)?);
                    Ok(Self::Mmap {
                        source_id,
                        mapped,
                        file_len,
                    })
                }
                #[cfg(not(unix))]
                {
                    Ok(Self::File {
                        source_id,
                        file,
                        file_len,
                    })
                }
            }
        }
    }

    #[inline(always)]
    pub(crate) fn id(&self) -> u64 {
        match self {
            Self::File { source_id, .. } => *source_id,
            #[cfg(unix)]
            Self::Mmap { source_id, .. } => *source_id,
        }
    }

    #[inline(always)]
    pub(crate) fn file_len(&self) -> u64 {
        match self {
            Self::File { file_len, .. } => *file_len,
            #[cfg(unix)]
            Self::Mmap { file_len, .. } => *file_len,
        }
    }

    #[inline(always)]
    pub(crate) fn is_mmap(&self) -> bool {
        match self {
            Self::File { .. } => false,
            #[cfg(unix)]
            Self::Mmap { .. } => true,
        }
    }

    pub(crate) fn advise_sequential(&self) {
        #[cfg(unix)]
        if let Self::Mmap { mapped, .. } = self {
            mapped.advise_sequential();
        }
    }

    pub(crate) fn advise_random(&self) {
        #[cfg(unix)]
        if let Self::Mmap { mapped, .. } = self {
            mapped.advise_random();
        }
    }

    pub(crate) fn read_window(&self, offset: u64, dst: &mut [u8]) -> io::Result<usize> {
        let len = self.file_len();
        if offset >= len || dst.is_empty() {
            return Ok(0);
        }
        let target = (len - offset).min(dst.len() as u64) as usize;
        match self {
            Self::File { file, .. } => {
                let mut filled = 0usize;
                while filled < target {
                    let n = read_at_pos(file, offset + filled as u64, &mut dst[filled..target])?;
                    if n == 0 {
                        break;
                    }
                    filled += n;
                }
                Ok(filled)
            }
            #[cfg(unix)]
            Self::Mmap { mapped, .. } => {
                let start = offset as usize;
                let end = start + target;
                dst[..target].copy_from_slice(&mapped.as_slice()[start..end]);
                Ok(target)
            }
        }
    }
}

#[inline(always)]
fn le_u32(slice: &[u8]) -> io::Result<u32> {
    let b: [u8; 4] = slice
        .try_into()
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "truncated u32"))?;
    Ok(u32::from_le_bytes(b))
}

/// Parses the BGZF member header at `slice[0..]` without decompressing the payload.
/// Returns `Ok((block_total_bytes, deflate_start, deflate_end, expected_crc, isize))`.
#[inline]
pub(crate) fn parse_bgzf_header(
    slice: &[u8],
    coffset: u64,
) -> io::Result<(usize, usize, usize, u32, usize)> {
    if slice.len() < 18 {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("truncated BGZF header at offset {coffset}"),
        ));
    }

    if slice[0] != 0x1f || slice[1] != 0x8b || slice[2] != 0x08 || slice[3] != 0x04 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF header at offset {coffset}"),
        ));
    }

    let xlen = usize::from(u16::from_le_bytes([slice[10], slice[11]]));
    let extra_start = 12usize;
    let extra_end = extra_start + xlen;
    if extra_end + 8 > slice.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF XLEN at offset {coffset}"),
        ));
    }

    let mut bsize: Option<usize> = None;
    if xlen == 6 && slice[12] == b'B' && slice[13] == b'C' && slice[14] == 2 && slice[15] == 0 {
        bsize = Some(usize::from(u16::from_le_bytes([slice[16], slice[17]])));
    } else {
        let mut epos = extra_start;
        while epos + 4 <= extra_end {
            let si1 = slice[epos];
            let si2 = slice[epos + 1];
            let slen = usize::from(u16::from_le_bytes([slice[epos + 2], slice[epos + 3]]));
            if si1 == b'B' && si2 == b'C' && slen == 2 && epos + 6 <= extra_end {
                bsize = Some(usize::from(u16::from_le_bytes([
                    slice[epos + 4],
                    slice[epos + 5],
                ])));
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
    if block_total > slice.len() {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("truncated BGZF block at offset {coffset}"),
        ));
    }

    let deflate_end = block_total - 8;
    let expected_crc = le_u32(&slice[deflate_end..deflate_end + 4])?;
    let isize = le_u32(&slice[deflate_end + 4..block_total])? as usize;

    if isize > MAX_BGZF_BLOCK_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("BGZF ISIZE {isize} exceeds 64 KiB limit"),
        ));
    }

    Ok((block_total, extra_end, deflate_end, expected_crc, isize))
}

#[inline]
pub(crate) fn inflate_bgzf_slice(
    slice: &[u8],
    coffset: u64,
    decompressor: &mut Decompressor,
    dst: &mut [u8],
    verify_crc: bool,
) -> io::Result<(usize, usize)> {
    let (block_total, deflate_start, deflate_end, expected_crc, isize) =
        parse_bgzf_header(slice, coffset)?;

    if isize > 0 {
        let got = decompressor
            .deflate_decompress(&slice[deflate_start..deflate_end], &mut dst[..isize])
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        if got != isize {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BGZF ISIZE mismatch: expected {isize}, got {got}"),
            ));
        }
        if verify_crc {
            let mut crc = Crc::new();
            crc.update(&dst[..isize]);
            if crc.sum() != expected_crc {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("BGZF CRC32 mismatch at offset {coffset}"),
                ));
            }
        }
    } else {
        if verify_crc && expected_crc != 0 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("non-zero CRC32 on empty BGZF block at offset {coffset}"),
            ));
        }
        let deflated = &slice[deflate_start..deflate_end];
        if deflated != [0x03, 0x00] {
            let mut empty = [];
            let got = decompressor
                .deflate_decompress(deflated, &mut empty)
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            if got != 0 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("BGZF ISIZE mismatch: expected 0, got {got}"),
                ));
            }
        }
    }

    Ok((block_total, isize))
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum LoadStatus {
    Loaded,
    Eof,
    Cancelled,
}

#[derive(Default)]
struct CachedBlock {
    coffset: u64,
    next_coffset: u64,
    uncomp_len: usize,
    last_used: u64,
    valid: bool,
    data: Vec<u8>,
}

/// Per-worker reusable BGZF reader that streams [`RecordRef`] directly from
/// a 64 KiB block buffer using either adaptive positional `pread` or `mmap` I/O.
pub struct BlockStream {
    source: BlockSource,
    file_len: u64,
    verify_crc: bool,
    filter: RecordFilter,
    cancel: Option<CancelToken>,
    call_cancel: Option<CancelToken>,
    progress: Option<Arc<Progress>>,
    pending_comp_bytes: u64,
    pending_uncomp_bytes: u64,
    pending_blocks: u64,
    pending_cache_hits: u64,
    pending_passed: u64,
    pending_filtered: u64,
    comp_buf: Vec<u8>,
    comp_file_pos: u64,
    comp_valid: usize,
    cache: [CachedBlock; BLOCK_CACHE_SLOTS],
    active_slot: usize,
    cache_clock: u64,
    uoffset: usize,
    block_loaded: bool,
    spill_buf: Vec<u8>,
    decompressor: Option<Decompressor>,
    return_to_tls: bool,
}

struct StreamBuffers {
    source_id: u64,
    comp_buf: Vec<u8>,
    comp_file_pos: u64,
    comp_valid: usize,
    cache: [CachedBlock; BLOCK_CACHE_SLOTS],
    active_slot: usize,
    cache_clock: u64,
    block_loaded: bool,
    spill_buf: Vec<u8>,
    decompressor: Option<Decompressor>,
}

thread_local! {
    static LOCAL_STREAM_BUFFERS: RefCell<Vec<StreamBuffers>> = const { RefCell::new(Vec::new()) };
}

fn checkout_local_stream_buffers(source_id: u64) -> Option<StreamBuffers> {
    LOCAL_STREAM_BUFFERS
        .try_with(|cell| {
            cell.try_borrow_mut().ok().and_then(|mut v| {
                if let Some(pos) = v.iter().rposition(|b| b.source_id == source_id) {
                    Some(v.swap_remove(pos))
                } else {
                    v.pop()
                }
            })
        })
        .ok()
        .flatten()
}

fn return_local_stream_buffers(bufs: StreamBuffers) {
    let _ = LOCAL_STREAM_BUFFERS.try_with(|cell| {
        if let Ok(mut v) = cell.try_borrow_mut()
            && v.len() < MAX_THREAD_LOCAL_STREAMS
        {
            v.push(bufs);
        }
    });
}

#[cfg(test)]
pub(crate) fn clear_local_stream_buffers() {
    let _ = LOCAL_STREAM_BUFFERS.try_with(|cell| {
        if let Ok(mut v) = cell.try_borrow_mut() {
            v.clear();
        }
    });
}

#[cfg(test)]
pub(crate) fn local_stream_buffer_count() -> usize {
    LOCAL_STREAM_BUFFERS
        .try_with(|cell| cell.try_borrow().map_or(0, |v| v.len()))
        .unwrap_or(0)
}

impl Drop for BlockStream {
    fn drop(&mut self) {
        self.flush_progress();
        if self.return_to_tls {
            let bufs = StreamBuffers {
                source_id: self.source.id(),
                comp_buf: std::mem::take(&mut self.comp_buf),
                comp_file_pos: self.comp_file_pos,
                comp_valid: self.comp_valid,
                cache: std::mem::take(&mut self.cache),
                active_slot: self.active_slot,
                cache_clock: self.cache_clock,
                block_loaded: self.block_loaded,
                spill_buf: std::mem::take(&mut self.spill_buf),
                decompressor: self.decompressor.take(),
            };
            return_local_stream_buffers(bufs);
        }
    }
}

impl BlockStream {
    /// Creates a new reusable stream over an opened file handle using [`IoMode::Pread`].
    pub fn new(file: Arc<File>, file_len: u64, verify_crc: bool) -> io::Result<Self> {
        let source = BlockSource::open(file, file_len, IoMode::Pread)?;
        Self::from_source(source, verify_crc, RecordFilter::all(), None, None, None)
    }

    /// Creates a new reusable stream with explicit [`IoMode`] and [`RecordFilter`].
    pub fn with_options(
        file: Arc<File>,
        file_len: u64,
        io_mode: IoMode,
        verify_crc: bool,
        filter: RecordFilter,
    ) -> io::Result<Self> {
        let source = BlockSource::open(file, file_len, io_mode)?;
        Self::from_source(source, verify_crc, filter, None, None, None)
    }

    pub(crate) fn from_source(
        source: BlockSource,
        verify_crc: bool,
        filter: RecordFilter,
        cancel: Option<CancelToken>,
        call_cancel: Option<CancelToken>,
        progress: Option<Arc<Progress>>,
    ) -> io::Result<Self> {
        let file_len = source.file_len();
        let comp_buf = if source.is_mmap() {
            Vec::new()
        } else {
            vec![0u8; COMP_READAHEAD_BYTES]
        };

        Ok(Self {
            source,
            file_len,
            verify_crc,
            filter,
            cancel,
            call_cancel,
            progress,
            pending_comp_bytes: 0,
            pending_uncomp_bytes: 0,
            pending_blocks: 0,
            pending_cache_hits: 0,
            pending_passed: 0,
            pending_filtered: 0,
            comp_buf,
            comp_file_pos: 0,
            comp_valid: 0,
            cache: [
                CachedBlock::default(),
                CachedBlock::default(),
                CachedBlock::default(),
                CachedBlock::default(),
            ],
            active_slot: 0,
            cache_clock: 0,
            uoffset: 0,
            block_loaded: false,
            spill_buf: Vec::with_capacity(4096),
            decompressor: Some(Decompressor::new()),
            return_to_tls: false,
        })
    }

    pub(crate) fn checkout_from_tls(
        source: BlockSource,
        verify_crc: bool,
        filter: RecordFilter,
        cancel: Option<CancelToken>,
        call_cancel: Option<CancelToken>,
        progress: Option<Arc<Progress>>,
    ) -> io::Result<Self> {
        let file_len = source.file_len();
        let src_id = source.id();
        let mut bufs = match checkout_local_stream_buffers(src_id) {
            Some(mut b) => {
                if b.source_id != src_id {
                    b.source_id = src_id;
                    b.comp_file_pos = 0;
                    b.comp_valid = 0;
                    b.active_slot = 0;
                    b.block_loaded = false;
                    for slot in &mut b.cache {
                        slot.valid = false;
                    }
                }
                if !source.is_mmap() && b.comp_buf.len() < COMP_READAHEAD_BYTES {
                    b.comp_buf.resize(COMP_READAHEAD_BYTES, 0);
                }
                b
            }
            None => StreamBuffers {
                source_id: src_id,
                comp_buf: if source.is_mmap() {
                    Vec::new()
                } else {
                    vec![0u8; COMP_READAHEAD_BYTES]
                },
                comp_file_pos: 0,
                comp_valid: 0,
                cache: Default::default(),
                active_slot: 0,
                cache_clock: 0,
                block_loaded: false,
                spill_buf: Vec::with_capacity(4096),
                decompressor: Some(Decompressor::new()),
            },
        };
        if bufs.decompressor.is_none() {
            bufs.decompressor = Some(Decompressor::new());
        }
        Ok(Self {
            source,
            file_len,
            verify_crc,
            filter,
            cancel,
            call_cancel,
            progress,
            pending_comp_bytes: 0,
            pending_uncomp_bytes: 0,
            pending_blocks: 0,
            pending_cache_hits: 0,
            pending_passed: 0,
            pending_filtered: 0,
            comp_buf: bufs.comp_buf,
            comp_file_pos: bufs.comp_file_pos,
            comp_valid: bufs.comp_valid,
            cache: bufs.cache,
            active_slot: bufs.active_slot,
            cache_clock: bufs.cache_clock,
            uoffset: 0,
            block_loaded: bufs.block_loaded,
            spill_buf: bufs.spill_buf,
            decompressor: bufs.decompressor,
            return_to_tls: true,
        })
    }

    #[inline(always)]
    fn active_coffset(&self) -> u64 {
        self.cache[self.active_slot].coffset
    }

    #[inline(always)]
    fn active_next_coffset(&self) -> u64 {
        self.cache[self.active_slot].next_coffset
    }

    #[inline(always)]
    fn active_uncomp_len(&self) -> usize {
        self.cache[self.active_slot].uncomp_len
    }

    /// Updates the pushed-down 32-byte header [`RecordFilter`].
    pub fn set_filter(&mut self, filter: RecordFilter) {
        self.filter = filter;
    }

    /// Attaches a cooperative [`CancelToken`].
    pub fn set_cancel(&mut self, cancel: Option<CancelToken>) {
        self.cancel = cancel;
    }

    /// Attaches a shared [`Progress`] counter updated once per BGZF block.
    pub fn set_progress(&mut self, progress: Option<Arc<Progress>>) {
        self.progress = progress;
    }

    /// Streams all matching BAM records in `[start, end)` to `f` in file order.
    pub fn stream_range<F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        mut f: F,
    ) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        self.stream_range_while(start, end, |rec| {
            f(rec)?;
            Ok(true)
        })
        .map(|_| ())
    }

    /// Streams matching BAM records in `[start, end)` until `end` is reached or `f` returns `Ok(false)`.
    ///
    /// Returns `Ok(true)` if the range completed normally, or `Ok(false)` if stopped early / cancelled.
    pub fn stream_range_while<F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        mut f: F,
    ) -> io::Result<bool>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<bool>,
    {
        self.stream_raw_while(start, end, |_, rec| f(rec))
    }

    #[inline(always)]
    fn is_cancelled(&self) -> bool {
        self.cancel.as_ref().is_some_and(CancelToken::is_cancelled)
            || self
                .call_cancel
                .as_ref()
                .is_some_and(CancelToken::is_cancelled)
    }

    /// Streams matching BAM records in `[start, end)` passing both the raw validated slice
    /// (for 1-copy [`RawRecord`] construction) and zero-copy [`RecordRef`].
    pub fn stream_raw_while<F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        f: F,
    ) -> io::Result<bool>
    where
        F: FnMut(&[u8], RecordRef<'_>) -> io::Result<bool>,
    {
        self.stream_raw_while_with_hint(start, end, end.compressed(), f)
    }

    /// Like [`Self::stream_raw_while`], accepting a task-wide compressed end hint (`end_hint_c`)
    /// so consecutive small chunks share one sliding `comp_buf` read-ahead window without extra `pread`s.
    pub(crate) fn stream_raw_while_with_hint<F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        end_hint_c: u64,
        mut f: F,
    ) -> io::Result<bool>
    where
        F: FnMut(&[u8], RecordRef<'_>) -> io::Result<bool>,
    {
        self.stream_raw_bytes_while_with_hint(start, end, end_hint_c, |raw| {
            let rec = RecordRef::new(raw).ok_or_else(|| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM record shorter than 32 bytes",
                )
            })?;
            f(raw, rec)
        })
    }

    /// Streams raw validated BAM payloads (`refID..aux`) in `[start, end)` to `f`, avoiding
    /// [`RecordRef`] construction when callers operate on raw record headers/CIGAR bytes directly.
    pub(crate) fn stream_raw_bytes_while_with_hint<F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        end_hint_c: u64,
        mut f: F,
    ) -> io::Result<bool>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        if start >= end {
            return Ok(true);
        }
        if self.is_cancelled() {
            return Ok(false);
        }

        let end_hint_c = end_hint_c.max(end.compressed()).min(self.file_len);
        let start_c = start.compressed();
        if !self.block_loaded || self.active_coffset() != start_c {
            match self.load_block_at(start_c, end_hint_c, false) {
                Ok(LoadStatus::Loaded) => {}
                Ok(LoadStatus::Eof) => {
                    self.flush_progress();
                    return Ok(true);
                }
                Ok(LoadStatus::Cancelled) => {
                    self.flush_progress();
                    return Ok(false);
                }
                Err(e) => {
                    self.flush_progress();
                    return Err(e);
                }
            }
        } else {
            self.pending_cache_hits += 1;
            self.cache_clock = self.cache_clock.wrapping_add(1);
            self.cache[self.active_slot].last_used = self.cache_clock;
        }

        let start_u = usize::from(start.uncompressed());
        let first_uncomp_len = self.active_uncomp_len();
        if start_u > first_uncomp_len {
            self.flush_progress();
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "virtual position uncompressed offset {start_u} exceeds BGZF block length {first_uncomp_len}",
                ),
            ));
        }
        self.uoffset = start_u;

        let filter = self.filter;
        let check_filter = !filter.is_noop();
        let end_c = end.compressed();
        let end_u = usize::from(end.uncompressed());

        loop {
            while self.uoffset == self.active_uncomp_len() {
                if self.is_cancelled() {
                    self.flush_progress();
                    return Ok(false);
                }
                let next_c = self.active_next_coffset();
                if (next_c > end_c || (next_c == end_c && end_u == 0)) || next_c >= self.file_len {
                    self.flush_progress();
                    return Ok(true);
                }
                match self.load_block_at(next_c, end_hint_c, true) {
                    Ok(LoadStatus::Loaded) => {}
                    Ok(LoadStatus::Eof) => {
                        self.flush_progress();
                        return Ok(true);
                    }
                    Ok(LoadStatus::Cancelled) => {
                        self.flush_progress();
                        return Ok(false);
                    }
                    Err(e) => {
                        self.flush_progress();
                        return Err(e);
                    }
                }
            }

            let cur_coffset = self.active_coffset();
            let uncomp_len = self.active_uncomp_len();
            if cur_coffset > end_c || (cur_coffset == end_c && self.uoffset >= end_u) {
                self.flush_progress();
                return Ok(true);
            }

            let block_end_u = if cur_coffset == end_c {
                end_u.min(uncomp_len)
            } else {
                uncomp_len
            };

            let uncomp_slice = &self.cache[self.active_slot].data[..uncomp_len];
            let mut u = self.uoffset;
            let mut hit_straddle = false;
            let mut blk_passed = 0u64;
            let mut blk_filtered = 0u64;

            while u < block_end_u {
                if uncomp_len - u < 4 {
                    hit_straddle = true;
                    break;
                }
                let bs = u32::from_le_bytes([
                    uncomp_slice[u],
                    uncomp_slice[u + 1],
                    uncomp_slice[u + 2],
                    uncomp_slice[u + 3],
                ]) as usize;
                let rec_start = u + 4;
                if bs > uncomp_len - rec_start {
                    hit_straddle = true;
                    break;
                }
                u = rec_start + bs;
                let rec_slice = &uncomp_slice[rec_start..u];
                if rec_slice.len() < MIN_BAM_RECORD_SIZE {
                    let rec_len = rec_slice.len();
                    self.uoffset = u;
                    self.pending_passed += blk_passed;
                    self.pending_filtered += blk_filtered;
                    self.flush_progress();
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("BAM record length {rec_len} smaller than 32-byte header"),
                    ));
                }
                if check_filter && !filter.matches_raw_head_unchecked_len(rec_slice) {
                    blk_filtered += 1;
                    continue;
                }
                if let Err(e) = validate_bam_record_bounds_ge32(rec_slice) {
                    self.uoffset = u;
                    self.pending_passed += blk_passed;
                    self.pending_filtered += blk_filtered;
                    self.flush_progress();
                    return Err(e);
                }
                blk_passed += 1;
                match f(rec_slice) {
                    Ok(true) => {}
                    Ok(false) => {
                        self.uoffset = u;
                        self.pending_passed += blk_passed;
                        self.pending_filtered += blk_filtered;
                        self.flush_progress();
                        return Ok(false);
                    }
                    Err(e) => {
                        self.uoffset = u;
                        self.pending_passed += blk_passed;
                        self.pending_filtered += blk_filtered;
                        self.flush_progress();
                        return Err(e);
                    }
                }
            }

            self.uoffset = u;
            self.pending_passed += blk_passed;
            self.pending_filtered += blk_filtered;
            if !hit_straddle {
                continue;
            }

            let mut bs_buf = [0u8; 4];
            match self.read_exact_across_blocks(&mut bs_buf, end_hint_c) {
                Ok(true) => {}
                Ok(false) => {
                    self.flush_progress();
                    return Ok(false);
                }
                Err(e) => {
                    self.flush_progress();
                    return Err(e);
                }
            }
            let bs = u32::from_le_bytes(bs_buf) as usize;
            if !(MIN_BAM_RECORD_SIZE..=MAX_SANE_BAM_RECORD_SIZE).contains(&bs) {
                self.flush_progress();
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM record block_size {bs}"),
                ));
            }
            let mut spill = std::mem::take(&mut self.spill_buf);
            spill.resize(bs, 0);
            match self.read_exact_across_blocks(&mut spill, end_hint_c) {
                Ok(true) => {}
                Ok(false) => {
                    self.spill_buf = spill;
                    self.flush_progress();
                    return Ok(false);
                }
                Err(e) => {
                    self.spill_buf = spill;
                    self.flush_progress();
                    return Err(e);
                }
            }
            if check_filter && !filter.matches_raw_head(&spill) {
                self.spill_buf = spill;
                self.pending_filtered += 1;
                continue;
            }
            if let Err(e) = validate_bam_record_bounds_ge32(&spill) {
                self.spill_buf = spill;
                self.flush_progress();
                return Err(e);
            }
            self.pending_passed += 1;
            let rec_res = f(&spill);
            self.spill_buf = spill;
            match rec_res {
                Ok(true) => {}
                Ok(false) => {
                    self.flush_progress();
                    return Ok(false);
                }
                Err(e) => {
                    self.flush_progress();
                    return Err(e);
                }
            }
        }
    }

    /// Pulls the next matching validated BAM record in `[start, end)` directly into `dst`,
    /// positioning to `start` on the first call (`!*started`). Returns `Ok(false)` at `end`/EOF/cancel.
    pub(crate) fn next_raw_record_into(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        end_hint_c: u64,
        started: &mut bool,
        dst: &mut RawRecord,
    ) -> io::Result<bool> {
        let end_hint_c = end_hint_c.max(end.compressed()).min(self.file_len);
        if !*started {
            *started = true;
            if start >= end || self.is_cancelled() {
                self.flush_progress();
                return Ok(false);
            }
            let start_c = start.compressed();
            if !self.block_loaded || self.active_coffset() != start_c {
                match self.load_block_at(start_c, end_hint_c, false) {
                    Ok(LoadStatus::Loaded) => {}
                    Ok(LoadStatus::Eof | LoadStatus::Cancelled) => {
                        self.flush_progress();
                        return Ok(false);
                    }
                    Err(e) => {
                        self.flush_progress();
                        return Err(e);
                    }
                }
            } else {
                self.pending_cache_hits += 1;
                self.cache_clock = self.cache_clock.wrapping_add(1);
                self.cache[self.active_slot].last_used = self.cache_clock;
            }
            let start_u = usize::from(start.uncompressed());
            let first_uncomp_len = self.active_uncomp_len();
            if start_u > first_uncomp_len {
                self.flush_progress();
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "virtual position uncompressed offset {start_u} exceeds BGZF block length {first_uncomp_len}",
                    ),
                ));
            }
            self.uoffset = start_u;
        } else if start >= end || self.is_cancelled() {
            self.flush_progress();
            return Ok(false);
        }

        let filter = self.filter;
        let check_filter = !filter.is_noop();
        let end_c = end.compressed();
        let end_u = usize::from(end.uncompressed());

        loop {
            while self.uoffset == self.active_uncomp_len() {
                if self.is_cancelled() {
                    self.flush_progress();
                    return Ok(false);
                }
                let next_c = self.active_next_coffset();
                if (next_c > end_c || (next_c == end_c && end_u == 0)) || next_c >= self.file_len {
                    self.flush_progress();
                    return Ok(false);
                }
                match self.load_block_at(next_c, end_hint_c, true) {
                    Ok(LoadStatus::Loaded) => {}
                    Ok(LoadStatus::Eof | LoadStatus::Cancelled) => {
                        self.flush_progress();
                        return Ok(false);
                    }
                    Err(e) => {
                        self.flush_progress();
                        return Err(e);
                    }
                }
            }

            let cur_coffset = self.active_coffset();
            let uncomp_len = self.active_uncomp_len();
            if cur_coffset > end_c || (cur_coffset == end_c && self.uoffset >= end_u) {
                self.flush_progress();
                return Ok(false);
            }

            let u = self.uoffset;
            let uncomp_slice = &self.cache[self.active_slot].data[..uncomp_len];
            if uncomp_len - u >= 4 {
                let bs = u32::from_le_bytes([
                    uncomp_slice[u],
                    uncomp_slice[u + 1],
                    uncomp_slice[u + 2],
                    uncomp_slice[u + 3],
                ]) as usize;
                let rec_start = u + 4;
                if bs <= uncomp_len - rec_start {
                    self.uoffset = rec_start + bs;
                    let rec_slice = &uncomp_slice[rec_start..rec_start + bs];
                    if rec_slice.len() < MIN_BAM_RECORD_SIZE {
                        let rec_len = rec_slice.len();
                        self.flush_progress();
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("BAM record length {rec_len} smaller than 32-byte header"),
                        ));
                    }
                    if check_filter && !filter.matches_raw_head_unchecked_len(rec_slice) {
                        self.pending_filtered += 1;
                        continue;
                    }
                    if let Err(e) = validate_bam_record_bounds_ge32(rec_slice) {
                        self.flush_progress();
                        return Err(e);
                    }
                    dst.copy_from_validated_slice(rec_slice);
                    self.pending_passed += 1;
                    return Ok(true);
                }
            }

            let mut bs_buf = [0u8; 4];
            match self.read_exact_across_blocks(&mut bs_buf, end_hint_c) {
                Ok(true) => {}
                Ok(false) => {
                    self.flush_progress();
                    return Ok(false);
                }
                Err(e) => {
                    self.flush_progress();
                    return Err(e);
                }
            }
            let bs = u32::from_le_bytes(bs_buf) as usize;
            if !(MIN_BAM_RECORD_SIZE..=MAX_SANE_BAM_RECORD_SIZE).contains(&bs) {
                self.flush_progress();
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM record block_size {bs}"),
                ));
            }
            let mut spill = std::mem::take(&mut self.spill_buf);
            spill.resize(bs, 0);
            match self.read_exact_across_blocks(&mut spill, end_hint_c) {
                Ok(true) => {}
                Ok(false) => {
                    self.spill_buf = spill;
                    self.flush_progress();
                    return Ok(false);
                }
                Err(e) => {
                    self.spill_buf = spill;
                    self.flush_progress();
                    return Err(e);
                }
            }
            if check_filter && !filter.matches_raw_head(&spill) {
                self.spill_buf = spill;
                self.pending_filtered += 1;
                continue;
            }
            if let Err(e) = validate_bam_record_bounds_ge32(&spill) {
                self.spill_buf = spill;
                self.flush_progress();
                return Err(e);
            }
            dst.copy_from_validated_slice(&spill);
            self.spill_buf = spill;
            self.pending_passed += 1;
            return Ok(true);
        }
    }

    #[inline]
    pub(crate) fn flush_progress(&mut self) {
        if (self.pending_comp_bytes
            | self.pending_uncomp_bytes
            | self.pending_blocks
            | self.pending_cache_hits
            | self.pending_passed
            | self.pending_filtered)
            != 0
        {
            if let Some(p) = &self.progress {
                p.add_batch(
                    self.pending_comp_bytes,
                    self.pending_uncomp_bytes,
                    self.pending_blocks,
                    self.pending_cache_hits,
                    self.pending_passed,
                    self.pending_filtered,
                );
            }
            self.pending_comp_bytes = 0;
            self.pending_uncomp_bytes = 0;
            self.pending_blocks = 0;
            self.pending_cache_hits = 0;
            self.pending_passed = 0;
            self.pending_filtered = 0;
        }
    }

    fn read_exact_across_blocks(
        &mut self,
        mut dst: &mut [u8],
        end_hint_c: u64,
    ) -> io::Result<bool> {
        while !dst.is_empty() {
            while self.uoffset == self.active_uncomp_len() {
                let next_c = self.active_next_coffset();
                match self.load_block_at(next_c, end_hint_c, true)? {
                    LoadStatus::Loaded => {}
                    LoadStatus::Cancelled => return Ok(false),
                    LoadStatus::Eof => {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "unexpected EOF inside BAM record",
                        ));
                    }
                }
            }
            let uncomp_len = self.active_uncomp_len();
            let avail = uncomp_len - self.uoffset;
            let take = avail.min(dst.len());
            dst[..take].copy_from_slice(
                &self.cache[self.active_slot].data[self.uoffset..self.uoffset + take],
            );
            self.uoffset += take;
            dst = &mut dst[take..];
        }
        Ok(true)
    }

    fn load_block_at(
        &mut self,
        coffset: u64,
        end_hint_c: u64,
        is_sequential: bool,
    ) -> io::Result<LoadStatus> {
        if coffset >= self.file_len {
            self.block_loaded = false;
            return Ok(LoadStatus::Eof);
        }
        if self.is_cancelled() {
            return Ok(LoadStatus::Cancelled);
        }

        if self.block_loaded
            && self.cache[self.active_slot].valid
            && self.cache[self.active_slot].coffset == coffset
        {
            self.pending_cache_hits += 1;
            self.cache_clock = self.cache_clock.wrapping_add(1);
            self.cache[self.active_slot].last_used = self.cache_clock;
            self.uoffset = 0;
            return Ok(LoadStatus::Loaded);
        }

        for idx in 0..BLOCK_CACHE_SLOTS {
            if self.cache[idx].valid && self.cache[idx].coffset == coffset {
                self.pending_cache_hits += 1;
                self.cache_clock = self.cache_clock.wrapping_add(1);
                self.cache[idx].last_used = self.cache_clock;
                self.active_slot = idx;
                self.uoffset = 0;
                self.block_loaded = true;
                return Ok(LoadStatus::Loaded);
            }
        }

        let victim = if is_sequential && self.block_loaded {
            self.active_slot
        } else {
            let mut chosen = 0usize;
            let mut oldest_used = u64::MAX;
            for (idx, slot) in self.cache.iter().enumerate() {
                if !slot.valid {
                    chosen = idx;
                    break;
                }
                if slot.last_used < oldest_used {
                    oldest_used = slot.last_used;
                    chosen = idx;
                }
            }
            chosen
        };

        self.cache[victim].valid = false;
        if self.active_slot == victim {
            self.block_loaded = false;
        }

        if self.cache[victim].data.len() < MAX_BGZF_BLOCK_SIZE {
            self.cache[victim].data.resize(MAX_BGZF_BLOCK_SIZE, 0);
        }

        if !self.source.is_mmap() {
            if self.comp_buf.len() < COMP_READAHEAD_BYTES {
                self.comp_buf.resize(COMP_READAHEAD_BYTES, 0);
            }
            self.ensure_comp_window(coffset, end_hint_c)?;
        }
        let decomp = self.decompressor.get_or_insert_with(Decompressor::new);
        let (block_total, isize) = match &self.source {
            #[cfg(unix)]
            BlockSource::Mmap { mapped, .. } => {
                let slice = &mapped.as_slice()[coffset as usize..];
                inflate_bgzf_slice(
                    slice,
                    coffset,
                    decomp,
                    &mut self.cache[victim].data,
                    self.verify_crc,
                )?
            }
            BlockSource::File { .. } => {
                let buf_off = (coffset - self.comp_file_pos) as usize;
                let slice = &self.comp_buf[buf_off..self.comp_valid];
                inflate_bgzf_slice(
                    slice,
                    coffset,
                    decomp,
                    &mut self.cache[victim].data,
                    self.verify_crc,
                )?
            }
        };

        self.pending_comp_bytes += block_total as u64;
        self.pending_uncomp_bytes += isize as u64;
        self.pending_blocks += 1;
        if self.pending_blocks >= PROGRESS_FLUSH_BLOCKS {
            self.flush_progress();
        }

        self.cache_clock = self.cache_clock.wrapping_add(1);
        self.cache[victim].coffset = coffset;
        self.cache[victim].next_coffset = coffset + block_total as u64;
        self.cache[victim].uncomp_len = isize;
        self.cache[victim].last_used = self.cache_clock;
        self.cache[victim].valid = true;
        self.active_slot = victim;
        self.uoffset = 0;
        self.block_loaded = true;
        Ok(LoadStatus::Loaded)
    }

    fn ensure_comp_window(&mut self, coffset: u64, end_hint_c: u64) -> io::Result<()> {
        let win_end = self.comp_file_pos + self.comp_valid as u64;
        let span = end_hint_c.saturating_sub(coffset);
        let desired = if span <= SMALL_SEEK_READAHEAD_BYTES as u64 {
            SMALL_SEEK_READAHEAD_BYTES.min(self.comp_buf.len())
        } else {
            span.saturating_add(MAX_BGZF_BLOCK_SIZE as u64)
                .clamp(MAX_BGZF_BLOCK_SIZE as u64, self.comp_buf.len() as u64) as usize
        };

        if self.comp_valid > 0 && coffset >= self.comp_file_pos && coffset < win_end {
            let buf_off = (coffset - self.comp_file_pos) as usize;
            let avail = self.comp_valid - buf_off;
            if avail >= MAX_BGZF_BLOCK_SIZE || win_end == self.file_len {
                return Ok(());
            }
            let block_total = peek_bgzf_block_total(&self.comp_buf[buf_off..self.comp_valid]);
            if let Some(bt) = block_total
                && avail >= bt
            {
                return Ok(());
            }
            // Slide remaining tail forward and pread only `[win_end..]` to eliminate duplicate I/O.
            self.comp_buf.copy_within(buf_off..self.comp_valid, 0);
            let need = block_total
                .unwrap_or(MAX_BGZF_BLOCK_SIZE)
                .max(desired)
                .min(self.comp_buf.len());
            let to_read = need.saturating_sub(avail);
            let got = if to_read > 0 {
                self.source
                    .read_window(win_end, &mut self.comp_buf[avail..avail + to_read])?
            } else {
                0
            };
            let mut filled = avail + got;
            if filled < MAX_BGZF_BLOCK_SIZE && coffset + (filled as u64) < self.file_len {
                let extra_need = peek_bgzf_block_total(&self.comp_buf[..filled])
                    .unwrap_or(MAX_BGZF_BLOCK_SIZE)
                    .min(self.comp_buf.len());
                if extra_need > filled {
                    filled += self.source.read_window(
                        coffset + filled as u64,
                        &mut self.comp_buf[filled..extra_need],
                    )?;
                }
            }
            self.comp_file_pos = coffset;
            self.comp_valid = filled;
            return Ok(());
        }

        let mut filled = self
            .source
            .read_window(coffset, &mut self.comp_buf[..desired])?;
        if filled > 0 && filled < MAX_BGZF_BLOCK_SIZE && coffset + (filled as u64) < self.file_len {
            let need = peek_bgzf_block_total(&self.comp_buf[..filled])
                .unwrap_or(MAX_BGZF_BLOCK_SIZE)
                .min(self.comp_buf.len());
            if need > filled {
                filled += self
                    .source
                    .read_window(coffset + filled as u64, &mut self.comp_buf[filled..need])?;
            }
        }
        self.comp_file_pos = coffset;
        self.comp_valid = filled;
        Ok(())
    }
}

#[inline]
pub(crate) fn peek_bgzf_block_total(s: &[u8]) -> Option<usize> {
    if s.len() < 18 || s[0] != 0x1f || s[1] != 0x8b || s[2] != 0x08 || s[3] != 0x04 {
        return None;
    }
    let xlen = usize::from(u16::from_le_bytes([s[10], s[11]]));
    let extra_start = 12usize;
    let extra_end = extra_start + xlen;
    if extra_end + 8 > s.len() {
        return None;
    }
    if xlen == 6 && s[12] == b'B' && s[13] == b'C' && s[14] == 2 && s[15] == 0 {
        let block_total = usize::from(u16::from_le_bytes([s[16], s[17]])) + 1;
        return (26..=MAX_BGZF_BLOCK_SIZE)
            .contains(&block_total)
            .then_some(block_total);
    }
    let mut epos = extra_start;
    while epos + 4 <= extra_end {
        let si1 = s[epos];
        let si2 = s[epos + 1];
        let slen = usize::from(u16::from_le_bytes([s[epos + 2], s[epos + 3]]));
        if si1 == b'B' && si2 == b'C' && slen == 2 && epos + 6 <= extra_end {
            let block_total = usize::from(u16::from_le_bytes([s[epos + 4], s[epos + 5]])) + 1;
            return (block_total >= extra_end + 8 && block_total <= MAX_BGZF_BLOCK_SIZE)
                .then_some(block_total);
        }
        epos += 4 + slen;
    }
    None
}

#[inline(always)]
pub(crate) fn validate_bam_record_bounds(rec: &[u8]) -> io::Result<()> {
    if rec.len() < MIN_BAM_RECORD_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "BAM record length {} smaller than 32-byte header",
                rec.len()
            ),
        ));
    }
    validate_bam_record_bounds_ge32(rec)
}

#[inline(always)]
pub(crate) fn validate_bam_record_bounds_ge32(rec: &[u8]) -> io::Result<()> {
    debug_assert!(rec.len() >= MIN_BAM_RECORD_SIZE);
    let l_read_name = usize::from(rec[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([rec[12], rec[13]]));
    let l_seq_i32 = i32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]);
    if l_seq_i32 < 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("negative BAM l_seq {l_seq_i32}"),
        ));
    }
    let l_seq = l_seq_i32 as usize;

    #[cfg(target_pointer_width = "64")]
    let min_len = MIN_BAM_RECORD_SIZE + l_read_name + (n_cigar_op << 2) + l_seq.div_ceil(2) + l_seq;

    #[cfg(not(target_pointer_width = "64"))]
    let min_len = MIN_BAM_RECORD_SIZE
        .checked_add(l_read_name)
        .and_then(|v| v.checked_add(n_cigar_op.saturating_mul(4)))
        .and_then(|v| v.checked_add(l_seq.div_ceil(2)))
        .and_then(|v| v.checked_add(l_seq))
        .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidData, "BAM record size overflow"))?;

    if min_len > rec.len() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!(
                "truncated BAM record: header fields require {min_len} bytes, block_size is {}",
                rec.len()
            ),
        ));
    }

    Ok(())
}

fn read_at_pos(file: &File, offset: u64, dst: &mut [u8]) -> io::Result<usize> {
    #[cfg(unix)]
    {
        use std::os::unix::fs::FileExt;
        loop {
            match file.read_at(dst, offset) {
                Ok(n) => return Ok(n),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
    }
    #[cfg(windows)]
    {
        use std::os::windows::fs::FileExt;
        loop {
            match file.seek_read(dst, offset) {
                Ok(n) => return Ok(n),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
    }
    #[cfg(not(any(unix, windows)))]
    {
        use std::io::{Read, Seek, SeekFrom};
        let mut f = file.try_clone()?;
        f.seek(SeekFrom::Start(offset))?;
        loop {
            match f.read(dst) {
                Ok(n) => return Ok(n),
                Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
                Err(e) => return Err(e),
            }
        }
    }
}
