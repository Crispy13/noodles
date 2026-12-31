//! Zero-copy per-worker BGZF block streamer (`Pread` and optional Unix `Mmap`).

use std::{
    cell::RefCell,
    fmt,
    fs::File,
    io::{self, Read, Seek, SeekFrom},
    ops::ControlFlow,
    sync::{
        Arc,
        atomic::{AtomicU64, Ordering},
    },
};

use libdeflater::{Crc, Decompressor};
use noodles_bam::RecordRef;
use noodles_bgzf::VirtualPosition;

#[cfg(test)]
use crate::RawRecord;
use crate::{
    filter::RecordFilter,
    progress::{CancelToken, Progress},
};

pub(crate) const COMP_READAHEAD_BYTES: usize = 256 * 1024;
pub(crate) const SMALL_SEEK_READAHEAD_BYTES: usize = 32 * 1024;
pub(crate) const MAX_BGZF_BLOCK_SIZE: usize = 65_536;
pub(crate) const MIN_BAM_RECORD_SIZE: usize = 32;
pub(crate) const MAX_SANE_BAM_RECORD_SIZE: usize = 512 * 1024 * 1024;
/// Up-front reserve for a record spilling across BGZF blocks; larger records grow as data arrives.
const SPILL_PREALLOC: usize = 1 << 20;
const BLOCK_CACHE_SLOTS: usize = 4;
const PROGRESS_FLUSH_BLOCKS: u64 = 16;
/// Maximum number of idle [`BlockStream`] buffer sets cached per thread.
///
/// A set is about 512 KiB (256 KiB read-ahead + four 64 KiB cached blocks) plus the spill buffer,
/// so at most roughly `MAX_THREAD_LOCAL_STREAMS * 0.5 MiB` stays resident per worker thread no
/// matter how many BAMs it has touched. Four sets cover every nesting depth used by the crate
/// (a worker holds one stream per task, or a few when it joins several sources).
const MAX_THREAD_LOCAL_STREAMS: usize = 4;
/// Spill buffers (cross-block records) larger than this are released when a stream returns to the
/// thread-local pool, so one giant record does not pin memory for the thread's lifetime.
const MAX_POOLED_SPILL_CAPACITY: usize = 1024 * 1024;

static NEXT_SOURCE_ID: AtomicU64 = AtomicU64::new(1);

/// Compressed file I/O strategy used by [`BlockStream`] and [`ParallelReader`](crate::ParallelReader).
///
/// # Examples
///
/// ```
/// use noodles_bam_par::IoMode;
///
/// assert_eq!(IoMode::default(), IoMode::Pread);
/// ```
///
/// ```no_run
/// use noodles_bam_par::{IoMode, ParallelReader};
///
/// // `Mmap` is opt-in: use it for a local file that is not truncated while it is read.
/// let reader = ParallelReader::builder("sample.bam").io_mode(IoMode::Mmap).build()?;
/// # let _ = reader;
/// # Ok::<_, std::io::Error>(())
/// ```
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum IoMode {
    /// Positional read-at syscalls (`pread` on Unix) into a bounded (64–256 KiB) read-ahead buffer.
    /// Safe against concurrent file truncation and works on all filesystems.
    #[default]
    Pread,
    /// Read-only memory map (`mmap` + `madvise` on Unix; falls back to [`IoMode::Pread`] on non-Unix).
    /// Zero `pread` copies, opt-in for stable local files that will not be truncated while open.
    ///
    /// The mapped length must not exceed the real file size (a larger caller-supplied length is
    /// rejected with [`io::ErrorKind::InvalidInput`]), and the file **must not be truncated** while
    /// it is being scanned: reading mapped pages past a truncated end terminates the process with
    /// `SIGBUS`. Use [`IoMode::Pread`] for files that may change.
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
    /// Maps the first `file_len` bytes of `file` read-only.
    ///
    /// `file_len` must not exceed the real file size: touching mapped pages beyond EOF raises
    /// `SIGBUS`, so a larger caller-supplied length is rejected with `InvalidInput`. The file must
    /// also not be truncated while the mapping is alive (see [`IoMode::Mmap`]).
    pub(crate) fn new(file: &File, file_len: u64) -> io::Result<Self> {
        use std::os::unix::io::AsRawFd;

        if file_len == 0 {
            return Ok(Self {
                ptr: std::ptr::null_mut(),
                len: 0,
            });
        }
        let real_len = file.metadata()?.len();
        if file_len > real_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("mmap length {file_len} exceeds the file size {real_len}"),
            ));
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

/// Pluggable thread-safe random-access compressed byte source (e.g. in-memory buffers,
/// custom VFS, or remote object-store range readers).
///
/// # Examples
///
/// A byte source for [`ParallelReader::from_source`](crate::ParallelReader::from_source) (an object
/// store, HTTP ranges, memory). `Vec<u8>` and `Arc<[u8]>` implement it already; here is a wrapper:
///
/// ```
/// use std::io;
/// use noodles_bam_par::ReadAt;
///
/// struct Bytes(Vec<u8>);
///
/// impl ReadAt for Bytes {
///     fn len(&self) -> u64 {
///         self.0.len() as u64
///     }
///
///     fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
///         let Some(rest) = usize::try_from(offset).ok().and_then(|o| self.0.get(o..)) else {
///             return Ok(0); // past the end
///         };
///         let n = rest.len().min(buf.len());
///         buf[..n].copy_from_slice(&rest[..n]);
///         Ok(n)
///     }
/// }
///
/// let source = Bytes(vec![1, 2, 3, 4]);
/// let mut buf = [0u8; 2];
/// assert_eq!(source.read_at(1, &mut buf)?, 2);
/// assert_eq!(buf, [2, 3]);
/// assert_eq!(source.read_at(10, &mut buf)?, 0);
/// assert!(!source.is_empty());
/// # Ok::<_, io::Error>(())
/// ```
pub trait ReadAt: Send + Sync {
    /// Returns the total byte length of the compressed BAM stream.
    fn len(&self) -> u64;

    /// Returns `true` if the source is empty.
    fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// Reads up to `buf.len()` bytes starting at compressed byte `offset`.
    ///
    /// Returning `Ok(0)` indicates EOF or out-of-range `offset`. Short reads (`0 < n < buf.len()`)
    /// are permitted and retried by callers as needed.
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize>;
}

impl ReadAt for Vec<u8> {
    #[inline]
    fn len(&self) -> u64 {
        self.len() as u64
    }

    #[inline]
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        read_at_slice(self.as_slice(), offset, buf)
    }
}

impl ReadAt for Arc<[u8]> {
    #[inline]
    fn len(&self) -> u64 {
        (**self).len() as u64
    }

    #[inline]
    fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
        read_at_slice(self.as_ref(), offset, buf)
    }
}

#[inline]
fn read_at_slice(slice: &[u8], offset: u64, buf: &mut [u8]) -> io::Result<usize> {
    let Ok(off) = usize::try_from(offset) else {
        return Ok(0);
    };
    if off >= slice.len() || buf.is_empty() {
        return Ok(0);
    }
    let avail = slice.len() - off;
    let take = avail.min(buf.len());
    buf[..take].copy_from_slice(&slice[off..off + take]);
    Ok(take)
}

/// Shared backing store for compressed BAM bytes (`File`, `MappedFile`, or pluggable `ReadAt`).
#[derive(Clone)]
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
    Custom {
        source_id: u64,
        reader: Arc<dyn ReadAt>,
        file_len: u64,
    },
}

impl fmt::Debug for BlockSource {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::File {
                source_id,
                file_len,
                ..
            } => f
                .debug_struct("BlockSource::File")
                .field("source_id", source_id)
                .field("file_len", file_len)
                .finish_non_exhaustive(),
            #[cfg(unix)]
            Self::Mmap {
                source_id,
                file_len,
                ..
            } => f
                .debug_struct("BlockSource::Mmap")
                .field("source_id", source_id)
                .field("file_len", file_len)
                .finish_non_exhaustive(),
            Self::Custom {
                source_id,
                file_len,
                ..
            } => f
                .debug_struct("BlockSource::Custom")
                .field("source_id", source_id)
                .field("file_len", file_len)
                .finish_non_exhaustive(),
        }
    }
}

impl BlockSource {
    pub(crate) fn from_custom(reader: Arc<dyn ReadAt>) -> Self {
        let source_id = NEXT_SOURCE_ID.fetch_add(1, Ordering::Relaxed);
        let file_len = reader.len();
        Self::Custom {
            source_id,
            reader,
            file_len,
        }
    }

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
            Self::File { source_id, .. } | Self::Custom { source_id, .. } => *source_id,
            #[cfg(unix)]
            Self::Mmap { source_id, .. } => *source_id,
        }
    }

    #[inline(always)]
    pub(crate) fn file_len(&self) -> u64 {
        match self {
            Self::File { file_len, .. } | Self::Custom { file_len, .. } => *file_len,
            #[cfg(unix)]
            Self::Mmap { file_len, .. } => *file_len,
        }
    }

    #[inline(always)]
    pub(crate) fn is_mmap(&self) -> bool {
        match self {
            Self::File { .. } | Self::Custom { .. } => false,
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
            Self::File { file, .. } => read_window_loop(
                target,
                |off, buf| read_at_pos(file, offset + off as u64, buf),
                dst,
            ),
            Self::Custom { reader, .. } => read_window_loop(
                target,
                |off, buf| reader.read_at(offset + off as u64, buf),
                dst,
            ),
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

#[inline]
fn read_window_loop<F>(target: usize, mut read_chunk: F, dst: &mut [u8]) -> io::Result<usize>
where
    F: FnMut(usize, &mut [u8]) -> io::Result<usize>,
{
    let mut filled = 0usize;
    while filled < target {
        let want = target - filled;
        let n = match read_chunk(filled, &mut dst[filled..target]) {
            Ok(n) => n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        };
        if n == 0 {
            break;
        }
        if n > want {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("ReadAt reported {n} bytes read into a {want}-byte buffer"),
            ));
        }
        filled += n;
    }
    Ok(filled)
}

/// Synchronous `Read + Seek` cursor over a [`BlockSource`] for reading BAM headers from any [`ReadAt`].
pub(crate) struct ReadAtCursor {
    source: BlockSource,
    pos: u64,
}

impl ReadAtCursor {
    pub(crate) fn new(source: BlockSource) -> Self {
        Self { source, pos: 0 }
    }
}

impl Read for ReadAtCursor {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = self.source.read_window(self.pos, buf)?;
        self.pos = self.pos.saturating_add(n as u64);
        Ok(n)
    }
}

impl Seek for ReadAtCursor {
    fn seek(&mut self, pos: SeekFrom) -> io::Result<u64> {
        let len = self.source.file_len();
        let next = match pos {
            SeekFrom::Start(off) => Some(off),
            SeekFrom::Current(delta) => self.pos.checked_add_signed(delta),
            SeekFrom::End(delta) => len.checked_add_signed(delta),
        }
        .ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidInput, "seek before start of stream")
        })?;
        self.pos = next;
        Ok(self.pos)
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

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum ScanStop {
    ReachedEnd,
    Cancelled,
    StoppedByCallback,
}

/// One BGZF block as seen by a scan: where it lives and what its trailer says.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub(crate) struct BlockInfo {
    pub(crate) coffset: u64,
    /// Total compressed frame length (header + payload + trailer).
    pub(crate) comp_len: u32,
    /// Uncompressed length (`ISIZE`).
    pub(crate) isize: usize,
    /// CRC32 stored in the trailer.
    pub(crate) crc: u32,
}

/// Read access to the compressed bytes of blocks the scan has passed (for pass-through copies).
///
/// Uses the stream's read-ahead window when it still holds the block and re-reads the block from
/// the source otherwise, so it never depends on what the window currently contains.
#[derive(Clone, Copy)]
pub(crate) struct CompView<'a> {
    source: Option<&'a BlockSource>,
    win: &'a [u8],
    win_pos: u64,
}

impl CompView<'_> {
    /// Replaces `out` with the compressed frame of `b`.
    pub(crate) fn read_block(&self, b: &BlockInfo, out: &mut Vec<u8>) -> io::Result<()> {
        let total = b.comp_len as usize;
        out.clear();
        let unavailable = || io::Error::other("compressed BGZF block unavailable for pass-through");
        let source = self.source.ok_or_else(unavailable)?;
        #[cfg(unix)]
        if let BlockSource::Mmap { mapped, .. } = source {
            let start = usize::try_from(b.coffset).map_err(|_| unavailable())?;
            let bytes = mapped
                .as_slice()
                .get(start..start + total)
                .ok_or_else(|| io::Error::from(io::ErrorKind::UnexpectedEof))?;
            out.extend_from_slice(bytes);
            return Ok(());
        }
        if b.coffset >= self.win_pos {
            let off = (b.coffset - self.win_pos) as usize;
            if let Some(bytes) = self.win.get(off..off + total) {
                out.extend_from_slice(bytes);
                return Ok(());
            }
        }
        out.resize(total, 0);
        if source.read_window(b.coffset, out)? != total {
            return Err(io::Error::from(io::ErrorKind::UnexpectedEof));
        }
        Ok(())
    }
}

/// Where a scanned record sits in the uncompressed stream, for the pass-through producers.
///
/// The record occupies `first.isize`-relative bytes `[start_u..)` of block `first` and ends at
/// `end_u` in its last block: `first` itself (`tail` empty) or the last of `tail`, the blocks
/// entered while reading the rest of a record that straddles block edges (in file order, empty
/// blocks included; every one but the last is wholly inside the record). `end_u` may equal the
/// block's length (the record ends exactly at a block edge).
pub(crate) struct RecExt<'a> {
    pub(crate) first: BlockInfo,
    pub(crate) start_u: usize,
    pub(crate) tail: &'a [BlockInfo],
    pub(crate) end_u: usize,
    pub(crate) comp: CompView<'a>,
}

impl RecExt<'static> {
    /// Placeholder handed to scan callbacks that do not use the extent (nothing is computed).
    pub(crate) const NONE: RecExt<'static> = RecExt {
        first: BlockInfo {
            coffset: 0,
            comp_len: 0,
            isize: 0,
            crc: 0,
        },
        start_u: 0,
        tail: &[],
        end_u: 0,
        comp: CompView {
            source: None,
            win: &[],
            win_pos: 0,
        },
    };
}

#[derive(Default)]
struct CachedBlock {
    coffset: u64,
    next_coffset: u64,
    uncomp_len: usize,
    /// CRC32 stored in the block trailer.
    crc: u32,
    last_used: u64,
    valid: bool,
    data: Vec<u8>,
}

/// The error for a record that runs past `end`, the start of the next chunk.
pub(crate) fn chunk_overrun(end: VirtualPosition) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!(
            "a BAM record runs past the start of the next chunk (compressed offset {}, \
             uncompressed offset {}): the size of a record or the index is wrong, or the \
             chunk start was found by a search and is wrong (`StreamReader` needs no search)",
            end.compressed(),
            end.uncompressed()
        ),
    )
}

/// A BGZF block in [`InflatedBlocks`].
#[derive(Clone, Copy, Debug)]
pub(crate) struct InflatedBlock {
    pub(crate) coffset: u64,
    /// The compressed offset of the block after it.
    pub(crate) next_coffset: u64,
    /// CRC32 stored in the block trailer.
    pub(crate) crc: u32,
    /// Where its bytes start in [`InflatedBlocks::data`].
    pub(crate) ustart: usize,
    /// How many of its bytes are there.
    pub(crate) ulen: usize,
    /// Whether these are all its bytes.
    pub(crate) whole: bool,
}

/// Inflated BGZF blocks that follow each other in the file: what the search for a record start
/// inflated ([`CutSyncer`](crate::sync::CutSyncer)). A [`BlockStream`] that reads the same part of
/// the file takes them from here ([`BlockStream::swap_inflated`]).
#[derive(Default)]
pub(crate) struct InflatedBlocks {
    pub(crate) data: Vec<u8>,
    /// In file order.
    pub(crate) blocks: Vec<InflatedBlock>,
}

impl InflatedBlocks {
    pub(crate) fn clear(&mut self) {
        self.data.clear();
        self.blocks.clear();
    }

    /// The block at `coffset` and its bytes, if all of them are here.
    #[inline]
    fn get(&self, coffset: u64) -> Option<(&InflatedBlock, &[u8])> {
        let i = self
            .blocks
            .binary_search_by_key(&coffset, |b| b.coffset)
            .ok()?;
        let block = &self.blocks[i];
        block
            .whole
            .then(|| (block, &self.data[block.ustart..block.ustart + block.ulen]))
    }
}

/// Per-worker reusable BGZF reader that streams [`RecordRef`] directly from
/// a 64 KiB block buffer using either adaptive positional `pread` or `mmap` I/O.
///
/// # Examples
///
/// ```no_run
/// use std::{fs::File, sync::Arc};
/// use noodles_bam_par::{BlockStream, ParallelReader, PlanConfig, plan_whole_file};
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let file = Arc::new(File::open("sample.bam")?);
/// let file_len = file.metadata()?.len();
/// let index = reader.index().expect("sample.bam has an index");
///
/// // A stream reads the records between two virtual positions; here the chunks of a plan.
/// let chunks = plan_whole_file(reader.header_end(), file_len, index, PlanConfig::default());
/// let mut stream = BlockStream::new(file, file_len, true)?;
/// let mut n = 0u64;
/// for chunk in &chunks {
///     stream.stream_range(chunk.start, chunk.end, |_rec| {
///         n += 1;
///         Ok(())
///     })?;
/// }
/// # Ok::<_, std::io::Error>(())
/// ```
///
/// `ParallelReader` does this for you on many threads; use a `BlockStream` to build your own scheduler.
pub struct BlockStream {
    source: BlockSource,
    file_len: u64,
    verify_crc: bool,
    filter: RecordFilter,
    /// The number of contigs in the header, `usize::MAX` if this stream was made without one.
    reference_count: usize,
    cancel: Option<CancelToken>,
    call_cancel: Option<CancelToken>,
    /// The last record scan ended because of cancellation (see [`Self::last_scan_cancelled`]).
    last_scan_cancelled: bool,
    /// The last record scan reached its end inside a record (see [`Self::check_chunk_end`]).
    last_scan_overran: bool,
    progress: Option<Arc<Progress>>,
    pending_comp_bytes: u64,
    pending_uncomp_bytes: u64,
    pending_blocks: u64,
    pending_cache_hits: u64,
    pending_passed: u64,
    pending_filtered: u64,
    /// Records read since the stream was created, also those that the filter dropped.
    records_read: u64,
    comp_buf: Vec<u8>,
    comp_file_pos: u64,
    comp_valid: usize,
    cache: [CachedBlock; BLOCK_CACHE_SLOTS],
    active_slot: usize,
    cache_clock: u64,
    uoffset: usize,
    block_loaded: bool,
    spill_buf: Vec<u8>,
    /// Blocks entered while reading the current straddling record (only filled while
    /// `track_straddle`, i.e. during an extent-reporting scan).
    straddle: Vec<BlockInfo>,
    track_straddle: bool,
    decompressor: Option<Decompressor>,
    /// Blocks that are inflated already: they are copied from here instead (empty but for the
    /// jobs of [`UnindexedJobs`](crate::unindexed_jobs::UnindexedJobs)).
    inflated: InflatedBlocks,
    return_to_tls: bool,
}

impl fmt::Debug for BlockStream {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("BlockStream")
            .field("file_len", &self.file_len)
            .field("verify_crc", &self.verify_crc)
            .field("filter", &self.filter)
            .finish_non_exhaustive()
    }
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

fn return_local_stream_buffers(mut bufs: StreamBuffers) {
    let _ = LOCAL_STREAM_BUFFERS.try_with(|cell| {
        if let Ok(mut v) = cell.try_borrow_mut()
            && v.len() < MAX_THREAD_LOCAL_STREAMS
        {
            if bufs.spill_buf.capacity() > MAX_POOLED_SPILL_CAPACITY {
                bufs.spill_buf = Vec::with_capacity(4096);
            }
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

#[cfg(test)]
pub(crate) fn local_stream_spill_capacity_max() -> usize {
    LOCAL_STREAM_BUFFERS
        .try_with(|cell| {
            cell.try_borrow().map_or(0, |v| {
                v.iter().map(|b| b.spill_buf.capacity()).max().unwrap_or(0)
            })
        })
        .unwrap_or(0)
}

#[cfg(test)]
impl BlockStream {
    pub(crate) fn spill_capacity(&self) -> usize {
        self.spill_buf.capacity()
    }
}

#[cfg(test)]
pub(crate) const fn max_thread_local_streams() -> usize {
    MAX_THREAD_LOCAL_STREAMS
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
    ///
    /// See the example on [`BlockStream`].
    pub fn new(file: Arc<File>, file_len: u64, verify_crc: bool) -> io::Result<Self> {
        let source = BlockSource::open(file, file_len, IoMode::Pread)?;
        Self::from_source(source, verify_crc, RecordFilter::all(), None, None, None)
    }

    /// Creates a new reusable stream with explicit [`IoMode`] and [`RecordFilter`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, sync::Arc};
    /// use noodles_bam_par::{BlockStream, IoMode, RecordFilter};
    ///
    /// let file = Arc::new(File::open("sample.bam")?);
    /// let file_len = file.metadata()?.len();
    ///
    /// let stream = BlockStream::with_options(file, file_len, IoMode::Pread, true, RecordFilter::mapped_primary())?;
    /// # let _ = stream;
    /// # Ok::<_, std::io::Error>(())
    /// ```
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

    /// Creates a new reusable stream over any pluggable [`ReadAt`] source.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::sync::Arc;
    /// use noodles_bam_par::{BlockStream, RecordFilter};
    ///
    /// let bytes = std::fs::read("sample.bam")?; // `Vec<u8>` is a `ReadAt`
    /// let stream = BlockStream::from_read_at(Arc::new(bytes), true, RecordFilter::all())?;
    /// # let _ = stream;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_read_at(
        reader: Arc<dyn ReadAt>,
        verify_crc: bool,
        filter: RecordFilter,
    ) -> io::Result<Self> {
        let source = BlockSource::from_custom(reader);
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
            reference_count: usize::MAX,
            cancel,
            call_cancel,
            last_scan_cancelled: false,
            last_scan_overran: false,
            progress,
            pending_comp_bytes: 0,
            pending_uncomp_bytes: 0,
            pending_blocks: 0,
            pending_cache_hits: 0,
            pending_passed: 0,
            pending_filtered: 0,
            records_read: 0,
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
            straddle: Vec::new(),
            track_straddle: false,
            decompressor: Some(Decompressor::new()),
            inflated: InflatedBlocks::default(),
            return_to_tls: false,
        })
    }

    pub(crate) fn checkout_from_tls(
        source: BlockSource,
        verify_crc: bool,
        filter: RecordFilter,
        reference_count: usize,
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
            reference_count,
            cancel,
            call_cancel,
            last_scan_cancelled: false,
            last_scan_overran: false,
            progress,
            pending_comp_bytes: 0,
            pending_uncomp_bytes: 0,
            pending_blocks: 0,
            pending_cache_hits: 0,
            pending_passed: 0,
            pending_filtered: 0,
            records_read: 0,
            comp_buf: bufs.comp_buf,
            comp_file_pos: bufs.comp_file_pos,
            comp_valid: bufs.comp_valid,
            cache: bufs.cache,
            active_slot: bufs.active_slot,
            cache_clock: bufs.cache_clock,
            uoffset: 0,
            block_loaded: bufs.block_loaded,
            spill_buf: bufs.spill_buf,
            straddle: Vec::new(),
            track_straddle: false,
            decompressor: bufs.decompressor,
            inflated: InflatedBlocks::default(),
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

    #[inline(always)]
    fn active_info(&self) -> BlockInfo {
        let b = &self.cache[self.active_slot];
        BlockInfo {
            coffset: b.coffset,
            comp_len: (b.next_coffset - b.coffset) as u32,
            isize: b.uncomp_len,
            crc: b.crc,
        }
    }

    /// Read access to compressed bytes (see [`CompView`]).
    #[inline(always)]
    fn comp_view(&self) -> CompView<'_> {
        CompView {
            source: Some(&self.source),
            win: &self.comp_buf[..self.comp_valid.min(self.comp_buf.len())],
            win_pos: self.comp_file_pos,
        }
    }

    /// Updates the pushed-down 32-byte header [`RecordFilter`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, sync::Arc};
    /// use noodles_bam_par::{BlockStream, RecordFilter};
    ///
    /// let file = Arc::new(File::open("sample.bam")?);
    /// let file_len = file.metadata()?.len();
    /// let mut stream = BlockStream::new(file, file_len, true)?;
    /// stream.set_filter(RecordFilter::mapped_primary()); // for the ranges that follow
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn set_filter(&mut self, filter: RecordFilter) {
        self.filter = filter;
    }

    /// Attaches a cooperative [`CancelToken`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, sync::Arc};
    /// use noodles_bam_par::{BlockStream, CancelToken};
    ///
    /// let file = Arc::new(File::open("sample.bam")?);
    /// let file_len = file.metadata()?.len();
    /// let mut stream = BlockStream::new(file, file_len, true)?;
    ///
    /// let token = CancelToken::new();
    /// stream.set_cancel(Some(token.clone())); // checked once per BGZF block
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn set_cancel(&mut self, cancel: Option<CancelToken>) {
        self.cancel = cancel;
    }

    /// Attaches a shared [`Progress`] counter updated once per BGZF block.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, sync::Arc};
    /// use noodles_bam_par::{BlockStream, Progress};
    ///
    /// let file = Arc::new(File::open("sample.bam")?);
    /// let file_len = file.metadata()?.len();
    /// let mut stream = BlockStream::new(file, file_len, true)?;
    ///
    /// let progress = Progress::new();
    /// stream.set_progress(Some(progress.clone())); // updated once per BGZF block
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn set_progress(&mut self, progress: Option<Arc<Progress>>) {
        self.progress = progress;
    }

    /// Streams all matching BAM records in `[start, end)` to `f` in file order.
    ///
    /// See the example on [`BlockStream`].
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
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, sync::Arc};
    /// use noodles_bam_par::{BlockStream, ParallelReader, PlanConfig, plan_whole_file};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let file = Arc::new(File::open("sample.bam")?);
    /// let file_len = file.metadata()?.len();
    /// let index = reader.index().expect("sample.bam has an index");
    /// let chunks = plan_whole_file(reader.header_end(), file_len, index, PlanConfig::default());
    ///
    /// // Stop at the first record that is reversed: `Ok(false)` ends the range early.
    /// let mut stream = BlockStream::new(file, file_len, true)?;
    /// let finished = stream.stream_range_while(chunks[0].start, chunks[0].end, |rec| {
    ///     Ok(!rec.flags().is_reverse_complemented())
    /// })?;
    /// # let _ = finished; // `true` if the whole range was read
    /// # Ok::<_, std::io::Error>(())
    /// ```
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

    /// `true` if the most recent [`Self::stream_raw_ext_while`] / [`Self::scan_raw_bytes_resumable`]
    /// call stopped because it observed cancellation (not at the range end, and not because the
    /// callback stopped it). Unlike [`Self::is_cancelled`] it does not re-read the token, so a
    /// later token reset cannot hide that the scan ended early.
    #[inline(always)]
    pub(crate) fn last_scan_cancelled(&self) -> bool {
        self.last_scan_cancelled
    }

    /// Fails with `InvalidData` if the last record scan went past `end`, its end, because a
    /// record started before `end` and ended after it.
    ///
    /// This is for the chunks of a whole-file read, where the next chunk starts at `end`, so a
    /// record must start there. If not, the records in between are lost, or the next chunk reads
    /// the inside of a record. A scan that was stopped or cancelled before its end passes.
    ///
    /// Region scans don't check it, as in htslib: their ends come from the chunks of the index.
    pub(crate) fn check_chunk_end(&self, end: VirtualPosition) -> io::Result<()> {
        if !self.last_scan_overran {
            return Ok(());
        }
        Err(chunk_overrun(end))
    }

    /// Whether the read position is after `(end_c, end_u)`.
    fn is_past(&self, end_c: u64, end_u: usize) -> bool {
        let cur_c = self.active_coffset();
        cur_c > end_c || (cur_c == end_c && self.uoffset > end_u)
    }

    /// The number of contigs in the header, for [`crate::reader::check_later_contig`].
    #[inline(always)]
    pub(crate) fn reference_count(&self) -> usize {
        self.reference_count
    }

    #[inline(always)]
    pub(crate) fn is_cancelled(&self) -> bool {
        self.cancel.as_ref().is_some_and(CancelToken::is_cancelled)
            || self
                .call_cancel
                .as_ref()
                .is_some_and(CancelToken::is_cancelled)
    }

    /// Streams matching BAM records in `[start, end)` passing both the raw validated slice
    /// (for 1-copy [`RawRecord`](crate::RawRecord) construction) and zero-copy [`RecordRef`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::{fs::File, sync::Arc};
    /// use noodles_bam_par::{BlockStream, ParallelReader, PlanConfig, RawRecord, plan_whole_file};
    ///
    /// let reader = ParallelReader::open("sample.bam")?;
    /// let file = Arc::new(File::open("sample.bam")?);
    /// let file_len = file.metadata()?.len();
    /// let index = reader.index().expect("sample.bam has an index");
    /// let chunks = plan_whole_file(reader.header_end(), file_len, index, PlanConfig::default());
    ///
    /// let mut stream = BlockStream::new(file, file_len, true)?;
    /// let mut first = None;
    /// stream.stream_raw_while(chunks[0].start, chunks[0].end, |raw, _rec| {
    ///     first = Some(RawRecord::from_raw_bytes(raw)?);
    ///     Ok(false) // stop after the first record
    /// })?;
    /// # let _ = first;
    /// # Ok::<_, std::io::Error>(())
    /// ```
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
        self.stream_raw_ext_while::<false, _>(start, end, end_hint_c, |raw, _| f(raw))
    }

    /// Like [`Self::stream_raw_bytes_while_with_hint`], also passing each record's [`RecExt`].
    /// With `EXT == false` the extent is a placeholder and no extent bookkeeping is done.
    pub(crate) fn stream_raw_ext_while<const EXT: bool, F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        end_hint_c: u64,
        mut f: F,
    ) -> io::Result<bool>
    where
        F: FnMut(&[u8], &RecExt<'_>) -> io::Result<bool>,
    {
        let mut started = false;
        self.last_scan_cancelled = false;
        match self.scan_range_core::<EXT, _>(start, end, end_hint_c, &mut started, |raw, ext| {
            Ok(if f(raw, ext)? {
                ControlFlow::Continue(())
            } else {
                ControlFlow::Break(())
            })
        })? {
            ScanStop::ReachedEnd => Ok(true),
            ScanStop::Cancelled => {
                self.last_scan_cancelled = true;
                Ok(false)
            }
            ScanStop::StoppedByCallback => {
                self.flush_progress();
                Ok(false)
            }
        }
    }

    /// Streams raw validated BAM payloads in `[start, end)` across resumable pause points
    /// (`!*started` positions to `start`; returning `ControlFlow::Break(())` leaves `self.uoffset`
    /// positioned at the next unread record so a subsequent call with `*started == true` resumes).
    ///
    /// Returns `Ok(true)` if paused by `on_record`, or `Ok(false)` at `end`/EOF/cancel.
    pub(crate) fn scan_raw_bytes_resumable<F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        end_hint_c: u64,
        started: &mut bool,
        mut on_record: F,
    ) -> io::Result<bool>
    where
        F: FnMut(&[u8]) -> io::Result<ControlFlow<()>>,
    {
        self.last_scan_cancelled = false;
        match self
            .scan_range_core::<false, _>(start, end, end_hint_c, started, |raw, _| on_record(raw))?
        {
            ScanStop::StoppedByCallback => Ok(true),
            ScanStop::ReachedEnd => Ok(false),
            ScanStop::Cancelled => {
                self.last_scan_cancelled = true;
                Ok(false)
            }
        }
    }

    /// Pulls the next matching validated BAM record in `[start, end)` directly into `dst`,
    /// positioning to `start` on the first call (`!*started`). Returns `Ok(false)` at `end`/EOF/cancel.
    #[cfg(test)]
    pub(crate) fn next_raw_record_into(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        end_hint_c: u64,
        started: &mut bool,
        dst: &mut RawRecord,
    ) -> io::Result<bool> {
        let got = self.scan_raw_bytes_resumable(start, end, end_hint_c, started, |raw| {
            dst.copy_from_validated_slice(raw);
            Ok(ControlFlow::Break(()))
        })?;
        if got {
            self.flush_progress();
        }
        Ok(got)
    }

    /// Core record scan. With `EXT` the callback also receives each record's [`RecExt`]
    /// (block-level extent and compressed-byte access); without it the extent is a constant
    /// placeholder, nothing extra is tracked, and the generated code is the plain scan.
    #[inline]
    fn scan_range_core<const EXT: bool, F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        end_hint_c: u64,
        started: &mut bool,
        mut on_record: F,
    ) -> io::Result<ScanStop>
    where
        F: FnMut(&[u8], &RecExt<'_>) -> io::Result<ControlFlow<()>>,
    {
        self.track_straddle = EXT;
        self.last_scan_overran = false;
        let end_hint_c = end_hint_c.max(end.compressed()).min(self.file_len);
        if !*started {
            *started = true;
            if start >= end {
                self.flush_progress();
                return Ok(ScanStop::ReachedEnd);
            }
            // An index-derived range reaching past the file (e.g. a BAM truncated at a block
            // boundary, opened with its original index) must fail, not look like a clean end.
            // `(file_len, 0)` stays valid: the whole-file end sentinel, and the chunk end of a
            // file that lacks the BGZF EOF marker (scanning such a file only reaches EOF, as in
            // htslib, which merely warns). So does `VirtualPosition::MAX` ("to the end").
            let end_c = end.compressed();
            if end != VirtualPosition::MAX
                && (end_c > self.file_len || (end_c == self.file_len && end.uncompressed() != 0))
            {
                self.flush_progress();
                return Err(io::Error::new(
                    io::ErrorKind::UnexpectedEof,
                    format!(
                        "BAM range ends at compressed offset {end_c}, beyond the {}-byte file \
                         (truncated BAM or stale index?)",
                        self.file_len
                    ),
                ));
            }
            if self.is_cancelled() {
                self.flush_progress();
                return Ok(ScanStop::Cancelled);
            }
            let start_c = start.compressed();
            if !self.block_loaded || self.active_coffset() != start_c {
                match self.load_block_at(start_c, end_hint_c, false) {
                    Ok(LoadStatus::Loaded) => {}
                    Ok(LoadStatus::Eof) => {
                        self.flush_progress();
                        return Ok(ScanStop::ReachedEnd);
                    }
                    Ok(LoadStatus::Cancelled) => {
                        self.flush_progress();
                        return Ok(ScanStop::Cancelled);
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
        } else {
            if start >= end {
                self.flush_progress();
                return Ok(ScanStop::ReachedEnd);
            }
            if self.is_cancelled() {
                self.flush_progress();
                return Ok(ScanStop::Cancelled);
            }
        }

        let filter = self.filter;
        let check_filter = !filter.is_noop();
        let end_c = end.compressed();
        let end_u = usize::from(end.uncompressed());

        loop {
            while self.uoffset == self.active_uncomp_len() {
                if self.is_cancelled() {
                    self.flush_progress();
                    return Ok(ScanStop::Cancelled);
                }
                let next_c = self.active_next_coffset();
                if (next_c > end_c || (next_c == end_c && end_u == 0)) || next_c >= self.file_len {
                    self.last_scan_overran = self.is_past(end_c, end_u);
                    self.flush_progress();
                    return Ok(ScanStop::ReachedEnd);
                }
                match self.load_block_at(next_c, end_hint_c, true) {
                    Ok(LoadStatus::Loaded) => {}
                    Ok(LoadStatus::Eof) => {
                        self.flush_progress();
                        return Ok(ScanStop::ReachedEnd);
                    }
                    Ok(LoadStatus::Cancelled) => {
                        self.flush_progress();
                        return Ok(ScanStop::Cancelled);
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
                self.last_scan_overran = self.is_past(end_c, end_u);
                self.flush_progress();
                return Ok(ScanStop::ReachedEnd);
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
                let cb = if EXT {
                    on_record(
                        rec_slice,
                        &RecExt {
                            first: self.active_info(),
                            start_u: rec_start - 4,
                            tail: &[],
                            end_u: u,
                            comp: self.comp_view(),
                        },
                    )
                } else {
                    on_record(rec_slice, &RecExt::NONE)
                };
                match cb {
                    Ok(ControlFlow::Continue(())) => {}
                    Ok(ControlFlow::Break(())) => {
                        self.uoffset = u;
                        self.pending_passed += blk_passed;
                        self.pending_filtered += blk_filtered;
                        return Ok(ScanStop::StoppedByCallback);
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

            let straddle_first = if EXT {
                self.straddle.clear();
                self.active_info()
            } else {
                RecExt::NONE.first
            };
            let straddle_start_u = self.uoffset;
            let mut bs_buf = [0u8; 4];
            match self.read_exact_across_blocks(&mut bs_buf, end_hint_c) {
                Ok(true) => {}
                Ok(false) => {
                    self.flush_progress();
                    return Ok(ScanStop::Cancelled);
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
            match self.read_across_blocks_into_vec(&mut spill, bs, end_hint_c) {
                Ok(true) => {}
                Ok(false) => {
                    self.spill_buf = spill;
                    self.flush_progress();
                    return Ok(ScanStop::Cancelled);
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
            let rec_res = if EXT {
                on_record(
                    &spill,
                    &RecExt {
                        first: straddle_first,
                        start_u: straddle_start_u,
                        tail: &self.straddle,
                        end_u: self.uoffset,
                        comp: self.comp_view(),
                    },
                )
            } else {
                on_record(&spill, &RecExt::NONE)
            };
            self.spill_buf = spill;
            match rec_res {
                Ok(ControlFlow::Continue(())) => {}
                Ok(ControlFlow::Break(())) => {
                    return Ok(ScanStop::StoppedByCallback);
                }
                Err(e) => {
                    self.flush_progress();
                    return Err(e);
                }
            }
        }
    }

    /// The records read since the stream was created, up to the last [`Self::flush_progress`]
    /// (every scan ends with one), also those that the filter dropped.
    pub(crate) fn records_read(&self) -> u64 {
        self.records_read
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
            self.records_read += self.pending_passed + self.pending_filtered;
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
                    LoadStatus::Loaded => {
                        if self.track_straddle {
                            let info = self.active_info();
                            self.straddle.push(info);
                        }
                    }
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

    /// Replaces `dst` with the next `n` bytes of the stream, growing it only as bytes actually
    /// arrive: a corrupt `block_size` (up to [`MAX_SANE_BAM_RECORD_SIZE`]) in a tiny file must not
    /// force an `n`-byte allocation. Normal records need a single reserve; longer ones double.
    fn read_across_blocks_into_vec(
        &mut self,
        dst: &mut Vec<u8>,
        n: usize,
        end_hint_c: u64,
    ) -> io::Result<bool> {
        dst.clear();
        dst.reserve(n.min(SPILL_PREALLOC));
        while dst.len() < n {
            while self.uoffset == self.active_uncomp_len() {
                let next_c = self.active_next_coffset();
                match self.load_block_at(next_c, end_hint_c, true)? {
                    LoadStatus::Loaded => {
                        if self.track_straddle {
                            let info = self.active_info();
                            self.straddle.push(info);
                        }
                    }
                    LoadStatus::Cancelled => return Ok(false),
                    LoadStatus::Eof => {
                        return Err(io::Error::new(
                            io::ErrorKind::UnexpectedEof,
                            "unexpected EOF inside BAM record",
                        ));
                    }
                }
            }
            let avail = self.active_uncomp_len() - self.uoffset;
            let take = avail.min(n - dst.len());
            dst.extend_from_slice(
                &self.cache[self.active_slot].data[self.uoffset..self.uoffset + take],
            );
            self.uoffset += take;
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

        let ready = self.inflated.get(coffset).map(|(block, bytes)| {
            self.cache[victim].data[..bytes.len()].copy_from_slice(bytes);
            (
                (block.next_coffset - coffset) as usize,
                bytes.len(),
                block.crc,
            )
        });
        let (block_total, isize, crc) = match ready {
            Some(block) => block,
            None => self.inflate_block_into(victim, coffset, end_hint_c)?,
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
        self.cache[victim].crc = crc;
        self.cache[victim].last_used = self.cache_clock;
        self.cache[victim].valid = true;
        self.active_slot = victim;
        self.uoffset = 0;
        self.block_loaded = true;
        Ok(LoadStatus::Loaded)
    }

    /// Reads the block at `coffset` and inflates it into the cache slot `victim`: its compressed
    /// and inflated sizes and its CRC32.
    #[inline]
    fn inflate_block_into(
        &mut self,
        victim: usize,
        coffset: u64,
        end_hint_c: u64,
    ) -> io::Result<(usize, usize, u32)> {
        if !self.source.is_mmap() {
            if self.comp_buf.len() < COMP_READAHEAD_BYTES {
                self.comp_buf.resize(COMP_READAHEAD_BYTES, 0);
            }
            self.ensure_comp_window(coffset, end_hint_c)?;
        }
        let decomp = self.decompressor.get_or_insert_with(Decompressor::new);
        Ok(match &self.source {
            #[cfg(unix)]
            BlockSource::Mmap { mapped, .. } => {
                let slice = &mapped.as_slice()[coffset as usize..];
                let (bt, isz) = inflate_bgzf_slice(
                    slice,
                    coffset,
                    decomp,
                    &mut self.cache[victim].data,
                    self.verify_crc,
                )?;
                (bt, isz, trailer_crc(slice, bt))
            }
            BlockSource::File { .. } | BlockSource::Custom { .. } => {
                let buf_off = (coffset - self.comp_file_pos) as usize;
                let slice = &self.comp_buf[buf_off..self.comp_valid];
                let (bt, isz) = inflate_bgzf_slice(
                    slice,
                    coffset,
                    decomp,
                    &mut self.cache[victim].data,
                    self.verify_crc,
                )?;
                (bt, isz, trailer_crc(slice, bt))
            }
        })
    }

    /// Exchanges the blocks that this stream copies instead of inflating them. They must be blocks
    /// of its source.
    pub(crate) fn swap_inflated(&mut self, blocks: &mut InflatedBlocks) {
        std::mem::swap(&mut self.inflated, blocks);
    }

    pub(crate) fn source(&self) -> &BlockSource {
        &self.source
    }

    /// The position after the last record that a scan read, at the start of the next block rather
    /// than at the end of one.
    pub(crate) fn position(&self) -> VirtualPosition {
        let (c, u) = if self.uoffset == self.active_uncomp_len() {
            (self.active_next_coffset(), 0)
        } else {
            (self.active_coffset(), self.uoffset)
        };
        u16::try_from(u)
            .ok()
            .and_then(|u| VirtualPosition::new(c, u))
            .unwrap_or(VirtualPosition::MAX)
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
            // The window no longer matches `comp_file_pos`: should a read below fail or unwind,
            // this buffer returns to the thread-local pool and must not look valid.
            self.comp_valid = 0;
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

        // The read below overwrites the window: if it fails or unwinds part-way, the buffer must
        // not look valid (see above).
        self.comp_valid = 0;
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

/// The CRC32 field of a (parsed) BGZF frame trailer.
#[inline(always)]
pub(crate) fn trailer_crc(frame: &[u8], block_total: usize) -> u32 {
    let o = block_total - 8;
    u32::from_le_bytes([frame[o], frame[o + 1], frame[o + 2], frame[o + 3]])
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
