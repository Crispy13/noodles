//! Zero-copy per-worker BGZF block streamer (`Pread` and optional Unix `Mmap`).

use std::{
    fs::File,
    io,
    sync::Arc,
};

use libdeflater::{Crc, Decompressor};
use noodles_bam::RecordRef;
use noodles_bgzf::VirtualPosition;

use crate::filter::RecordFilter;

pub(crate) const COMP_READAHEAD_BYTES: usize = 256 * 1024;
pub(crate) const MAX_BGZF_BLOCK_SIZE: usize = 65_536;
pub(crate) const MIN_BAM_RECORD_SIZE: usize = 32;
pub(crate) const MAX_SANE_BAM_RECORD_SIZE: usize = 512 * 1024 * 1024;

/// Compressed file I/O strategy used by [`BlockStream`] and [`ParallelReader`](crate::ParallelReader).
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub enum IoMode {
    /// Positional read-at syscalls (`pread` on Unix) into a 256 KiB L2-resident read-ahead buffer.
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
        file: Arc<File>,
        file_len: u64,
    },
    #[cfg(unix)]
    Mmap {
        mapped: Arc<MappedFile>,
        file_len: u64,
    },
}

impl BlockSource {
    pub(crate) fn open(file: Arc<File>, file_len: u64, mode: IoMode) -> io::Result<Self> {
        match mode {
            IoMode::Pread => Ok(Self::File { file, file_len }),
            IoMode::Mmap => {
                #[cfg(unix)]
                {
                    let mapped = Arc::new(MappedFile::new(&file, file_len)?);
                    Ok(Self::Mmap { mapped, file_len })
                }
                #[cfg(not(unix))]
                {
                    Ok(Self::File { file, file_len })
                }
            }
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

    if slice[0] != 0x1f || slice[1] != 0x8b || slice[2] != 0x08 || (slice[3] & 0x04) == 0 {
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

    let block_total = bsize
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidData,
                format!("BGZF block missing BC subfield at offset {coffset}"),
            )
        })?
        + 1;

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
    let expected_crc =
        u32::from_le_bytes(slice[deflate_end..deflate_end + 4].try_into().unwrap());
    let isize =
        u32::from_le_bytes(slice[deflate_end + 4..block_total].try_into().unwrap()) as usize;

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
    } else if verify_crc && expected_crc != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("non-zero CRC32 on empty BGZF block at offset {coffset}"),
        ));
    }

    Ok((block_total, isize))
}

/// Per-worker reusable BGZF reader that streams [`RecordRef`] directly from
/// a 64 KiB block buffer using either positional `pread` or `mmap` I/O.
pub struct BlockStream {
    source: BlockSource,
    file_len: u64,
    verify_crc: bool,
    filter: RecordFilter,
    comp_buf: Vec<u8>,
    comp_file_pos: u64,
    comp_valid: usize,
    uncomp_buf: Box<[u8; MAX_BGZF_BLOCK_SIZE]>,
    uncomp_len: usize,
    uoffset: usize,
    block_coffset: u64,
    next_block_coffset: u64,
    block_loaded: bool,
    spill_buf: Vec<u8>,
    decompressor: Decompressor,
}

impl BlockStream {
    /// Creates a new reusable stream over an opened file handle using [`IoMode::Pread`].
    pub fn new(file: Arc<File>, file_len: u64, verify_crc: bool) -> io::Result<Self> {
        let source = BlockSource::open(file, file_len, IoMode::Pread)?;
        Self::from_source(source, verify_crc, RecordFilter::all())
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
        Self::from_source(source, verify_crc, filter)
    }

    pub(crate) fn from_source(
        source: BlockSource,
        verify_crc: bool,
        filter: RecordFilter,
    ) -> io::Result<Self> {
        let file_len = source.file_len();
        let comp_buf = if source.is_mmap() {
            Vec::new()
        } else {
            vec![0u8; COMP_READAHEAD_BYTES]
        };

        let uncomp_buf = vec![0u8; MAX_BGZF_BLOCK_SIZE]
            .into_boxed_slice()
            .try_into()
            .expect("fixed 64 KiB BGZF buffer");

        Ok(Self {
            source,
            file_len,
            verify_crc,
            filter,
            comp_buf,
            comp_file_pos: 0,
            comp_valid: 0,
            uncomp_buf,
            uncomp_len: 0,
            uoffset: 0,
            block_coffset: 0,
            next_block_coffset: 0,
            block_loaded: false,
            spill_buf: Vec::with_capacity(4096),
            decompressor: Decompressor::new(),
        })
    }

    /// Updates the pushed-down 32-byte header [`RecordFilter`].
    pub fn set_filter(&mut self, filter: RecordFilter) {
        self.filter = filter;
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
    /// Returns `Ok(true)` if the range completed normally, or `Ok(false)` if stopped early.
    pub fn stream_range_while<F>(
        &mut self,
        start: VirtualPosition,
        end: VirtualPosition,
        mut f: F,
    ) -> io::Result<bool>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<bool>,
    {
        if start >= end {
            return Ok(true);
        }

        let start_c = start.compressed();
        if (!self.block_loaded || self.block_coffset != start_c)
            && !self.load_block_at(start_c)?
        {
            return Ok(true);
        }

        let start_u = usize::from(start.uncompressed());
        if start_u > self.uncomp_len {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!(
                    "virtual position uncompressed offset {start_u} exceeds BGZF block length {}",
                    self.uncomp_len
                ),
            ));
        }
        self.uoffset = start_u;

        let filter = self.filter;
        let check_filter = !filter.is_noop();

        loop {
            while self.uoffset == self.uncomp_len {
                let next_c = self.next_block_coffset;
                let next_vpos = VirtualPosition::new(next_c, 0).unwrap_or(VirtualPosition::MAX);
                if next_vpos >= end || next_c >= self.file_len {
                    return Ok(true);
                }
                if !self.load_block_at(next_c)? {
                    return Ok(true);
                }
            }

            let cur_u16 = u16::try_from(self.uoffset).map_err(|_| {
                io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BGZF uncompressed offset exceeds u16::MAX",
                )
            })?;
            let cur_vpos =
                VirtualPosition::new(self.block_coffset, cur_u16).unwrap_or(VirtualPosition::MAX);
            if cur_vpos >= end {
                return Ok(true);
            }

            // Fast zero-copy path: full record sits inside active 64 KiB block.
            if self.uoffset + 4 <= self.uncomp_len {
                let bs = u32::from_le_bytes(
                    self.uncomp_buf[self.uoffset..self.uoffset + 4]
                        .try_into()
                        .unwrap(),
                ) as usize;
                if self.uoffset + 4 + bs <= self.uncomp_len {
                    let rec_start = self.uoffset + 4;
                    let rec_end = rec_start + bs;
                    self.uoffset = rec_end;

                    let rec_slice = &self.uncomp_buf[rec_start..rec_end];
                    if rec_slice.len() < MIN_BAM_RECORD_SIZE {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!(
                                "BAM record length {} smaller than 32-byte header",
                                rec_slice.len()
                            ),
                        ));
                    }
                    if check_filter && !filter.matches_raw_head(rec_slice) {
                        continue;
                    }
                    validate_bam_record_bounds(rec_slice)?;
                    let rec = RecordRef::new(rec_slice).ok_or_else(|| {
                        io::Error::new(io::ErrorKind::InvalidData, "BAM record shorter than 32 bytes")
                    })?;
                    if !f(rec)? {
                        return Ok(false);
                    }
                    continue;
                }
            }

            // Slow spill path: `block_size` or body straddles BGZF block boundaries.
            let mut bs_buf = [0u8; 4];
            self.read_exact_across_blocks(&mut bs_buf)?;
            let bs = u32::from_le_bytes(bs_buf) as usize;
            if !(MIN_BAM_RECORD_SIZE..=MAX_SANE_BAM_RECORD_SIZE).contains(&bs) {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM record block_size {bs}"),
                ));
            }
            let mut spill = std::mem::take(&mut self.spill_buf);
            spill.resize(bs, 0);
            if let Err(e) = self.read_exact_across_blocks(&mut spill) {
                self.spill_buf = spill;
                return Err(e);
            }
            if check_filter && !filter.matches_raw_head(&spill) {
                self.spill_buf = spill;
                continue;
            }
            if let Err(e) = validate_bam_record_bounds(&spill) {
                self.spill_buf = spill;
                return Err(e);
            }
            let rec_res = {
                let rec = RecordRef::new(&spill).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "BAM record shorter than 32 bytes")
                })?;
                f(rec)
            };
            self.spill_buf = spill;
            if !rec_res? {
                return Ok(false);
            }
        }
    }

    fn read_exact_across_blocks(&mut self, mut dst: &mut [u8]) -> io::Result<()> {
        while !dst.is_empty() {
            while self.uoffset == self.uncomp_len {
                let next_c = self.next_block_coffset;
                if !self.load_block_at(next_c)? {
                    return Err(io::Error::new(
                        io::ErrorKind::UnexpectedEof,
                        "unexpected EOF inside BAM record",
                    ));
                }
            }
            let avail = self.uncomp_len - self.uoffset;
            let take = avail.min(dst.len());
            dst[..take].copy_from_slice(&self.uncomp_buf[self.uoffset..self.uoffset + take]);
            self.uoffset += take;
            dst = &mut dst[take..];
        }
        Ok(())
    }

    fn load_block_at(&mut self, coffset: u64) -> io::Result<bool> {
        if coffset >= self.file_len {
            self.block_loaded = false;
            return Ok(false);
        }

        let (block_total, isize) = match &self.source {
            #[cfg(unix)]
            BlockSource::Mmap { mapped, .. } => {
                let slice = &mapped.as_slice()[coffset as usize..];
                inflate_bgzf_slice(
                    slice,
                    coffset,
                    &mut self.decompressor,
                    &mut *self.uncomp_buf,
                    self.verify_crc,
                )?
            }
            BlockSource::File { .. } => {
                self.ensure_comp_window(coffset)?;
                let buf_off = (coffset - self.comp_file_pos) as usize;
                let slice = &self.comp_buf[buf_off..self.comp_valid];
                inflate_bgzf_slice(
                    slice,
                    coffset,
                    &mut self.decompressor,
                    &mut *self.uncomp_buf,
                    self.verify_crc,
                )?
            }
        };

        self.block_coffset = coffset;
        self.next_block_coffset = coffset + block_total as u64;
        self.uncomp_len = isize;
        self.uoffset = 0;
        self.block_loaded = true;
        Ok(true)
    }

    fn ensure_comp_window(&mut self, coffset: u64) -> io::Result<()> {
        let win_end = self.comp_file_pos + self.comp_valid as u64;
        if self.comp_valid > 0 && coffset >= self.comp_file_pos && coffset < win_end {
            let avail = (win_end - coffset) as usize;
            if avail >= MAX_BGZF_BLOCK_SIZE || win_end == self.file_len {
                return Ok(());
            }
        }

        let filled = self.source.read_window(coffset, &mut self.comp_buf)?;
        self.comp_file_pos = coffset;
        self.comp_valid = filled;
        Ok(())
    }
}

#[inline(always)]
pub(crate) fn validate_bam_record_bounds(rec: &[u8]) -> io::Result<()> {
    if rec.len() < MIN_BAM_RECORD_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("BAM record length {} smaller than 32-byte header", rec.len()),
        ));
    }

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
    #[cfg(not(unix))]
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
