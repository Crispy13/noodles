//! Pipelined parallel BGZF decompression and record streaming over unseekable `std::io::Read`
//! streams (such as `stdin`, Unix pipes, sockets, and compressed byte buffers).

use std::{
    fmt,
    io::{self, Read},
    sync::Arc,
};

use libdeflater::Decompressor;
use noodles_bam::{self as bam, Record, RecordRef};
use noodles_sam as sam;
use rayon::prelude::*;

use crate::{
    RawRecord,
    block_stream::{
        MAX_BGZF_BLOCK_SIZE, MAX_SANE_BAM_RECORD_SIZE, MIN_BAM_RECORD_SIZE, inflate_bgzf_slice,
        validate_bam_record_bounds_ge32,
    },
    filter::RecordFilter,
    progress::{CancelToken, Progress},
    raw_record::raw_bytes_into_bam_record,
};

const BGZF_HEADER_MIN_LEN: usize = 18;

fn read_up_to<R: Read>(reader: &mut R, dst: &mut [u8]) -> io::Result<usize> {
    let mut filled = 0usize;
    while filled < dst.len() {
        match reader.read(&mut dst[filled..]) {
            Ok(0) => break,
            Ok(n) => filled += n,
            Err(e) if e.kind() == io::ErrorKind::Interrupted => continue,
            Err(e) => return Err(e),
        }
    }
    Ok(filled)
}

/// Reads the next complete raw BGZF member frame from `reader` into `dst`.
/// Returns `Ok(true)` if a block was read, or `Ok(false)` on clean EOF at a block boundary.
fn read_bgzf_frame<R: Read>(reader: &mut R, dst: &mut Vec<u8>, coffset: u64) -> io::Result<bool> {
    dst.resize(BGZF_HEADER_MIN_LEN, 0);
    let head_got = read_up_to(reader, &mut dst[..BGZF_HEADER_MIN_LEN])?;
    if head_got == 0 {
        dst.clear();
        return Ok(false);
    }
    if head_got < BGZF_HEADER_MIN_LEN {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            format!("truncated BGZF header at offset {coffset}"),
        ));
    }
    if dst[0] != 0x1f || dst[1] != 0x8b || dst[2] != 0x08 || dst[3] != 0x04 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF header at offset {coffset}"),
        ));
    }

    let xlen = usize::from(u16::from_le_bytes([dst[10], dst[11]]));
    let extra_end = 12usize + xlen;
    if extra_end + 8 > MAX_BGZF_BLOCK_SIZE {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            format!("invalid BGZF XLEN {xlen} at offset {coffset}"),
        ));
    }

    let mut already_read = BGZF_HEADER_MIN_LEN;
    if extra_end > BGZF_HEADER_MIN_LEN {
        dst.resize(extra_end, 0);
        reader.read_exact(&mut dst[BGZF_HEADER_MIN_LEN..extra_end])?;
        already_read = extra_end;
    }

    let mut bsize: Option<usize> = None;
    if xlen == 6 && dst[12] == b'B' && dst[13] == b'C' && dst[14] == 2 && dst[15] == 0 {
        bsize = Some(usize::from(u16::from_le_bytes([dst[16], dst[17]])));
    } else {
        let mut epos = 12usize;
        while epos + 4 <= extra_end {
            let si1 = dst[epos];
            let si2 = dst[epos + 1];
            let slen = usize::from(u16::from_le_bytes([dst[epos + 2], dst[epos + 3]]));
            if si1 == b'B' && si2 == b'C' && slen == 2 && epos + 6 <= extra_end {
                bsize = Some(usize::from(u16::from_le_bytes([
                    dst[epos + 4],
                    dst[epos + 5],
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

    if block_total > already_read {
        dst.resize(block_total, 0);
        reader.read_exact(&mut dst[already_read..block_total])?;
    }
    Ok(true)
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
            if !read_bgzf_frame(self.reader, &mut self.frame_buf, self.stream_coffset)? {
                return Ok(0);
            }
            let (bt, isize) = inflate_bgzf_slice(
                &self.frame_buf,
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

/// Builder for configuring a [`StreamReader`].
#[derive(Clone, Debug)]
pub struct StreamReaderBuilder {
    verify_crc: bool,
    filter: RecordFilter,
    batch_blocks: Option<usize>,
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
    pub fn new() -> Self {
        Self {
            verify_crc: true,
            filter: RecordFilter::all(),
            batch_blocks: None,
            threads: None,
            thread_pool: None,
            cancel_token: None,
            progress: None,
        }
    }

    /// Enables or disables BGZF CRC32 verification (default: `true`).
    pub fn verify_crc(mut self, verify: bool) -> Self {
        self.verify_crc = verify;
        self
    }

    /// Sets the 32-byte raw header [`RecordFilter`] pushed into batch decoding.
    pub fn filter(mut self, filter: RecordFilter) -> Self {
        self.filter = filter;
        self
    }

    /// Sets how many raw BGZF blocks are buffered per parallel decompression batch
    /// (defaults to `max(pool_threads * 2, 16)`).
    pub fn batch_blocks(mut self, batch_blocks: usize) -> Self {
        self.batch_blocks = Some(batch_blocks.max(1));
        self
    }

    /// Creates a private Rayon thread pool with `threads` workers for this reader.
    pub fn threads(mut self, threads: usize) -> Self {
        self.threads = Some(threads.max(1));
        self.thread_pool = None;
        self
    }

    /// Attaches a caller-managed shared [`rayon::ThreadPool`] to this reader.
    pub fn thread_pool(mut self, pool: Arc<rayon::ThreadPool>) -> Self {
        self.thread_pool = Some(pool);
        self.threads = None;
        self
    }

    /// Attaches a cooperative [`CancelToken`].
    pub fn cancel_token(mut self, token: CancelToken) -> Self {
        self.cancel_token = Some(token);
        self
    }

    /// Attaches a shared [`Progress`] counter.
    pub fn progress(mut self, progress: Arc<Progress>) -> Self {
        self.progress = Some(progress);
        self
    }

    /// Reads the BAM header from `reader` and constructs a pipelined [`StreamReader`].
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
        let batch_blocks = self.batch_blocks.unwrap_or_else(|| (n_threads * 2).max(16));

        let mut raw_frames = Vec::with_capacity(batch_blocks);
        let mut inflated_blocks = Vec::with_capacity(batch_blocks);
        for _ in 0..batch_blocks {
            raw_frames.push(Vec::with_capacity(32 * 1024));
            inflated_blocks.push(vec![0u8; MAX_BGZF_BLOCK_SIZE]);
        }

        Ok(StreamReader {
            inner: reader,
            header,
            verify_crc: self.verify_crc,
            filter: self.filter,
            batch_blocks,
            pool,
            cancel: self.cancel_token,
            progress: self.progress,
            raw_frames,
            frame_offsets: vec![0u64; batch_blocks],
            inflated_blocks,
            inflated_lens: vec![0usize; batch_blocks],
            tail_buf,
            batch_buf: Vec::with_capacity(batch_blocks * 16 * 1024),
            record_ranges: Vec::with_capacity(4096),
            record_cursor: 0,
            stream_coffset,
            eof_reached: false,
        })
    }
}

/// Pipelined multi-threaded BGZF streaming BAM reader for unseekable [`std::io::Read`] sources
/// (`stdin`, Unix pipes, sockets, compressed buffers).
///
/// Reads raw BGZF frames sequentially into batches, decompresses and CRC32-verifies batches in
/// parallel across Rayon, stitches cross-block records, applies [`RecordFilter`], and yields
/// records in strict stream order via either zero-copy callbacks or pull iterators.
pub struct StreamReader<R: Read> {
    inner: R,
    header: sam::Header,
    verify_crc: bool,
    filter: RecordFilter,
    batch_blocks: usize,
    pool: Option<Arc<rayon::ThreadPool>>,
    cancel: Option<CancelToken>,
    progress: Option<Arc<Progress>>,
    raw_frames: Vec<Vec<u8>>,
    frame_offsets: Vec<u64>,
    inflated_blocks: Vec<Vec<u8>>,
    inflated_lens: Vec<usize>,
    tail_buf: Vec<u8>,
    batch_buf: Vec<u8>,
    record_ranges: Vec<(usize, usize)>,
    record_cursor: usize,
    stream_coffset: u64,
    eof_reached: bool,
}

impl<R: Read> fmt::Debug for StreamReader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("StreamReader")
            .field("verify_crc", &self.verify_crc)
            .field("filter", &self.filter)
            .field("batch_blocks", &self.batch_blocks)
            .field("stream_coffset", &self.stream_coffset)
            .field("eof_reached", &self.eof_reached)
            .finish_non_exhaustive()
    }
}

impl StreamReader<std::io::Empty> {
    /// Returns a [`StreamReaderBuilder`] for custom CRC32, filter, thread pool, and batch sizing.
    pub fn builder() -> StreamReaderBuilder {
        StreamReaderBuilder::new()
    }
}

impl<R: Read> StreamReader<R> {
    /// Wraps any [`std::io::Read`] BAM stream, reads its header, and enables parallel batch inflate
    /// with CRC32 verification enabled (`true`).
    pub fn new(reader: R) -> io::Result<Self> {
        StreamReaderBuilder::new().build(reader)
    }

    /// Returns the parsed SAM header.
    #[inline]
    pub fn header(&self) -> &sam::Header {
        &self.header
    }

    /// Consumes the reader and returns the underlying stream.
    #[inline]
    pub fn into_inner(self) -> R {
        self.inner
    }

    #[inline]
    fn is_cancelled(&self) -> bool {
        self.cancel.as_ref().is_some_and(CancelToken::is_cancelled)
    }

    fn scan_batch_buf(&mut self) -> io::Result<(u64, u64)> {
        self.record_ranges.clear();
        self.record_cursor = 0;

        let filter = self.filter;
        let check_filter = !filter.is_noop();
        let total_len = self.batch_buf.len();
        let mut off = 0usize;
        let mut passed = 0u64;
        let mut filtered = 0u64;

        while total_len - off >= 4 {
            let bs = u32::from_le_bytes([
                self.batch_buf[off],
                self.batch_buf[off + 1],
                self.batch_buf[off + 2],
                self.batch_buf[off + 3],
            ]) as usize;
            if !(MIN_BAM_RECORD_SIZE..=MAX_SANE_BAM_RECORD_SIZE).contains(&bs) {
                if bs < MIN_BAM_RECORD_SIZE && off + 4 + bs <= total_len {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("BAM record length {bs} smaller than 32-byte header"),
                    ));
                }
                if bs > MAX_SANE_BAM_RECORD_SIZE {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("invalid BAM record block_size {bs}"),
                    ));
                }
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
            let rec_slice = &self.batch_buf[rec_start..rec_end];
            if rec_slice.len() < MIN_BAM_RECORD_SIZE {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!(
                        "BAM record length {} smaller than 32-byte header",
                        rec_slice.len()
                    ),
                ));
            }
            if check_filter && !filter.matches_raw_head_unchecked_len(rec_slice) {
                filtered += 1;
            } else {
                validate_bam_record_bounds_ge32(rec_slice)?;
                passed += 1;
                self.record_ranges.push((rec_start, rec_end));
            }
            off = rec_end;
        }

        if self.eof_reached && off < total_len {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record at end of stream",
            ));
        }

        self.tail_buf.clear();
        if off < total_len {
            self.tail_buf.extend_from_slice(&self.batch_buf[off..]);
        }

        Ok((passed, filtered))
    }

    fn fill_next_batch(&mut self) -> io::Result<bool> {
        while self.record_cursor >= self.record_ranges.len() {
            if self.eof_reached || self.is_cancelled() {
                return Ok(false);
            }

            let mut n_frames = 0usize;
            let mut batch_comp_bytes = 0u64;
            while n_frames < self.batch_blocks {
                let off = self.stream_coffset;
                if !read_bgzf_frame(&mut self.inner, &mut self.raw_frames[n_frames], off)? {
                    self.eof_reached = true;
                    break;
                }
                let flen = self.raw_frames[n_frames].len() as u64;
                self.frame_offsets[n_frames] = off;
                self.stream_coffset = self.stream_coffset.saturating_add(flen);
                batch_comp_bytes = batch_comp_bytes.saturating_add(flen);
                n_frames += 1;
            }

            if n_frames == 0 {
                if self.tail_buf.is_empty() {
                    return Ok(false);
                }
                self.batch_buf.clear();
                self.batch_buf.append(&mut self.tail_buf);
                let (passed, filtered) = self.scan_batch_buf()?;
                if let Some(p) = &self.progress
                    && (passed | filtered) != 0
                {
                    p.add_batch(0, 0, 0, 0, passed, filtered);
                }
                return Ok(self.record_cursor < self.record_ranges.len());
            }

            let verify_crc = self.verify_crc;
            let raw_frames = &self.raw_frames[..n_frames];
            let offsets = &self.frame_offsets[..n_frames];
            let inflated = &mut self.inflated_blocks[..n_frames];
            let lens = &mut self.inflated_lens[..n_frames];
            let mut work = || {
                raw_frames
                    .par_iter()
                    .zip(offsets.par_iter())
                    .zip(inflated.par_iter_mut())
                    .zip(lens.par_iter_mut())
                    .try_for_each_init(
                        Decompressor::new,
                        |decomp, (((frame, &coffset), dst), out_len)| -> io::Result<()> {
                            let (_bt, isize) =
                                inflate_bgzf_slice(frame, coffset, decomp, dst, verify_crc)?;
                            *out_len = isize;
                            Ok(())
                        },
                    )
            };
            match self.pool.as_deref() {
                Some(pool) => pool.install(work)?,
                None => work()?,
            }

            let mut batch_uncomp_bytes = 0u64;
            for &l in &self.inflated_lens[..n_frames] {
                batch_uncomp_bytes = batch_uncomp_bytes.saturating_add(l as u64);
            }

            self.batch_buf.clear();
            self.batch_buf
                .reserve(self.tail_buf.len() + batch_uncomp_bytes as usize);
            self.batch_buf.extend_from_slice(&self.tail_buf);
            self.tail_buf.clear();
            for i in 0..n_frames {
                let len = self.inflated_lens[i];
                if len > 0 {
                    self.batch_buf
                        .extend_from_slice(&self.inflated_blocks[i][..len]);
                }
            }

            let (passed, filtered) = self.scan_batch_buf()?;
            if let Some(p) = &self.progress {
                p.add_batch(
                    batch_comp_bytes,
                    batch_uncomp_bytes,
                    n_frames as u64,
                    0,
                    passed,
                    filtered,
                );
            }
        }
        Ok(true)
    }

    /// Streams every matching record in strict file order, passing both raw validated BAM bytes
    /// (for 1-copy [`RawRecord`] or zero-decode forwarding) and zero-copy [`RecordRef`].
    pub fn for_each_raw_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(&[u8], RecordRef<'_>) -> io::Result<()>,
    {
        loop {
            while self.record_cursor < self.record_ranges.len() {
                if self.is_cancelled() {
                    return Ok(());
                }
                let (s, e) = self.record_ranges[self.record_cursor];
                self.record_cursor += 1;
                let raw = &self.batch_buf[s..e];
                let rec = RecordRef::new(raw).ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "BAM record shorter than 32 bytes",
                    )
                })?;
                f(raw, rec)?;
            }
            if !self.fill_next_batch()? {
                break;
            }
        }
        Ok(())
    }

    /// Streams every matching [`RecordRef`] in strict file order.
    pub fn for_each_record<F>(&mut self, mut f: F) -> io::Result<()>
    where
        F: FnMut(RecordRef<'_>) -> io::Result<()>,
    {
        self.for_each_raw_record(|_, rec| f(rec))
    }

    #[inline]
    fn next_validated_slice(&mut self) -> io::Result<Option<&[u8]>> {
        if self.record_cursor >= self.record_ranges.len() && !self.fill_next_batch()? {
            return Ok(None);
        }
        if self.is_cancelled() {
            return Ok(None);
        }
        let (s, e) = self.record_ranges[self.record_cursor];
        self.record_cursor += 1;
        Ok(Some(&self.batch_buf[s..e]))
    }

    /// Pulls the next matching validated BAM record into `dst` (reusing `dst`'s allocation).
    /// Returns `Ok(false)` at EOF or cancellation.
    pub fn next_raw_record_into(&mut self, dst: &mut RawRecord) -> io::Result<bool> {
        let Some(slice) = self.next_validated_slice()? else {
            return Ok(false);
        };
        dst.copy_from_validated_slice(slice);
        Ok(true)
    }

    /// Pulls the next matching record into `dst` (reusing `dst`'s buffer).
    /// Returns `Ok(false)` at EOF or cancellation.
    pub fn next_bam_record(&mut self, dst: &mut Record) -> io::Result<bool> {
        let Some(slice) = self.next_validated_slice()? else {
            return Ok(false);
        };
        raw_bytes_into_bam_record(slice, dst)?;
        Ok(true)
    }

    /// Returns a pull-based iterator over owned [`RawRecord`]s.
    pub fn raw_records(&mut self) -> StreamRawRecords<'_, R> {
        StreamRawRecords { reader: self }
    }

    /// Returns a pull-based iterator over owned [`noodles_bam::Record`]s.
    pub fn records(&mut self) -> StreamBamRecords<'_, R> {
        StreamBamRecords { reader: self }
    }
}

/// Iterator over owned [`RawRecord`]s produced by [`StreamReader::raw_records`].
pub struct StreamRawRecords<'a, R: Read> {
    reader: &'a mut StreamReader<R>,
}

impl<R: Read> Iterator for StreamRawRecords<'_, R> {
    type Item = io::Result<RawRecord>;

    fn next(&mut self) -> Option<Self::Item> {
        match self.reader.next_validated_slice() {
            Ok(Some(slice)) => Some(Ok(RawRecord::from_validated_slice(slice))),
            Ok(None) => None,
            Err(e) => Some(Err(e)),
        }
    }
}

/// Iterator over owned [`noodles_bam::Record`]s produced by [`StreamReader::records`].
pub struct StreamBamRecords<'a, R: Read> {
    reader: &'a mut StreamReader<R>,
}

impl<R: Read> Iterator for StreamBamRecords<'_, R> {
    type Item = io::Result<Record>;

    fn next(&mut self) -> Option<Self::Item> {
        let mut rec = Record::default();
        match self.reader.next_bam_record(&mut rec) {
            Ok(true) => Some(Ok(rec)),
            Ok(false) => None,
            Err(e) => Some(Err(e)),
        }
    }
}
