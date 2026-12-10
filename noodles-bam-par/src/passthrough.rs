//! BGZF block packing for `par_filter_to_writer` / `par_query_to_writer`, with compressed-block
//! pass-through.
//!
//! # Pass-through invariants
//!
//! The packer receives the kept records of one task in input order, each with its extent in the
//! input ([`RecExt`]): the block holding its first byte, the offset there, the blocks entered
//! while reading the rest, and the offset where it ends. An input block is copied verbatim when
//! its *entire* uncompressed payload is output contiguously and in order, i.e. every record with
//! bytes in the block was kept and the records tile it without a gap. Records may straddle block
//! edges, so coverage is tracked per block, and a decision can need a later record (the one that
//! ends the block), so nothing is committed early:
//!
//! 1. Output bytes are never emitted before they are final. Record bytes are appended to the
//!    pending buffer `uncomp` and deflated only once 65,280 of them lie *before the mark*.
//! 2. The mark is a position in `uncomp` marking the start of an input block `B` whose bytes from
//!    offset 0 are all in `uncomp[mark..]`: every record since `B`'s start was kept and
//!    contiguous. `mark_next` is the input position the next record must start at to continue it.
//!    So `uncomp.len() - mark == mark_next.offset` always holds while the mark is live, and a
//!    record that does not start at `mark_next` (a rejected or de-duplicated record, a range
//!    jump, a chunk start) drops the mark. The bytes stay pending and are compressed normally.
//! 3. When a record completes `B` (it ends at `B`'s end, or continues into the next block) and the
//!    mark is live, `uncomp[mark..]` is exactly `B`'s payload: the pending bytes before the mark
//!    are flushed as (short) BGZF blocks, `uncomp[mark..]` is discarded and `B`'s compressed
//!    frame is appended instead. Blocks wholly inside a straddling record are copied the same
//!    way without ever being staged.
//! 4. A copy happens only if the frame read back matches what the scan inflated and CRC-checked
//!    (same length, `ISIZE` and `CRC32`), is a canonical 18-byte-header BGZF frame, and the block
//!    is neither tiny nor above the writer's 65,280-byte block size (otherwise its bytes are
//!    simply compressed with the rest). Empty blocks are never copied. At most one short block is created per copied run, at each end of the run.
//! 5. `comp_out` is only handed to the writer when the task completes, so an error or a
//!    cancellation discards everything, including copies. The same record seen twice (two targets
//!    of a region task) is written plainly the second time.

use std::{
    io,
    sync::{Arc, Mutex, PoisonError},
};

use libdeflater::CompressionLvl;

use crate::{
    block_stream::{BlockInfo, RecExt},
    writer::{MAX_BGZF_UNCOMPRESSED_SIZE, compress_bgzf_block, with_compressor},
};

/// Input blocks with fewer uncompressed bytes than this are recompressed, not copied: copying
/// would keep (and amplify) a tiny-block layout.
pub(crate) const MIN_COPY_ISIZE: usize = 16 * 1024;

/// A small pool of output buffers recycled between the producers (which fill them) and the
/// consumer (which writes them out), so a task result does not allocate a fresh `Vec` per chunk.
pub(crate) struct BufPool {
    free: Mutex<Vec<Vec<u8>>>,
    cap: usize,
}

impl BufPool {
    pub(crate) fn new(cap: usize) -> Self {
        Self {
            free: Mutex::new(Vec::new()),
            cap,
        }
    }

    pub(crate) fn take(&self) -> Vec<u8> {
        self.free
            .lock()
            .unwrap_or_else(PoisonError::into_inner)
            .pop()
            .unwrap_or_default()
    }

    pub(crate) fn give(&self, mut buf: Vec<u8>) {
        // A buffer grown by a giant chunk is not worth pinning.
        if buf.capacity() > 16 << 20 {
            return;
        }
        buf.clear();
        let mut free = self.free.lock().unwrap_or_else(PoisonError::into_inner);
        if free.len() < self.cap {
            free.push(buf);
        }
    }
}

/// Packs the kept records of one task into BGZF blocks (see the module docs).
pub(crate) struct BamBlockPacker {
    level: u32,
    lvl: CompressionLvl,
    pass: bool,
    pool: Arc<BufPool>,
    /// Pending uncompressed bytes; `uncomp[..head]` has already been deflated.
    uncomp: Vec<u8>,
    head: usize,
    /// See the module docs (invariant 2).
    mark: Option<usize>,
    mark_next: (u64, usize),
    /// Input start of the last kept record (to spot a record kept twice).
    last_start: (u64, usize),
    scratch: Vec<u8>,
    frame: Vec<u8>,
    copied: u64,
}

impl BamBlockPacker {
    pub(crate) fn new(level: u32, lvl: CompressionLvl, pass: bool, pool: Arc<BufPool>) -> Self {
        Self {
            level,
            lvl,
            pass,
            pool,
            uncomp: Vec::with_capacity(2 * MAX_BGZF_UNCOMPRESSED_SIZE + 4096),
            head: 0,
            mark: None,
            mark_next: (0, 0),
            last_start: (u64::MAX, 0),
            scratch: Vec::new(),
            frame: Vec::new(),
            copied: 0,
        }
    }

    /// Starts a task: resets the state and returns an (empty) output buffer.
    pub(crate) fn begin_chunk(&mut self) -> Vec<u8> {
        self.uncomp.clear();
        self.head = 0;
        self.mark = None;
        self.last_start = (u64::MAX, 0);
        self.copied = 0;
        self.pool.take()
    }

    /// Compresses `uncomp[head..end]` into `out` (blocks of at most 65,280 bytes).
    fn deflate_range(&mut self, end: usize, out: &mut Vec<u8>) -> io::Result<()> {
        while self.head < end {
            let stop = end.min(self.head + MAX_BGZF_UNCOMPRESSED_SIZE);
            let chunk = &self.uncomp[self.head..stop];
            let scratch = &mut self.scratch;
            let n = with_compressor(self.level, self.lvl, |c| {
                compress_bgzf_block(c, chunk, scratch)
            })?;
            out.extend_from_slice(&self.scratch[..n]);
            self.head = stop;
        }
        Ok(())
    }

    /// Deflates every full block that lies before the mark (or before the end without a mark).
    fn drain_full(&mut self, out: &mut Vec<u8>) -> io::Result<()> {
        let limit = self.mark.unwrap_or(self.uncomp.len());
        let full = (limit - self.head) / MAX_BGZF_UNCOMPRESSED_SIZE * MAX_BGZF_UNCOMPRESSED_SIZE;
        if full > 0 {
            self.deflate_range(self.head + full, out)?;
        }
        // Reclaim the consumed prefix lazily (a memmove of at most the unconsumed tail).
        if self.head == self.uncomp.len() && self.mark.is_none() {
            self.uncomp.clear();
            self.head = 0;
        } else if self.head >= 2 * MAX_BGZF_UNCOMPRESSED_SIZE {
            self.uncomp.drain(..self.head);
            if let Some(m) = &mut self.mark {
                *m -= self.head;
            }
            self.head = 0;
        }
        Ok(())
    }

    /// Appends bytes `a..b` of the record image `len4 ++ raw` to the pending buffer.
    fn push_range(
        &mut self,
        len4: &[u8; 4],
        raw: &[u8],
        a: usize,
        b: usize,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        if a < 4 {
            self.uncomp.extend_from_slice(&len4[a..b.min(4)]);
        }
        if b > 4 {
            self.uncomp.extend_from_slice(&raw[a.max(4) - 4..b - 4]);
        }
        self.drain_full(out)
    }

    /// Plain (recompress) path: appends one record.
    pub(crate) fn push_raw(&mut self, raw: &[u8], out: &mut Vec<u8>) -> io::Result<()> {
        let len4 = record_len4(raw)?;
        self.uncomp.extend_from_slice(&len4);
        self.uncomp.extend_from_slice(raw);
        self.drain_full(out)
    }

    /// Keeps one record, copying whole input blocks it completes when possible.
    pub(crate) fn keep(
        &mut self,
        raw: &[u8],
        ext: &RecExt<'_>,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        let len4 = record_len4(raw)?;
        let total = 4 + raw.len();
        let start = (ext.first.coffset, ext.start_u);
        let dup = start == self.last_start;
        self.last_start = start;
        if !self.pass || dup || !extent_matches(ext, total) {
            self.mark = None;
            return self.push_range(&len4, raw, 0, total, out);
        }
        // Continue the live mark only if this record starts exactly where it left off.
        if ext.start_u == 0 {
            self.mark = Some(self.uncomp.len());
        } else if self.mark.is_none() || self.mark_next != start {
            self.mark = None;
        }

        if ext.tail.is_empty() {
            self.push_range(&len4, raw, 0, total, out)?;
            if ext.end_u == ext.first.isize {
                self.complete_block(&ext.first, ext, out)?;
            } else if self.mark.is_some() {
                self.mark_next = (ext.first.coffset, ext.end_u);
            }
            return Ok(());
        }

        // Straddling record: the rest of the first block, the blocks wholly inside the record,
        // and a (possibly partial) last block.
        let seg0 = ext.first.isize - ext.start_u;
        self.push_range(&len4, raw, 0, seg0, out)?;
        self.complete_block(&ext.first, ext, out)?;
        let mut off = seg0;
        let last = ext.tail.len() - 1;
        for (i, b) in ext.tail.iter().enumerate() {
            if b.isize == 0 {
                continue;
            }
            if i < last || ext.end_u == b.isize {
                // Wholly inside the record.
                if !self.try_copy(b, ext, out)? {
                    self.push_range(&len4, raw, off, off + b.isize, out)?;
                }
                off += b.isize;
            } else {
                self.mark = Some(self.uncomp.len());
                self.mark_next = (b.coffset, ext.end_u);
                self.push_range(&len4, raw, off, off + ext.end_u, out)?;
                off += ext.end_u;
            }
        }
        debug_assert_eq!(off, total);
        Ok(())
    }

    /// The record just pushed completed block `b`: copy it if the mark says all of it is pending.
    fn complete_block(
        &mut self,
        b: &BlockInfo,
        ext: &RecExt<'_>,
        out: &mut Vec<u8>,
    ) -> io::Result<()> {
        if self.mark.is_some() && !self.try_copy(b, ext, out)? {
            self.mark = None;
        }
        Ok(())
    }

    /// Replaces the pending bytes of block `b` (everything after the mark, if any) by its
    /// compressed frame. Returns `false` (nothing changed except possibly the mark) if `b` must
    /// be recompressed instead.
    fn try_copy(&mut self, b: &BlockInfo, ext: &RecExt<'_>, out: &mut Vec<u8>) -> io::Result<bool> {
        if !self.pass || !(MIN_COPY_ISIZE..=MAX_BGZF_UNCOMPRESSED_SIZE).contains(&b.isize) {
            self.mark = None;
            return Ok(false);
        }
        let end = match self.mark {
            // The pending bytes after the mark must be exactly this block.
            Some(m) if self.uncomp.len() - m == b.isize => m,
            Some(_) => {
                self.mark = None;
                return Ok(false);
            }
            None => self.uncomp.len(),
        };
        ext.comp.read_block(b, &mut self.frame)?;
        if !is_plain_frame(&self.frame, b) {
            self.mark = None;
            return Ok(false);
        }
        self.deflate_range(end, out)?;
        self.uncomp.clear();
        self.head = 0;
        self.mark = None;
        out.extend_from_slice(&self.frame);
        self.copied += 1;
        Ok(true)
    }

    /// Ends a task: flushes the pending bytes (a short last block) and returns the number of
    /// input blocks copied.
    pub(crate) fn finish_chunk(&mut self, out: &mut Vec<u8>) -> io::Result<u64> {
        self.mark = None;
        let end = self.uncomp.len();
        self.deflate_range(end, out)?;
        self.uncomp.clear();
        self.head = 0;
        Ok(self.copied)
    }
}

#[inline]
fn record_len4(raw: &[u8]) -> io::Result<[u8; 4]> {
    u32::try_from(raw.len())
        .map(u32::to_le_bytes)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "BAM record exceeds u32::MAX"))
}

/// Whether the extent is consistent with a record image of `total` bytes (a safety net: the scan
/// guarantees it).
fn extent_matches(ext: &RecExt<'_>, total: usize) -> bool {
    if ext.tail.is_empty() {
        return ext.end_u >= ext.start_u
            && ext.end_u <= ext.first.isize
            && ext.end_u - ext.start_u == total;
    }
    if ext.start_u > ext.first.isize {
        return false;
    }
    let last = ext.tail.len() - 1;
    let mid: usize = ext.tail[..last].iter().map(|b| b.isize).sum();
    ext.end_u <= ext.tail[last].isize && (ext.first.isize - ext.start_u) + mid + ext.end_u == total
}

/// Whether `frame` is a canonical BGZF frame (18-byte header with the `BC` subfield) for block
/// `b`, identical in length, `ISIZE` and `CRC32` to what the scan inflated.
fn is_plain_frame(frame: &[u8], b: &BlockInfo) -> bool {
    let n = frame.len();
    if b.isize == 0 || n != b.comp_len as usize || !(26..=65_536).contains(&n) {
        return false;
    }
    let header_ok = frame[..4] == [0x1f, 0x8b, 0x08, 0x04]
        && frame[10..16] == [0x06, 0x00, b'B', b'C', 0x02, 0x00]
        && usize::from(u16::from_le_bytes([frame[16], frame[17]])) + 1 == n;
    let crc = u32::from_le_bytes([frame[n - 8], frame[n - 7], frame[n - 6], frame[n - 5]]);
    let isize = u32::from_le_bytes([frame[n - 4], frame[n - 3], frame[n - 2], frame[n - 1]]);
    header_ok && crc == b.crc && isize as usize == b.isize
}
