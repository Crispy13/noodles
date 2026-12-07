//! Streaming per-base column pileup (`pysam`/`htslib`-style) parallelized across byte-weighted windows.

use std::{io, iter::FusedIterator, ops::Range};

use noodles_bam::RecordRef;
use noodles_core::Position;

use crate::{
    RawRecord,
    block_stream::BlockStream,
    ext::RecordRefExt,
    planner::{RegionTask, TargetRegion, WindowTask},
    reader::{WindowRecordStream, stream_task_raw_records},
};

const BAM_BASE_LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

const SEG_FLAG_DEL: u8 = 1 << 0;
const SEG_FLAG_REFSKIP: u8 = 1 << 1;
const SEG_FLAG_HEAD: u8 = 1 << 2;
const SEG_FLAG_TAIL: u8 = 1 << 3;
const SEG_FLAG_HAS_QUERY_POS: u8 = 1 << 4;
const SEG_INDEL_SHIFT: u8 = 6;
const SEG_INDEL_MASK: u8 = 0b11 << SEG_INDEL_SHIFT;

const INDEL_NONE: u8 = 0;
const INDEL_INS: u8 = 1;
const INDEL_DEL: u8 = 2;

#[inline(always)]
fn decode_bam_base(raw_seq: &[u8], idx: usize) -> u8 {
    let byte = raw_seq[idx >> 1];
    let nib = if (idx & 1) == 0 {
        byte >> 4
    } else {
        byte & 0x0F
    };
    BAM_BASE_LUT[usize::from(nib)]
}

/// Configuration for [`ParallelReader::pileup`](crate::ParallelReader::pileup),
/// [`ParallelReader::par_pileup_with`](crate::ParallelReader::par_pileup_with), and
/// [`ParallelReader::par_pileup_windows`](crate::ParallelReader::par_pileup_windows).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PileupConfig {
    /// Maximum active overlapping reads kept at any column (default: `8_000`, matching `samtools`/`pysam`).
    pub max_depth: usize,
    /// Minimum Phred base quality required for aligned bases (`M`/`=`/`X`); deletions and ref-skips
    /// are unaffected (default: `0`).
    pub min_base_quality: u8,
    /// Skip columns with zero depth (default: `true`, matching `pysam.pileup`).
    pub skip_empty: bool,
}

impl Default for PileupConfig {
    fn default() -> Self {
        Self {
            max_depth: 8_000,
            min_base_quality: 0,
            skip_empty: true,
        }
    }
}

impl PileupConfig {
    /// Returns a copy with `max_depth` set.
    #[inline]
    pub const fn with_max_depth(mut self, max_depth: usize) -> Self {
        self.max_depth = max_depth;
        self
    }

    /// Returns a copy with `min_base_quality` set.
    #[inline]
    pub const fn with_min_base_quality(mut self, min_base_quality: u8) -> Self {
        self.min_base_quality = min_base_quality;
        self
    }

    /// Returns a copy with `skip_empty` set.
    #[inline]
    pub const fn with_skip_empty(mut self, skip_empty: bool) -> Self {
        self.skip_empty = skip_empty;
        self
    }
}

/// Indel event immediately following a [`PileupSegment`]'s current column.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Indel {
    /// No indel immediately follows this column.
    None,
    /// Insertion of `usize` query bases immediately following this column.
    Insertion(usize),
    /// Deletion of `usize` reference bases starting at `pos + 1`.
    Deletion(usize),
}

/// Read-only view of all reads covering one reference position.
pub struct PileupColumn<'a> {
    reference_sequence_id: usize,
    position: Position,
    active: &'a [ActiveRead],
    entries: &'a [SegmentEntry],
}

impl<'a> PileupColumn<'a> {
    #[inline]
    pub(crate) fn empty(reference_sequence_id: usize, position: Position) -> Self {
        Self {
            reference_sequence_id,
            position,
            active: &[],
            entries: &[],
        }
    }

    /// Returns the reference sequence ID (`tid`) in the BAM header.
    #[inline]
    pub fn reference_sequence_id(&self) -> usize {
        self.reference_sequence_id
    }

    /// Returns the 1-based genomic [`Position`] of this column.
    #[inline]
    pub fn position(&self) -> Position {
        self.position
    }

    /// Returns the 1-based genomic coordinate of this column (`position().get()`).
    #[inline]
    pub fn pos(&self) -> usize {
        self.position.get()
    }

    /// Returns total active segments at this position (including deletions/ref-skips, matching `pysam`).
    #[inline]
    pub fn depth(&self) -> usize {
        self.entries.len()
    }

    /// Returns the number of aligned base segments (`!is_del && !is_refskip`, matching `par_depth`).
    #[inline]
    pub fn aligned_depth(&self) -> usize {
        self.entries
            .iter()
            .filter(|e| (e.flags & (SEG_FLAG_DEL | SEG_FLAG_REFSKIP)) == 0)
            .count()
    }

    /// Returns `true` if no segments cover this column.
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Iterates over all [`PileupSegment`] entries at this position in genomic/file order.
    #[inline]
    pub fn segments(&self) -> PileupSegments<'a> {
        PileupSegments {
            active: self.active,
            entries: self.entries.iter(),
        }
    }

    /// Returns the `index`-th [`PileupSegment`], if in bounds.
    #[inline]
    pub fn get(&self, index: usize) -> Option<PileupSegment<'a>> {
        self.entries.get(index).map(|entry| PileupSegment {
            active: self.active,
            entry,
        })
    }
}

/// Exact-size iterator over [`PileupSegment`]s in a [`PileupColumn`].
pub struct PileupSegments<'a> {
    active: &'a [ActiveRead],
    entries: std::slice::Iter<'a, SegmentEntry>,
}

impl<'a> Iterator for PileupSegments<'a> {
    type Item = PileupSegment<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        self.entries.next().map(|entry| PileupSegment {
            active: self.active,
            entry,
        })
    }

    #[inline]
    fn size_hint(&self) -> (usize, Option<usize>) {
        self.entries.size_hint()
    }
}

impl ExactSizeIterator for PileupSegments<'_> {}

impl DoubleEndedIterator for PileupSegments<'_> {
    #[inline]
    fn next_back(&mut self) -> Option<Self::Item> {
        self.entries.next_back().map(|entry| PileupSegment {
            active: self.active,
            entry,
        })
    }
}

impl FusedIterator for PileupSegments<'_> {}

/// Single read overlapping a [`PileupColumn`].
#[derive(Clone, Copy)]
pub struct PileupSegment<'a> {
    active: &'a [ActiveRead],
    entry: &'a SegmentEntry,
}

impl<'a> PileupSegment<'a> {
    /// Returns the raw zero-copy [`RecordRef`] view for this read.
    #[inline]
    pub fn record(&self) -> RecordRef<'a> {
        self.raw_record().as_record_ref()
    }

    /// Returns the underlying reusable [`RawRecord`] storage for this read.
    #[inline]
    pub fn raw_record(&self) -> &'a RawRecord {
        &self.active[self.entry.active_idx as usize].raw
    }

    /// Returns the 0-based read coordinate at this column (`None` for deletions and ref-skips).
    #[inline]
    pub fn query_pos(&self) -> Option<usize> {
        if (self.entry.flags & SEG_FLAG_HAS_QUERY_POS) != 0 {
            Some(self.entry.query_pos as usize)
        } else {
            None
        }
    }

    /// Returns the uppercase ASCII base (`A`/`C`/`G`/`T`/`N`/`=`/...) at this position, or `None`
    /// if this segment is a deletion, ref-skip, or has empty (`*`) sequence.
    #[inline(always)]
    pub fn base(&self) -> Option<u8> {
        (self.entry.base != 0).then_some(self.entry.base)
    }

    /// Returns the Phred base quality (`0..=93`) at this position, or `None` if deletion, ref-skip,
    /// missing quality (`0xFF`), or empty (`*`) sequence.
    #[inline(always)]
    pub fn qual(&self) -> Option<u8> {
        (self.entry.qual != 0xFF).then_some(self.entry.qual)
    }

    /// Returns `true` if the read has a deletion (`D`) at this column.
    #[inline]
    pub fn is_del(&self) -> bool {
        (self.entry.flags & SEG_FLAG_DEL) != 0
    }

    /// Returns `true` if the read has a reference skip (`N`) at this column.
    #[inline]
    pub fn is_refskip(&self) -> bool {
        (self.entry.flags & SEG_FLAG_REFSKIP) != 0
    }

    /// Returns `true` if this column is the first reference base of this read alignment.
    #[inline]
    pub fn is_head(&self) -> bool {
        (self.entry.flags & SEG_FLAG_HEAD) != 0
    }

    /// Returns `true` if this column is the last reference base of this read alignment.
    #[inline]
    pub fn is_tail(&self) -> bool {
        (self.entry.flags & SEG_FLAG_TAIL) != 0
    }

    /// Returns any insertion or deletion immediately following this column (matches `htslib`/`pysam`).
    #[inline]
    pub fn indel(&self) -> Indel {
        match (self.entry.flags & SEG_INDEL_MASK) >> SEG_INDEL_SHIFT {
            INDEL_INS => Indel::Insertion(self.entry.indel_len as usize),
            INDEL_DEL => Indel::Deletion(self.entry.indel_len as usize),
            _ => Indel::None,
        }
    }

    /// Returns the 0-based read coordinate slice for inserted bases when [`Self::indel`] is
    /// [`Indel::Insertion`].
    #[inline]
    pub fn insertion_query_range(&self) -> Option<Range<usize>> {
        if ((self.entry.flags & SEG_INDEL_MASK) >> SEG_INDEL_SHIFT) != INDEL_INS {
            return None;
        }
        let start = if (self.entry.flags & SEG_FLAG_HAS_QUERY_POS) != 0 {
            (self.entry.query_pos as usize).saturating_add(1)
        } else {
            self.entry.query_pos as usize
        };
        let end = start.saturating_add(self.entry.indel_len as usize);
        let l_seq = self.active[self.entry.active_idx as usize].l_seq as usize;
        (end <= l_seq).then_some(start..end)
    }

    /// Appends decoded uppercase ASCII inserted bases into `out`, returning `true` if an insertion
    /// with valid sequence bases was written.
    #[inline]
    pub fn write_inserted_bases(&self, out: &mut Vec<u8>) -> bool {
        let Some(range) = self.insertion_query_range() else {
            return false;
        };
        let ar = &self.active[self.entry.active_idx as usize];
        let raw_bytes = ar.raw.as_bytes();
        let seq_raw = &raw_bytes[ar.seq_start as usize..ar.qual_start as usize];
        out.reserve(range.len());
        for idx in range {
            out.push(decode_bam_base(seq_raw, idx));
        }
        true
    }
}

#[derive(Clone, Copy)]
pub(crate) struct SegmentEntry {
    active_idx: u32,
    query_pos: u32,
    indel_len: u32,
    flags: u8, // bits 0..4: DEL, REFSKIP, HEAD, TAIL, HAS_QUERY_POS; bits 6..7: indel_kind
    base: u8,  // 0 = None, else uppercase ASCII base
    qual: u8,  // 0xFF = None, else Phred 0..=93
    _pad: u8,
}

const _: () = assert!(std::mem::size_of::<SegmentEntry>() == 16);

pub(crate) struct ActiveRead {
    raw: RawRecord,
    align_start: usize,
    align_end: usize,
    cigar_start: u32,
    n_cigar_op: u32,
    seq_start: u32,
    qual_start: u32,
    l_seq: u32,
    next_op_idx: u32,
    op_ref_start: usize,
    op_ref_end: usize,
    op_query_start: u32,
    op_code: u8,
    next_indel_kind: u8,
    next_indel_len: u32,
    next_ins_qstart: u32,
    next_ref_pos: usize,
    next_query_pos: u32,
}

impl ActiveRead {
    fn from_raw(
        raw: RawRecord,
        align_start: usize,
        align_end: usize,
        target_pos: usize,
    ) -> io::Result<Result<Self, RawRecord>> {
        let bytes = raw.as_bytes();
        let l_read_name = usize::from(bytes[8]);
        let n_cigar_op = usize::from(u16::from_le_bytes([bytes[12], bytes[13]]));
        let l_seq = u32::from_le_bytes([bytes[16], bytes[17], bytes[18], bytes[19]]) as usize;
        let cigar_start = 32 + l_read_name;
        let seq_start = cigar_start + n_cigar_op * 4;
        let qual_start = seq_start + l_seq.div_ceil(2);

        if n_cigar_op == 0 {
            return Ok(Err(raw));
        }

        let mut ar = Self {
            raw,
            align_start,
            align_end,
            cigar_start: cigar_start as u32,
            n_cigar_op: n_cigar_op as u32,
            seq_start: seq_start as u32,
            qual_start: qual_start as u32,
            l_seq: l_seq as u32,
            next_op_idx: 0,
            op_ref_start: 0,
            op_ref_end: 0,
            op_query_start: 0,
            op_code: 0,
            next_indel_kind: INDEL_NONE,
            next_indel_len: 0,
            next_ins_qstart: 0,
            next_ref_pos: align_start,
            next_query_pos: 0,
        };

        if !ar.advance_to_pos(target_pos)? {
            return Ok(Err(ar.raw));
        }
        Ok(Ok(ar))
    }

    #[inline(always)]
    fn cigar_op_at(&self, op_idx: usize) -> (u8, usize) {
        let off = self.cigar_start as usize + op_idx * 4;
        let b = self.raw.as_bytes();
        let word = u32::from_le_bytes([b[off], b[off + 1], b[off + 2], b[off + 3]]);
        ((word & 0x0F) as u8, (word >> 4) as usize)
    }

    fn advance_to_pos(&mut self, target_pos: usize) -> io::Result<bool> {
        let mut op_idx = self.next_op_idx as usize;
        let mut ref_pos = self.next_ref_pos;
        let mut q_pos = self.next_query_pos as usize;
        let n_cigar_op = self.n_cigar_op as usize;

        while op_idx < n_cigar_op {
            let (code, len) = self.cigar_op_at(op_idx);
            if code > 8 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM CIGAR op code {code}"),
                ));
            }
            op_idx += 1;

            match code {
                // Reference- and query-consuming (`M`, `=`, `X`).
                0 | 7 | 8 => {
                    if len == 0 {
                        continue;
                    }
                    let op_end = ref_pos.saturating_add(len - 1);
                    let q_end = q_pos.saturating_add(len);
                    let r_next = ref_pos.saturating_add(len);
                    if target_pos <= op_end {
                        self.op_ref_start = ref_pos;
                        self.op_ref_end = op_end;
                        self.op_query_start = q_pos as u32;
                        self.op_code = code;
                        self.next_op_idx = op_idx as u32;
                        self.next_ref_pos = r_next;
                        self.next_query_pos = q_end as u32;
                        let (ik, il) = self.peek_next_indel(op_idx)?;
                        self.next_indel_kind = ik;
                        self.next_indel_len = il;
                        self.next_ins_qstart = q_end as u32;
                        return Ok(true);
                    }
                    ref_pos = r_next;
                    q_pos = q_end;
                }
                // Reference-consuming only (`D`, `N`).
                2 | 3 => {
                    if len == 0 {
                        continue;
                    }
                    let op_end = ref_pos.saturating_add(len - 1);
                    let r_next = ref_pos.saturating_add(len);
                    if target_pos <= op_end {
                        self.op_ref_start = ref_pos;
                        self.op_ref_end = op_end;
                        self.op_query_start = q_pos as u32;
                        self.op_code = code;
                        self.next_op_idx = op_idx as u32;
                        self.next_ref_pos = r_next;
                        self.next_query_pos = q_pos as u32;
                        let (ik, il) = if code == 2 {
                            self.peek_next_indel(op_idx)?
                        } else {
                            (INDEL_NONE, 0)
                        };
                        self.next_indel_kind = ik;
                        self.next_indel_len = il;
                        self.next_ins_qstart = q_pos as u32;
                        return Ok(true);
                    }
                    ref_pos = r_next;
                }
                // Query-consuming only (`I`, `S`).
                1 | 4 => {
                    q_pos = q_pos.saturating_add(len);
                }
                // Consumes neither (`H`, `P`).
                _ => {}
            }
        }

        self.next_op_idx = op_idx as u32;
        self.next_ref_pos = ref_pos;
        self.next_query_pos = q_pos as u32;
        Ok(false)
    }

    fn peek_next_indel(&self, mut op_idx: usize) -> io::Result<(u8, u32)> {
        let n_cigar_op = self.n_cigar_op as usize;
        while op_idx < n_cigar_op {
            let (code, len) = self.cigar_op_at(op_idx);
            if code > 8 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM CIGAR op code {code}"),
                ));
            }
            op_idx += 1;
            if len == 0 || code == 6 {
                // Skip zero-length and Padding (`P`) ops.
                continue;
            }
            return Ok(match code {
                1 => (INDEL_INS, len as u32),
                2 => (INDEL_DEL, len as u32),
                _ => (INDEL_NONE, 0),
            });
        }
        Ok((INDEL_NONE, 0))
    }

    #[inline(always)]
    fn segment_at(
        &mut self,
        active_idx: u32,
        pos: usize,
        min_base_quality: u8,
    ) -> io::Result<Option<SegmentEntry>> {
        if pos > self.op_ref_end && !self.advance_to_pos(pos)? {
            return Ok(None);
        }
        if pos < self.op_ref_start || pos > self.op_ref_end {
            return Ok(None);
        }

        let mut flags = 0u8;
        if pos == self.align_start {
            flags |= SEG_FLAG_HEAD;
        }
        if pos == self.align_end {
            flags |= SEG_FLAG_TAIL;
        }

        let (indel_kind, indel_len) = if pos == self.op_ref_end {
            (self.next_indel_kind, self.next_indel_len)
        } else {
            (INDEL_NONE, 0)
        };
        flags |= (indel_kind & 0b11) << SEG_INDEL_SHIFT;

        if self.op_code == 2 || self.op_code == 3 {
            flags |= if self.op_code == 2 {
                SEG_FLAG_DEL
            } else {
                SEG_FLAG_REFSKIP
            };
            return Ok(Some(SegmentEntry {
                active_idx,
                query_pos: self.next_ins_qstart,
                indel_len,
                flags,
                base: 0,
                qual: 0xFF,
                _pad: 0,
            }));
        }

        let qpos = self.op_query_start as usize + (pos - self.op_ref_start);
        flags |= SEG_FLAG_HAS_QUERY_POS;

        let l_seq = self.l_seq as usize;
        let raw_bytes = self.raw.as_bytes();
        let qual = if qpos < l_seq {
            raw_bytes[self.qual_start as usize + qpos]
        } else {
            0xFF
        };
        if min_base_quality > 0 && (qual == 0xFF || qual < min_base_quality) {
            return Ok(None);
        }
        let base = if qpos < l_seq {
            decode_bam_base(
                &raw_bytes[self.seq_start as usize..self.qual_start as usize],
                qpos,
            )
        } else {
            0
        };

        Ok(Some(SegmentEntry {
            active_idx,
            query_pos: qpos as u32,
            indel_len,
            flags,
            base,
            qual,
            _pad: 0,
        }))
    }
}

pub(crate) struct PileupEngine {
    active: Vec<ActiveRead>,
    free_pool: Vec<RawRecord>,
    entries: Vec<SegmentEntry>,
}

impl PileupEngine {
    pub(crate) fn new() -> Self {
        Self {
            active: Vec::new(),
            free_pool: Vec::new(),
            entries: Vec::new(),
        }
    }

    #[inline]
    pub(crate) fn pop_raw(&mut self) -> RawRecord {
        self.free_pool.pop().unwrap_or_default()
    }

    #[inline]
    pub(crate) fn recycle_raw(&mut self, raw: RawRecord, max_depth: usize) {
        let cap = max_depth.min(16_384);
        if self.free_pool.len() < cap {
            self.free_pool.push(raw);
        }
    }

    #[inline]
    pub(crate) fn has_active(&self) -> bool {
        !self.active.is_empty()
    }

    #[inline]
    pub(crate) fn prune_expired(&mut self, cur_pos: usize, max_depth: usize) {
        let mut write_idx = 0usize;
        for read_idx in 0..self.active.len() {
            if cur_pos <= self.active[read_idx].align_end {
                if write_idx != read_idx {
                    self.active.swap(write_idx, read_idx);
                }
                write_idx += 1;
            }
        }
        if write_idx < self.active.len() {
            let cap = max_depth.min(16_384);
            for ar in self.active.drain(write_idx..) {
                if self.free_pool.len() < cap {
                    self.free_pool.push(ar.raw);
                }
            }
        }
    }

    #[inline]
    pub(crate) fn push_owned_read(
        &mut self,
        owned: RawRecord,
        align_start: usize,
        align_end: usize,
        target_pos: usize,
        max_depth: usize,
    ) -> io::Result<()> {
        if self.active.len() >= max_depth {
            self.prune_expired(target_pos, max_depth);
            if self.active.len() >= max_depth {
                self.recycle_raw(owned, max_depth);
                return Ok(());
            }
        }
        match ActiveRead::from_raw(owned, align_start, align_end, target_pos)? {
            Ok(ar) => self.active.push(ar),
            Err(raw) => self.recycle_raw(raw, max_depth),
        }
        Ok(())
    }

    #[inline]
    pub(crate) fn step_pos(
        &mut self,
        pos: usize,
        min_base_quality: u8,
        max_depth: usize,
    ) -> io::Result<bool> {
        self.entries.clear();
        let mut write_idx = 0usize;
        for read_idx in 0..self.active.len() {
            if pos <= self.active[read_idx].align_end {
                if write_idx != read_idx {
                    self.active.swap(write_idx, read_idx);
                }
                if let Some(entry) =
                    self.active[write_idx].segment_at(write_idx as u32, pos, min_base_quality)?
                {
                    self.entries.push(entry);
                }
                write_idx += 1;
            }
        }
        if write_idx < self.active.len() {
            let cap = max_depth.min(16_384);
            for ar in self.active.drain(write_idx..) {
                if self.free_pool.len() < cap {
                    self.free_pool.push(ar.raw);
                }
            }
        }
        Ok(!self.entries.is_empty())
    }

    #[inline]
    pub(crate) fn column_view(&self, ref_id: usize, position: Position) -> PileupColumn<'_> {
        PileupColumn {
            reference_sequence_id: ref_id,
            position,
            active: &self.active,
            entries: &self.entries,
        }
    }

    pub(crate) fn clear_active(&mut self, max_depth: usize) {
        let cap = max_depth.min(16_384);
        for ar in self.active.drain(..) {
            if self.free_pool.len() < cap {
                self.free_pool.push(ar.raw);
            }
        }
        self.entries.clear();
    }

    pub(crate) fn run_window<F>(
        &mut self,
        task: &WindowTask,
        stream: &mut WindowRecordStream<'_>,
        config: PileupConfig,
        mut on_column: F,
    ) -> io::Result<()>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        self.clear_active(config.max_depth);

        let (start, end) = task.emit_range();
        let ref_id = task.reference_sequence_id;
        let mut cur_pos = start;

        stream.for_each_raw_record(|raw, rec| {
            let Some(align_start_pos) = rec.alignment_start().transpose()? else {
                return Ok(());
            };
            let align_start = align_start_pos.get();

            let flush_target = align_start.min(end.saturating_add(1));
            if cur_pos < flush_target {
                self.flush_until(ref_id, &mut cur_pos, flush_target, config, &mut on_column)?;
            }

            if align_start > end {
                return Ok(());
            }

            let Some(span) = rec.alignment_span_fast()? else {
                return Ok(());
            };
            let align_end = align_start
                .checked_add(span.saturating_sub(1))
                .ok_or_else(|| {
                    io::Error::new(
                        io::ErrorKind::InvalidData,
                        "alignment end position overflow",
                    )
                })?;
            if align_end < cur_pos {
                return Ok(());
            }
            if self.active.len() >= config.max_depth {
                self.prune_expired(cur_pos, config.max_depth);
                if self.active.len() >= config.max_depth {
                    return Ok(());
                }
            }

            let mut owned = self.pop_raw();
            owned.copy_from_validated_slice(raw);
            self.push_owned_read(
                owned,
                align_start,
                align_end,
                cur_pos.max(align_start),
                config.max_depth,
            )
        })?;

        let end_plus_one = end.saturating_add(1);
        if cur_pos < end_plus_one {
            self.flush_until(ref_id, &mut cur_pos, end_plus_one, config, &mut on_column)?;
        }

        self.clear_active(config.max_depth);
        Ok(())
    }

    pub(crate) fn run_region_task_sites<F>(
        &mut self,
        task: &RegionTask,
        stream: &mut BlockStream,
        config: PileupConfig,
        mut on_column: F,
    ) -> io::Result<()>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        if task.targets.is_empty() {
            return Ok(());
        }

        self.clear_active(config.max_depth);
        let ref_id = task.reference_sequence_id;
        let targets = &task.targets;
        let mut target_idx = 0usize;
        let mut cur_pos = targets[0].start.get();
        let max_end_bp = task.max_target_end.get();

        stream_task_raw_records(
            stream,
            ref_id,
            max_end_bp,
            &task.bgzf_chunks,
            task.estimated_comp_bytes,
            |raw, rec, align_start| {
                Self::flush_sites_until(
                    self,
                    ref_id,
                    targets,
                    &mut target_idx,
                    &mut cur_pos,
                    align_start,
                    config,
                    &mut on_column,
                )?;
                if target_idx >= targets.len() {
                    return Ok(false);
                }

                let Some(span) = rec.alignment_span_fast()? else {
                    return Ok(true);
                };
                let align_end =
                    align_start
                        .checked_add(span.saturating_sub(1))
                        .ok_or_else(|| {
                            io::Error::new(
                                io::ErrorKind::InvalidData,
                                "alignment end position overflow",
                            )
                        })?;
                if align_end < cur_pos {
                    return Ok(true);
                }

                if self.active.len() >= config.max_depth {
                    self.prune_expired(cur_pos, config.max_depth);
                    if self.active.len() >= config.max_depth {
                        return Ok(true);
                    }
                }

                let mut owned = self.pop_raw();
                owned.copy_from_validated_slice(raw);
                self.push_owned_read(
                    owned,
                    align_start,
                    align_end,
                    cur_pos.max(align_start),
                    config.max_depth,
                )?;
                Ok(true)
            },
        )?;

        Self::flush_sites_until(
            self,
            ref_id,
            targets,
            &mut target_idx,
            &mut cur_pos,
            usize::MAX,
            config,
            &mut on_column,
        )?;
        self.clear_active(config.max_depth);
        Ok(())
    }

    #[allow(clippy::too_many_arguments)]
    fn flush_sites_until<F>(
        engine: &mut Self,
        ref_id: usize,
        targets: &[TargetRegion],
        target_idx: &mut usize,
        cur_pos: &mut usize,
        limit_pos: usize,
        config: PileupConfig,
        on_column: &mut F,
    ) -> io::Result<()>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        while *target_idx < targets.len() {
            if *cur_pos >= limit_pos {
                break;
            }
            let t_end = targets[*target_idx].end.get();
            let stop = limit_pos.min(t_end.saturating_add(1));
            if *cur_pos < stop {
                if !engine.has_active() && config.skip_empty {
                    *cur_pos = stop;
                } else {
                    engine.flush_until(ref_id, cur_pos, stop, config, on_column)?;
                }
            }
            if *cur_pos > t_end {
                *target_idx += 1;
                if *target_idx < targets.len() {
                    let next_start = targets[*target_idx].start.get();
                    *cur_pos = next_start;
                    if engine.has_active() {
                        engine.prune_expired(next_start, config.max_depth);
                    }
                }
            }
        }
        Ok(())
    }

    fn flush_until<F>(
        &mut self,
        ref_id: usize,
        cur_pos: &mut usize,
        target_pos: usize,
        config: PileupConfig,
        on_column: &mut F,
    ) -> io::Result<()>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        while *cur_pos < target_pos {
            let pos = *cur_pos;
            if self.active.is_empty() {
                if config.skip_empty {
                    *cur_pos = target_pos;
                    break;
                }
                self.entries.clear();
                let position = Position::new(pos).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid pileup position 0")
                })?;
                on_column(self.column_view(ref_id, position))?;
                *cur_pos += 1;
                continue;
            }

            let has_entries = self.step_pos(pos, config.min_base_quality, config.max_depth)?;
            if self.active.is_empty() && config.skip_empty {
                *cur_pos = target_pos;
                break;
            }

            if has_entries || !config.skip_empty {
                let position = Position::new(pos).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "invalid pileup position 0")
                })?;
                on_column(self.column_view(ref_id, position))?;
            }

            *cur_pos += 1;
        }

        Ok(())
    }
}
