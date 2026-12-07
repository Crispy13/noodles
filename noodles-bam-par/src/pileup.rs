//! Streaming per-base column pileup (`pysam`/`htslib`-style) parallelized across byte-weighted windows.

use std::{io, iter::FusedIterator, ops::Range};

use noodles_bam::RecordRef;
use noodles_core::Position;

use crate::{
    RawRecord,
    block_stream::BlockStream,
    ext::alignment_span_fast_raw,
    planner::{RegionTask, TargetRegion, WindowTask},
    reader::stream_task_raw_records,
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
fn decode_bam_base_at(raw_bytes: &[u8], seq_start: usize, idx: usize) -> u8 {
    let byte = raw_bytes[seq_start + (idx >> 1)];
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
    raws: &'a [RawRecord],
    entries: &'a [SegmentEntry],
}

impl<'a> PileupColumn<'a> {
    #[inline]
    pub(crate) fn empty(reference_sequence_id: usize, position: Position) -> Self {
        Self {
            reference_sequence_id,
            position,
            raws: &[],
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
            raws: self.raws,
            entries: self.entries.iter(),
        }
    }

    /// Returns the `index`-th [`PileupSegment`], if in bounds.
    #[inline]
    pub fn get(&self, index: usize) -> Option<PileupSegment<'a>> {
        self.entries.get(index).map(|entry| PileupSegment {
            raws: self.raws,
            entry,
        })
    }
}

/// Exact-size iterator over [`PileupSegment`]s in a [`PileupColumn`].
pub struct PileupSegments<'a> {
    raws: &'a [RawRecord],
    entries: std::slice::Iter<'a, SegmentEntry>,
}

impl<'a> Iterator for PileupSegments<'a> {
    type Item = PileupSegment<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        self.entries.next().map(|entry| PileupSegment {
            raws: self.raws,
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
            raws: self.raws,
            entry,
        })
    }
}

impl FusedIterator for PileupSegments<'_> {}

/// Single read overlapping a [`PileupColumn`].
#[derive(Clone, Copy)]
pub struct PileupSegment<'a> {
    raws: &'a [RawRecord],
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
        &self.raws[self.entry.active_idx as usize]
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
        let raw_bytes = self.raws[self.entry.active_idx as usize].as_bytes();
        let l_seq = u32::from_le_bytes([raw_bytes[16], raw_bytes[17], raw_bytes[18], raw_bytes[19]])
            as usize;
        (end <= l_seq).then_some(start..end)
    }

    /// Appends decoded uppercase ASCII inserted bases into `out`, returning `true` if an insertion
    /// with valid sequence bases was written.
    #[inline]
    pub fn write_inserted_bases(&self, out: &mut Vec<u8>) -> bool {
        let Some(range) = self.insertion_query_range() else {
            return false;
        };
        let raw_bytes = self.raws[self.entry.active_idx as usize].as_bytes();
        let l_read_name = usize::from(raw_bytes[8]);
        let n_cigar_op = usize::from(u16::from_le_bytes([raw_bytes[12], raw_bytes[13]]));
        let seq_start = 32 + l_read_name + n_cigar_op * 4;
        out.reserve(range.len());
        for idx in range {
            out.push(decode_bam_base_at(raw_bytes, seq_start, idx));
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

#[derive(Clone, Copy)]
pub(crate) struct ActiveCursor {
    raw_slot: u32,
    align_start: u32,
    align_end: u32,
    cigar_start: u32,
    n_cigar_op: u32,
    seq_start: u32,
    qual_start: u32,
    l_seq: u32,
    next_op_idx: u32,
    op_ref_start: u32,
    op_ref_end: u32,
    op_query_start: u32,
    next_indel_len: u32,
    next_ref_pos: u32,
    next_query_pos: u32,
    op_code: u8,
    next_indel_kind: u8,
    _pad: u16,
}

const _: () = assert!(std::mem::size_of::<ActiveCursor>() == 64);

impl ActiveCursor {
    fn from_raw_slot(
        raw_slot: u32,
        raw_bytes: &[u8],
        align_start: usize,
        align_end: usize,
        target_pos: usize,
    ) -> io::Result<Option<Self>> {
        let align_start_u32 = u32::try_from(align_start).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM alignment start overflow")
        })?;
        let align_end_u32 = u32::try_from(align_end).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM alignment end overflow")
        })?;
        let target_pos_u32 = u32::try_from(target_pos).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM target position overflow")
        })?;

        let l_read_name = usize::from(raw_bytes[8]);
        let n_cigar_op = usize::from(u16::from_le_bytes([raw_bytes[12], raw_bytes[13]]));
        if n_cigar_op == 0 {
            return Ok(None);
        }
        let l_seq = u32::from_le_bytes([raw_bytes[16], raw_bytes[17], raw_bytes[18], raw_bytes[19]])
            as usize;
        let cigar_start = 32 + l_read_name;
        let seq_start = cigar_start + n_cigar_op * 4;
        let qual_start = seq_start + l_seq.div_ceil(2);

        let mut cur = Self {
            raw_slot,
            align_start: align_start_u32,
            align_end: align_end_u32,
            cigar_start: cigar_start as u32,
            n_cigar_op: n_cigar_op as u32,
            seq_start: seq_start as u32,
            qual_start: qual_start as u32,
            l_seq: l_seq as u32,
            next_op_idx: 0,
            op_ref_start: 0,
            op_ref_end: 0,
            op_query_start: 0,
            next_indel_len: 0,
            next_ref_pos: align_start_u32,
            next_query_pos: 0,
            op_code: 0,
            next_indel_kind: INDEL_NONE,
            _pad: 0,
        };

        if !cur.advance_to_pos(raw_bytes, target_pos_u32)? {
            return Ok(None);
        }
        Ok(Some(cur))
    }

    #[inline(always)]
    fn cigar_op_at(raw_bytes: &[u8], cigar_start: u32, op_idx: usize) -> (u8, u32) {
        let off = cigar_start as usize + op_idx * 4;
        let word = u32::from_le_bytes([
            raw_bytes[off],
            raw_bytes[off + 1],
            raw_bytes[off + 2],
            raw_bytes[off + 3],
        ]);
        ((word & 0x0F) as u8, word >> 4)
    }

    fn advance_to_pos(&mut self, raw_bytes: &[u8], target_pos: u32) -> io::Result<bool> {
        let mut op_idx = self.next_op_idx as usize;
        let mut ref_pos = self.next_ref_pos;
        let mut q_pos = self.next_query_pos;
        let n_cigar_op = self.n_cigar_op as usize;
        let cigar_start = self.cigar_start;

        while op_idx < n_cigar_op {
            let (code, len) = Self::cigar_op_at(raw_bytes, cigar_start, op_idx);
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
                        self.op_query_start = q_pos;
                        self.op_code = code;
                        self.next_op_idx = op_idx as u32;
                        self.next_ref_pos = r_next;
                        self.next_query_pos = q_end;
                        let (ik, il) =
                            Self::peek_next_indel(raw_bytes, cigar_start, n_cigar_op, op_idx)?;
                        self.next_indel_kind = ik;
                        self.next_indel_len = il;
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
                        self.op_query_start = q_pos;
                        self.op_code = code;
                        self.next_op_idx = op_idx as u32;
                        self.next_ref_pos = r_next;
                        self.next_query_pos = q_pos;
                        let (ik, il) = if code == 2 {
                            Self::peek_next_indel(raw_bytes, cigar_start, n_cigar_op, op_idx)?
                        } else {
                            (INDEL_NONE, 0)
                        };
                        self.next_indel_kind = ik;
                        self.next_indel_len = il;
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
        self.next_query_pos = q_pos;
        Ok(false)
    }

    fn peek_next_indel(
        raw_bytes: &[u8],
        cigar_start: u32,
        n_cigar_op: usize,
        mut op_idx: usize,
    ) -> io::Result<(u8, u32)> {
        while op_idx < n_cigar_op {
            let (code, len) = Self::cigar_op_at(raw_bytes, cigar_start, op_idx);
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
                1 => (INDEL_INS, len),
                2 => (INDEL_DEL, len),
                _ => (INDEL_NONE, 0),
            });
        }
        Ok((INDEL_NONE, 0))
    }

    #[inline(always)]
    fn segment_at(
        &mut self,
        raws: &[RawRecord],
        pos: u32,
        min_base_quality: u8,
    ) -> io::Result<Option<SegmentEntry>> {
        let raw_bytes = raws[self.raw_slot as usize].as_bytes();

        // 2-branch fast path for interior M/=/X bases (neither head, tail, nor adjacent indel).
        if pos > self.op_ref_start && pos < self.op_ref_end && matches!(self.op_code, 0 | 7 | 8) {
            let qpos = (self.op_query_start + (pos - self.op_ref_start)) as usize;
            let l_seq = self.l_seq as usize;
            let qual = if qpos < l_seq {
                raw_bytes[self.qual_start as usize + qpos]
            } else {
                0xFF
            };
            if min_base_quality > 0 && (qual == 0xFF || qual < min_base_quality) {
                return Ok(None);
            }
            let base = if qpos < l_seq {
                decode_bam_base_at(raw_bytes, self.seq_start as usize, qpos)
            } else {
                0
            };
            return Ok(Some(SegmentEntry {
                active_idx: self.raw_slot,
                query_pos: qpos as u32,
                indel_len: 0,
                flags: SEG_FLAG_HAS_QUERY_POS,
                base,
                qual,
                _pad: 0,
            }));
        }

        if pos > self.op_ref_end && !self.advance_to_pos(raw_bytes, pos)? {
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
                active_idx: self.raw_slot,
                query_pos: self.next_query_pos,
                indel_len,
                flags,
                base: 0,
                qual: 0xFF,
                _pad: 0,
            }));
        }

        let qpos = (self.op_query_start + (pos - self.op_ref_start)) as usize;
        flags |= SEG_FLAG_HAS_QUERY_POS;

        let l_seq = self.l_seq as usize;
        let qual = if qpos < l_seq {
            raw_bytes[self.qual_start as usize + qpos]
        } else {
            0xFF
        };
        if min_base_quality > 0 && (qual == 0xFF || qual < min_base_quality) {
            return Ok(None);
        }
        let base = if qpos < l_seq {
            decode_bam_base_at(raw_bytes, self.seq_start as usize, qpos)
        } else {
            0
        };

        Ok(Some(SegmentEntry {
            active_idx: self.raw_slot,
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
    active: Vec<ActiveCursor>,
    raws: Vec<RawRecord>,
    free_slots: Vec<u32>,
    entries: Vec<SegmentEntry>,
}

impl PileupEngine {
    pub(crate) fn new() -> Self {
        Self {
            active: Vec::new(),
            raws: Vec::new(),
            free_slots: Vec::new(),
            entries: Vec::new(),
        }
    }

    #[inline]
    pub(crate) fn has_active(&self) -> bool {
        !self.active.is_empty()
    }

    #[inline]
    fn alloc_raw_slot(&mut self) -> u32 {
        if let Some(slot) = self.free_slots.pop() {
            slot
        } else {
            let slot = self.raws.len() as u32;
            self.raws.push(RawRecord::default());
            slot
        }
    }

    #[inline]
    pub(crate) fn prune_expired(&mut self, cur_pos: usize, _max_depth: usize) {
        let mut write_idx = 0usize;
        for read_idx in 0..self.active.len() {
            let cur = self.active[read_idx];
            if cur_pos <= cur.align_end as usize {
                if write_idx != read_idx {
                    self.active[write_idx] = cur;
                }
                write_idx += 1;
            } else {
                self.free_slots.push(cur.raw_slot);
            }
        }
        self.active.truncate(write_idx);
    }

    #[inline]
    pub(crate) fn push_from_raw_slice(
        &mut self,
        raw: &[u8],
        align_start: usize,
        align_end: usize,
        target_pos: usize,
        max_depth: usize,
    ) -> io::Result<()> {
        if self.active.len() >= max_depth {
            self.prune_expired(target_pos, max_depth);
            if self.active.len() >= max_depth {
                return Ok(());
            }
        }
        let slot = self.alloc_raw_slot();
        self.raws[slot as usize].copy_from_validated_slice(raw);
        match ActiveCursor::from_raw_slot(
            slot,
            self.raws[slot as usize].as_bytes(),
            align_start,
            align_end,
            target_pos,
        )? {
            Some(cur) => self.active.push(cur),
            None => self.free_slots.push(slot),
        }
        Ok(())
    }

    #[inline]
    pub(crate) fn step_pos(
        &mut self,
        pos: usize,
        min_base_quality: u8,
        _max_depth: usize,
    ) -> io::Result<bool> {
        self.entries.clear();
        let mut write_idx = 0usize;
        for read_idx in 0..self.active.len() {
            let mut cur = self.active[read_idx];
            if pos <= cur.align_end as usize {
                let maybe_entry = cur.segment_at(&self.raws, pos as u32, min_base_quality)?;
                self.active[write_idx] = cur;
                if let Some(entry) = maybe_entry {
                    self.entries.push(entry);
                }
                write_idx += 1;
            } else {
                self.free_slots.push(cur.raw_slot);
            }
        }
        self.active.truncate(write_idx);
        Ok(!self.entries.is_empty())
    }

    #[inline]
    pub(crate) fn column_view(&self, ref_id: usize, position: Position) -> PileupColumn<'_> {
        PileupColumn {
            reference_sequence_id: ref_id,
            position,
            raws: &self.raws,
            entries: &self.entries,
        }
    }

    pub(crate) fn clear_active(&mut self, max_depth: usize) {
        let cap = max_depth.clamp(64, 16_384);
        self.active.clear();
        self.entries.clear();
        self.free_slots.clear();
        if self.raws.len() > cap {
            self.raws.truncate(cap);
        }
        self.free_slots.extend((0..self.raws.len() as u32).rev());
    }

    pub(crate) fn run_window<F>(
        &mut self,
        task: &WindowTask,
        stream: &mut BlockStream,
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

        stream_task_raw_records(
            stream,
            ref_id,
            end,
            &task.bgzf_chunks,
            task.estimated_comp_bytes,
            |raw, _rec, align_start| {
                let flush_target = align_start.min(end.saturating_add(1));
                if cur_pos < flush_target {
                    self.flush_until(ref_id, &mut cur_pos, flush_target, config, &mut on_column)?;
                }

                if align_start > end {
                    return Ok(false);
                }

                let Some(span) = alignment_span_fast_raw(raw)? else {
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
                self.push_from_raw_slice(
                    raw,
                    align_start,
                    align_end,
                    cur_pos.max(align_start),
                    config.max_depth,
                )?;
                Ok(true)
            },
        )?;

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
            |raw, _rec, align_start| {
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

                let Some(span) = alignment_span_fast_raw(raw)? else {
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

                self.push_from_raw_slice(
                    raw,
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
