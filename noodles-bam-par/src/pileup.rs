//! Streaming per-base column pileup (`pysam`/`htslib`-style) parallelized across byte-weighted windows.

use std::{cell::RefCell, fmt, io, iter::FusedIterator, ops::Range};

use noodles_bam::{Index as BamIndex, RecordRef};
use noodles_core::Position;
use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
use noodles_sam::alignment::record::{Flags, MappingQuality};

use crate::{
    RawRecord,
    admission::{Admission, Complete, Verdict},
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    block_stream::BlockStream,
    ext::{
        BAM_BASE_LUT, EffCigar, decode_bam_sequence_into, decode_bam_sequence_string_into,
        effective_cigar, effective_ref_span,
    },
    planner::{
        RegionTask, TargetRegion, WindowTask, leaf_end, leaf_floor, leaf_min_shift,
        merge_bgzf_chunks, pos_or_err, query_index_fast, sum_chunk_comp_bytes,
    },
    progress::Progress,
    raw_record::RawRecord as RawRecordExt,
    reader::stream_task_raw_bytes,
};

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

/// Bit of `ActiveCursor::next_indel_kind` marking a cursor that replays `htslib`'s `resolve_cigar2`.
const EXACT_MODE: u8 = 0x80;

fn invalid_cigar_op(code: u8) -> io::Error {
    io::Error::new(
        io::ErrorKind::InvalidData,
        format!("invalid BAM CIGAR op code {code}"),
    )
}

/// `true` if the CIGAR ops in `raw_bytes[off..end]` include a zero-length one.
#[inline]
fn cigar_has_zero_len_op(raw_bytes: &[u8], off: usize, end: usize) -> bool {
    raw_bytes[off..end]
        .as_chunks::<4>()
        .0
        .iter()
        .any(|w| u32::from_le_bytes(*w) >> 4 == 0)
}

/// Rejects records whose `SEQ`/`QUAL` sections do not fit, so the cursor's fast path can index the
/// slab without a per-record length.
#[inline(always)]
fn check_record_covers_seq_qual(raw_len: usize, qual_start: usize, l_seq: usize) -> io::Result<()> {
    if qual_start
        .checked_add(l_seq)
        .is_none_or(|end| end > raw_len)
    {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "BAM sequence/quality exceed record",
        ));
    }
    Ok(())
}

const SLAB_COMPACT_THRESHOLD: usize = 256 * 1024;
const SLAB_MAX_RETAINED_CAP: usize = 16 * 1024 * 1024;
const MAX_THREAD_LOCAL_ENGINES: usize = 32;

#[inline(always)]
fn slab_slice(slab: &[u8], raw_offset: u32) -> &[u8] {
    let off = raw_offset as usize;
    debug_assert!(off >= 4 && off <= slab.len());
    let len =
        u32::from_le_bytes([slab[off - 4], slab[off - 3], slab[off - 2], slab[off - 1]]) as usize;
    &slab[off..off + len]
}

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
///
/// # Examples
///
/// ```
/// use noodles_bam_par::PileupConfig;
///
/// let config = PileupConfig::default(); // 8_000, 0, true
/// assert_eq!((config.max_depth, config.min_base_quality, config.skip_empty), (8_000, 0, true));
///
/// let config = PileupConfig::default()
///     .with_max_depth(250)
///     .with_min_base_quality(20)
///     .with_skip_empty(false);
/// assert_eq!((config.max_depth, config.min_base_quality, config.skip_empty), (250, 20, false));
/// ```
///
/// Pass it to [`ParallelReaderBuilder::pileup_config`](crate::ParallelReaderBuilder::pileup_config)
/// or to the `par_pileup_*` methods.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct PileupConfig {
    /// `htslib`'s `bam_plp_set_maxcnt` (default: `8_000`, matching `samtools`/`pysam`), reproduced
    /// **exactly** by every pileup API: the single-BAM window mode
    /// ([`ParallelReader::pileup`](crate::ParallelReader::pileup),
    /// [`ParallelReader::pileup_regions`](crate::ParallelReader::pileup_regions),
    /// [`ParallelReader::par_pileup_windows`](crate::ParallelReader::par_pileup_windows) and the
    /// `par_pileup*` wrappers), the single-BAM site mode
    /// ([`ParallelReader::par_pileup_sites`](crate::ParallelReader::par_pileup_sites),
    /// [`ParallelReader::par_pileup_sites_fold`](crate::ParallelReader::par_pileup_sites_fold)) and
    /// the multi-BAM pileups ([`MultiBamReader`](crate::MultiBamReader)), where it applies to
    /// every sample (BAM) on its own.
    ///
    /// Every column equals what an `htslib` `bam_plp` iterator over the whole contig yields for
    /// that column (for a [`MultiBamReader`](crate::MultiBamReader): for that sample's BAM alone):
    /// reads are admitted in file order (after the reader's
    /// [`RecordFilter`](crate::RecordFilter)). The first read at each start position is always
    /// kept. A later read at the same start position `P` is dropped when at least `max_depth`
    /// kept reads have an exclusive end `>= P`, that is kept reads that still cover `P` and kept
    /// reads whose last base is the one just before `P` (`htslib` only removes reads that end
    /// before `P - 1` when it emits a column). Consequently:
    ///
    /// * the depth of a column **can exceed `max_depth`** (a deep pile of reads starting at
    ///   different positions is not truncated); `max_depth` bounds how many reads are admitted per
    ///   start position, as in `samtools mpileup -d`;
    /// * `max_depth == 0` keeps only the first read at each start position (and, like `htslib`,
    ///   nothing at `tid 0 / pos 0`). This is not the `0` of `samtools mpileup -d 0`, which means
    ///   unlimited; here unlimited is `usize::MAX`;
    /// * `max_depth >= i32::MAX` (including `usize::MAX`) means unlimited;
    /// * reads with the `UNMAPPED` flag are skipped before admission, even if they are placed, so
    ///   they never count and never appear in a column;
    /// * results do not depend on regions or sites, window or task boundaries,
    ///   [`PlanConfig`](crate::PlanConfig) settings, thread count or [`IoMode`](crate::IoMode).
    ///   When the index stream of a window or site task cannot decide a read's admission, the
    ///   task (for a [`MultiBamReader`](crate::MultiBamReader): only the affected sample's
    ///   stream) is transparently re-read from further back (see
    ///   [`Progress::pileup_restarts`](crate::Progress::pileup_restarts), counted in the
    ///   [`Progress`] of the reader whose stream was re-read); columns are
    ///   emitted exactly once either way.
    pub max_depth: usize,
    /// Minimum Phred base quality required for aligned bases (`M`/`=`/`X`): a base with a quality
    /// below it is left out of the column (default: `0`, no filtering). A missing quality
    /// (`0xFF`, e.g. a record without `QUAL`) passes every threshold, as in
    /// `record.qual()[qpos] >= min` with `rust-htslib`. Deletions and ref-skips have no query
    /// base and are never filtered.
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
    ///
    /// See the example on [`PileupConfig`].
    #[inline]
    pub const fn with_max_depth(mut self, max_depth: usize) -> Self {
        self.max_depth = max_depth;
        self
    }

    /// Returns a copy with `min_base_quality` set.
    ///
    /// See the example on [`PileupConfig`].
    #[inline]
    pub const fn with_min_base_quality(mut self, min_base_quality: u8) -> Self {
        self.min_base_quality = min_base_quality;
        self
    }

    /// Returns a copy with `skip_empty` set.
    ///
    /// See the example on [`PileupConfig`].
    #[inline]
    pub const fn with_skip_empty(mut self, skip_empty: bool) -> Self {
        self.skip_empty = skip_empty;
        self
    }
}

/// Indel event immediately following a [`PileupSegment`]'s current column, as `htslib` reports it
/// (`bam_pileup1_t::indel`): the length is never zero, a zero-length `I`/`D` op is no indel. For
/// the other effects of zero-length CIGAR ops (a zero-length `M`/`D`/`N` takes the next column
/// with its own type) the pileup mirrors `htslib`'s `resolve_cigar2` exactly.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::Indel;
///
/// // What `PileupSegment::indel` returns, for a column followed by an insertion of 2 bases:
/// let indel = Indel::Insertion(2);
/// match indel {
///     Indel::None => {}
///     Indel::Insertion(n) => assert_eq!(n, 2),
///     Indel::Deletion(_) => unreachable!(),
/// }
/// ```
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
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let region = "chr20:1000-2000".parse()?;
///
/// let columns = reader.pileup(&region).map(|col| {
///     let tid = col.reference_sequence_id(); // index in the header
///     let pos = col.position(); // 1-based `Position`; `col.pos()` is the `usize`
///     let depth = col.depth(); // reads, with deletions and ref-skips
///     let aligned = col.aligned_depth(); // reads with a base here
///     let first = col.get(0).map(|segment| segment.base());
///     Ok((tid, pos, depth, aligned, first, col.is_empty()))
/// })?;
/// # let _ = columns;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
///
/// The column is only valid inside the closure; copy what you need.
pub struct PileupColumn<'a> {
    reference_sequence_id: usize,
    position: Position,
    slab: &'a [u8],
    entries: &'a [SegmentEntry],
}

impl fmt::Debug for PileupColumn<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("PileupColumn")
            .field("reference_sequence_id", &self.reference_sequence_id)
            .field("position", &self.position)
            .field("depth", &self.entries.len())
            .finish_non_exhaustive()
    }
}

impl<'a> PileupColumn<'a> {
    #[inline]
    pub(crate) fn empty(reference_sequence_id: usize, position: Position) -> Self {
        Self {
            reference_sequence_id,
            position,
            slab: &[],
            entries: &[],
        }
    }

    /// Returns the reference sequence ID (`tid`) in the BAM header.
    ///
    /// See the example on [`PileupColumn`].
    #[inline]
    pub fn reference_sequence_id(&self) -> usize {
        self.reference_sequence_id
    }

    /// Returns the 1-based genomic [`Position`] of this column.
    ///
    /// See the example on [`PileupColumn`].
    #[inline]
    pub fn position(&self) -> Position {
        self.position
    }

    /// Returns the 1-based genomic coordinate of this column (`position().get()`).
    ///
    /// See the example on [`PileupColumn`].
    #[inline]
    pub fn pos(&self) -> usize {
        self.position.get()
    }

    /// Returns total active segments at this position (including deletions/ref-skips, matching `pysam`).
    ///
    /// See the example on [`PileupColumn`].
    #[inline]
    pub fn depth(&self) -> usize {
        self.entries.len()
    }

    /// Returns the number of aligned base segments (`!is_del && !is_refskip`).
    ///
    /// It equals what [`ParallelReader::par_depth`](crate::ParallelReader::par_depth) returns for
    /// this position only if no read is dropped by [`PileupConfig::max_depth`] and
    /// [`PileupConfig::min_base_quality`] is `0`, because `par_depth` applies neither.
    ///
    /// See the example on [`PileupColumn`].
    #[inline]
    pub fn aligned_depth(&self) -> usize {
        self.entries
            .iter()
            .filter(|e| (e.flags & (SEG_FLAG_DEL | SEG_FLAG_REFSKIP)) == 0)
            .count()
    }

    /// Returns `true` if no segments cover this column.
    ///
    /// See the example on [`PileupColumn`].
    #[inline]
    pub fn is_empty(&self) -> bool {
        self.entries.is_empty()
    }

    /// Iterates over all [`PileupSegment`] entries at this position in genomic/file order.
    ///
    /// See the example on [`PileupColumn`] and [`PileupSegment`].
    #[inline]
    pub fn segments(&self) -> PileupSegments<'a> {
        PileupSegments {
            slab: self.slab,
            entries: self.entries.iter(),
        }
    }

    /// Returns the `index`-th [`PileupSegment`], if in bounds.
    ///
    /// See the example on [`PileupColumn`].
    #[inline]
    pub fn get(&self, index: usize) -> Option<PileupSegment<'a>> {
        self.entries.get(index).map(|entry| PileupSegment {
            slab: self.slab,
            entry,
        })
    }
}

/// Exact-size iterator over [`PileupSegment`]s in a [`PileupColumn`].
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let region = "chr20:1000-2000".parse()?;
///
/// reader.pileup(&region).for_each(|col| {
///     let segments = col.segments(); // exact size, and double ended
///     assert_eq!(segments.len(), col.depth());
///     let last = col.segments().next_back();
///     # let _ = last;
///     Ok(())
/// })?;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
pub struct PileupSegments<'a> {
    slab: &'a [u8],
    entries: std::slice::Iter<'a, SegmentEntry>,
}

impl fmt::Debug for PileupSegments<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("PileupSegments")
            .field("remaining", &self.entries.len())
            .finish_non_exhaustive()
    }
}

impl<'a> Iterator for PileupSegments<'a> {
    type Item = PileupSegment<'a>;

    #[inline]
    fn next(&mut self) -> Option<Self::Item> {
        self.entries.next().map(|entry| PileupSegment {
            slab: self.slab,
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
            slab: self.slab,
            entry,
        })
    }
}

impl FusedIterator for PileupSegments<'_> {}

struct RawSectionOffsets<'a> {
    raw: &'a [u8],
    cigar_start: usize,
    seq_start: usize,
    qual_start: usize,
    aux_start: usize,
    l_seq: usize,
}

/// Single read overlapping a [`PileupColumn`].
///
/// # Examples
///
/// The base, its quality, deletions and indels of one read at a column:
///
/// ```no_run
/// use noodles_bam_par::{Indel, ParallelReader};
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let region = "chr20:1000-2000".parse()?;
///
/// reader.pileup(&region).for_each(|col| {
///     let mut inserted = Vec::new();
///     for segment in col.segments() {
///         if segment.is_del() || segment.is_refskip() {
///             continue; // no base: `base()` and `qual()` are `None`
///         }
///         let _base = segment.base(); // `Some(b'A')`, ...
///         let _qual = segment.qual(); // Phred, `None` if missing
///         let _read_offset = segment.query_pos(); // 0-based position in the read
///         let _edges = (segment.is_head(), segment.is_tail());
///
///         // An indel that follows this column, as htslib reports it.
///         match segment.indel() {
///             Indel::Insertion(_len) => {
///                 inserted.clear();
///                 segment.write_inserted_bases(&mut inserted);
///             }
///             Indel::Deletion(_len) => {}
///             Indel::None => {}
///         }
///     }
///     Ok(())
/// })?;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
///
/// The fields of the read, without copying it:
///
/// ```no_run
/// use noodles_bam_par::ParallelReader;
///
/// let reader = ParallelReader::open("sample.bam")?;
/// let region = "chr20:1000-2000".parse()?;
///
/// reader.pileup(&region).for_each(|col| {
///     let mut sequence = Vec::new();
///     for segment in col.segments() {
///         let _flags = segment.flags();
///         let _mapq = segment.mapping_quality();
///         let _start = segment.alignment_start();
///         let _name = segment.raw_name_bytes();
///         let _nm = segment.aux_int(*b"NM")?; // aux tags: `aux_str`, `aux_float`, `aux_raw`
///         segment.decode_sequence_into(&mut sequence); // the whole read, to a reused buffer
///         let _record = segment.record(); // a `RecordRef` for everything else
///         let _copy = segment.to_raw_record(); // an owned copy that outlives the closure
///     }
///     Ok(())
/// })?;
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy)]
pub struct PileupSegment<'a> {
    slab: &'a [u8],
    entry: &'a SegmentEntry,
}

impl fmt::Debug for PileupSegment<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("PileupSegment").finish_non_exhaustive()
    }
}

impl<'a> PileupSegment<'a> {
    /// Returns the raw zero-copy [`RecordRef`] view for this read.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn record(&self) -> RecordRef<'a> {
        RecordRef::new(self.raw_bytes()).unwrap_or_else(RawRecordExt::fallback_record_ref)
    }

    /// Returns the raw BAM binary record bytes (`refID..aux`) directly from the pileup slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn raw_bytes(&self) -> &'a [u8] {
        slab_slice(self.slab, self.entry.raw_offset)
    }

    /// Returns the raw zero-copy read name bytes without the trailing NUL directly from the slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn raw_name_bytes(&self) -> &'a [u8] {
        let raw = self.raw_bytes();
        let l_read_name = usize::from(raw.get(8).copied().unwrap_or(0));
        if l_read_name == 0 {
            return &[];
        }
        raw.get(32..32 + l_read_name - 1).unwrap_or(&[])
    }

    #[inline(always)]
    fn raw_section_offsets(&self) -> Option<RawSectionOffsets<'a>> {
        let raw = self.raw_bytes();
        if raw.len() < 32 {
            return None;
        }
        let l_read_name = usize::from(raw[8]);
        let n_cigar_op = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
        let l_seq = i32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]);
        if l_seq < 0 {
            return None;
        }
        let l_seq = l_seq as usize;
        let cigar_start = 32 + l_read_name;
        let seq_start = cigar_start + n_cigar_op * 4;
        let qual_start = seq_start + l_seq.div_ceil(2);
        let aux_start = qual_start + l_seq;
        Some(RawSectionOffsets {
            raw,
            cigar_start,
            seq_start,
            qual_start,
            aux_start,
            l_seq,
        })
    }

    /// Returns SAM [`Flags`] directly from the slab 32-byte BAM header.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn flags(&self) -> Flags {
        let raw = self.raw_bytes();
        if raw.len() < 32 {
            return Flags::empty();
        }
        Flags::from(u16::from_le_bytes([raw[14], raw[15]]))
    }

    /// Returns mapping quality (`None` if missing `255`) directly from the slab 32-byte BAM header.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn mapping_quality(&self) -> Option<MappingQuality> {
        self.raw_bytes()
            .get(9)
            .copied()
            .and_then(MappingQuality::new)
    }

    /// Returns the BAM reference sequence ID (`tid`, `None` if unplaced `-1`) directly from the slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn reference_sequence_id(&self) -> Option<usize> {
        let raw = self.raw_bytes();
        if raw.len() < 32 {
            return None;
        }
        let id = i32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]);
        (id >= 0).then_some(id as usize)
    }

    /// Returns the 1-based alignment start position directly from the slab 32-byte header.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn alignment_start(&self) -> Option<Position> {
        let raw = self.raw_bytes();
        if raw.len() < 32 {
            return None;
        }
        let pos = i32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]);
        if pos < 0 {
            return None;
        }
        (pos as usize).checked_add(1).and_then(Position::new)
    }

    /// Returns the mate BAM reference sequence ID (`None` if `-1`) directly from the slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn mate_reference_sequence_id(&self) -> Option<usize> {
        let raw = self.raw_bytes();
        if raw.len() < 32 {
            return None;
        }
        let id = i32::from_le_bytes([raw[20], raw[21], raw[22], raw[23]]);
        (id >= 0).then_some(id as usize)
    }

    /// Returns the 1-based mate alignment start position directly from the slab 32-byte header.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn mate_alignment_start(&self) -> Option<Position> {
        let raw = self.raw_bytes();
        if raw.len() < 32 {
            return None;
        }
        let pos = i32::from_le_bytes([raw[24], raw[25], raw[26], raw[27]]);
        if pos < 0 {
            return None;
        }
        (pos as usize).checked_add(1).and_then(Position::new)
    }

    /// Returns the signed template length (`TLEN`) directly from the slab 32-byte header.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn template_length(&self) -> i32 {
        let raw = self.raw_bytes();
        if raw.len() < 32 {
            return 0;
        }
        i32::from_le_bytes([raw[28], raw[29], raw[30], raw[31]])
    }

    /// Returns the raw little-endian BAM CIGAR op slice exactly as stored in the record's CIGAR
    /// field.
    ///
    /// For reads with more than 65,535 CIGAR ops this is the two-op placeholder (`<l_seq>S <ref_len>N`)
    /// and the real CIGAR lives in the `CG` tag; use [`Self::effective_cigar_bytes`] to get the
    /// CIGAR that `htslib` (and this crate's pileup/depth engines) walk.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn cigar_bytes(&self) -> &'a [u8] {
        let Some(off) = self.raw_section_offsets() else {
            return &[];
        };
        off.raw.get(off.cigar_start..off.seq_start).unwrap_or(&[])
    }

    /// Returns the CIGAR that `htslib` uses (CG-resolved) as raw little-endian BAM CIGAR ops.
    ///
    /// Identical to [`Self::cigar_bytes`] unless the stored CIGAR is the long-read placeholder
    /// (`<l_seq>S ...`) and the record carries a valid `CG:B,I`/`CG:B,i` tag (mapped read, array
    /// length `>= n_cigar_op`), in which case the `CG` payload is returned, exactly like
    /// `htslib`'s `bam_tag2cigar`. [`Self::query_pos`], [`Self::indel`], [`Self::is_head`] and
    /// [`Self::is_tail`] are all derived from this CIGAR. Malformed records yield an empty slice.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn effective_cigar_bytes(&self) -> &'a [u8] {
        crate::ext::effective_cigar_bytes(self.raw_bytes()).unwrap_or(&[])
    }

    /// Returns the raw BAM auxiliary tag data section directly from the slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn aux_bytes(&self) -> &'a [u8] {
        let Some(off) = self.raw_section_offsets() else {
            return &[];
        };
        off.raw.get(off.aux_start..).unwrap_or(&[])
    }

    /// Zero-copy raw auxiliary tag lookup directly over the slab record's aux bytes.
    ///
    /// See the example on [`PileupSegment`] and [`AuxValueRef`].
    #[inline]
    pub fn aux_raw(&self, tag: [u8; 2]) -> io::Result<Option<AuxValueRef<'a>>> {
        find_aux_raw(self.aux_bytes(), tag)
    }

    /// Zero-copy integer auxiliary tag lookup (`c/C/s/S/i/I` -> `i64`) directly from the slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn aux_int(&self, tag: [u8; 2]) -> io::Result<Option<i64>> {
        find_aux_int(self.aux_bytes(), tag)
    }

    /// Zero-copy string/hex auxiliary tag lookup (`Z`/`H`) directly from the slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn aux_str(&self, tag: [u8; 2]) -> io::Result<Option<&'a [u8]>> {
        find_aux_str(self.aux_bytes(), tag)
    }

    /// Zero-copy float auxiliary tag lookup (`f` -> `f32`) directly from the slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn aux_float(&self, tag: [u8; 2]) -> io::Result<Option<f32>> {
        find_aux_float(self.aux_bytes(), tag)
    }

    /// Returns the raw Phred base quality bytes (`0..=93` or `0xFF` missing) directly from the slab.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn quality_scores_bytes(&self) -> &'a [u8] {
        let Some(off) = self.raw_section_offsets() else {
            return &[];
        };
        if off.l_seq == 0 {
            return &[];
        }
        off.raw.get(off.qual_start..off.aux_start).unwrap_or(&[])
    }

    #[inline(always)]
    fn packed_sequence_slice(&self) -> (&'a [u8], usize) {
        let Some(off) = self.raw_section_offsets() else {
            return (&[], 0);
        };
        if off.l_seq == 0 {
            return (&[], 0);
        }
        let packed = off.raw.get(off.seq_start..off.qual_start).unwrap_or(&[]);
        (packed, off.l_seq)
    }

    /// Batch-decodes this read's full sequence as uppercase ASCII directly from the slab into `dst`.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn decode_sequence_into(&self, dst: &mut Vec<u8>) {
        let (packed, l_seq) = self.packed_sequence_slice();
        decode_bam_sequence_into(packed, l_seq, dst);
    }

    /// Batch-decodes this read's full sequence into an existing `String` buffer directly from the
    /// slab without reallocation once warmed up.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn decode_sequence_string_into(&self, dst: &mut String) {
        let (packed, l_seq) = self.packed_sequence_slice();
        decode_bam_sequence_string_into(packed, l_seq, dst);
    }

    /// Copies this read's validated binary record bytes into an owned [`RawRecord`].
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn to_raw_record(&self) -> RawRecord {
        RawRecord::from_validated_slice(self.raw_bytes())
    }

    /// Returns the 0-based read coordinate at this column (`None` for deletions and ref-skips).
    ///
    /// See the example on [`PileupSegment`].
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
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn base(&self) -> Option<u8> {
        (self.entry.base != 0).then_some(self.entry.base)
    }

    /// Returns the Phred base quality (`0..=93`) at this position, or `None` if deletion, ref-skip,
    /// missing quality (`0xFF`), or empty (`*`) sequence.
    ///
    /// See the example on [`PileupSegment`].
    #[inline(always)]
    pub fn qual(&self) -> Option<u8> {
        (self.entry.qual != 0xFF).then_some(self.entry.qual)
    }

    /// Returns `true` if the read has a deletion (`D`) at this column.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn is_del(&self) -> bool {
        (self.entry.flags & SEG_FLAG_DEL) != 0
    }

    /// Returns `true` if the read has a reference skip (`N`) at this column.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn is_refskip(&self) -> bool {
        (self.entry.flags & SEG_FLAG_REFSKIP) != 0
    }

    /// Returns `true` if this column is the first reference base of this read alignment.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn is_head(&self) -> bool {
        (self.entry.flags & SEG_FLAG_HEAD) != 0
    }

    /// Returns `true` if this column is the last reference base of this read alignment.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn is_tail(&self) -> bool {
        (self.entry.flags & SEG_FLAG_TAIL) != 0
    }

    /// Returns any insertion or deletion immediately following this column, resolved like
    /// `htslib`'s `bam_plp` (`resolve_cigar2`) at the last base of an `M`/`=`/`X`/`D`/`N` op: a
    /// following `D` (not inside a deletion) is reported with directly adjacent `D` ops merged
    /// (`1D2D` is `3D`), a following `I` with further `I` ops summed (`P` ops in between are
    /// skipped), and `P` followed by `I` ops reports those `I` ops; `M P D` reports nothing.
    ///
    /// See the example on [`PileupSegment`].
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
    ///
    /// See the example on [`PileupSegment`]. The range indexes the read, so it can slice the sequence
    /// that [`Self::decode_sequence_into`] decodes.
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
        let raw_bytes = self.raw_bytes();
        let l_seq = u32::from_le_bytes([raw_bytes[16], raw_bytes[17], raw_bytes[18], raw_bytes[19]])
            as usize;
        (end <= l_seq).then_some(start..end)
    }

    /// Appends decoded uppercase ASCII inserted bases into `out`, returning `true` if an insertion
    /// with valid sequence bases was written.
    ///
    /// See the example on [`PileupSegment`].
    #[inline]
    pub fn write_inserted_bases(&self, out: &mut Vec<u8>) -> bool {
        let Some(range) = self.insertion_query_range() else {
            return false;
        };
        let raw_bytes = self.raw_bytes();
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
    raw_offset: u32,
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
    raw_offset: u32,
    raw_len: u32,
    align_start: u32,
    align_end: u32,
    seq_start: u32,
    qual_start: u32,
    l_seq: u32,
    op_ref_start: u32,
    op_ref_end: u32,
    op_query_start: u32,
    next_indel_len: u32,
    next_ref_pos: u32,
    next_query_pos: u32,
    /// Byte offset (inside the record) of the next unread *effective* CIGAR op. The effective
    /// CIGAR is the stored one or the `CG` payload, which sits after SEQ/QUAL, so offsets and op
    /// counts may exceed `u16::MAX`.
    next_op_off: u32,
    /// Byte offset one past the last effective CIGAR op.
    cigar_end: u32,
    /// Code of the current op.
    op_code: u8,
    /// Indel after the current op's last column. [`EXACT_MODE`] marks a cursor of a CIGAR with a
    /// zero-length op, which mirrors `htslib`'s `resolve_cigar2` (see [`Self::advance_exact`]).
    next_indel_kind: u8,
}

const _: () = assert!(std::mem::size_of::<ActiveCursor>() == 64);

impl ActiveCursor {
    #[allow(clippy::too_many_arguments)]
    fn from_slab_multi(
        raw_offset: u32,
        raw_bytes: &[u8],
        align_start: u32,
        align_end: u32,
        cigar_start: u32,
        cigar_end: u32,
        seq_start: u32,
        qual_start: u32,
        l_seq: u32,
        target_pos: u32,
    ) -> io::Result<Option<Self>> {
        let mut cur = Self {
            raw_offset,
            raw_len: raw_bytes.len() as u32,
            align_start,
            align_end,
            seq_start,
            qual_start,
            l_seq,
            op_ref_start: 0,
            op_ref_end: 0,
            op_query_start: 0,
            next_indel_len: 0,
            next_ref_pos: align_start,
            next_query_pos: 0,
            next_op_off: cigar_start,
            cigar_end,
            op_code: 0,
            next_indel_kind: INDEL_NONE,
        };

        if cigar_has_zero_len_op(raw_bytes, cigar_start as usize, cigar_end as usize) {
            cur.init_exact(raw_bytes)?;
            return Ok(Some(cur));
        }
        if !cur.advance_to_pos(raw_bytes, target_pos)? {
            return Ok(None);
        }
        Ok(Some(cur))
    }

    /// Starts the `htslib` walk of a read with zero-length ops at its first column (`s->k == -1`
    /// of `resolve_cigar2`): the first `M`/`D`/`N`/`=`/`X` op, even a zero-length one, is current.
    ///
    /// State of an exact cursor between columns: `next_op_off` = offset of the current op
    /// (`s->k`), `next_query_pos` = `s->y`, `next_ref_pos` = the last column that took a step,
    /// `op_ref_start` = the last column served `t` (`align_start` before the first) and
    /// `op_query_start` = `y + (t - s->x)`; `op_ref_end` is `t` after a column and `0` before the
    /// first, so every column leaves the fast path and reaches [`Self::advance_exact`].
    fn init_exact(&mut self, raw_bytes: &[u8]) -> io::Result<()> {
        let mut off = self.next_op_off as usize;
        let mut y = 0u32;
        while off < self.cigar_end as usize {
            let (code, len) = Self::cigar_op_at(raw_bytes, off);
            match code {
                0 | 2 | 3 | 7 | 8 => break,
                1 | 4 => y = y.saturating_add(len),
                5 | 6 => {}
                _ => return Err(invalid_cigar_op(code)),
            }
            off += 4;
        }
        // A read without a reference-consuming op has no span and is never pushed.
        debug_assert!(off < self.cigar_end as usize);
        self.next_op_off = off as u32;
        self.next_query_pos = y;
        self.next_ref_pos = self.align_start;
        self.op_ref_start = self.align_start;
        self.op_query_start = y;
        self.op_ref_end = 0;
        self.next_indel_kind = EXACT_MODE;
        Ok(())
    }

    #[inline(always)]
    fn cigar_op_at(raw_bytes: &[u8], off: usize) -> (u8, u32) {
        let word = u32::from_le_bytes([
            raw_bytes[off],
            raw_bytes[off + 1],
            raw_bytes[off + 2],
            raw_bytes[off + 3],
        ]);
        ((word & 0x0F) as u8, word >> 4)
    }

    fn advance_to_pos(&mut self, raw_bytes: &[u8], target_pos: u32) -> io::Result<bool> {
        if self.next_indel_kind & EXACT_MODE != 0 {
            return self.advance_exact(raw_bytes, target_pos);
        }
        let mut op_off = self.next_op_off as usize;
        let mut ref_pos = self.next_ref_pos;
        let mut q_pos = self.next_query_pos;
        let cigar_end = self.cigar_end as usize;

        while op_off < cigar_end {
            let (code, len) = Self::cigar_op_at(raw_bytes, op_off);
            if code > 8 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM CIGAR op code {code}"),
                ));
            }
            op_off += 4;

            match code {
                // Reference- and query-consuming (`M`, `=`, `X`).
                0 | 7 | 8 => {
                    debug_assert!(len > 0, "zero-length ops use the exact cursor");
                    let op_end = ref_pos.saturating_add(len - 1);
                    let q_end = q_pos.saturating_add(len);
                    let r_next = ref_pos.saturating_add(len);
                    if target_pos <= op_end {
                        self.op_ref_start = ref_pos;
                        self.op_ref_end = op_end;
                        self.op_query_start = q_pos;
                        self.op_code = code;
                        self.next_op_off = op_off as u32;
                        self.next_ref_pos = r_next;
                        self.next_query_pos = q_end;
                        let (ik, il) = Self::peek_next_indel(raw_bytes, op_off, cigar_end, code)?;
                        self.next_indel_kind = ik;
                        self.next_indel_len = il;
                        return Ok(true);
                    }
                    ref_pos = r_next;
                    q_pos = q_end;
                }
                // Reference-consuming only (`D`, `N`).
                2 | 3 => {
                    debug_assert!(len > 0, "zero-length ops use the exact cursor");
                    let op_end = ref_pos.saturating_add(len - 1);
                    let r_next = ref_pos.saturating_add(len);
                    if target_pos <= op_end {
                        self.op_ref_start = ref_pos;
                        self.op_ref_end = op_end;
                        self.op_query_start = q_pos;
                        self.op_code = code;
                        self.next_op_off = op_off as u32;
                        self.next_ref_pos = r_next;
                        self.next_query_pos = q_pos;
                        let (ik, il) = Self::peek_next_indel(raw_bytes, op_off, cigar_end, code)?;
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

        self.next_op_off = op_off as u32;
        self.next_ref_pos = ref_pos;
        self.next_query_pos = q_pos;
        Ok(false)
    }

    /// The indel htslib attaches to the last base of the `cur_code` op (`resolve_cigar2`), from the
    /// op that immediately follows it (`op_off`):
    ///
    /// * `D` (when the current op is not itself `D`): all directly following `D` ops merged
    ///   (`1D2D` is `3D`); inside a deletion nothing is reported;
    /// * `I`: the following `I` ops summed, skipping `P` between them (`1I2P2I` is `3I`);
    /// * `P` followed by more ops: the `I` ops after it, up to the next `M`/`=`/`X`/`D`/`N`.
    ///
    /// Applies to `M`/`=`/`X`, `D` and `N` (so `N` followed by `D` or `I` reports it too).
    fn peek_next_indel(
        raw_bytes: &[u8],
        op_off: usize,
        cigar_end: usize,
        cur_code: u8,
    ) -> io::Result<(u8, u32)> {
        if op_off >= cigar_end {
            return Ok((INDEL_NONE, 0));
        }
        let (code, len) = Self::cigar_op_at(raw_bytes, op_off);
        if code > 8 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM CIGAR op code {code}"),
            ));
        }
        let mut off = op_off + 4;
        match code {
            2 if cur_code != 2 => {
                let mut total = u64::from(len);
                while off < cigar_end {
                    let (c, l) = Self::cigar_op_at(raw_bytes, off);
                    if c != 2 {
                        break;
                    }
                    total += u64::from(l);
                    off += 4;
                }
                Ok((INDEL_DEL, total.min(u64::from(u32::MAX)) as u32))
            }
            1 => {
                let mut total = u64::from(len);
                while off < cigar_end {
                    let (c, l) = Self::cigar_op_at(raw_bytes, off);
                    match c {
                        1 => total += u64::from(l),
                        6 => {}
                        _ => break,
                    }
                    off += 4;
                }
                Ok((INDEL_INS, total.min(u64::from(u32::MAX)) as u32))
            }
            6 if off < cigar_end => {
                let mut total = 0u64;
                while off < cigar_end {
                    let (c, l) = Self::cigar_op_at(raw_bytes, off);
                    match c {
                        1 => total += u64::from(l),
                        0 | 2 | 3 | 7 | 8 => break,
                        _ => {}
                    }
                    off += 4;
                }
                if total > 0 {
                    Ok((INDEL_INS, total.min(u64::from(u32::MAX)) as u32))
                } else {
                    Ok((INDEL_NONE, 0))
                }
            }
            _ => Ok((INDEL_NONE, 0)),
        }
    }

    /// Base and quality of query position `qpos`, or `None` if the base is below
    /// `min_base_quality`. A missing quality (`0xFF`) passes every threshold; a position past
    /// `SEQ` (a record without sequence) has none.
    #[inline(always)]
    fn base_and_qual(
        &self,
        raw_bytes: &[u8],
        qpos: usize,
        min_base_quality: u8,
    ) -> Option<(u8, u8)> {
        if qpos < self.l_seq as usize {
            let q = raw_bytes[self.qual_start as usize + qpos];
            if q < min_base_quality && q != 0xFF {
                return None;
            }
            Some((
                decode_bam_base_at(raw_bytes, self.seq_start as usize, qpos),
                q,
            ))
        } else {
            Some((0, 0xFF))
        }
    }

    /// Moves a cursor of a CIGAR with a zero-length op to column `pos` exactly as `htslib` does
    /// (`resolve_cigar2`, one step per column), leaving the op of the column in the fields the
    /// regular path reads (`op_code`, a single-column `op_ref_start == op_ref_end == pos`,
    /// `op_query_start`, the indel). Returns `false` if the read has no op left.
    ///
    /// `htslib` moves to the next op only once per column and treats a zero-length
    /// `M`/`=`/`X`/`D`/`N` as a current op, so such an op takes the first column of what follows
    /// and reports its own type there (`5M0D5M`: the sixth column is a deletion, and nothing is
    /// reported as an indel after the fifth). Columns not visited (site mode) are replayed: only
    /// the steps due before `pos` matter, not the columns. Never reports a zero-length indel.
    #[cold]
    #[inline(never)]
    fn advance_exact(&mut self, raw_bytes: &[u8], pos: u32) -> io::Result<bool> {
        let end = self.cigar_end as usize;
        let t = i64::from(pos);
        let mut off = self.next_op_off as usize;
        let mut y = i64::from(self.next_query_pos);
        let mut x = i64::from(self.op_ref_start) - (i64::from(self.op_query_start) - y);
        let mut last = i64::from(self.next_ref_pos);
        let is_aligned = |c: u8| matches!(c, 0 | 7 | 8);
        let consumes_ref = |c: u8| matches!(c, 0 | 2 | 3 | 7 | 8);
        loop {
            let (code, len) = Self::cigar_op_at(raw_bytes, off);
            let due = (last + 1).max(x + i64::from(len));
            if due > t {
                break;
            }
            // Step to the next op (`pos - s->x >= l`): directly if it is an `M`/`D`/`N`/`=`/`X`,
            // else the next such op, adding the query length of the `I`/`S` ops passed.
            if is_aligned(code) {
                y = y.saturating_add(i64::from(len));
            }
            x += i64::from(len);
            off += 4;
            loop {
                if off >= end {
                    return Ok(false);
                }
                let (c, l) = Self::cigar_op_at(raw_bytes, off);
                if c > 8 {
                    return Err(invalid_cigar_op(c));
                }
                if consumes_ref(c) {
                    break;
                }
                if matches!(c, 1 | 4) {
                    y = y.saturating_add(i64::from(l));
                }
                off += 4;
            }
            last = due;
        }
        let (code, len) = Self::cigar_op_at(raw_bytes, off);
        let (mut indel_kind, mut indel_len) = (INDEL_NONE, 0u64);
        // The last column of the op by length (never true for a zero-length op).
        if x + i64::from(len) - 1 == t && off + 4 < end {
            let (c2, l2) = Self::cigar_op_at(raw_bytes, off + 4);
            let mut k = off + 8;
            if c2 == 2 && code != 2 {
                // A deletion starts: `1D2D` is `3D`.
                indel_kind = INDEL_DEL;
                indel_len = u64::from(l2);
                while k < end {
                    let (c, l) = Self::cigar_op_at(raw_bytes, k);
                    if c != 2 {
                        break;
                    }
                    indel_len += u64::from(l);
                    k += 4;
                }
            } else if c2 == 1 {
                indel_kind = INDEL_INS;
                indel_len = u64::from(l2);
                while k < end {
                    let (c, l) = Self::cigar_op_at(raw_bytes, k);
                    match c {
                        1 => indel_len += u64::from(l),
                        6 => {}
                        _ => break,
                    }
                    k += 4;
                }
            } else if c2 == 6 && k < end {
                // `P` followed by `I` ops, up to the next `M`/`D`/`N`/`=`/`X`.
                while k < end {
                    let (c, l) = Self::cigar_op_at(raw_bytes, k);
                    if c == 1 {
                        indel_len += u64::from(l);
                    } else if consumes_ref(c) {
                        break;
                    }
                    k += 4;
                }
                if indel_len > 0 {
                    indel_kind = INDEL_INS;
                }
            }
            if indel_len == 0 {
                indel_kind = INDEL_NONE;
            }
        }
        self.next_op_off = off as u32;
        self.next_query_pos = y as u32;
        self.next_ref_pos = last as u32;
        self.op_code = code;
        self.op_ref_start = pos;
        self.op_ref_end = pos;
        self.op_query_start = (y + (t - x)).max(0) as u32;
        self.next_indel_kind = EXACT_MODE | indel_kind;
        self.next_indel_len = indel_len.min(u64::from(u32::MAX)) as u32;
        Ok(true)
    }

    #[inline(always)]
    fn segment_at(
        &mut self,
        slab: &[u8],
        pos: u32,
        min_base_quality: u8,
    ) -> io::Result<Option<SegmentEntry>> {
        let raw_off = self.raw_offset as usize;
        let raw_bytes = &slab[raw_off..raw_off + self.raw_len as usize];

        // 2-branch fast path for interior M/=/X bases (neither head, tail, nor adjacent indel).
        if pos > self.op_ref_start && pos < self.op_ref_end && matches!(self.op_code, 0 | 7 | 8) {
            let qpos = (self.op_query_start + (pos - self.op_ref_start)) as usize;
            let Some((base, qual)) = self.base_and_qual(raw_bytes, qpos, min_base_quality) else {
                return Ok(None);
            };
            return Ok(Some(SegmentEntry {
                raw_offset: self.raw_offset,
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
                raw_offset: self.raw_offset,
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

        let Some((base, qual)) = self.base_and_qual(raw_bytes, qpos, min_base_quality) else {
            return Ok(None);
        };

        Ok(Some(SegmentEntry {
            raw_offset: self.raw_offset,
            query_pos: qpos as u32,
            indel_len,
            flags,
            base,
            qual,
            _pad: 0,
        }))
    }
}

/// Per-reader context of the `max_depth` admission restarts (see [`PileupEngine::run_window`],
/// [`PileupEngine::run_region_task_sites`] and the multi-BAM pileup).
pub(crate) struct AdmitCtx<'a> {
    pub(crate) index: &'a BamIndex,
    /// Index leaf shift (`min_shift`; 14 for BAI).
    pub(crate) min_shift: u8,
    pub(crate) exclude_unmapped: bool,
    pub(crate) stats: Option<&'a Progress>,
}

impl<'a> AdmitCtx<'a> {
    pub(crate) fn new(
        index: &'a BamIndex,
        exclude_unmapped: bool,
        stats: Option<&'a Progress>,
    ) -> Self {
        Self {
            index,
            min_shift: leaf_min_shift(index),
            exclude_unmapped,
            stats,
        }
    }
}

/// Outcome of one pass over a window stream.
enum PassEnd {
    Done,
    /// The stream was cut short by cancellation: only the columns emitted so far are final.
    Cancelled,
    /// Column `resume_pos` (1-based) is not certain with this stream; nothing at or after it was
    /// emitted.
    Uncertain {
        resume_pos: usize,
    },
}

pub(crate) struct PileupEngine {
    active: Vec<ActiveCursor>,
    slab: Vec<u8>,
    live_bytes: usize,
    entries: Vec<SegmentEntry>,
    /// `htslib` read admission; fully reset by `begin_contig` at the start of every pass, so no
    /// state survives between tasks.
    admission: Admission,
    /// Site mode scratch: sorted disjoint complete-start intervals of the current task.
    site_ivs: Vec<(u64, u64)>,
}

/// Stream of a restarted site task pass.
struct SiteRestart {
    /// 0-based start of the look-back leaf; `0` means an exact stream from the contig's start.
    l: u64,
    /// End (exclusive, 0-based) of the look-back's complete range `[l + 1, e)`.
    e: u64,
    chunks: Vec<Chunk>,
    /// Complete-start intervals of the stream (unused when `l == 0`).
    ivs: Vec<(u64, u64)>,
}

/// Sorts `ivs` and merges intervals that overlap or touch with at most one start between them:
/// when one query ends exactly where the next query's leaf begins, the start at that boundary is
/// complete as well (reads that end there overlap the first query's last leaf).
pub(crate) fn normalize_intervals(ivs: &mut Vec<(u64, u64)>) {
    ivs.sort_unstable();
    let mut w = 0usize;
    for r in 1..ivs.len() {
        let (lo, hi) = ivs[r];
        if lo <= ivs[w].1.saturating_add(1) {
            ivs[w].1 = ivs[w].1.max(hi);
        } else {
            w += 1;
            ivs[w] = (lo, hi);
        }
    }
    ivs.truncate(w + 1);
}

/// Reference span of `raw`'s effective (CG-resolved) CIGAR, as `bam_cigar2rlen` computes it.
#[inline(always)]
pub(crate) fn read_ref_span(raw: &[u8]) -> io::Result<u64> {
    if u16::from_le_bytes([raw[12], raw[13]]) == 1 {
        let off = 32 + usize::from(raw[8]);
        if let Some(b) = raw.get(off..off + 4) {
            let word = u32::from_le_bytes([b[0], b[1], b[2], b[3]]);
            let code = word & 0x0F;
            // A lone `<l_seq>S` may still be a `CG` placeholder; every other single op is final.
            if code != 4 {
                if code > 8 {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        format!("invalid BAM CIGAR op code {code}"),
                    ));
                }
                return Ok(if matches!(code, 0 | 2 | 3 | 7 | 8) {
                    u64::from(word >> 4)
                } else {
                    0
                });
            }
        }
    }
    effective_ref_span(raw)
}

impl PileupEngine {
    pub(crate) fn new() -> Self {
        Self {
            active: Vec::new(),
            slab: Vec::new(),
            live_bytes: 0,
            entries: Vec::new(),
            admission: Admission::new(PileupConfig::default().max_depth),
            site_ivs: Vec::new(),
        }
    }

    #[inline]
    pub(crate) fn has_active(&self) -> bool {
        !self.active.is_empty()
    }

    fn compact_slab(&mut self) {
        let mut write = 0usize;
        for cur in &mut self.active {
            let src_hdr = (cur.raw_offset as usize) - 4;
            let framed_len = (cur.raw_len as usize) + 4;
            debug_assert!(write <= src_hdr);
            if write != src_hdr {
                self.slab.copy_within(src_hdr..src_hdr + framed_len, write);
            }
            cur.raw_offset = (write + 4) as u32;
            write += framed_len;
        }
        self.slab.truncate(write);
        self.live_bytes = write;
    }

    #[inline]
    fn append_to_slab(&mut self, raw: &[u8]) -> io::Result<u32> {
        let raw_len_u32 = u32::try_from(raw.len()).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM record exceeds u32::MAX")
        })?;
        let framed_len = raw.len().checked_add(4).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM slab frame size overflow")
        })?;

        if self.active.is_empty() {
            self.slab.clear();
            self.live_bytes = 0;
        } else if (self.slab.len() >= SLAB_COMPACT_THRESHOLD
            && self.live_bytes.saturating_mul(2) < self.slab.len())
            || self.slab.len().saturating_add(framed_len) > u32::MAX as usize
        {
            self.compact_slab();
            if self.slab.len().saturating_add(framed_len) > u32::MAX as usize {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    "BAM pileup active slab exceeds 4 GiB",
                ));
            }
        }

        self.slab.reserve(framed_len);
        self.slab.extend_from_slice(&raw_len_u32.to_le_bytes());
        let raw_offset = self.slab.len() as u32;
        self.slab.extend_from_slice(raw);
        self.live_bytes += framed_len;
        Ok(raw_offset)
    }

    #[inline]
    pub(crate) fn prune_expired(&mut self, cur_pos: usize) {
        let mut write_idx = 0usize;
        for read_idx in 0..self.active.len() {
            let cur = self.active[read_idx];
            if cur_pos <= cur.align_end as usize {
                if write_idx != read_idx {
                    self.active[write_idx] = cur;
                }
                write_idx += 1;
            } else {
                self.live_bytes = self.live_bytes.saturating_sub(cur.raw_len as usize + 4);
            }
        }
        self.active.truncate(write_idx);
        if self.active.is_empty() {
            self.slab.clear();
            self.live_bytes = 0;
        }
    }

    #[inline]
    #[allow(clippy::too_many_arguments)]
    fn push_single_op_raw(
        &mut self,
        raw: &[u8],
        align_start: usize,
        align_end: usize,
        target_pos: usize,
        l_read_name: usize,
        code: u8,
        op_len: u32,
    ) -> io::Result<()> {
        if align_end < target_pos {
            return Ok(());
        }
        let align_start_u32 = u32::try_from(align_start).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM alignment start overflow")
        })?;
        let align_end_u32 = u32::try_from(align_end).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM alignment end overflow")
        })?;
        let _ = u32::try_from(target_pos).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM target position overflow")
        })?;

        let l_seq = u32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]) as usize;
        let cigar_start = 32 + l_read_name;
        let seq_start = cigar_start + 4;
        let qual_start = seq_start + l_seq.div_ceil(2);
        check_record_covers_seq_qual(raw.len(), qual_start, l_seq)?;
        let raw_offset = self.append_to_slab(raw)?;
        self.active.push(ActiveCursor {
            raw_offset,
            raw_len: raw.len() as u32,
            align_start: align_start_u32,
            align_end: align_end_u32,
            seq_start: seq_start as u32,
            qual_start: qual_start as u32,
            l_seq: l_seq as u32,
            op_ref_start: align_start_u32,
            op_ref_end: align_end_u32,
            op_query_start: 0,
            next_indel_len: 0,
            next_ref_pos: align_end_u32.saturating_add(1),
            next_query_pos: if matches!(code, 0 | 7 | 8) { op_len } else { 0 },
            next_op_off: (cigar_start + 4) as u32,
            cigar_end: (cigar_start + 4) as u32,
            op_code: code,
            next_indel_kind: INDEL_NONE,
        });
        Ok(())
    }

    /// Pushes a read whose effective CIGAR is walked by [`ActiveCursor`]. `eff` locates that CIGAR
    /// (the stored one or the `CG` payload); `SEQ`/`QUAL` always follow the *stored* CIGAR.
    #[allow(clippy::too_many_arguments)]
    fn push_multi_op_raw(
        &mut self,
        raw: &[u8],
        align_start: usize,
        align_end: usize,
        target_pos: usize,
        l_read_name: usize,
        eff: EffCigar,
    ) -> io::Result<()> {
        if align_end < target_pos {
            return Ok(());
        }
        let align_start_u32 = u32::try_from(align_start).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM alignment start overflow")
        })?;
        let align_end_u32 = u32::try_from(align_end).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM alignment end overflow")
        })?;
        let target_pos_u32 = u32::try_from(target_pos).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM target position overflow")
        })?;
        let cigar_start = u32::try_from(eff.off)
            .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "BAM CIGAR offset overflow"))?;

        let cigar_end = u32::try_from(eff.off + eff.n_ops as usize * 4).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM CIGAR end offset overflow")
        })?;
        let n_cigar_stored = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
        let l_seq = u32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]) as usize;
        let seq_start = 32 + l_read_name + n_cigar_stored * 4;
        let qual_start = seq_start + l_seq.div_ceil(2);
        check_record_covers_seq_qual(raw.len(), qual_start, l_seq)?;
        debug_assert!(eff.off + eff.n_ops as usize * 4 <= raw.len());
        // The caller's end must be the htslib `bam_cigar2rlen` span of the effective CIGAR.
        debug_assert_eq!(
            crate::ext::effective_ref_span(raw).ok(),
            Some((align_end - align_start + 1) as u64),
            "pileup align_end disagrees with the effective CIGAR span"
        );

        let raw_offset = self.append_to_slab(raw)?;
        let prev_slab_len = (raw_offset as usize) - 4;
        let framed_len = raw.len() + 4;
        let raw_bytes = slab_slice(&self.slab, raw_offset);
        match ActiveCursor::from_slab_multi(
            raw_offset,
            raw_bytes,
            align_start_u32,
            align_end_u32,
            cigar_start,
            cigar_end,
            seq_start as u32,
            qual_start as u32,
            l_seq as u32,
            target_pos_u32,
        ) {
            Ok(Some(cur)) => self.active.push(cur),
            Ok(None) => {
                self.slab.truncate(prev_slab_len);
                self.live_bytes -= framed_len;
            }
            Err(e) => {
                self.slab.truncate(prev_slab_len);
                self.live_bytes -= framed_len;
                return Err(e);
            }
        }
        Ok(())
    }

    /// Pushes a record whose `align_end` (computed from the effective CIGAR by the caller) is known.
    /// The caller has already decided (`max_depth` admission) that the read is kept.
    #[inline]
    fn push_from_raw_slice(
        &mut self,
        raw: &[u8],
        align_start: usize,
        align_end: usize,
        target_pos: usize,
    ) -> io::Result<()> {
        let n_cigar_op = u16::from_le_bytes([raw[12], raw[13]]);
        if n_cigar_op == 0 {
            return Ok(());
        }
        let l_read_name = usize::from(raw[8]);
        if n_cigar_op == 1 {
            let cigar_start = 32 + l_read_name;
            let word = u32::from_le_bytes([
                raw[cigar_start],
                raw[cigar_start + 1],
                raw[cigar_start + 2],
                raw[cigar_start + 3],
            ]);
            let code = (word & 0x0F) as u8;
            if code > 8 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM CIGAR op code {code}"),
                ));
            }
            if code != 4 {
                if !matches!(code, 0 | 2 | 3 | 7 | 8) {
                    return Ok(());
                }
                let op_len = word >> 4;
                if op_len == 0 {
                    return Ok(());
                }
                return self.push_single_op_raw(
                    raw,
                    align_start,
                    align_end,
                    target_pos,
                    l_read_name,
                    code,
                    op_len,
                );
            }
        }
        let eff = effective_cigar(raw)?;
        if n_cigar_op == 1 && !eff.from_cg {
            return Ok(());
        }
        self.push_multi_op_raw(raw, align_start, align_end, target_pos, l_read_name, eff)
    }

    #[inline]
    pub(crate) fn step_pos(&mut self, pos: usize, min_base_quality: u8) -> io::Result<bool> {
        self.entries.clear();
        if self.active.is_empty() {
            return Ok(false);
        }
        self.entries.reserve(self.active.len());
        let pos_u32 = pos as u32;
        let mut write_idx = 0usize;
        for read_idx in 0..self.active.len() {
            let maybe_entry = {
                let cur = &mut self.active[read_idx];
                if pos_u32 > cur.align_end {
                    let framed_len = (cur.raw_len as usize) + 4;
                    self.live_bytes = self.live_bytes.saturating_sub(framed_len);
                    continue;
                }
                cur.segment_at(&self.slab, pos_u32, min_base_quality)?
            };
            if write_idx != read_idx {
                self.active[write_idx] = self.active[read_idx];
            }
            if let Some(entry) = maybe_entry {
                self.entries.push(entry);
            }
            write_idx += 1;
        }
        self.active.truncate(write_idx);
        if self.active.is_empty() {
            self.slab.clear();
            self.live_bytes = 0;
        }
        Ok(!self.entries.is_empty())
    }

    #[inline]
    pub(crate) fn column_view(&self, ref_id: usize, position: Position) -> PileupColumn<'_> {
        PileupColumn {
            reference_sequence_id: ref_id,
            position,
            slab: &self.slab,
            entries: &self.entries,
        }
    }

    pub(crate) fn clear_active(&mut self) {
        self.active.clear();
        self.entries.clear();
        self.slab.clear();
        self.live_bytes = 0;
        if self.slab.capacity() > SLAB_MAX_RETAINED_CAP {
            self.slab.shrink_to(SLAB_COMPACT_THRESHOLD);
        }
    }

    /// Pushes a read that [`Admission`] kept and that reaches `target_pos` (1-based).
    #[inline]
    pub(crate) fn push_admitted(
        &mut self,
        raw: &[u8],
        align_start: usize,
        align_end: usize,
        target_pos: usize,
    ) -> io::Result<()> {
        self.push_from_raw_slice(raw, align_start, align_end, target_pos)
    }

    /// Streams one window and emits its columns exactly as an `htslib` `bam_plp` iterator over
    /// the whole contig would (`max_depth` admission, see [`PileupConfig::max_depth`]).
    ///
    /// Every mapped read of the stream is admitted, whether or not it reaches the window; only
    /// kept reads that cover the current column enter the active set. The stream starts at the
    /// index leaf of `task.fetch_interval`, so reads at starts up to that leaf cannot be decided
    /// ([`Verdict::Unknown`]). A column covered by such a read is not emitted from this pass:
    /// the pass aborts and the window is re-run with a stream that starts further back (4x longer
    /// look-back each time, ending at the contig's first record, which is always exact), emitting
    /// only the columns not yet emitted. Restarts affect cost only, never the output.
    ///
    /// Returns `false` if cancellation cut the stream short: the columns emitted before are exact
    /// but the window is incomplete (never a column built from the reads admitted so far).
    pub(crate) fn run_window<F>(
        &mut self,
        task: &WindowTask,
        stream: &mut BlockStream,
        config: PileupConfig,
        ctx: &AdmitCtx<'_>,
        mut on_column: F,
    ) -> io::Result<bool>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        let (emit_start, emit_end) = task.emit_range();
        let ref_id = task.reference_sequence_id;
        let (fetch_start, fetch_end) = task.fetch_range();
        self.admission.set_maxcnt(config.max_depth);

        // `task.bgzf_chunks` is the index query of `fetch_interval`; by leaf invariance it equals
        // the query of the leaf containing `fetch_start` (0-based `Yq`).
        let mut leaf = leaf_floor((fetch_start - 1) as u64, ctx.min_shift);
        let mut complete = if leaf == 0 {
            Complete::All
        } else {
            Complete::From(leaf + 1)
        };
        let mut restart_chunks: Vec<Chunk> = Vec::new();
        let mut restarted = false;
        let mut resume = emit_start;
        loop {
            let chunks: &[Chunk] = if restarted {
                &restart_chunks
            } else {
                &task.bgzf_chunks
            };
            let resume_pos = match self.run_window_pass(
                ref_id,
                emit_end,
                stream,
                chunks,
                complete,
                resume,
                config,
                &mut on_column,
            )? {
                PassEnd::Done => break,
                PassEnd::Cancelled => {
                    self.clear_active();
                    return Ok(false);
                }
                PassEnd::Uncertain { resume_pos } => resume_pos,
            };
            if stream.is_cancelled() {
                self.clear_active();
                return Ok(false);
            }
            debug_assert!(resume_pos >= resume);
            resume = resume_pos;
            let resume0 = (resume_pos - 1) as u64;
            let new_leaf = if restarted {
                leaf_floor(
                    resume0.saturating_sub(4u64.saturating_mul(resume0 - leaf)),
                    ctx.min_shift,
                )
            } else {
                // Strictly before the query leaf and before the first undecided read, so that read
                // becomes a complete start of the new stream.
                let first_unknown = self
                    .admission
                    .unknown_min_start0()
                    .map_or(u64::MAX, |s| s.saturating_sub(1));
                leaf_floor(first_unknown.min(leaf - 1), ctx.min_shift)
            };
            debug_assert!(new_leaf < leaf);
            leaf = new_leaf;
            complete = if leaf == 0 {
                Complete::All
            } else {
                Complete::From(leaf + 1)
            };
            restart_chunks = query_index_fast(
                ctx.index,
                ref_id,
                pos_or_err(leaf as usize + 1)?,
                pos_or_err(fetch_end)?,
                ctx.exclude_unmapped,
            )?;
            if let Some(stats) = ctx.stats {
                stats.add_pileup_restart(sum_chunk_comp_bytes(&restart_chunks));
            }
            restarted = true;
        }
        self.clear_active();
        Ok(true)
    }

    /// One pass over `chunks` (the whole stream is admitted; columns `< resume` are neither
    /// stepped nor emitted).
    #[allow(clippy::too_many_arguments)]
    fn run_window_pass<F>(
        &mut self,
        ref_id: usize,
        end: usize,
        stream: &mut BlockStream,
        chunks: &[Chunk],
        complete: Complete<'_>,
        resume: usize,
        config: PileupConfig,
        on_column: &mut F,
    ) -> io::Result<PassEnd>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        self.clear_active();
        self.admission.begin_contig(ref_id, complete);

        let mut cur_pos = resume;
        let mut uncertain: Option<usize> = None;
        let end_plus_one = end.saturating_add(1);

        let cancelled = stream_task_raw_bytes(stream, ref_id, end, chunks, |raw, align_start| {
            // `bam_plp_push` skips unmapped reads before admission.
            if raw[14] & 0x04 != 0 {
                return Ok(true);
            }
            let flush_target = align_start.min(end_plus_one);
            if cur_pos < flush_target {
                // Every read with start <= column has been admitted (reads are start-sorted).
                if !self.admission.is_certain((cur_pos - 1) as u64) {
                    uncertain = Some(cur_pos);
                    return Ok(false);
                }
                self.flush_until(ref_id, &mut cur_pos, flush_target, config, on_column)?;
            }

            let span = read_ref_span(raw)?;
            let start0 = (align_start - 1) as u64;
            if self.admission.admit(start0, start0 + span) == Verdict::Keep && span > 0 {
                let align_end = align_start.saturating_add(span as usize - 1);
                if align_end >= cur_pos {
                    self.push_admitted(raw, align_start, align_end, cur_pos.max(align_start))?;
                }
            }
            Ok(true)
        })?;

        if let Some(resume_pos) = uncertain {
            self.clear_active();
            return Ok(PassEnd::Uncertain { resume_pos });
        }
        if cancelled {
            // The reads past the cut are missing: flushing now would emit too shallow columns.
            self.clear_active();
            return Ok(PassEnd::Cancelled);
        }
        if cur_pos < end_plus_one {
            if !self.admission.is_certain((cur_pos - 1) as u64) {
                self.clear_active();
                return Ok(PassEnd::Uncertain {
                    resume_pos: cur_pos,
                });
            }
            self.flush_until(ref_id, &mut cur_pos, end_plus_one, config, on_column)?;
        }
        Ok(PassEnd::Done)
    }

    /// Streams one site task and emits the columns of its targets exactly as an `htslib`
    /// `bam_plp` iterator over the whole contig would (`max_depth` admission, see
    /// [`PileupConfig::max_depth`]).
    ///
    /// `queries` are the 1-based inclusive intervals whose index queries make up
    /// `task.bgzf_chunks` (see `plan_sites_for_pileup`).
    /// For each query `[a, b]` the stream contains every read that overlaps the leaf-widened
    /// interval, so the read starts in `[leaf_floor(a - 1) + 1, leaf_end(b - 1))` are
    /// *complete*: [`Admission`] decides them exactly up to the reads at incomplete starts, which
    /// it reports as [`Verdict::Unknown`].
    ///
    /// Every mapped read of the stream is admitted, whether or not it reaches a target; only kept
    /// reads that cover the current column enter the active set. The first column of every
    /// contiguous emitted segment (each target start and each jump) is checked with
    /// [`Admission::is_certain`]; if it is not certain the pass aborts and the task is re-run from
    /// that target with a stream that starts further back (4x longer look-back each time,
    /// ending at the contig's first record, which is always exact), emitting only the columns not
    /// emitted yet. Restarts affect cost only, never the output.
    ///
    /// Returns `false` if cancellation cut the stream short: the columns emitted before are exact
    /// but later targets (or the rest of one) are missing (see [`Self::run_window`]).
    pub(crate) fn run_region_task_sites<F>(
        &mut self,
        task: &RegionTask,
        queries: &[(Position, Position)],
        stream: &mut BlockStream,
        config: PileupConfig,
        ctx: &AdmitCtx<'_>,
        mut on_column: F,
    ) -> io::Result<bool>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        if task.targets.is_empty() {
            return Ok(true);
        }
        self.admission.set_maxcnt(config.max_depth);
        let mut ivs = std::mem::take(&mut self.site_ivs);
        ivs.clear();
        for &(a, b) in queries {
            let y = leaf_floor((a.get() - 1) as u64, ctx.min_shift);
            let lo = if y == 0 { 0 } else { y + 1 };
            ivs.push((lo, leaf_end((b.get() - 1) as u64, ctx.min_shift)));
        }
        normalize_intervals(&mut ivs);
        let result =
            self.run_sites_with_restarts(task, queries, &ivs, stream, config, ctx, &mut on_column);
        self.site_ivs = ivs;
        self.clear_active();
        result
    }

    #[allow(clippy::too_many_arguments)]
    fn run_sites_with_restarts<F>(
        &mut self,
        task: &RegionTask,
        queries: &[(Position, Position)],
        task_ivs: &[(u64, u64)],
        stream: &mut BlockStream,
        config: PileupConfig,
        ctx: &AdmitCtx<'_>,
        on_column: &mut F,
    ) -> io::Result<bool>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        let ref_id = task.reference_sequence_id;
        let targets = &task.targets;
        let max_end_bp = task.max_target_end.get();
        let shift = ctx.min_shift;
        let mut target_idx = 0usize;
        let mut cur_pos = targets[0].start.get();
        let mut restart: Option<SiteRestart> = None;
        loop {
            let (chunks, complete): (&[Chunk], Complete<'_>) = match &restart {
                None => (&task.bgzf_chunks, Complete::Intervals(task_ivs)),
                Some(r) if r.l == 0 => (&r.chunks, Complete::All),
                Some(r) => (&r.chunks, Complete::Intervals(&r.ivs)),
            };
            match self.run_sites_pass(
                ref_id,
                targets,
                max_end_bp,
                &mut target_idx,
                &mut cur_pos,
                stream,
                chunks,
                complete,
                config,
                on_column,
            )? {
                PassEnd::Done => return Ok(true),
                PassEnd::Cancelled => return Ok(false),
                PassEnd::Uncertain { .. } => {}
            }
            if stream.is_cancelled() {
                return Ok(false);
            }
            // Column `cur_pos` of target `target_idx` is not certain: nothing at or after it was
            // emitted. Choose the new stream start `l` (an index leaf start, 0-based).
            let k = target_idx;
            let c0 = (cur_pos - 1) as u64;
            let in_restart = restart.as_ref().filter(|r| r.l <= c0 && c0 < r.e);
            let l = if let Some(r) = in_restart {
                // Already restarted for this column: 4x longer look-back.
                debug_assert!(r.l > 0, "an exact stream is always certain");
                let dist = c0 - r.l;
                leaf_floor(
                    c0.saturating_sub(dist.saturating_mul(4)).min(r.l - 1),
                    shift,
                )
            } else {
                // Leaf start `y` of the query interval containing the column.
                let y = queries
                    .iter()
                    .filter_map(|&(a, b)| {
                        let y = leaf_floor((a.get() - 1) as u64, shift);
                        (y <= c0 && c0 < leaf_end((b.get() - 1) as u64, shift)).then_some(y)
                    })
                    .max()
                    .unwrap_or_else(|| leaf_floor(c0, shift));
                if y == 0 {
                    0
                } else {
                    // Strictly before the query leaf and before the first undecided read that
                    // covers the column, so that read becomes a complete start of the new stream.
                    let first_unknown =
                        self.admission.first_unknown_start_covering(c0).unwrap_or(y);
                    leaf_floor(first_unknown.saturating_sub(1).min(y - 1), shift)
                }
            };
            let target_end = targets[k].end;
            let chunks = if l == 0 {
                // Exact fallback: a contiguous stream from the contig's first record.
                query_index_fast(
                    ctx.index,
                    ref_id,
                    Position::MIN,
                    task.max_target_end,
                    ctx.exclude_unmapped,
                )?
            } else {
                // The look-back query up to the end of target `k`, plus the original chunks (from
                // the look-back's first record on) which cover the later targets.
                let mut chunks = query_index_fast(
                    ctx.index,
                    ref_id,
                    pos_or_err(l as usize + 1)?,
                    target_end,
                    ctx.exclude_unmapped,
                )?;
                let first = chunks.iter().map(|c| c.start()).min();
                for c in &task.bgzf_chunks {
                    match first {
                        Some(f) if c.end() <= f => {}
                        Some(f) => chunks.push(Chunk::new(c.start().max(f), c.end())),
                        None => chunks.push(*c),
                    }
                }
                merge_bgzf_chunks(chunks, 0)
            };
            let e = leaf_end((target_end.get() - 1) as u64, shift);
            let mut ivs = restart.take().map(|r| r.ivs).unwrap_or_default();
            ivs.clear();
            if l > 0 {
                ivs.push((l + 1, e));
                for &(lo, hi) in task_ivs {
                    if hi > l + 1 {
                        ivs.push((lo.max(l + 1), hi));
                    }
                }
                normalize_intervals(&mut ivs);
            }
            if let Some(stats) = ctx.stats {
                stats.add_pileup_restart(sum_chunk_comp_bytes(&chunks));
            }
            restart = Some(SiteRestart { l, e, chunks, ivs });
        }
    }

    /// One pass over `chunks`. `target_idx` / `cur_pos` are the first target / column still to emit
    /// and are advanced as columns are emitted. Returns [`PassEnd::Uncertain`] iff the pass stopped
    /// because column `cur_pos` of target `target_idx` is not certain (nothing at or after it was
    /// emitted), and [`PassEnd::Cancelled`] if cancellation cut the stream short.
    #[allow(clippy::too_many_arguments)]
    fn run_sites_pass<F>(
        &mut self,
        ref_id: usize,
        targets: &[TargetRegion],
        max_end_bp: usize,
        target_idx: &mut usize,
        cur_pos: &mut usize,
        stream: &mut BlockStream,
        chunks: &[Chunk],
        complete: Complete<'_>,
        config: PileupConfig,
        on_column: &mut F,
    ) -> io::Result<PassEnd>
    where
        F: FnMut(PileupColumn<'_>) -> io::Result<()>,
    {
        self.clear_active();
        self.admission.begin_contig(ref_id, complete);
        let mut uncertain = false;

        let cancelled =
            stream_task_raw_bytes(stream, ref_id, max_end_bp, chunks, |raw, align_start| {
                // `bam_plp_push` skips unmapped reads before admission.
                if raw[14] & 0x04 != 0 {
                    return Ok(true);
                }
                // Columns before this read's start are final (the call is a no-op otherwise).
                if *cur_pos < align_start
                    && self.flush_sites_until(
                        ref_id,
                        targets,
                        target_idx,
                        cur_pos,
                        align_start,
                        config,
                        on_column,
                    )?
                {
                    uncertain = true;
                    return Ok(false);
                }
                if *target_idx >= targets.len() {
                    return Ok(false);
                }

                let span = read_ref_span(raw)?;
                let start0 = (align_start - 1) as u64;
                match self.admission.admit(start0, start0 + span) {
                    Verdict::Keep if span > 0 => {
                        let align_end = align_start.saturating_add(span as usize - 1);
                        if align_end >= *cur_pos {
                            self.push_admitted(
                                raw,
                                align_start,
                                align_end,
                                (*cur_pos).max(align_start),
                            )?;
                        }
                    }
                    _ => {}
                }
                Ok(true)
            })?;

        if cancelled && !uncertain {
            // The reads past the cut are missing: flushing now would emit too shallow columns.
            self.clear_active();
            return Ok(PassEnd::Cancelled);
        }
        if !uncertain {
            uncertain = self.flush_sites_until(
                ref_id,
                targets,
                target_idx,
                cur_pos,
                usize::MAX,
                config,
                on_column,
            )?;
        }
        self.clear_active();
        Ok(if uncertain {
            PassEnd::Uncertain {
                resume_pos: *cur_pos,
            }
        } else {
            PassEnd::Done
        })
    }

    /// Emits the columns of the targets in `[cur_pos, limit_pos)`; every read with a start `<=` the
    /// next column has been admitted. Returns `true` (nothing emitted at or after the column) as
    /// soon as the first column of a segment is not certain.
    #[allow(clippy::too_many_arguments)]
    fn flush_sites_until<F>(
        &mut self,
        ref_id: usize,
        targets: &[TargetRegion],
        target_idx: &mut usize,
        cur_pos: &mut usize,
        limit_pos: usize,
        config: PileupConfig,
        on_column: &mut F,
    ) -> io::Result<bool>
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
                // A segment lies inside one target, which lies inside one complete interval:
                // certainty cannot change within it (no read is admitted meanwhile).
                if !self.admission.is_certain((*cur_pos - 1) as u64) {
                    return Ok(true);
                }
                if !self.has_active() && config.skip_empty {
                    *cur_pos = stop;
                } else {
                    self.flush_until(ref_id, cur_pos, stop, config, on_column)?;
                }
            }
            if *cur_pos > t_end {
                *target_idx += 1;
                if *target_idx < targets.len() {
                    let next_start = targets[*target_idx].start.get();
                    *cur_pos = next_start;
                    if next_start >= limit_pos && self.has_active() {
                        self.prune_expired(next_start);
                    }
                }
            }
        }
        Ok(false)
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

            let has_entries = self.step_pos(pos, config.min_base_quality)?;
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

thread_local! {
    static LOCAL_PILEUP_ENGINES: RefCell<Vec<PileupEngine>> = const { RefCell::new(Vec::new()) };
}

pub(crate) struct LocalPileupEngine {
    engine: Option<PileupEngine>,
}

impl LocalPileupEngine {
    #[inline]
    pub(crate) fn get_mut(&mut self) -> &mut PileupEngine {
        self.engine.as_mut().expect("local pileup engine present")
    }
}

impl Drop for LocalPileupEngine {
    fn drop(&mut self) {
        if let Some(engine) = self.engine.take() {
            return_local_pileup_engine(engine);
        }
    }
}

#[inline]
pub(crate) fn checkout_local_pileup_engine_raw() -> PileupEngine {
    LOCAL_PILEUP_ENGINES
        .try_with(|cell| cell.try_borrow_mut().ok().and_then(|mut v| v.pop()))
        .ok()
        .flatten()
        .unwrap_or_else(PileupEngine::new)
}

#[inline]
pub(crate) fn return_local_pileup_engine(mut engine: PileupEngine) {
    engine.clear_active();
    let _ = LOCAL_PILEUP_ENGINES.try_with(|cell| {
        if let Ok(mut v) = cell.try_borrow_mut()
            && v.len() < MAX_THREAD_LOCAL_ENGINES
        {
            v.push(engine);
        }
    });
}

#[inline]
pub(crate) fn checkout_local_pileup_engine() -> LocalPileupEngine {
    LocalPileupEngine {
        engine: Some(checkout_local_pileup_engine_raw()),
    }
}
