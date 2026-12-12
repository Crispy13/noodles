//! 32-byte raw BAM header filter pushdown.

use noodles_bam::RecordRef;
use noodles_sam::alignment::record::{Flags, MappingQuality};

/// Predicate pushed down into [`BlockStream`](crate::BlockStream) to skip unwanted BAM records
/// directly from their 32-byte binary header before parsing or validating record bodies.
///
/// # Pileup Column Existence
///
/// Reads rejected by [`RecordFilter`] never enter `PileupEngine` and are invisible to the
/// `max_depth` admission ([`PileupConfig::max_depth`](crate::PileupConfig::max_depth) behaves exactly
/// as an `htslib` pileup iterator fed with only the matching reads, so rejected reads neither
/// count towards nor get dropped by it; `UNMAPPED` reads are skipped by the pileup regardless
/// of the filter). With [`PileupConfig::skip_empty`](crate::PileupConfig::skip_empty) enabled (`true` by default), a site
/// covered only by rejected reads emits no [`PileupColumn`](crate::PileupColumn). If downstream logic needs an empty
/// column at sites covered only by e.g. `SECONDARY` or non-proper-pair reads, exclude only
/// `Flags::UNMAPPED` on [`RecordFilter`] and filter remaining reads inside the column callback.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::RecordFilter;
///
/// let filter = RecordFilter::mapped_primary()
///     .min_mapq(20)
///     .proper_pair()
///     .abs_tlen_range(50, 1000);
///
/// assert_eq!(filter.min_mapq, 20);
/// assert_eq!(filter.min_abs_tlen, 50);
/// assert_eq!(filter.max_abs_tlen, Some(1000));
/// assert!(!filter.is_noop());
/// ```
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct RecordFilter {
    /// Reject any record where `(flags & exclude_flags) != 0`.
    pub exclude_flags: u16,
    /// Require `(flags & include_flags) == include_flags`.
    pub include_flags: u16,
    /// Reject records with MAPQ strictly below `min_mapq`.
    pub min_mapq: u8,
    /// When `true` and `min_mapq > 0`, reject BAM missing MAPQ (`255`) as well.
    pub exclude_missing_mapq: bool,
    /// Minimum read sequence length (`l_seq >= min_read_len`).
    pub min_read_len: u32,
    /// Optional maximum read sequence length (`l_seq <= max`).
    pub max_read_len: Option<u32>,
    /// Minimum absolute template length (`tlen.unsigned_abs() >= min_abs_tlen`).
    pub min_abs_tlen: u32,
    /// Optional maximum absolute template length (`tlen.unsigned_abs() <= max`).
    pub max_abs_tlen: Option<u32>,
    /// Optional required BAM `refID` (`0..n_ref`, or `-1` for unplaced unmapped).
    pub ref_id: Option<i32>,
}

impl RecordFilter {
    /// Returns a no-op filter accepting every BAM record.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    ///
    /// assert!(RecordFilter::all().is_noop());
    /// ```
    #[inline]
    pub const fn all() -> Self {
        Self {
            exclude_flags: 0,
            include_flags: 0,
            min_mapq: 0,
            exclude_missing_mapq: false,
            min_read_len: 0,
            max_read_len: None,
            min_abs_tlen: 0,
            max_abs_tlen: None,
            ref_id: None,
        }
    }

    /// Returns a filter accepting only mapped primary non-duplicate QC-passing alignments.
    ///
    /// Excludes `UNMAPPED | SECONDARY | SUPPLEMENTARY | DUPLICATE | QC_FAIL`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// let filter = RecordFilter::mapped_primary();
    /// let dropped = Flags::UNMAPPED
    ///     | Flags::SECONDARY
    ///     | Flags::SUPPLEMENTARY
    ///     | Flags::DUPLICATE
    ///     | Flags::QC_FAIL;
    /// assert_eq!(filter.exclude_flags, dropped.bits());
    /// ```
    ///
    /// `samtools depth` and `pysam` do not drop `SUPPLEMENTARY` by default. For their set use
    /// `RecordFilter::all().exclude_flags(Flags::UNMAPPED | Flags::SECONDARY | Flags::QC_FAIL | Flags::DUPLICATE)`.
    #[inline]
    pub const fn mapped_primary() -> Self {
        let mask = Flags::UNMAPPED.bits()
            | Flags::SECONDARY.bits()
            | Flags::SUPPLEMENTARY.bits()
            | Flags::DUPLICATE.bits()
            | Flags::QC_FAIL.bits();
        let mut f = Self::all();
        f.exclude_flags = mask;
        f
    }

    /// Returns a filter matching only unplaced unmapped records (`refID == -1`).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{RawRecord, RecordFilter};
    ///
    /// // The default `RawRecord` is an unmapped record without a reference sequence.
    /// let record = RawRecord::default();
    /// assert!(RecordFilter::unplaced_unmapped().matches_raw_head(record.as_bytes()));
    /// assert!(!RecordFilter::mapped_primary().matches_raw_head(record.as_bytes()));
    /// ```
    #[inline]
    pub const fn unplaced_unmapped() -> Self {
        let mut f = Self::all();
        f.ref_id = Some(-1);
        f
    }

    /// Rejects any record having any bit of `flags` set.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// // The set of `samtools depth` and `pysam`: skip unmapped, secondary, QC-failed and duplicate reads.
    /// let filter = RecordFilter::all()
    ///     .exclude_flags(Flags::UNMAPPED | Flags::SECONDARY | Flags::QC_FAIL | Flags::DUPLICATE);
    /// assert!(!filter.is_noop());
    /// assert!(!filter.matches_fields(Flags::DUPLICATE, None));
    /// assert!(filter.matches_fields(Flags::SUPPLEMENTARY, None));
    /// ```
    #[inline]
    pub const fn exclude_flags(mut self, flags: Flags) -> Self {
        self.exclude_flags |= flags.bits();
        self
    }

    /// Requires every bit of `flags` to be set.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// let filter = RecordFilter::all().include_flags(Flags::SEGMENTED | Flags::FIRST_SEGMENT);
    /// assert!(filter.matches_fields(Flags::SEGMENTED | Flags::FIRST_SEGMENT, None));
    /// assert!(!filter.matches_fields(Flags::SEGMENTED, None));
    /// ```
    #[inline]
    pub const fn include_flags(mut self, flags: Flags) -> Self {
        self.include_flags |= flags.bits();
        self
    }

    /// Alias for [`Self::include_flags`]: requires every bit of `flags` to be set
    /// (e.g. `Flags::PROPERLY_SEGMENTED`; see also [`Self::proper_pair`]).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// let filter = RecordFilter::all().require_flags(Flags::PROPERLY_SEGMENTED);
    /// assert_eq!(filter, RecordFilter::all().proper_pair());
    /// ```
    #[inline]
    pub const fn require_flags(self, flags: Flags) -> Self {
        self.include_flags(flags)
    }

    /// Requires `PROPERLY_SEGMENTED` flag (`0x02`).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// let filter = RecordFilter::all().proper_pair();
    /// assert!(filter.matches_fields(Flags::PROPERLY_SEGMENTED, None));
    /// assert!(!filter.matches_fields(Flags::empty(), None));
    /// ```
    #[inline]
    pub const fn proper_pair(self) -> Self {
        self.include_flags(Flags::PROPERLY_SEGMENTED)
    }

    /// Sets the minimum acceptable mapping quality (also excludes BAM `255` missing MAPQ when `> 0`).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::{Flags, MappingQuality};
    ///
    /// let filter = RecordFilter::all().min_mapq(20);
    /// assert!(filter.matches_fields(Flags::empty(), MappingQuality::new(20)));
    /// assert!(!filter.matches_fields(Flags::empty(), MappingQuality::new(19)));
    /// assert!(!filter.matches_fields(Flags::empty(), None)); // missing MAPQ (255) is rejected too
    ///
    /// let keep_missing = filter.exclude_missing_mapq(false);
    /// assert!(keep_missing.matches_fields(Flags::empty(), None));
    /// ```
    #[inline]
    pub const fn min_mapq(mut self, min_mapq: u8) -> Self {
        self.min_mapq = min_mapq;
        if min_mapq > 0 {
            self.exclude_missing_mapq = true;
        }
        self
    }

    /// Controls whether BAM missing MAPQ (`255`) is rejected when `min_mapq > 0`.
    ///
    /// See [`RecordFilter::min_mapq`].
    #[inline]
    pub const fn exclude_missing_mapq(mut self, exclude: bool) -> Self {
        self.exclude_missing_mapq = exclude;
        self
    }

    /// Requires `l_seq >= min_len`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// let filter = RecordFilter::all().min_read_len(50).max_read_len(151);
    /// assert!(filter.matches_decoded(Flags::empty(), None, Some(0), 100, 0));
    /// assert!(!filter.matches_decoded(Flags::empty(), None, Some(0), 30, 0));
    /// assert!(!filter.matches_decoded(Flags::empty(), None, Some(0), 200, 0));
    /// ```
    #[inline]
    pub const fn min_read_len(mut self, min_len: u32) -> Self {
        self.min_read_len = min_len;
        self
    }

    /// Requires `l_seq <= max_len`.
    ///
    /// See [`RecordFilter::min_read_len`].
    #[inline]
    pub const fn max_read_len(mut self, max_len: u32) -> Self {
        self.max_read_len = Some(max_len);
        self
    }

    /// Requires `min <= tlen.unsigned_abs() <= max` (e.g., `90..=150` for short cfDNA fragments).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// let filter = RecordFilter::all().abs_tlen_range(90, 150);
    /// assert!(filter.matches_decoded(Flags::empty(), None, Some(0), 100, -120)); // the sign is ignored
    /// assert!(!filter.matches_decoded(Flags::empty(), None, Some(0), 100, 300));
    /// ```
    #[inline]
    pub const fn abs_tlen_range(mut self, min: u32, max: u32) -> Self {
        self.min_abs_tlen = min;
        self.max_abs_tlen = Some(max);
        self
    }

    /// Requires the BAM reference sequence ID to equal `ref_id`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::Flags;
    ///
    /// let filter = RecordFilter::all().only_ref_id(1); // the second reference sequence of the header
    /// assert!(filter.matches_decoded(Flags::empty(), None, Some(1), 100, 0));
    /// assert!(!filter.matches_decoded(Flags::empty(), None, Some(0), 100, 0));
    /// ```
    #[inline]
    pub fn only_ref_id(mut self, ref_id: usize) -> Self {
        self.ref_id = Some(i32::try_from(ref_id).unwrap_or(i32::MIN));
        self
    }

    /// Returns `true` if this filter passes all records without inspecting any header bytes.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    ///
    /// assert!(RecordFilter::all().is_noop());
    /// assert!(!RecordFilter::all().min_mapq(1).is_noop());
    /// ```
    #[inline(always)]
    pub const fn is_noop(self) -> bool {
        self.exclude_flags == 0
            && self.include_flags == 0
            && self.min_mapq == 0
            && self.min_read_len == 0
            && self.max_read_len.is_none()
            && self.min_abs_tlen == 0
            && self.max_abs_tlen.is_none()
            && self.ref_id.is_none()
    }

    /// Evaluates the filter directly on a raw BAM record payload (returns `false` if `rec.len() < 32`).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{RawRecord, RecordFilter};
    ///
    /// let record = RawRecord::default(); // unmapped, no reference sequence
    /// assert!(RecordFilter::all().matches_raw_head(record.as_bytes()));
    /// assert!(!RecordFilter::mapped_primary().matches_raw_head(record.as_bytes()));
    /// assert!(!RecordFilter::all().matches_raw_head(&[0; 8])); // shorter than 32 bytes
    /// ```
    #[inline(always)]
    pub fn matches_raw_head(self, rec: &[u8]) -> bool {
        if rec.len() < 32 {
            return false;
        }
        self.matches_raw_head_unchecked_len(rec)
    }

    /// Evaluates the filter on a raw BAM payload already verified to have `rec.len() >= 32`.
    #[inline(always)]
    pub(crate) fn matches_raw_head_unchecked_len(self, rec: &[u8]) -> bool {
        debug_assert!(rec.len() >= 32);
        let flags = u16::from_le_bytes([rec[14], rec[15]]);
        if (flags & self.exclude_flags) != 0 {
            return false;
        }
        if (flags & self.include_flags) != self.include_flags {
            return false;
        }
        if self.min_mapq > 0 {
            let mapq = rec[9];
            if mapq == 255 {
                if self.exclude_missing_mapq {
                    return false;
                }
            } else if mapq < self.min_mapq {
                return false;
            }
        }
        if let Some(target_tid) = self.ref_id {
            let tid = i32::from_le_bytes([rec[0], rec[1], rec[2], rec[3]]);
            // Invalid targets/ids (`< -1`) never match, in line with the decoded paths.
            if tid != target_tid || tid < -1 {
                return false;
            }
        }
        if self.min_read_len > 0 || self.max_read_len.is_some() {
            let l_seq = u32::from_le_bytes([rec[16], rec[17], rec[18], rec[19]]);
            if l_seq < self.min_read_len {
                return false;
            }
            if let Some(max_len) = self.max_read_len
                && l_seq > max_len
            {
                return false;
            }
        }
        if self.min_abs_tlen > 0 || self.max_abs_tlen.is_some() {
            let tlen = i32::from_le_bytes([rec[28], rec[29], rec[30], rec[31]]).unsigned_abs();
            if tlen < self.min_abs_tlen {
                return false;
            }
            if let Some(max_tlen) = self.max_abs_tlen
                && tlen > max_tlen
            {
                return false;
            }
        }
        true
    }

    /// Evaluates all flag and MAPQ predicates on decoded fields (legacy helper; preserves compatibility).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RecordFilter;
    /// use noodles_sam::alignment::record::{Flags, MappingQuality};
    ///
    /// let filter = RecordFilter::mapped_primary().min_mapq(30);
    /// assert!(filter.matches_fields(Flags::empty(), MappingQuality::new(60)));
    /// assert!(!filter.matches_fields(Flags::SECONDARY, MappingQuality::new(60)));
    /// ```
    #[inline(always)]
    pub fn matches_fields(self, flags: Flags, mapq: Option<MappingQuality>) -> bool {
        let bits = flags.bits();
        if (bits & self.exclude_flags) != 0 {
            return false;
        }
        if (bits & self.include_flags) != self.include_flags {
            return false;
        }
        if self.min_mapq > 0 {
            match mapq {
                None => {
                    if self.exclude_missing_mapq {
                        return false;
                    }
                }
                Some(q) => {
                    if q.get() < self.min_mapq {
                        return false;
                    }
                }
            }
        }
        true
    }

    /// Evaluates all predicates on decoded SAM fields.
    ///
    /// See [`RecordFilter::min_read_len`] and [`RecordFilter::abs_tlen_range`].
    #[inline]
    pub fn matches_decoded(
        self,
        flags: Flags,
        mapq: Option<MappingQuality>,
        ref_id: Option<usize>,
        read_len: usize,
        tlen: i32,
    ) -> bool {
        let bits = flags.bits();
        if (bits & self.exclude_flags) != 0 {
            return false;
        }
        if (bits & self.include_flags) != self.include_flags {
            return false;
        }
        if self.min_mapq > 0 {
            match mapq {
                None => {
                    if self.exclude_missing_mapq {
                        return false;
                    }
                }
                Some(q) => {
                    if q.get() < self.min_mapq {
                        return false;
                    }
                }
            }
        }
        if let Some(target_tid) = self.ref_id {
            let tid = match ref_id {
                Some(id) => i32::try_from(id).unwrap_or(-2),
                None => -1,
            };
            // Invalid targets/ids (`< -1`) never match, in line with the raw path.
            if tid != target_tid || tid < -1 {
                return false;
            }
        }
        let l_seq = u32::try_from(read_len).unwrap_or(u32::MAX);
        if l_seq < self.min_read_len {
            return false;
        }
        if let Some(max_len) = self.max_read_len
            && l_seq > max_len
        {
            return false;
        }
        let abs_t = tlen.unsigned_abs();
        if abs_t < self.min_abs_tlen {
            return false;
        }
        if let Some(max_tlen) = self.max_abs_tlen
            && abs_t > max_tlen
        {
            return false;
        }
        true
    }

    /// Decodes a record's reference ID for [`Self::matches_decoded`].
    ///
    /// The ID is only inspected when a `ref_id` constraint is set (like the raw path): without one,
    /// an invalid ID (`< -1`) must not reject an otherwise matching record. With a constraint, an
    /// invalid ID can never match and yields `None` (reject).
    #[inline]
    fn decoded_ref_id(
        self,
        decode: impl FnOnce() -> Option<std::io::Result<usize>>,
    ) -> Option<Option<usize>> {
        if self.ref_id.is_none() {
            return Some(None);
        }
        match decode() {
            Some(Ok(id)) => Some(Some(id)),
            Some(Err(_)) => None,
            None => Some(None),
        }
    }

    /// Evaluates every predicate directly against a [`RecordRef`].
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{RawRecord, RecordFilter};
    ///
    /// let raw = RawRecord::default();
    /// let record = raw.as_record_ref();
    /// assert!(RecordFilter::all().matches_record_ref(&record));
    /// assert!(!RecordFilter::mapped_primary().matches_record_ref(&record));
    /// ```
    #[inline]
    pub fn matches_record_ref(self, rec: &RecordRef<'_>) -> bool {
        let Some(ref_id) = self.decoded_ref_id(|| rec.reference_sequence_id()) else {
            return false;
        };
        self.matches_decoded(
            rec.flags(),
            rec.mapping_quality(),
            ref_id,
            rec.sequence().len(),
            rec.template_length(),
        )
    }

    /// Evaluates every predicate directly against an owned [`noodles_bam::Record`].
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{RawRecord, RecordFilter};
    ///
    /// let record = RawRecord::default().to_bam_record()?;
    /// assert!(RecordFilter::all().matches_record(&record));
    /// assert!(!RecordFilter::mapped_primary().matches_record(&record));
    /// # Ok::<_, std::io::Error>(())
    /// ```
    #[inline]
    pub fn matches_record(self, rec: &noodles_bam::Record) -> bool {
        let Some(ref_id) = self.decoded_ref_id(|| rec.reference_sequence_id()) else {
            return false;
        };
        self.matches_decoded(
            rec.flags(),
            rec.mapping_quality(),
            ref_id,
            rec.sequence().len(),
            rec.template_length(),
        )
    }
}
