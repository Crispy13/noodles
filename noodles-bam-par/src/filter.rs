//! 32-byte raw BAM header filter pushdown.

use noodles_sam::alignment::record::{Flags, MappingQuality};

/// Predicate pushed down into [`BlockStream`](crate::BlockStream) to skip unwanted BAM records
/// directly from their 32-byte binary header before parsing or validating record bodies.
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
}

impl RecordFilter {
    /// Returns a no-op filter accepting every BAM record.
    #[inline]
    pub const fn all() -> Self {
        Self {
            exclude_flags: 0,
            include_flags: 0,
            min_mapq: 0,
            exclude_missing_mapq: false,
        }
    }

    /// Returns a filter accepting only mapped primary non-duplicate QC-passing alignments.
    ///
    /// Excludes `UNMAPPED | SECONDARY | SUPPLEMENTARY | DUPLICATE | QC_FAIL`.
    #[inline]
    pub const fn mapped_primary() -> Self {
        let mask = Flags::UNMAPPED.bits()
            | Flags::SECONDARY.bits()
            | Flags::SUPPLEMENTARY.bits()
            | Flags::DUPLICATE.bits()
            | Flags::QC_FAIL.bits();
        Self {
            exclude_flags: mask,
            include_flags: 0,
            min_mapq: 0,
            exclude_missing_mapq: false,
        }
    }

    /// Rejects any record having any bit of `flags` set.
    #[inline]
    pub const fn exclude_flags(mut self, flags: Flags) -> Self {
        self.exclude_flags |= flags.bits();
        self
    }

    /// Requires every bit of `flags` to be set.
    #[inline]
    pub const fn include_flags(mut self, flags: Flags) -> Self {
        self.include_flags |= flags.bits();
        self
    }

    /// Sets the minimum acceptable mapping quality (also excludes BAM `255` missing MAPQ when `> 0`).
    #[inline]
    pub const fn min_mapq(mut self, min_mapq: u8) -> Self {
        self.min_mapq = min_mapq;
        if min_mapq > 0 {
            self.exclude_missing_mapq = true;
        }
        self
    }

    /// Controls whether BAM missing MAPQ (`255`) is rejected when `min_mapq > 0`.
    #[inline]
    pub const fn exclude_missing_mapq(mut self, exclude: bool) -> Self {
        self.exclude_missing_mapq = exclude;
        self
    }

    /// Returns `true` if this filter passes all records without inspection.
    #[inline(always)]
    pub const fn is_noop(self) -> bool {
        self.exclude_flags == 0 && self.include_flags == 0 && self.min_mapq == 0
    }

    /// Evaluates the filter directly on a raw BAM record payload (requires `rec.len() >= 32`).
    #[inline(always)]
    pub fn matches_raw_head(self, rec: &[u8]) -> bool {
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
        true
    }

    /// Evaluates the filter on decoded SAM `Flags` and `Option<MappingQuality>`.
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
}
