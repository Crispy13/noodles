//! Zero-allocation extension methods for [`noodles_bam::RecordRef`].

use std::io;

use noodles_bam::RecordRef;
use noodles_core::Position;

use crate::filter::RecordFilter;

const REF_CONSUMING_CIGAR_MASK: u32 = (1 << 0) | (1 << 2) | (1 << 3) | (1 << 7) | (1 << 8);

/// High-performance zero-allocation extensions on [`RecordRef`].
///
/// Upstream `sam::alignment::Record::alignment_end` delegates through
/// `RecordRef::cigar()`, which allocates `Box<dyn Cigar>` on every call.
/// [`RecordRefExt::alignment_end_fast`] walks the packed BAM CIGAR slice directly
/// with zero heap allocations.
pub trait RecordRefExt {
    /// Returns the reference alignment span (`M`, `D`, `N`, `=`, `X`) directly from
    /// raw CIGAR bytes without allocating `Box<dyn Cigar>`.
    fn alignment_span_fast(&self) -> io::Result<Option<usize>>;

    /// Calculates the 1-based inclusive alignment end position without heap allocation.
    fn alignment_end_fast(&self) -> Option<io::Result<Position>>;

    /// Evaluates [`RecordFilter`] against the record's flags and mapping quality.
    fn matches_filter(&self, filter: RecordFilter) -> bool;
}

impl RecordRefExt for RecordRef<'_> {
    #[inline]
    fn alignment_span_fast(&self) -> io::Result<Option<usize>> {
        let bytes = self.cigar().as_bytes();
        let (chunks, remainder) = bytes.as_chunks::<4>();
        if !remainder.is_empty() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "invalid BAM CIGAR byte length",
            ));
        }

        let mut span = 0usize;
        for &chunk in chunks {
            let word = u32::from_le_bytes(chunk);
            let code = word & 0x0F;
            if code > 8 {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM CIGAR op code {code}"),
                ));
            }
            if ((REF_CONSUMING_CIGAR_MASK >> code) & 1) != 0 {
                let op_len = (word >> 4) as usize;
                span = span.checked_add(op_len).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "BAM alignment span overflow")
                })?;
            }
        }

        Ok(if span == 0 { None } else { Some(span) })
    }

    #[inline]
    fn alignment_end_fast(&self) -> Option<io::Result<Position>> {
        let start = match self.alignment_start().transpose() {
            Ok(pos) => pos?,
            Err(e) => return Some(Err(e)),
        };

        match self.alignment_span_fast() {
            Ok(Some(span)) => {
                let Some(end) = start.get().checked_add(span - 1) else {
                    return Some(Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "alignment end position overflow",
                    )));
                };
                Position::new(end).map(Ok)
            }
            Ok(None) => Some(Ok(start)),
            Err(e) => Some(Err(e)),
        }
    }

    #[inline(always)]
    fn matches_filter(&self, filter: RecordFilter) -> bool {
        filter.matches_fields(self.flags(), self.mapping_quality())
    }
}
