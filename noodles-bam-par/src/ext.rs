//! Zero-allocation extension methods for [`noodles_bam::RecordRef`].

use std::io;

use noodles_bam::RecordRef;
use noodles_core::Position;

use crate::{
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    filter::RecordFilter,
    simd::{count_gc_fast, qual_stats_fast, unpack_seq_ascii_into, unpack_seq_codes_into},
};

const REF_CONSUMING_CIGAR_MASK: u32 = (1 << 0) | (1 << 2) | (1 << 3) | (1 << 7) | (1 << 8);

/// High-performance zero-allocation extensions on [`RecordRef`].
///
/// Upstream `sam::alignment::Record::alignment_end` delegates through
/// `RecordRef::cigar()`, which allocates `Box<dyn Cigar>` on every call.
/// [`RecordRefExt::alignment_end_fast`] walks the packed BAM CIGAR slice directly
/// with zero heap allocations, alongside fast aux-tag scanning and AVX2 sequence/quality helpers.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, RecordRefExt};
///
/// let reader = ParallelReader::from_path_unindexed("sample.bam")?;
/// let per_chunk = reader.par_map_chunks(|_, stream| {
///     let mut gc = 0u64;
///     let mut nm_sum = 0i64;
///     stream.for_each_record(|rec| {
///         let _end = rec.alignment_end_fast().transpose()?;
///         gc += rec.count_gc_fast();
///         if let Some(nm) = rec.aux_int(*b"NM")? {
///             nm_sum += nm;
///         }
///         Ok(())
///     })?;
///     Ok((gc, nm_sum))
/// })?;
/// # let _ = per_chunk;
/// # Ok::<_, std::io::Error>(())
/// ```
pub trait RecordRefExt {
    /// Returns the reference alignment span (`M`, `D`, `N`, `=`, `X`) directly from
    /// raw CIGAR bytes without allocating `Box<dyn Cigar>`.
    fn alignment_span_fast(&self) -> io::Result<Option<usize>>;

    /// Calculates the 1-based inclusive alignment end position without heap allocation.
    fn alignment_end_fast(&self) -> Option<io::Result<Position>>;

    /// Evaluates [`RecordFilter`] against the record's header fields.
    fn matches_filter(&self, filter: RecordFilter) -> bool;

    /// Zero-copy raw auxiliary tag lookup over `rec.data().as_bytes()`.
    fn aux_raw(&self, tag: [u8; 2]) -> io::Result<Option<AuxValueRef<'_>>>;

    /// Zero-copy integer auxiliary tag lookup (`c/C/s/S/i/I` -> `i64`).
    fn aux_int(&self, tag: [u8; 2]) -> io::Result<Option<i64>>;

    /// Zero-copy string/hex auxiliary tag lookup (`Z`/`H` without trailing NUL).
    fn aux_str(&self, tag: [u8; 2]) -> io::Result<Option<&[u8]>>;

    /// Zero-copy float auxiliary tag lookup (`f` -> `f32`).
    fn aux_float(&self, tag: [u8; 2]) -> io::Result<Option<f32>>;

    /// Unpacks 4-bit BAM bases into ASCII `=ACMGRSVTWYHKDBN` bytes (AVX2-accelerated on `x86_64`).
    fn unpack_seq_ascii_into(&self, dst: &mut Vec<u8>);

    /// Unpacks 4-bit BAM bases into compact codes (`0=A, 1=C, 2=G, 3=T, 4=N`) (AVX2-accelerated).
    fn unpack_seq_codes_into(&self, dst: &mut Vec<u8>);

    /// Counts `C` and `G` bases in the sequence (AVX2-accelerated on `x86_64`).
    fn count_gc_fast(&self) -> u64;

    /// Returns `(qual_sum, count_ge_thresh)` over Phred scores (AVX2-accelerated on `x86_64`).
    fn qual_stats_fast(&self, q_thresh: u8) -> (u64, u64);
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
        filter.matches_record_ref(self)
    }

    #[inline]
    fn aux_raw(&self, tag: [u8; 2]) -> io::Result<Option<AuxValueRef<'_>>> {
        find_aux_raw(self.data().as_bytes(), tag)
    }

    #[inline]
    fn aux_int(&self, tag: [u8; 2]) -> io::Result<Option<i64>> {
        find_aux_int(self.data().as_bytes(), tag)
    }

    #[inline]
    fn aux_str(&self, tag: [u8; 2]) -> io::Result<Option<&[u8]>> {
        find_aux_str(self.data().as_bytes(), tag)
    }

    #[inline]
    fn aux_float(&self, tag: [u8; 2]) -> io::Result<Option<f32>> {
        find_aux_float(self.data().as_bytes(), tag)
    }

    #[inline]
    fn unpack_seq_ascii_into(&self, dst: &mut Vec<u8>) {
        let seq = self.sequence();
        unpack_seq_ascii_into(seq.as_bytes(), seq.len(), dst);
    }

    #[inline]
    fn unpack_seq_codes_into(&self, dst: &mut Vec<u8>) {
        let seq = self.sequence();
        unpack_seq_codes_into(seq.as_bytes(), seq.len(), dst);
    }

    #[inline]
    fn count_gc_fast(&self) -> u64 {
        let seq = self.sequence();
        count_gc_fast(seq.as_bytes(), seq.len())
    }

    #[inline]
    fn qual_stats_fast(&self, q_thresh: u8) -> (u64, u64) {
        qual_stats_fast(self.quality_scores().as_bytes(), q_thresh)
    }
}
