//! Zero-allocation extension methods for [`noodles_bam::RecordRef`].

use std::io;
#[cfg(target_arch = "x86_64")]
use std::sync::OnceLock;

use noodles_bam::RecordRef;
use noodles_core::Position;

use crate::{
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    filter::RecordFilter,
};

const REF_CONSUMING_CIGAR_MASK: u32 = (1 << 0) | (1 << 2) | (1 << 3) | (1 << 7) | (1 << 8);

#[cfg(target_arch = "x86_64")]
#[inline]
fn has_avx2() -> bool {
    static HAS_AVX2: OnceLock<bool> = OnceLock::new();
    *HAS_AVX2.get_or_init(|| std::is_x86_feature_detected!("avx2"))
}

#[inline]
pub(crate) fn alignment_span_fast_raw(raw: &[u8]) -> io::Result<Option<usize>> {
    debug_assert!(raw.len() >= 32);
    let l_read_name = usize::from(raw[8]);
    let n_cigar_op = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
    if n_cigar_op == 0 {
        return Ok(None);
    }
    let cigar_start = 32 + l_read_name;
    if n_cigar_op == 1 {
        let word = u32::from_le_bytes([
            raw[cigar_start],
            raw[cigar_start + 1],
            raw[cigar_start + 2],
            raw[cigar_start + 3],
        ]);
        let code = word & 0x0F;
        if code > 8 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM CIGAR op code {code}"),
            ));
        }
        if ((REF_CONSUMING_CIGAR_MASK >> code) & 1) == 0 {
            return Ok(None);
        }
        let op_len = (word >> 4) as usize;
        return Ok((op_len > 0).then_some(op_len));
    }
    let cigar_end = cigar_start + n_cigar_op * 4;
    alignment_span_fast_bytes(&raw[cigar_start..cigar_end])
}

#[inline]
pub(crate) fn alignment_span_fast_bytes(bytes: &[u8]) -> io::Result<Option<usize>> {
    if (bytes.len() & 3) != 0 {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM CIGAR byte length",
        ));
    }
    if bytes.is_empty() {
        return Ok(None);
    }
    if bytes.len() == 4 {
        let word = u32::from_le_bytes([bytes[0], bytes[1], bytes[2], bytes[3]]);
        let code = word & 0x0F;
        if code > 8 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                format!("invalid BAM CIGAR op code {code}"),
            ));
        }
        if ((REF_CONSUMING_CIGAR_MASK >> code) & 1) == 0 {
            return Ok(None);
        }
        let op_len = (word >> 4) as usize;
        return Ok(if op_len == 0 { None } else { Some(op_len) });
    }
    #[cfg(target_arch = "x86_64")]
    if bytes.len() >= 64 && has_avx2() {
        // SAFETY: guarded by `has_avx2()` runtime feature check.
        return unsafe { alignment_span_avx2(bytes) };
    }
    alignment_span_scalar(bytes)
}

#[inline]
pub(crate) fn alignment_span_scalar(bytes: &[u8]) -> io::Result<Option<usize>> {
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

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub(crate) unsafe fn alignment_span_avx2(bytes: &[u8]) -> io::Result<Option<usize>> {
    use std::arch::x86_64::*;

    // Bits 0 (M), 2 (D), 3 (N), 7 (=), 8 (X) are ref-consuming. Index 0 must be 0xFF so upper
    // bytes `[0, 0, 0]` of zero-masked `u32` code lanes also resolve to `0xFF` in `vpshufb`.
    const LUT16: [u8; 16] = [
        0xFF, 0x00, 0xFF, 0xFF, 0x00, 0x00, 0x00, 0xFF, 0xFF, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
        0x00,
    ];

    let chunks = bytes.len() / 32;
    let sum_u64 = unsafe {
        let lut128 = _mm_loadu_si128(LUT16.as_ptr() as *const __m128i);
        let lut256 = _mm256_broadcastsi128_si256(lut128);
        let mask0f = _mm256_set1_epi32(0x0F);
        let max_code = _mm256_set1_epi32(8);
        let all_ones = _mm256_set1_epi32(-1);
        let zero = _mm256_setzero_si256();
        let mut acc = _mm256_setzero_si256();

        for idx in 0..chunks {
            let v = _mm256_loadu_si256(bytes.as_ptr().add(idx * 32) as *const __m256i);
            let codes = _mm256_and_si256(v, mask0f);
            let bad = _mm256_cmpgt_epi32(codes, max_code);
            if _mm256_movemask_epi8(bad) != 0 {
                return alignment_span_scalar(bytes);
            }

            let shuf = _mm256_shuffle_epi8(lut256, codes);
            let active = _mm256_cmpeq_epi32(shuf, all_ones);
            let lens = _mm256_and_si256(_mm256_srli_epi32(v, 4), active);

            let lo = _mm256_unpacklo_epi32(lens, zero);
            let hi = _mm256_unpackhi_epi32(lens, zero);
            acc = _mm256_add_epi64(acc, _mm256_add_epi64(lo, hi));
        }

        let mut lanes = [0u64; 4];
        _mm256_storeu_si256(lanes.as_mut_ptr() as *mut __m256i, acc);
        lanes[0] + lanes[1] + lanes[2] + lanes[3]
    };

    let mut span = usize::try_from(sum_u64)
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "BAM alignment span overflow"))?;
    if let Some(tail_span) = alignment_span_scalar(&bytes[chunks * 32..])? {
        span = span.checked_add(tail_span).ok_or_else(|| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM alignment span overflow")
        })?;
    }

    Ok(if span == 0 { None } else { Some(span) })
}

pub(crate) const BAM_BASE_LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";

const BAM_BASE_PAIR_LUT: [[u8; 2]; 256] = {
    let mut lut = [[0u8; 2]; 256];
    let mut b = 0usize;
    while b < 256 {
        lut[b] = [BAM_BASE_LUT[b >> 4], BAM_BASE_LUT[b & 0x0F]];
        b += 1;
    }
    lut
};

/// Batch-decodes `base_count` BAM 4-bit packed bases into `dst` (replaced length = `base_count`)
/// using a compile-time 2-base lookup table (`0` unsafe, `0` per-base heap allocations).
#[inline]
pub(crate) fn decode_bam_sequence_into(packed: &[u8], base_count: usize, dst: &mut Vec<u8>) {
    dst.clear();
    if base_count == 0 {
        return;
    }
    let full_bytes = base_count / 2;
    let needed_bytes = base_count.div_ceil(2);
    if packed.len() < needed_bytes {
        return;
    }
    dst.resize(base_count, 0);
    let (pairs, rem) = dst.as_chunks_mut::<2>();
    for (out_pair, &byte) in pairs.iter_mut().zip(&packed[..full_bytes]) {
        *out_pair = BAM_BASE_PAIR_LUT[usize::from(byte)];
    }
    if let Some(last) = rem.first_mut() {
        *last = BAM_BASE_LUT[usize::from(packed[full_bytes] >> 4)];
    }
}

/// Batch-decodes `base_count` BAM 4-bit packed bases into an existing `String` buffer without
/// reallocation once warmed up.
#[inline]
pub(crate) fn decode_bam_sequence_string_into(packed: &[u8], base_count: usize, dst: &mut String) {
    let mut bytes = std::mem::take(dst).into_bytes();
    decode_bam_sequence_into(packed, base_count, &mut bytes);
    *dst = String::from_utf8(bytes).expect("BAM_BASE_LUT emits valid ASCII");
}

/// High-performance zero-allocation extensions on [`RecordRef`].
///
/// Upstream `sam::alignment::Record::alignment_end` delegates through
/// `RecordRef::cigar()`, which allocates `Box<dyn Cigar>` on every call.
/// [`RecordRefExt::alignment_end_fast`] walks the packed BAM CIGAR slice directly
/// with zero heap allocations, alongside 32-byte header filtering and zero-copy aux-tag lookups.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, RecordRefExt};
///
/// let reader = ParallelReader::from_path_unindexed("sample.bam")?;
/// let per_chunk = reader.par_map_chunks(|_, stream| {
///     let (mut bases, mut nm_sum) = (0usize, 0i64);
///     stream.for_each_record(|rec| {
///         let _end = rec.alignment_end_fast().transpose()?;
///         bases += rec.sequence().len();
///         if let Some(nm) = rec.aux_int(*b"NM")? {
///             nm_sum += nm;
///         }
///         Ok(())
///     })?;
///     Ok((bases, nm_sum))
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

    /// Batch-decodes the record sequence as uppercase ASCII into `dst` without iterator overhead.
    fn decode_sequence_into(&self, dst: &mut Vec<u8>);

    /// Batch-decodes the record sequence into an existing `String` without iterator overhead or
    /// reallocation once warmed up.
    fn decode_sequence_string_into(&self, dst: &mut String);
}

impl RecordRefExt for RecordRef<'_> {
    #[inline]
    fn alignment_span_fast(&self) -> io::Result<Option<usize>> {
        alignment_span_fast_bytes(self.cigar().as_bytes())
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
    fn decode_sequence_into(&self, dst: &mut Vec<u8>) {
        let seq = self.sequence();
        decode_bam_sequence_into(seq.as_bytes(), seq.len(), dst);
    }

    #[inline]
    fn decode_sequence_string_into(&self, dst: &mut String) {
        let seq = self.sequence();
        decode_bam_sequence_string_into(seq.as_bytes(), seq.len(), dst);
    }
}
