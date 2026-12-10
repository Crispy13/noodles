//! Zero-allocation extension methods for [`noodles_bam::RecordRef`].

use std::io;
#[cfg(target_arch = "x86_64")]
use std::sync::OnceLock;

use noodles_bam::{Record, RecordRef};
use noodles_core::Position;

use crate::{
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    filter::RecordFilter,
};

const REF_CONSUMING_CIGAR_MASK: u32 = (1 << 0) | (1 << 2) | (1 << 3) | (1 << 7) | (1 << 8);
const QUERY_CONSUMING_CIGAR_MASK: u32 = (1 << 0) | (1 << 1) | (1 << 4) | (1 << 7) | (1 << 8);

#[cfg(target_arch = "x86_64")]
#[inline]
fn has_avx2() -> bool {
    static HAS_AVX2: OnceLock<bool> = OnceLock::new();
    *HAS_AVX2.get_or_init(|| std::is_x86_feature_detected!("avx2"))
}

/// Reference span of a raw BAM record over its *effective* CIGAR (`CG`-resolved like `htslib`,
/// see [`effective_cigar`]). `None` means the alignment consumes no reference.
///
/// Normal reads stay on the original path: one header read, and for the lone-op case no CIGAR scan
/// beyond the single word. Only records whose first stored op is `l_seq S` pay for the `CG` lookup.
#[inline]
pub(crate) fn alignment_span_fast_raw(raw: &[u8]) -> io::Result<Option<usize>> {
    cigar_span_fast_raw(raw, REF_CONSUMING_CIGAR_MASK)
}

/// Query span of a raw BAM record over its effective CIGAR (see [`alignment_span_fast_raw`]).
#[inline]
pub(crate) fn query_alignment_span_fast_raw(raw: &[u8]) -> io::Result<Option<usize>> {
    cigar_span_fast_raw(raw, QUERY_CONSUMING_CIGAR_MASK)
}

#[inline]
fn cigar_span_fast_raw(raw: &[u8], mask: u32) -> io::Result<Option<usize>> {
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
        // A lone `l_seq S` may be a `CG` placeholder (htslib resolves any `n_cigar >= 1`).
        if code != 4 {
            if ((mask >> code) & 1) == 0 {
                return Ok(None);
            }
            let op_len = (word >> 4) as usize;
            return Ok((op_len > 0).then_some(op_len));
        }
    }
    // Early exit unless the first op is `l_seq S`; then this is the stored CIGAR slice.
    let eff = effective_cigar(raw)?;
    if n_cigar_op == 1 && !eff.from_cg {
        // `l_seq S` alone: soft clips consume no reference (and, for the query mask, the clip
        // is counted exactly like the old single-op path).
        return cigar_span_scalar_masked(&raw[eff.off..eff.off + 4], mask);
    }
    let bytes = &raw[eff.off..eff.off + eff.n_ops as usize * 4];
    if mask == REF_CONSUMING_CIGAR_MASK {
        alignment_span_fast_bytes(bytes)
    } else {
        query_alignment_span_fast_bytes(bytes)
    }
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
        return cigar_span_scalar_masked(bytes, REF_CONSUMING_CIGAR_MASK);
    }
    #[cfg(target_arch = "x86_64")]
    if bytes.len() >= 64 && has_avx2() {
        // SAFETY: guarded by `has_avx2()` runtime feature check.
        return unsafe { alignment_span_avx2(bytes) };
    }
    cigar_span_scalar_masked(bytes, REF_CONSUMING_CIGAR_MASK)
}

#[inline]
pub(crate) fn query_alignment_span_fast_bytes(bytes: &[u8]) -> io::Result<Option<usize>> {
    cigar_span_scalar_masked(bytes, QUERY_CONSUMING_CIGAR_MASK)
}

#[inline]
pub(crate) fn alignment_span_scalar(bytes: &[u8]) -> io::Result<Option<usize>> {
    cigar_span_scalar_masked(bytes, REF_CONSUMING_CIGAR_MASK)
}

#[inline]
fn cigar_span_scalar_masked(bytes: &[u8], mask: u32) -> io::Result<Option<usize>> {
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
        if ((mask >> code) & 1) != 0 {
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

const _: () = {
    let mut i = 0;
    while i < 16 {
        assert!(BAM_BASE_LUT[i] < 0x80);
        i += 1;
    }
};

const BAM_BASE_PAIR_LUT: [[u8; 2]; 256] = {
    let mut lut = [[0u8; 2]; 256];
    let mut b = 0usize;
    while b < 256 {
        lut[b] = [BAM_BASE_LUT[b >> 4], BAM_BASE_LUT[b & 0x0F]];
        b += 1;
    }
    lut
};

/// Scalar fallback batch decoder using compile-time 2-base lookup (`0` zero-fill `memset`).
#[inline]
pub(crate) fn decode_bam_sequence_scalar(packed: &[u8], base_count: usize, dst: &mut Vec<u8>) {
    dst.clear();
    if base_count == 0 {
        return;
    }
    let needed_bytes = base_count.div_ceil(2);
    if packed.len() < needed_bytes {
        return;
    }
    dst.reserve(base_count);
    let full_bytes = base_count / 2;
    let out = dst.as_mut_ptr();
    // SAFETY: `dst.reserve(base_count)` ensures capacity for `base_count` bytes; every index
    // in `0..base_count` (`2 * full_bytes + (base_count & 1)`) is initialized before `set_len`.
    unsafe {
        for (i, &byte) in packed[..full_bytes].iter().enumerate() {
            let pair = BAM_BASE_PAIR_LUT[usize::from(byte)];
            std::ptr::copy_nonoverlapping(pair.as_ptr(), out.add(i * 2), 2);
        }
        if (base_count & 1) != 0 {
            *out.add(full_bytes * 2) = BAM_BASE_LUT[usize::from(packed[full_bytes] >> 4)];
        }
        dst.set_len(base_count);
    }
}

/// AVX2 batch decoder translating 16 packed bytes -> 32 uppercase ASCII bases per iteration.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub(crate) unsafe fn decode_bam_sequence_avx2(packed: &[u8], base_count: usize, dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    dst.clear();
    if base_count == 0 {
        return;
    }
    let needed_bytes = base_count.div_ceil(2);
    if packed.len() < needed_bytes {
        return;
    }
    dst.reserve(base_count);
    let vec_iters = base_count / 32;
    let full_bytes = base_count / 2;
    let out = dst.as_mut_ptr();

    // SAFETY: `dst.reserve(base_count)` ensures `base_count` writable bytes and `packed.len() >=
    // base_count.div_ceil(2)` covers all read slices; every byte `0..base_count` is initialized.
    unsafe {
        let lut128 = _mm_loadu_si128(BAM_BASE_LUT.as_ptr() as *const __m128i);
        let lut256 = _mm256_broadcastsi128_si256(lut128);
        let mask0f = _mm_set1_epi8(0x0F);

        for i in 0..vec_iters {
            let raw128 = _mm_loadu_si128(packed.as_ptr().add(i * 16) as *const __m128i);
            let hi_nib = _mm_and_si128(_mm_srli_epi16(raw128, 4), mask0f);
            let lo_nib = _mm_and_si128(raw128, mask0f);
            let nib_lo = _mm_unpacklo_epi8(hi_nib, lo_nib);
            let nib_hi = _mm_unpackhi_epi8(hi_nib, lo_nib);
            let nib32 = _mm256_inserti128_si256(_mm256_castsi128_si256(nib_lo), nib_hi, 1);
            let ascii32 = _mm256_shuffle_epi8(lut256, nib32);
            _mm256_storeu_si256(out.add(i * 32) as *mut __m256i, ascii32);
        }

        for i in (vec_iters * 16)..full_bytes {
            let pair = BAM_BASE_PAIR_LUT[usize::from(packed[i])];
            std::ptr::copy_nonoverlapping(pair.as_ptr(), out.add(i * 2), 2);
        }
        if (base_count & 1) != 0 {
            *out.add(full_bytes * 2) = BAM_BASE_LUT[usize::from(packed[full_bytes] >> 4)];
        }
        dst.set_len(base_count);
    }
}

/// Batch-decodes `base_count` BAM 4-bit packed bases into `dst` (replaced length = `base_count`)
/// using runtime-dispatched AVX2 (32 bases/iter) or 2-base LUT scalar fallback (`0` zero-fill `memset`).
#[inline]
pub(crate) fn decode_bam_sequence_into(packed: &[u8], base_count: usize, dst: &mut Vec<u8>) {
    #[cfg(target_arch = "x86_64")]
    if base_count >= 32 && has_avx2() {
        // SAFETY: guarded by `has_avx2()` runtime feature check.
        unsafe { decode_bam_sequence_avx2(packed, base_count, dst) };
        return;
    }
    decode_bam_sequence_scalar(packed, base_count, dst);
}

/// Batch-decodes `base_count` BAM 4-bit packed bases into an existing `String` buffer without
/// reallocation once warmed up.
#[inline]
pub(crate) fn decode_bam_sequence_string_into(packed: &[u8], base_count: usize, dst: &mut String) {
    let mut bytes = std::mem::take(dst).into_bytes();
    decode_bam_sequence_into(packed, base_count, &mut bytes);
    // SAFETY: compile-time `const` assertion above guarantees every byte in `BAM_BASE_LUT` is ASCII (< 0x80).
    *dst = unsafe { String::from_utf8_unchecked(bytes) };
}

/// Scalar fallback encoding raw Phred scores to FASTQ ASCII (`+33`, clamped at Phred `93` / `~`).
#[inline]
pub(crate) fn decode_bam_quality_ascii_scalar(raw_qual: &[u8], dst: &mut Vec<u8>) {
    dst.clear();
    if raw_qual.is_empty() {
        return;
    }
    dst.reserve(raw_qual.len());
    let out = dst.as_mut_ptr();
    // SAFETY: `dst.reserve(raw_qual.len())` guarantees capacity for `raw_qual.len()` bytes; every
    // element `0..raw_qual.len()` is initialized before `set_len`.
    unsafe {
        for (i, &q) in raw_qual.iter().enumerate() {
            *out.add(i) = q.min(93) + 33;
        }
        dst.set_len(raw_qual.len());
    }
}

/// AVX2 encoder translating 32 raw Phred scores per iteration into FASTQ ASCII (`+33`, max `~`).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
pub(crate) unsafe fn decode_bam_quality_ascii_avx2(raw_qual: &[u8], dst: &mut Vec<u8>) {
    use std::arch::x86_64::*;

    dst.clear();
    if raw_qual.is_empty() {
        return;
    }
    dst.reserve(raw_qual.len());
    let vec_iters = raw_qual.len() / 32;
    let out = dst.as_mut_ptr();

    // SAFETY: `dst.reserve(raw_qual.len())` guarantees writable bytes for `0..raw_qual.len()`, and
    // every element is initialized before `set_len`.
    unsafe {
        let max_phred = _mm256_set1_epi8(93);
        let offset_33 = _mm256_set1_epi8(33);
        for i in 0..vec_iters {
            let v = _mm256_loadu_si256(raw_qual.as_ptr().add(i * 32) as *const __m256i);
            let clamped = _mm256_min_epu8(v, max_phred);
            let ascii = _mm256_add_epi8(clamped, offset_33);
            _mm256_storeu_si256(out.add(i * 32) as *mut __m256i, ascii);
        }
        for (i, &q) in raw_qual.iter().enumerate().skip(vec_iters * 32) {
            *out.add(i) = q.min(93) + 33;
        }
        dst.set_len(raw_qual.len());
    }
}

/// Batch-encodes raw Phred quality scores into FASTQ ASCII (`+33`, clamped at `~` / 126).
#[inline]
pub(crate) fn decode_bam_quality_ascii_into(raw_qual: &[u8], dst: &mut Vec<u8>) {
    #[cfg(target_arch = "x86_64")]
    if raw_qual.len() >= 32 && has_avx2() {
        // SAFETY: guarded by `has_avx2()` runtime feature check.
        unsafe { decode_bam_quality_ascii_avx2(raw_qual, dst) };
        return;
    }
    decode_bam_quality_ascii_scalar(raw_qual, dst);
}

/// Batch-encodes raw Phred quality scores as FASTQ ASCII into a reusable `String` buffer.
#[inline]
pub(crate) fn decode_bam_quality_ascii_string_into(raw_qual: &[u8], dst: &mut String) {
    let mut bytes = std::mem::take(dst).into_bytes();
    decode_bam_quality_ascii_into(raw_qual, &mut bytes);
    // SAFETY: every output byte is `q.min(93) + 33`, which lies in `33..=126` (valid ASCII).
    *dst = unsafe { String::from_utf8_unchecked(bytes) };
}

#[inline]
pub(crate) fn alignment_end_from_parts(
    start: Option<io::Result<Position>>,
    cigar_bytes: &[u8],
) -> Option<io::Result<Position>> {
    let start = match start.transpose() {
        Ok(pos) => pos?,
        Err(e) => return Some(Err(e)),
    };

    match alignment_span_fast_bytes(cigar_bytes) {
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

/// `htslib`-style effective CIGAR bytes for a record seen through noodles' accessors (which do not
/// expose the raw record).
///
/// `stored` is noodles' `cigar().as_bytes()`: the stored CIGAR, or, for the exact 2-op `[l_seq S, N]`
/// layout, the `CG` payload noodles already resolved (recognised because it lies inside `aux`; it is
/// returned unchanged). Otherwise the `CG` rules of [`effective_cigar`] are applied, which resolves
/// layouts noodles itself leaves alone (`n_cigar_op != 2`, second op not `N`).
///
/// Residual difference from `htslib`: for a canonical `[l_seq S, N]` layout that noodles resolved
/// but `htslib` would not (`tid < 0`, `pos < 0`, or a `CG` array that is not `B,I`/`B,i`), the noodles
/// result is kept because the stored placeholder is no longer reachable from a `RecordRef`.
#[inline]
fn effective_cigar_bytes_from_views<'a>(
    stored: &'a [u8],
    l_seq: usize,
    aux: &'a [u8],
    mapped: impl FnOnce() -> bool,
) -> io::Result<&'a [u8]> {
    const CIGAR_SOFT_CLIP: u32 = 4;
    let Some(first) = stored.first_chunk::<4>() else {
        return Ok(stored);
    };
    if u32::from_le_bytes(*first) as u64 != (CIGAR_SOFT_CLIP as u64 | ((l_seq as u64) << 4)) {
        return Ok(stored);
    }
    // Resolved by noodles already? (`stored` points into the aux block.)
    let (s0, a0) = (stored.as_ptr() as usize, aux.as_ptr() as usize);
    if s0 >= a0 && s0 < a0 + aux.len() {
        return Ok(stored);
    }
    if !mapped() {
        return Ok(stored);
    }
    let Some(AuxValueRef::Array {
        subtype: b'I' | b'i',
        count,
        bytes,
    }) = find_aux_raw(aux, *b"CG")?
    else {
        return Ok(stored);
    };
    if count < stored.len() / 4 || count >= 1 << 29 {
        return Ok(stored);
    }
    Ok(bytes)
}

macro_rules! noodles_view_effective_cigar {
    ($rec:expr) => {{
        let rec = $rec;
        effective_cigar_bytes_from_views(
            rec.cigar().as_bytes(),
            rec.sequence().len(),
            rec.data().as_bytes(),
            || {
                matches!(rec.reference_sequence_id(), Some(Ok(_)))
                    && matches!(rec.alignment_start(), Some(Ok(_)))
            },
        )
    }};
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
    ///
    /// The span is computed over the CIGAR that `htslib` uses (`bam_tag2cigar`): when the stored
    /// CIGAR starts with the long-read placeholder `l_seq S` and the record is mapped
    /// (`tid >= 0`, `pos >= 0`) with a `CG:B,I`/`CG:B,i` tag of at least `n_cigar_op` ops, the `CG`
    /// payload is walked instead of the stored ops. This is a superset of upstream noodles
    /// (`RecordRef::cigar()`), which resolves `CG` only for the exact two-op `[l_seq S, mN]` layout
    /// and ignores `tid`/`pos` and the array subtype. The results differ only in rare or malformed
    /// layouts: `n_cigar_op != 2` or a non-`N` second op (resolved here, not by noodles) and
    /// `tid < 0`, `pos < 0` or `CG:B,S` (not resolved by `htslib`; for a [`RecordRef`] or
    /// [`Record`] whose placeholder noodles already resolved the noodles result is kept, a
    /// [`crate::RawRecord`] follows `htslib` exactly).
    fn alignment_span_fast(&self) -> io::Result<Option<usize>>;

    /// Returns the query alignment span (`M`, `I`, `S`, `=`, `X`) directly from
    /// raw CIGAR bytes without allocating `Box<dyn Cigar>`.
    ///
    /// Computed over the same `htslib`-resolved (`CG`) CIGAR as [`Self::alignment_span_fast`].
    fn query_alignment_span_fast(&self) -> io::Result<Option<usize>>;

    /// Calculates the 1-based inclusive alignment end position without heap allocation.
    ///
    /// Uses the same `htslib`-resolved (`CG`) CIGAR as [`Self::alignment_span_fast`].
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

    /// Batch-encodes the record's quality scores as Phred+33 FASTQ ASCII into `dst` (empty when missing).
    fn decode_quality_ascii_into(&self, dst: &mut Vec<u8>);

    /// Batch-encodes the record's quality scores as Phred+33 FASTQ ASCII into an existing `String`.
    fn decode_quality_ascii_string_into(&self, dst: &mut String);
}

impl RecordRefExt for RecordRef<'_> {
    #[inline]
    fn alignment_span_fast(&self) -> io::Result<Option<usize>> {
        alignment_span_fast_bytes(noodles_view_effective_cigar!(self)?)
    }

    #[inline]
    fn query_alignment_span_fast(&self) -> io::Result<Option<usize>> {
        query_alignment_span_fast_bytes(noodles_view_effective_cigar!(self)?)
    }

    #[inline]
    fn alignment_end_fast(&self) -> Option<io::Result<Position>> {
        match noodles_view_effective_cigar!(self) {
            Ok(cigar) => alignment_end_from_parts(self.alignment_start(), cigar),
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

    #[inline]
    fn decode_quality_ascii_into(&self, dst: &mut Vec<u8>) {
        decode_bam_quality_ascii_into(self.quality_scores().as_bytes(), dst);
    }

    #[inline]
    fn decode_quality_ascii_string_into(&self, dst: &mut String) {
        decode_bam_quality_ascii_string_into(self.quality_scores().as_bytes(), dst);
    }
}

impl RecordRefExt for Record {
    #[inline]
    fn alignment_span_fast(&self) -> io::Result<Option<usize>> {
        alignment_span_fast_bytes(noodles_view_effective_cigar!(self)?)
    }

    #[inline]
    fn query_alignment_span_fast(&self) -> io::Result<Option<usize>> {
        query_alignment_span_fast_bytes(noodles_view_effective_cigar!(self)?)
    }

    #[inline]
    fn alignment_end_fast(&self) -> Option<io::Result<Position>> {
        match noodles_view_effective_cigar!(self) {
            Ok(cigar) => alignment_end_from_parts(self.alignment_start(), cigar),
            Err(e) => Some(Err(e)),
        }
    }

    #[inline(always)]
    fn matches_filter(&self, filter: RecordFilter) -> bool {
        filter.matches_record(self)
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

    #[inline]
    fn decode_quality_ascii_into(&self, dst: &mut Vec<u8>) {
        decode_bam_quality_ascii_into(self.quality_scores().as_bytes(), dst);
    }

    #[inline]
    fn decode_quality_ascii_string_into(&self, dst: &mut String) {
        decode_bam_quality_ascii_string_into(self.quality_scores().as_bytes(), dst);
    }
}

/// Location of the CIGAR that htslib would use for a record, see [`effective_cigar`].
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct EffCigar {
    /// Byte offset into the record bytes (without `block_size`) of the first little-endian
    /// `u32` CIGAR op: either the stored CIGAR or the payload of the `CG:B,I`/`CG:B,i` tag.
    pub off: usize,
    /// Number of `u32` ops starting at `off`.
    pub n_ops: u32,
    /// `true` when the ops come from the `CG` tag (htslib `bam_tag2cigar` returns 1).
    pub from_cg: bool,
}

#[inline]
fn invalid_data(msg: &'static str) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

/// Locates the effective CIGAR of a raw BAM record exactly like htslib's `bam_tag2cigar`
/// (`sam.c`), without copying anything.
///
/// `raw` is the record without the leading `block_size` (like `RawRecord::as_bytes()`).
/// The `CG` tag is used iff all of the following hold (same order as htslib):
///
/// 1. `n_cigar_op != 0` and the first stored op equals `l_seq << 4 | BAM_CSOFT_CLIP`;
/// 2. `ref_id >= 0` and `pos >= 0`;
/// 3. the aux block has a `CG` tag (first occurrence) and it is `B` typed with subtype `I` or `i`;
/// 4. `CG` array length `>= n_cigar_op` and `< 1 << 29`.
///
/// If any check fails the stored CIGAR is returned. Differences from htslib, both stricter and
/// both only for malformed records: a `CG` array whose payload does not fit in the aux block is
/// an `InvalidData` error (htslib would read past the buffer), and a malformed aux block reached
/// before the `CG` tag is an error (htslib returns -1 too). Aux type `d` (not in the BAM spec) is
/// rejected by [`find_aux_raw`].
#[inline]
pub(crate) fn effective_cigar(raw: &[u8]) -> io::Result<EffCigar> {
    if raw.len() < 32 {
        return Err(invalid_data("BAM record shorter than 32 bytes"));
    }
    let ref_id = i32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]);
    let pos = i32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]);
    let l_read_name = usize::from(raw[8]);
    let n_cigar = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
    let l_seq = i32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]);
    if l_seq < 0 {
        return Err(invalid_data("negative BAM l_seq"));
    }
    let cigar_off = 32 + l_read_name;
    let cigar_end = cigar_off + n_cigar * 4;
    if cigar_end > raw.len() {
        return Err(invalid_data("BAM CIGAR exceeds record"));
    }
    let stored = EffCigar {
        off: cigar_off,
        n_ops: n_cigar as u32,
        from_cg: false,
    };

    // Easy case first (htslib: `n_cigar == 0 || test_CG != cigar[0]`).
    const CIGAR_SOFT_CLIP: u32 = 4;
    if n_cigar == 0 {
        return Ok(stored);
    }
    let first = u32::from_le_bytes([
        raw[cigar_off],
        raw[cigar_off + 1],
        raw[cigar_off + 2],
        raw[cigar_off + 3],
    ]);
    if first != (CIGAR_SOFT_CLIP | ((l_seq as u32) << 4)) {
        return Ok(stored);
    }
    if ref_id < 0 || pos < 0 {
        return Ok(stored);
    }

    effective_cigar_from_cg(raw, stored, cigar_end, l_seq as usize)
}

/// Slow half of [`effective_cigar`]: looks the `CG` tag up in the aux block. Only reached for
/// mapped-looking records whose first stored op is `l_seq S`.
#[inline(never)]
fn effective_cigar_from_cg(
    raw: &[u8],
    stored: EffCigar,
    cigar_end: usize,
    l_seq: usize,
) -> io::Result<EffCigar> {
    let n_cigar = stored.n_ops as usize;
    let aux_off = cigar_end + l_seq.div_ceil(2) + l_seq;
    let Some(aux) = raw.get(aux_off..) else {
        return Err(invalid_data("BAM sequence/quality exceed record"));
    };
    let Some(AuxValueRef::Array {
        subtype: b'I' | b'i',
        count,
        bytes,
    }) = find_aux_raw(aux, *b"CG")?
    else {
        return Ok(stored);
    };
    if count < n_cigar || count >= 1 << 29 {
        return Ok(stored);
    }
    // `bytes` is a subslice of `raw`; recover its offset without unsafe code.
    let off = bytes.as_ptr() as usize - raw.as_ptr() as usize;
    debug_assert!(off + count * 4 <= raw.len());
    Ok(EffCigar {
        off,
        n_ops: count as u32,
        from_cg: true,
    })
}

/// The effective CIGAR ops of `raw` as little-endian `u32` bytes (see [`effective_cigar`]).
#[inline]
pub(crate) fn effective_cigar_bytes(raw: &[u8]) -> io::Result<&[u8]> {
    let c = effective_cigar(raw)?;
    Ok(&raw[c.off..c.off + c.n_ops as usize * 4])
}

/// Reference span of `raw` computed like htslib's `bam_cigar2rlen` over the effective CIGAR:
/// the sum of the lengths of `M`, `D`, `N`, `=` and `X` ops. Op codes above 8 contribute nothing
/// (as in htslib), and a zero result is returned as `0` (callers must not clamp it to 1; that is
/// `bam_endpos`, not what `bam_plp_push` uses).
#[inline]
pub(crate) fn effective_ref_span(raw: &[u8]) -> io::Result<u64> {
    let bytes = effective_cigar_bytes(raw)?;
    let (chunks, _) = bytes.as_chunks::<4>();
    let mut span = 0u64;
    for &c in chunks {
        let w = u32::from_le_bytes(c);
        let keep = (REF_CONSUMING_CIGAR_MASK >> (w & 0x0F)) & 1;
        span += u64::from(w >> 4) * u64::from(keep);
    }
    Ok(span)
}
