//! Runtime-dispatched AVX2 (with portable scalar fallback) BAM nibble and quality helpers.

#[cfg(target_arch = "x86_64")]
use std::sync::OnceLock;

const ASCII_LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";
const CODE_LUT: [u8; 16] = [4, 0, 1, 4, 2, 4, 4, 4, 3, 4, 4, 4, 4, 4, 4, 4];

#[cfg(target_arch = "x86_64")]
#[inline]
fn has_avx2() -> bool {
    static HAS_AVX2: OnceLock<bool> = OnceLock::new();
    *HAS_AVX2.get_or_init(|| std::is_x86_feature_detected!("avx2"))
}

/// Decodes `base_count` 4-bit BAM nibbles from `raw` into ASCII bases (`=ACMGRSVTWYHKDBN`),
/// appending to `dst`.
pub fn unpack_seq_ascii_into(raw: &[u8], base_count: usize, dst: &mut Vec<u8>) {
    unpack_lut_into(raw, base_count, dst, &ASCII_LUT);
}

/// Decodes `base_count` 4-bit BAM nibbles from `raw` into compact codes (`0=A, 1=C, 2=G, 3=T, 4=N`),
/// appending to `dst`.
pub fn unpack_seq_codes_into(raw: &[u8], base_count: usize, dst: &mut Vec<u8>) {
    unpack_lut_into(raw, base_count, dst, &CODE_LUT);
}

fn unpack_lut_into(raw: &[u8], base_count: usize, dst: &mut Vec<u8>, lut16: &[u8; 16]) {
    let eff_bases = base_count.min(raw.len().saturating_mul(2));
    if eff_bases == 0 {
        return;
    }
    let old_len = dst.len();
    dst.resize(old_len + eff_bases, 0);
    let out = &mut dst[old_len..old_len + eff_bases];

    #[cfg(target_arch = "x86_64")]
    if eff_bases >= 32 && has_avx2() {
        // SAFETY: guarded by `has_avx2()` runtime check.
        unsafe { unpack_lut_avx2(raw, eff_bases, out, lut16) };
        return;
    }

    unpack_lut_scalar_slice(raw, eff_bases, out, lut16);
}

#[inline]
pub(crate) fn unpack_lut_scalar_slice(
    raw: &[u8],
    base_count: usize,
    out: &mut [u8],
    lut16: &[u8; 16],
) {
    let eff_bases = base_count.min(out.len()).min(raw.len().saturating_mul(2));
    let full_bytes = eff_bases / 2;
    for (j, &byte) in raw[..full_bytes].iter().enumerate() {
        out[2 * j] = lut16[usize::from(byte >> 4)];
        out[2 * j + 1] = lut16[usize::from(byte & 0x0F)];
    }
    if (eff_bases & 1) == 1 {
        let byte = raw[full_bytes];
        out[eff_bases - 1] = lut16[usize::from(byte >> 4)];
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn unpack_lut_avx2(raw: &[u8], eff_bases: usize, out: &mut [u8], lut16: &[u8; 16]) {
    use std::arch::x86_64::*;

    let chunks = eff_bases / 32;
    unsafe {
        let lut128 = _mm_loadu_si128(lut16.as_ptr() as *const __m128i);
        let lut256 = _mm256_broadcastsi128_si256(lut128);
        let mask0f = _mm_set1_epi8(0x0F);

        for c in 0..chunks {
            let v = _mm_loadu_si128(raw.as_ptr().add(c * 16) as *const __m128i);
            let hi = _mm_and_si128(_mm_srli_epi16(v, 4), mask0f);
            let lo = _mm_and_si128(v, mask0f);
            let pair_lo = _mm_unpacklo_epi8(hi, lo);
            let pair_hi = _mm_unpackhi_epi8(hi, lo);
            let nibs = _mm256_set_m128i(pair_hi, pair_lo);
            let decoded = _mm256_shuffle_epi8(lut256, nibs);
            _mm256_storeu_si256(out.as_mut_ptr().add(c * 32) as *mut __m256i, decoded);
        }
    }

    let done_bases = chunks * 32;
    let done_bytes = chunks * 16;
    if done_bases < eff_bases {
        unpack_lut_scalar_slice(
            &raw[done_bytes..],
            eff_bases - done_bases,
            &mut out[done_bases..],
            lut16,
        );
    }
}

/// Counts `C` (nibble `2`) and `G` (nibble `4`) bases across `base_count` 4-bit BAM nibbles.
pub fn count_gc_fast(raw: &[u8], base_count: usize) -> u64 {
    let eff_bases = base_count.min(raw.len().saturating_mul(2));
    #[cfg(target_arch = "x86_64")]
    if eff_bases >= 64 && has_avx2() {
        // SAFETY: guarded by `has_avx2()` runtime check.
        return unsafe { count_gc_avx2(raw, eff_bases) };
    }
    count_gc_scalar(raw, eff_bases)
}

#[inline]
pub(crate) fn count_gc_scalar(raw: &[u8], base_count: usize) -> u64 {
    let eff_bases = base_count.min(raw.len().saturating_mul(2));
    let full_bytes = eff_bases / 2;
    let mut gc = 0u64;
    for &byte in &raw[..full_bytes] {
        let hi = byte >> 4;
        let lo = byte & 0x0F;
        if hi == 2 || hi == 4 {
            gc += 1;
        }
        if lo == 2 || lo == 4 {
            gc += 1;
        }
    }
    if (eff_bases & 1) == 1 {
        let hi = raw[full_bytes] >> 4;
        if hi == 2 || hi == 4 {
            gc += 1;
        }
    }
    gc
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn count_gc_avx2(raw: &[u8], eff_bases: usize) -> u64 {
    use std::arch::x86_64::*;

    let chunks = eff_bases / 64;
    let mut gc = 0u64;
    unsafe {
        let mask0f = _mm256_set1_epi8(0x0F);
        let c_val = _mm256_set1_epi8(2);
        let g_val = _mm256_set1_epi8(4);

        for idx in 0..chunks {
            let v = _mm256_loadu_si256(raw.as_ptr().add(idx * 32) as *const __m256i);
            let hi = _mm256_and_si256(_mm256_srli_epi16(v, 4), mask0f);
            let lo = _mm256_and_si256(v, mask0f);

            let hi_hit =
                _mm256_or_si256(_mm256_cmpeq_epi8(hi, c_val), _mm256_cmpeq_epi8(hi, g_val));
            let lo_hit =
                _mm256_or_si256(_mm256_cmpeq_epi8(lo, c_val), _mm256_cmpeq_epi8(lo, g_val));

            let m_hi = _mm256_movemask_epi8(hi_hit) as u32;
            let m_lo = _mm256_movemask_epi8(lo_hit) as u32;
            gc += u64::from(m_hi.count_ones() + m_lo.count_ones());
        }
    }

    let done_bases = chunks * 64;
    let done_bytes = chunks * 32;
    if done_bases < eff_bases {
        gc += count_gc_scalar(&raw[done_bytes..], eff_bases - done_bases);
    }
    gc
}

/// Computes `(qual_sum, count_ge_thresh)` over BAM Phred quality bytes (skipping `0xFF` missing markers).
pub fn qual_stats_fast(quals: &[u8], q_thresh: u8) -> (u64, u64) {
    #[cfg(target_arch = "x86_64")]
    if quals.len() >= 32 && q_thresh <= 127 && has_avx2() {
        // SAFETY: guarded by `has_avx2()` runtime check.
        return unsafe { qual_stats_avx2(quals, q_thresh) };
    }
    qual_stats_scalar(quals, q_thresh)
}

#[inline]
pub(crate) fn qual_stats_scalar(quals: &[u8], q_thresh: u8) -> (u64, u64) {
    let mut sum = 0u64;
    let mut pass = 0u64;
    for &q in quals {
        if q != 0xFF {
            sum += u64::from(q);
            if q >= q_thresh {
                pass += 1;
            }
        }
    }
    (sum, pass)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn qual_stats_avx2(quals: &[u8], q_thresh: u8) -> (u64, u64) {
    use std::arch::x86_64::*;

    let chunks = quals.len() / 32;
    let mut pass = 0u64;
    let mut sum = 0u64;

    unsafe {
        let zero = _mm256_setzero_si256();
        let ff = _mm256_set1_epi8(-1i8); // 0xFF
        let thresh_m1 = if q_thresh == 0 {
            _mm256_set1_epi8(-1i8)
        } else {
            _mm256_set1_epi8((q_thresh as i8).wrapping_sub(1))
        };
        let high_bit = _mm256_set1_epi8(-128i8); // 0x80
        let mut sum_acc = _mm256_setzero_si256();

        for i in 0..chunks {
            let v = _mm256_loadu_si256(quals.as_ptr().add(i * 32) as *const __m256i);
            let is_ff = _mm256_cmpeq_epi8(v, ff);
            let valid = _mm256_andnot_si256(is_ff, ff); // 0xFF for != 0xFF, 0x00 for == 0xFF
            let v_valid = _mm256_and_si256(v, valid);

            let sad = _mm256_sad_epu8(v_valid, zero);
            sum_acc = _mm256_add_epi64(sum_acc, sad);

            let hit_mask = if q_thresh == 0 {
                _mm256_movemask_epi8(valid) as u32
            } else {
                // Clamp high bytes (128..254) safely via unsigned compare? Valid Phred <= 93,
                // so any byte 128..254 has bit 7 set (`_mm256_and_si256(v_valid, high_bit)` != 0).
                let ge_signed = _mm256_cmpgt_epi8(v_valid, thresh_m1);
                let high = _mm256_cmpeq_epi8(_mm256_and_si256(v_valid, high_bit), high_bit);
                let ge = _mm256_and_si256(_mm256_or_si256(ge_signed, high), valid);
                _mm256_movemask_epi8(ge) as u32
            };
            pass += u64::from(hit_mask.count_ones());
        }

        let mut lanes = [0u64; 4];
        _mm256_storeu_si256(lanes.as_mut_ptr() as *mut __m256i, sum_acc);
        sum += lanes[0] + lanes[1] + lanes[2] + lanes[3];
    }

    let tail_start = chunks * 32;
    if tail_start < quals.len() {
        let (ts, tp) = qual_stats_scalar(&quals[tail_start..], q_thresh);
        sum += ts;
        pass += tp;
    }

    (sum, pass)
}
