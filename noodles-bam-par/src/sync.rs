//! Unindexed / unsorted BAM and unmapped-tail parallel BGZF + record-boundary synchronization.

use std::io;

use bstr::ByteSlice;
use libdeflater::Decompressor;
use noodles_bgzf::VirtualPosition;
use noodles_sam as sam;
use rayon::prelude::*;

use crate::{
    block_stream::{BlockSource, MAX_BGZF_BLOCK_SIZE, inflate_bgzf_slice, parse_bgzf_header},
    planner::{ByteChunk, PlanConfig},
    progress::CancelToken,
};

const LOOKAHEAD_BLOCKS: usize = 4;
const MAX_LOOKAHEAD_BLOCKS: usize = 12;
const SYNC_CHAIN_RECORDS: usize = 4;
const MAX_SYNC_RECORD_SIZE: usize = 16 * 1024 * 1024;
const QUERY_CONSUMING_MASK: u32 = (1 << 0) | (1 << 1) | (1 << 4) | (1 << 7) | (1 << 8); // M, I, S, =, X
pub(crate) const MAX_UNINDEXED_CHUNKS: usize = 512;

#[inline]
pub(crate) fn effective_unindexed_target(span: u64, target: u64) -> u64 {
    let target = target.max(1);
    target.max(span.div_ceil(MAX_UNINDEXED_CHUNKS as u64))
}

/// Splits an unindexed or unsorted BAM file over `[header_end, eof)` into compressed-byte-balanced chunks.
pub fn plan_unindexed_file(
    header: &sam::Header,
    header_end: VirtualPosition,
    file: std::sync::Arc<std::fs::File>,
    file_len: u64,
    io_mode: crate::IoMode,
    verify_crc: bool,
    cfg: PlanConfig,
) -> io::Result<Vec<ByteChunk>> {
    let source = BlockSource::open(file, file_len, io_mode)?;
    let eof_c = file_len.min((1u64 << 48) - 1);
    let eof_vpos = VirtualPosition::new(eof_c, 0).unwrap_or(VirtualPosition::MAX);
    plan_unindexed_range(header, header_end, eof_vpos, &source, verify_crc, cfg, None)
}

/// Splits `[start_vpos, end_vpos)` into compressed-byte-balanced BAM chunks without a `.bai`/`.csi` index.
pub(crate) fn plan_unindexed_range(
    header: &sam::Header,
    start_vpos: VirtualPosition,
    end_vpos: VirtualPosition,
    source: &BlockSource,
    _verify_crc: bool,
    cfg: PlanConfig,
    cancel: Option<&CancelToken>,
) -> io::Result<Vec<ByteChunk>> {
    let file_len = source.file_len();
    if start_vpos >= end_vpos {
        return Ok(Vec::new());
    }
    if cancel.is_some_and(CancelToken::is_cancelled) {
        return Ok(Vec::new());
    }

    let span = end_vpos
        .compressed()
        .saturating_sub(start_vpos.compressed());
    let target = effective_unindexed_target(span, cfg.target_chunk_bytes);
    if span <= target {
        return Ok(vec![ByteChunk {
            chunk_index: 0,
            start: start_vpos,
            end: end_vpos,
            estimated_comp_bytes: span.max(1),
        }]);
    }

    let contig_lens: Vec<usize> = header
        .reference_sequences()
        .values()
        .map(|rs| rs.length().get())
        .collect();

    let num_parts = span.div_ceil(target).max(1) as usize;
    let start_c = start_vpos.compressed();
    let end_c = end_vpos.compressed().min(file_len);
    let guesses: Vec<u64> = (1..num_parts)
        .filter_map(|k| {
            let g = start_c.saturating_add((k as u64).saturating_mul(target));
            (g > start_c && g < end_c).then_some(g)
        })
        .collect();

    let synced_cuts: Vec<Option<VirtualPosition>> = guesses
        .par_iter()
        .map_init(
            || {
                (
                    Decompressor::new(),
                    vec![0u8; 2 * MAX_BGZF_BLOCK_SIZE],
                    vec![0u8; MAX_BGZF_BLOCK_SIZE],
                    Vec::with_capacity(LOOKAHEAD_BLOCKS * MAX_BGZF_BLOCK_SIZE),
                )
            },
            |(decomp, comp_scratch, uncomp_scratch, lookahead),
             &guess_c|
             -> io::Result<Option<VirtualPosition>> {
                if cancel.is_some_and(CancelToken::is_cancelled) {
                    return Ok(None);
                }
                let search_end = (guess_c + MAX_BGZF_BLOCK_SIZE as u64 + 64).min(end_c);
                let Some((blk_c, blk_total, blk_len)) = find_next_bgzf_block(
                    source,
                    file_len,
                    guess_c,
                    search_end,
                    true,
                    decomp,
                    comp_scratch,
                    uncomp_scratch,
                )?
                else {
                    return Ok(None);
                };

                sync_bam_record_at(
                    source,
                    file_len,
                    blk_c,
                    blk_total,
                    blk_len,
                    end_vpos,
                    &contig_lens,
                    true,
                    cancel,
                    decomp,
                    comp_scratch,
                    uncomp_scratch,
                    lookahead,
                )
            },
        )
        .collect::<io::Result<Vec<_>>>()?;

    let mut boundaries = Vec::with_capacity(synced_cuts.len() + 2);
    boundaries.push(start_vpos);
    for v in synced_cuts.into_iter().flatten() {
        if v > start_vpos && v < end_vpos {
            boundaries.push(v);
        }
    }
    boundaries.push(end_vpos);
    boundaries.sort_unstable();
    boundaries.dedup();

    let mut chunks = Vec::with_capacity(boundaries.len().saturating_sub(1));
    for (idx, w) in boundaries.windows(2).enumerate() {
        let est = w[1].compressed().saturating_sub(w[0].compressed()).max(1);
        chunks.push(ByteChunk {
            chunk_index: idx,
            start: w[0],
            end: w[1],
            estimated_comp_bytes: est,
        });
    }

    chunks.sort_by(|a, b| {
        b.estimated_comp_bytes
            .cmp(&a.estimated_comp_bytes)
            .then_with(|| a.chunk_index.cmp(&b.chunk_index))
    });

    Ok(chunks)
}

#[allow(clippy::too_many_arguments)]
pub(crate) fn find_next_bgzf_block(
    source: &BlockSource,
    file_len: u64,
    search_start: u64,
    search_end: u64,
    verify_crc: bool,
    decomp: &mut Decompressor,
    comp_scratch: &mut Vec<u8>,
    uncomp_scratch: &mut [u8],
) -> io::Result<Option<(u64, usize, usize)>> {
    if search_start >= search_end || search_start >= file_len {
        return Ok(None);
    }

    let win_len = (file_len - search_start).min((2 * MAX_BGZF_BLOCK_SIZE) as u64) as usize;
    let slice: &[u8] = match source {
        #[cfg(unix)]
        BlockSource::Mmap { mapped, .. } => {
            let full = mapped.as_slice();
            let end_idx = (search_start as usize)
                .saturating_add(win_len)
                .min(full.len());
            full.get(search_start as usize..end_idx).unwrap_or(&[])
        }
        BlockSource::File { .. } | BlockSource::Custom { .. } => {
            if comp_scratch.len() < win_len {
                comp_scratch.resize(win_len, 0);
            }
            let got = source.read_window(search_start, &mut comp_scratch[..win_len])?;
            &comp_scratch[..got]
        }
    };

    let scan_limit = ((search_end - search_start) as usize).min(slice.len().saturating_sub(18));
    if scan_limit == 0 {
        return Ok(None);
    }
    let search_end_off = (scan_limit + 3).min(slice.len());
    let mut off = 0usize;

    while off < scan_limit {
        let Some(rel) = slice[off..search_end_off].find(b"\x1f\x8b\x08\x04") else {
            break;
        };
        off += rel;
        let cand_c = search_start + off as u64;
        let Ok((block_total, _, _, _, _)) = parse_bgzf_header(&slice[off..], cand_c) else {
            off += 1;
            continue;
        };

        let next_off = off + block_total;
        let next_c = cand_c + block_total as u64;
        if next_c != file_len {
            if next_off + 18 > slice.len() {
                off += 1;
                continue;
            }
            if parse_bgzf_header(&slice[next_off..], next_c).is_err() {
                off += 1;
                continue;
            }
        }

        if let Ok((_, isize)) =
            inflate_bgzf_slice(&slice[off..], cand_c, decomp, uncomp_scratch, verify_crc)
        {
            if isize > 0 {
                return Ok(Some((cand_c, block_total, isize)));
            }
            let mut cur_c = next_c;
            while cur_c < search_end && cur_c < file_len {
                let rel_blk = (cur_c - search_start) as usize;
                let blk_slice: &[u8] = if rel_blk + 26 <= slice.len() {
                    &slice[rel_blk..]
                } else {
                    break;
                };
                match inflate_bgzf_slice(blk_slice, cur_c, decomp, uncomp_scratch, verify_crc) {
                    Ok((bt, sz)) if sz > 0 => return Ok(Some((cur_c, bt, sz))),
                    Ok((bt, _)) => cur_c += bt as u64,
                    Err(_) => break,
                }
            }
        }
        off += 1;
    }

    Ok(None)
}

#[allow(clippy::too_many_arguments)]
fn sync_bam_record_at(
    source: &BlockSource,
    file_len: u64,
    blk0_coffset: u64,
    blk0_total: usize,
    blk0_len: usize,
    end_vpos: VirtualPosition,
    contig_lens: &[usize],
    verify_crc: bool,
    cancel: Option<&CancelToken>,
    decomp: &mut Decompressor,
    comp_scratch: &mut Vec<u8>,
    uncomp_scratch: &mut [u8],
    lookahead: &mut Vec<u8>,
) -> io::Result<Option<VirtualPosition>> {
    lookahead.clear();
    let blk0_scan_len = if blk0_coffset == end_vpos.compressed() && end_vpos.uncompressed() > 0 {
        blk0_len.min(usize::from(end_vpos.uncompressed()))
    } else {
        blk0_len
    };
    lookahead.extend_from_slice(&uncomp_scratch[..blk0_scan_len]);

    let mut cur_c = blk0_coffset + blk0_total as u64;
    let mut reached_end = cur_c >= file_len
        || (blk0_coffset == end_vpos.compressed() && end_vpos.uncompressed() > 0)
        || VirtualPosition::new(cur_c, 0).unwrap_or(VirtualPosition::MAX) >= end_vpos;

    if comp_scratch.len() < 2 * MAX_BGZF_BLOCK_SIZE {
        comp_scratch.resize(2 * MAX_BGZF_BLOCK_SIZE, 0);
    }
    let mut comp_win_start = u64::MAX;
    let mut comp_win_valid = 0usize;

    let mut blocks_loaded = 1usize;

    loop {
        while blocks_loaded < LOOKAHEAD_BLOCKS && !reached_end {
            if !extend_sync_lookahead(
                source,
                file_len,
                end_vpos,
                verify_crc,
                cancel,
                decomp,
                comp_scratch,
                uncomp_scratch,
                lookahead,
                &mut cur_c,
                &mut reached_end,
                &mut comp_win_start,
                &mut comp_win_valid,
            )? {
                return Ok(None);
            }
            blocks_loaded += 1;
        }

        if blk0_scan_len > 0
            && lookahead.len() >= 36
            && let Some(vpos) = find_valid_sync_vpos(
                lookahead,
                blk0_scan_len,
                blk0_coffset,
                end_vpos,
                contig_lens,
                reached_end,
            )
        {
            return Ok(Some(vpos));
        }

        if reached_end || blocks_loaded >= MAX_LOOKAHEAD_BLOCKS {
            return Ok(None);
        }

        if !extend_sync_lookahead(
            source,
            file_len,
            end_vpos,
            verify_crc,
            cancel,
            decomp,
            comp_scratch,
            uncomp_scratch,
            lookahead,
            &mut cur_c,
            &mut reached_end,
            &mut comp_win_start,
            &mut comp_win_valid,
        )? {
            return Ok(None);
        }
        blocks_loaded += 1;
    }
}

#[allow(clippy::too_many_arguments)]
fn extend_sync_lookahead(
    source: &BlockSource,
    file_len: u64,
    end_vpos: VirtualPosition,
    verify_crc: bool,
    cancel: Option<&CancelToken>,
    decomp: &mut Decompressor,
    comp_scratch: &mut [u8],
    uncomp_scratch: &mut [u8],
    lookahead: &mut Vec<u8>,
    cur_c: &mut u64,
    reached_end: &mut bool,
    comp_win_start: &mut u64,
    comp_win_valid: &mut usize,
) -> io::Result<bool> {
    if cancel.is_some_and(CancelToken::is_cancelled) {
        return Ok(false);
    }

    let c = *cur_c;
    let inflated = match source {
        #[cfg(unix)]
        BlockSource::Mmap { mapped, .. } => {
            let slice = mapped.as_slice().get(c as usize..).unwrap_or(&[]);
            inflate_bgzf_slice(slice, c, decomp, uncomp_scratch, verify_crc)
        }
        BlockSource::File { .. } | BlockSource::Custom { .. } => {
            let win_end = comp_win_start.saturating_add(*comp_win_valid as u64);
            let need_reload = *comp_win_start == u64::MAX
                || c < *comp_win_start
                || c >= win_end
                || ((win_end - c) < MAX_BGZF_BLOCK_SIZE as u64 && win_end < file_len);
            if need_reload {
                *comp_win_valid = source.read_window(c, comp_scratch)?;
                *comp_win_start = c;
            }
            let off = (c - *comp_win_start) as usize;
            inflate_bgzf_slice(
                &comp_scratch[off..*comp_win_valid],
                c,
                decomp,
                uncomp_scratch,
                verify_crc,
            )
        }
    };
    let Ok((bt, isize)) = inflated else {
        return Ok(false);
    };

    let at_mid_end = c == end_vpos.compressed() && end_vpos.uncompressed() > 0;
    let append_len = if at_mid_end {
        isize.min(usize::from(end_vpos.uncompressed()))
    } else {
        isize
    };
    if append_len > 0 {
        lookahead.extend_from_slice(&uncomp_scratch[..append_len]);
    }
    *cur_c = c + bt as u64;
    if at_mid_end
        || *cur_c >= file_len
        || VirtualPosition::new(*cur_c, 0).unwrap_or(VirtualPosition::MAX) >= end_vpos
    {
        *reached_end = true;
    }
    Ok(true)
}

fn find_valid_sync_vpos(
    lookahead: &[u8],
    blk0_scan_len: usize,
    blk0_coffset: u64,
    end_vpos: VirtualPosition,
    contig_lens: &[usize],
    reached_end: bool,
) -> Option<VirtualPosition> {
    for u in 0..blk0_scan_len {
        if validate_record_chain(lookahead, u, contig_lens, reached_end) {
            let u16_off = u16::try_from(u).ok()?;
            let vpos = VirtualPosition::new(blk0_coffset, u16_off)?;
            return (vpos < end_vpos).then_some(vpos);
        }
    }
    None
}

#[inline(always)]
fn read_i32_le(buf: &[u8]) -> Option<i32> {
    let b: [u8; 4] = buf.try_into().ok()?;
    Some(i32::from_le_bytes(b))
}

#[inline(always)]
fn read_u32_le(buf: &[u8]) -> Option<u32> {
    let b: [u8; 4] = buf.try_into().ok()?;
    Some(u32::from_le_bytes(b))
}

fn validate_record_chain(
    buf: &[u8],
    start: usize,
    contig_lens: &[usize],
    reached_end: bool,
) -> bool {
    let mut pos = start;
    let mut count = 0usize;

    while count < SYNC_CHAIN_RECORDS {
        if pos == buf.len() {
            return reached_end && count >= 2;
        }
        let Some(bs_raw) = buf.get(pos..pos + 4).and_then(read_u32_le) else {
            return false;
        };
        let bs = bs_raw as usize;
        if !(32..=MAX_SYNC_RECORD_SIZE).contains(&bs) {
            return false;
        }
        let Some(rec) = buf.get(pos + 4..pos + 4 + bs) else {
            return false;
        };
        if !is_plausible_bam_record(rec, contig_lens) {
            return false;
        }
        pos += 4 + bs;
        count += 1;
    }

    true
}

fn is_plausible_bam_record(rec: &[u8], contig_lens: &[usize]) -> bool {
    if rec.len() < 32 {
        return false;
    }

    let Some(ref_id) = read_i32_le(&rec[0..4]) else {
        return false;
    };
    let Some(rpos) = read_i32_le(&rec[4..8]) else {
        return false;
    };
    if ref_id == -1 {
        if rpos != -1 {
            return false;
        }
    } else if ref_id < 0
        || (ref_id as usize) >= contig_lens.len()
        || rpos < -1
        || (rpos >= 0 && (rpos as usize) >= contig_lens[ref_id as usize])
    {
        return false;
    }

    let l_read_name = usize::from(rec[8]);
    if l_read_name == 0 || 32 + l_read_name > rec.len() {
        return false;
    }
    let name_bytes = &rec[32..32 + l_read_name];
    if name_bytes.last().copied() != Some(0) {
        return false;
    }
    if !name_bytes[..l_read_name - 1]
        .iter()
        .all(|&b| (0x21..=0x7e).contains(&b))
    {
        return false;
    }

    let n_cigar_op = usize::from(u16::from_le_bytes([rec[12], rec[13]]));
    let Some(l_seq) = read_i32_le(&rec[16..20]) else {
        return false;
    };
    if !(0..=10_000_000).contains(&l_seq) {
        return false;
    }
    let l_seq_u = l_seq as usize;

    let Some(next_ref_id) = read_i32_le(&rec[20..24]) else {
        return false;
    };
    let Some(next_pos) = read_i32_le(&rec[24..28]) else {
        return false;
    };
    if next_ref_id == -1 {
        if next_pos != -1 {
            return false;
        }
    } else if next_ref_id < 0
        || (next_ref_id as usize) >= contig_lens.len()
        || next_pos < -1
        || (next_pos >= 0 && (next_pos as usize) >= contig_lens[next_ref_id as usize])
    {
        return false;
    }

    let cigar_off = 32 + l_read_name;
    let Some(cigar_bytes) = n_cigar_op.checked_mul(4) else {
        return false;
    };
    let Some(seq_off) = cigar_off.checked_add(cigar_bytes) else {
        return false;
    };
    let Some(qual_off) = seq_off.checked_add(l_seq_u.div_ceil(2)) else {
        return false;
    };
    let Some(aux_off) = qual_off.checked_add(l_seq_u) else {
        return false;
    };
    if aux_off > rec.len() {
        return false;
    }

    if n_cigar_op > 0 {
        let mut query_len = 0usize;
        let cigar_slice = &rec[cigar_off..seq_off];
        let (ops, []) = cigar_slice.as_chunks::<4>() else {
            return false;
        };
        let is_long_cigar_sentinel = if n_cigar_op == 2 && l_seq_u > 0 {
            let w0 = u32::from_le_bytes(ops[0]);
            let w1 = u32::from_le_bytes(ops[1]);
            (w0 & 0xF) == 4 && (w0 >> 4) as usize == l_seq_u && (w1 & 0xF) == 3
        } else {
            false
        };
        for &raw in ops {
            let w = u32::from_le_bytes(raw);
            let op = w & 0x0F;
            let len = (w >> 4) as usize;
            if op > 8 || len == 0 {
                return false;
            }
            if ((QUERY_CONSUMING_MASK >> op) & 1) != 0 {
                let Some(next) = query_len.checked_add(len) else {
                    return false;
                };
                query_len = next;
            }
        }
        if l_seq_u > 0 && !is_long_cigar_sentinel && query_len != l_seq_u {
            return false;
        }
    }

    let qual_slice = &rec[qual_off..aux_off];
    if !qual_slice.is_empty() {
        let all_missing = qual_slice.iter().all(|&q| q == 0xFF);
        if !all_missing && !qual_slice.iter().all(|&q| q <= 93) {
            return false;
        }
    }

    validate_aux_tags(&rec[aux_off..])
}

fn validate_aux_tags(aux: &[u8]) -> bool {
    let mut p = 0usize;
    while p < aux.len() {
        if p + 3 > aux.len() {
            return false;
        }
        let t0 = aux[p];
        let t1 = aux[p + 1];
        if !t0.is_ascii_alphabetic() || !t1.is_ascii_alphanumeric() {
            return false;
        }
        let ty = aux[p + 2];
        p += 3;
        match ty {
            b'A' | b'c' | b'C' => p += 1,
            b's' | b'S' => p += 2,
            b'i' | b'I' | b'f' => p += 4,
            b'Z' | b'H' => {
                let Some(nul_rel) = aux[p..].find_byte(0) else {
                    return false;
                };
                if !aux[p..p + nul_rel]
                    .iter()
                    .all(|&b| (0x20..=0x7e).contains(&b) || b == b'\t')
                {
                    return false;
                }
                p += nul_rel + 1;
            }
            b'B' => {
                let Some(cnt_slice) = aux.get(p + 1..p + 5) else {
                    return false;
                };
                let Some(cnt) = read_u32_le(cnt_slice).map(|v| v as usize) else {
                    return false;
                };
                let sub = aux[p];
                let elem_sz = match sub {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => return false,
                };
                let Some(arr_bytes) = cnt.checked_mul(elem_sz) else {
                    return false;
                };
                let Some(next) = p.checked_add(5).and_then(|v| v.checked_add(arr_bytes)) else {
                    return false;
                };
                p = next;
            }
            _ => return false,
        }
        if p > aux.len() {
            return false;
        }
    }
    p == aux.len()
}
