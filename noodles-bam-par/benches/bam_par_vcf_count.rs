//! Fair A/B VCF variant REF/ALT allele-counting benchmark and parity verifier:
//! compares stock `noodles-bam` (1T & 12T naive Rayon) vs `noodles-bam-par`
//! (12T coalesced `par_fetch_regions` and 12T whole-BAM `par_map_chunks` with monotonic cursor).

use std::{
    env,
    fs::{self, File},
    io::{self, BufRead, BufReader},
    time::Instant,
};

use noodles_bam_par::{
    IoMode, ParallelReader, PlanConfig, RecordFilter, RecordRefExt, bam, discover_associated_index,
};
use noodles_bgzf as bgzf;
use noodles_core::{Position, Region};
use noodles_csi::BinningIndex;
use noodles_sam::alignment::record::Flags;
use rayon::prelude::*;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct VarCount {
    ref_cnt: u32,
    alt_cnt: u32,
    other_cnt: u32,
    depth: u32,
}

impl VarCount {
    #[inline]
    fn add_assign(&mut self, other: Self) {
        self.ref_cnt += other.ref_cnt;
        self.alt_cnt += other.alt_cnt;
        self.other_cnt += other.other_cnt;
        self.depth += other.depth;
    }
}

#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum VarKind {
    Snv { ref_base: u8, alt_base: u8 },
    Deletion { del_len: usize },
    Insertion,
}

#[derive(Clone, Debug)]
struct Variant {
    orig_idx: usize,
    ref_id: usize,
    pos: usize,
    span_end: usize,
    alt_allele: Vec<u8>,
    kind: VarKind,
    region: Region,
}

#[inline(always)]
fn ascii_base_upper(b: u8) -> u8 {
    match b {
        b'a' | b'A' => b'A',
        b'c' | b'C' => b'C',
        b'g' | b'G' => b'G',
        b't' | b'T' => b'T',
        _ => b'N',
    }
}

#[inline(always)]
fn bam_nibble_ascii(raw: &[u8], idx: usize) -> u8 {
    const LUT: [u8; 16] = *b"=ACMGRSVTWYHKDBN";
    let byte = raw[idx >> 1];
    let nib = if (idx & 1) == 0 {
        byte >> 4
    } else {
        byte & 0x0F
    };
    LUT[usize::from(nib)]
}

fn build_variant(
    header: &noodles_sam::Header,
    orig_idx: usize,
    chrom: &str,
    pos: usize,
    ref_raw: &str,
    alt_raw: &str,
) -> io::Result<Variant> {
    let ref_id = header
        .reference_sequences()
        .get_index_of(chrom.as_bytes())
        .ok_or_else(|| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("chromosome '{chrom}' not in BAM header"),
            )
        })?;
    let contig_len = header
        .reference_sequences()
        .get_index(ref_id)
        .map(|(_, rs)| rs.length().get())
        .unwrap_or(pos);
    let ref_allele: Vec<u8> = ref_raw.bytes().map(ascii_base_upper).collect();
    let alt_allele: Vec<u8> = alt_raw.bytes().map(ascii_base_upper).collect();
    if ref_allele.is_empty() || alt_allele.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "empty REF/ALT allele",
        ));
    }
    let span_end = (pos + ref_allele.len() - 1).min(contig_len.max(pos));
    let kind = if ref_allele.len() == 1 && alt_allele.len() == 1 {
        VarKind::Snv {
            ref_base: ref_allele[0],
            alt_base: alt_allele[0],
        }
    } else if ref_allele.len() > 1 && alt_allele.len() == 1 {
        VarKind::Deletion {
            del_len: ref_allele.len() - 1,
        }
    } else {
        VarKind::Insertion
    };

    let p1 = Position::try_from(pos)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, format!("bad pos {pos}: {e}")))?;
    let p2 = Position::try_from(span_end)
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidInput, format!("bad end: {e}")))?;
    let region = Region::new(chrom, p1..=p2);

    Ok(Variant {
        orig_idx,
        ref_id,
        pos,
        span_end,
        alt_allele,
        kind,
        region,
    })
}

fn load_variants_from_file(
    path: &str,
    is_vcf: bool,
    header: &noodles_sam::Header,
) -> io::Result<Vec<Variant>> {
    let reader = BufReader::new(File::open(path)?);
    let mut out = Vec::new();
    for line in reader.lines() {
        let line = line?;
        let trimmed = line.trim();
        if trimmed.is_empty() || trimmed.starts_with('#') {
            continue;
        }
        let cols: Vec<&str> = trimmed.split('\t').collect();
        let (chrom, pos_s, ref_s, alt_s) = if is_vcf {
            if cols.len() < 5 {
                continue;
            }
            (
                cols[0],
                cols[1],
                cols[3],
                cols[4].split(',').next().unwrap_or(cols[4]),
            )
        } else {
            if cols.len() < 4 {
                continue;
            }
            (cols[0], cols[1], cols[2], cols[3])
        };
        let pos: usize = pos_s.parse().map_err(|e| {
            io::Error::new(
                io::ErrorKind::InvalidInput,
                format!("bad POS '{pos_s}': {e}"),
            )
        })?;
        let idx = out.len();
        out.push(build_variant(header, idx, chrom, pos, ref_s, alt_s)?);
    }
    Ok(out)
}

fn generate_covered_variants(
    header: &noodles_sam::Header,
    index: &bam::Index,
    target_count: usize,
) -> io::Result<Vec<Variant>> {
    const SNV_PAIRS: [(&str, &str); 4] = [("A", "G"), ("C", "T"), ("G", "A"), ("T", "C")];
    const INDEL_PAIRS: [(&str, &str); 2] = [("AT", "A"), ("G", "GCA")];

    let mut bins: Vec<(usize, String, usize, usize)> = Vec::new();
    for (tid, (name, rs_map)) in header.reference_sequences().iter().enumerate() {
        let contig_len = rs_map.length().get();
        let cname = String::from_utf8_lossy(name.as_slice()).into_owned();
        match index {
            bam::Index::Bai(bai_idx) => {
                if let Some(bai_rs) = bai_idx.reference_sequences().get(tid) {
                    for (bin_idx, &vpos) in bai_rs.index().iter().enumerate() {
                        if vpos != bgzf::VirtualPosition::MIN {
                            let s = bin_idx * 16_384 + 1;
                            let e = ((bin_idx + 1) * 16_384).min(contig_len);
                            if s + 64 < e {
                                bins.push((tid, cname.clone(), s, e));
                            }
                        }
                    }
                }
            }
            bam::Index::Csi(csi_idx) => {
                if let Some(csi_rs) = csi_idx.reference_sequences().get(tid) {
                    let shift = usize::from(csi_idx.min_shift());
                    let bin_bp = 1usize << shift;
                    for (&bin_id, _) in csi_rs.bins() {
                        let s = (bin_id % 1024) * bin_bp + 1;
                        let e = (s + bin_bp).min(contig_len);
                        if s + 64 < e {
                            bins.push((tid, cname.clone(), s, e));
                        }
                    }
                }
            }
        }
    }

    if bins.is_empty() {
        return Err(io::Error::new(
            io::ErrorKind::InvalidInput,
            "no covered index bins found to sample arbitrary variants",
        ));
    }

    let slots_per_bin = target_count.div_ceil(bins.len()).max(1);
    let bin_step = (bins.len() / target_count).max(1);
    let mut vars = Vec::with_capacity(target_count);

    'outer: for (_, cname, s, e) in bins.into_iter().step_by(bin_step) {
        let usable = e.saturating_sub(s + 32);
        if usable == 0 {
            continue;
        }
        let stride = (usable / slots_per_bin).max(10);
        for slot in 0..slots_per_bin {
            let pos = s + 16 + slot * stride;
            if pos + 8 >= e {
                break;
            }
            let idx = vars.len();
            let (ref_s, alt_s) = if idx % 7 == 0 {
                INDEL_PAIRS[(idx / 7) % INDEL_PAIRS.len()]
            } else {
                SNV_PAIRS[idx % SNV_PAIRS.len()]
            };
            vars.push(build_variant(header, idx, &cname, pos, ref_s, alt_s)?);
            if vars.len() >= target_count {
                break 'outer;
            }
        }
    }

    vars.sort_by(|a, b| a.ref_id.cmp(&b.ref_id).then_with(|| a.pos.cmp(&b.pos)));
    for (i, v) in vars.iter_mut().enumerate() {
        v.orig_idx = i;
    }
    Ok(vars)
}

/// Shared allele-counting kernel called identically by stock `noodles` and `noodles-bam-par`.
#[allow(clippy::too_many_arguments)]
#[inline]
fn tally_variant_read(
    var: &Variant,
    start_pos_bp: usize,
    flags: Flags,
    seq_raw: &[u8],
    seq_len: usize,
    qual_raw: &[u8],
    cigar_raw: &[u8],
    min_baseq: u8,
    counts: &mut VarCount,
) -> io::Result<()> {
    if flags.is_unmapped() || flags.is_duplicate() || flags.is_secondary() {
        return Ok(());
    }

    let (ops, []) = cigar_raw.as_chunks::<4>() else {
        return Err(io::Error::new(
            io::ErrorKind::InvalidData,
            "invalid BAM CIGAR byte length",
        ));
    };

    let mut ref_pos = start_pos_bp;
    let mut read_pos = 0usize;

    match var.kind {
        VarKind::Snv { ref_base, alt_base } => {
            for &chunk in ops {
                let word = u32::from_le_bytes(chunk);
                let code = word & 0x0F;
                let len = (word >> 4) as usize;
                match code {
                    0 | 7 | 8 => {
                        if len > 0 && var.pos >= ref_pos && var.pos < ref_pos + len {
                            let ridx = read_pos + (var.pos - ref_pos);
                            if ridx < qual_raw.len() && qual_raw[ridx] < min_baseq {
                                return Ok(());
                            }
                            let base = if ridx < seq_len {
                                bam_nibble_ascii(seq_raw, ridx)
                            } else {
                                b'N'
                            };
                            counts.depth += 1;
                            if base == alt_base {
                                counts.alt_cnt += 1;
                            } else if base == ref_base {
                                counts.ref_cnt += 1;
                            } else {
                                counts.other_cnt += 1;
                            }
                            return Ok(());
                        }
                        ref_pos += len;
                        read_pos += len;
                    }
                    2 => {
                        if len > 0 && var.pos >= ref_pos && var.pos < ref_pos + len {
                            counts.depth += 1;
                            counts.other_cnt += 1;
                            return Ok(());
                        }
                        ref_pos += len;
                    }
                    1 | 4 => read_pos += len,
                    3 => ref_pos += len,
                    5 | 6 => {}
                    _ => return Err(io::Error::new(io::ErrorKind::InvalidData, "bad CIGAR op")),
                }
                if ref_pos > var.pos {
                    break;
                }
            }
        }
        VarKind::Deletion { del_len } => {
            let target_del_start = var.pos + 1;
            let mut saw_anchor = false;
            for &chunk in ops {
                let word = u32::from_le_bytes(chunk);
                let code = word & 0x0F;
                let len = (word >> 4) as usize;
                match code {
                    0 | 7 | 8 => {
                        if len > 0 && var.pos >= ref_pos && var.pos < ref_pos + len {
                            let ridx = read_pos + (var.pos - ref_pos);
                            if ridx < qual_raw.len() && qual_raw[ridx] < min_baseq {
                                return Ok(());
                            }
                            saw_anchor = true;
                        }
                        if len > 0
                            && target_del_start >= ref_pos
                            && target_del_start < ref_pos + len
                        {
                            if saw_anchor {
                                counts.depth += 1;
                                counts.ref_cnt += 1;
                            }
                            return Ok(());
                        }
                        ref_pos += len;
                        read_pos += len;
                    }
                    2 => {
                        if len > 0
                            && target_del_start >= ref_pos
                            && target_del_start < ref_pos + len
                        {
                            counts.depth += 1;
                            if ref_pos == target_del_start && len == del_len {
                                counts.alt_cnt += 1;
                            } else {
                                counts.other_cnt += 1;
                            }
                            return Ok(());
                        }
                        ref_pos += len;
                    }
                    1 | 4 => read_pos += len,
                    3 => ref_pos += len,
                    5 | 6 => {}
                    _ => return Err(io::Error::new(io::ErrorKind::InvalidData, "bad CIGAR op")),
                }
                if ref_pos > var.span_end {
                    break;
                }
            }
        }
        VarKind::Insertion => {
            let ins_seq = &var.alt_allele[1..];
            let mut saw_anchor = false;
            for &chunk in ops {
                let word = u32::from_le_bytes(chunk);
                let code = word & 0x0F;
                let len = (word >> 4) as usize;
                match code {
                    0 | 7 | 8 => {
                        if len > 0 && var.pos >= ref_pos && var.pos < ref_pos + len {
                            let ridx = read_pos + (var.pos - ref_pos);
                            if ridx < qual_raw.len() && qual_raw[ridx] < min_baseq {
                                return Ok(());
                            }
                            saw_anchor = true;
                        }
                        if saw_anchor && ref_pos + len > var.pos + 1 {
                            counts.depth += 1;
                            counts.ref_cnt += 1;
                            return Ok(());
                        }
                        ref_pos += len;
                        read_pos += len;
                    }
                    1 => {
                        if ref_pos == var.pos + 1 && saw_anchor {
                            counts.depth += 1;
                            let matched = len == ins_seq.len()
                                && read_pos + len <= seq_len
                                && (0..len)
                                    .all(|k| bam_nibble_ascii(seq_raw, read_pos + k) == ins_seq[k]);
                            if matched {
                                counts.alt_cnt += 1;
                            } else {
                                counts.other_cnt += 1;
                            }
                            return Ok(());
                        }
                        read_pos += len;
                    }
                    2 | 3 => ref_pos += len,
                    4 => read_pos += len,
                    5 | 6 => {}
                    _ => return Err(io::Error::new(io::ErrorKind::InvalidData, "bad CIGAR op")),
                }
                if ref_pos > var.pos + 1 {
                    break;
                }
            }
        }
    }

    Ok(())
}

fn run_stock_1t(
    bam_path: &str,
    index: &bam::Index,
    variants: &[Variant],
    filter: RecordFilter,
    min_baseq: u8,
) -> io::Result<(f64, Vec<VarCount>)> {
    let t0 = Instant::now();
    let mut reader = File::open(bam_path).map(bam::io::Reader::new)?;
    let header = reader.read_header()?;
    let mut rec = bam::Record::default();
    let mut out = vec![VarCount::default(); variants.len()];

    for (i, var) in variants.iter().enumerate() {
        let mut q = reader.query(&header, index, &var.region)?;
        while q.read_record(&mut rec)? != 0 {
            if !filter.matches_decoded(
                rec.flags(),
                rec.mapping_quality(),
                Some(var.ref_id),
                rec.sequence().len(),
                rec.template_length(),
            ) {
                continue;
            }
            let Some(start) = rec.alignment_start().transpose()? else {
                continue;
            };
            let seq = rec.sequence();
            tally_variant_read(
                var,
                start.get(),
                rec.flags(),
                seq.as_bytes(),
                seq.len(),
                rec.quality_scores().as_bytes(),
                rec.cigar().as_bytes(),
                min_baseq,
                &mut out[i],
            )?;
        }
    }

    Ok((t0.elapsed().as_secs_f64() * 1000.0, out))
}

fn run_stock_12t_naive(
    bam_path: &str,
    n_threads: usize,
    index: &bam::Index,
    variants: &[Variant],
    filter: RecordFilter,
    min_baseq: u8,
) -> io::Result<(f64, Vec<VarCount>)> {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(n_threads)
        .build()
        .map_err(|e| io::Error::other(e.to_string()))?;

    let t0 = Instant::now();
    let out = pool.install(|| {
        variants
            .par_iter()
            .map_init(
                || -> io::Result<(bam::io::Reader<bgzf::io::Reader<File>>, noodles_sam::Header, bam::Record)> {
                    let mut r = File::open(bam_path).map(bam::io::Reader::new)?;
                    let h = r.read_header()?;
                    Ok((r, h, bam::Record::default()))
                },
                |state_res, var| -> io::Result<VarCount> {
                    let (reader, header, rec) = match state_res {
                        Ok(s) => s,
                        Err(e) => return Err(io::Error::new(e.kind(), e.to_string())),
                    };
                    let mut cnt = VarCount::default();
                    let mut q = reader.query(header, index, &var.region)?;
                    while q.read_record(rec)? != 0 {
                        if !filter.matches_decoded(
                            rec.flags(),
                            rec.mapping_quality(),
                            Some(var.ref_id),
                            rec.sequence().len(),
                            rec.template_length(),
                        ) {
                            continue;
                        }
                        let Some(start) = rec.alignment_start().transpose()? else {
                            continue;
                        };
                        let seq = rec.sequence();
                        tally_variant_read(
                            var,
                            start.get(),
                            rec.flags(),
                            seq.as_bytes(),
                            seq.len(),
                            rec.quality_scores().as_bytes(),
                            rec.cigar().as_bytes(),
                            min_baseq,
                            &mut cnt,
                        )?;
                    }
                    Ok(cnt)
                },
            )
            .collect::<io::Result<Vec<VarCount>>>()
    })?;

    Ok((t0.elapsed().as_secs_f64() * 1000.0, out))
}

#[derive(Default)]
struct FetchScratch {
    counts: Vec<VarCount>,
    touched: Vec<usize>,
    seen: Vec<u32>,
    stamp: u32,
}

fn run_par_fetch(
    reader: &ParallelReader,
    variants: &[Variant],
    regions: &[Region],
    min_baseq: u8,
) -> io::Result<(f64, Vec<VarCount>)> {
    let t0 = Instant::now();
    let total = variants.len();
    let per_task = reader.par_fetch_regions_with(
        regions,
        || {
            let mut s = FetchScratch::default();
            s.counts.resize(total, VarCount::default());
            s.seen.resize(total, 0);
            s
        },
        |scratch, _task, stream| {
            scratch.stamp = scratch.stamp.wrapping_add(1).max(1);
            let stamp = scratch.stamp;
            scratch.touched.clear();

            stream.for_each_record(|orig_idx, rec| {
                let Some(start) = rec.alignment_start().transpose()? else {
                    return Ok(());
                };
                if scratch.seen[orig_idx] != stamp {
                    scratch.seen[orig_idx] = stamp;
                    scratch.counts[orig_idx] = VarCount::default();
                    scratch.touched.push(orig_idx);
                }
                let seq = rec.sequence();
                tally_variant_read(
                    &variants[orig_idx],
                    start.get(),
                    rec.flags(),
                    seq.as_bytes(),
                    seq.len(),
                    rec.quality_scores().as_bytes(),
                    rec.cigar().as_bytes(),
                    min_baseq,
                    &mut scratch.counts[orig_idx],
                )
            })?;

            let mut sparse = Vec::with_capacity(scratch.touched.len());
            for &idx in &scratch.touched {
                sparse.push((idx, scratch.counts[idx]));
            }
            Ok(sparse)
        },
    )?;

    let mut out = vec![VarCount::default(); total];
    for sparse in per_task {
        for (idx, cnt) in sparse {
            out[idx].add_assign(cnt);
        }
    }

    Ok((t0.elapsed().as_secs_f64() * 1000.0, out))
}

fn run_par_whole_scan_cursor_exact(
    reader: &ParallelReader,
    variants: &[Variant],
    min_baseq: u8,
) -> io::Result<(f64, Vec<VarCount>)> {
    let n_ref = reader.header().reference_sequences().len();
    let mut by_contig: Vec<Vec<usize>> = vec![Vec::new(); n_ref];
    let mut max_span = 0usize;
    for (idx, v) in variants.iter().enumerate() {
        by_contig[v.ref_id].push(idx);
        max_span = max_span.max(v.span_end.saturating_sub(v.pos));
    }

    let t0 = Instant::now();
    let total = variants.len();
    let per_chunk = reader.par_map_chunks_with(
        || FetchScratch {
            counts: vec![VarCount::default(); total],
            seen: vec![0u32; total],
            touched: Vec::new(),
            stamp: 0,
        },
        |scratch, _chunk, stream| {
            scratch.stamp = scratch.stamp.wrapping_add(1).max(1);
            let stamp = scratch.stamp;
            scratch.touched.clear();
            let mut cur_ref = usize::MAX;
            let mut cur_cursor = 0usize;

            stream.for_each_raw_record(|raw, rec| {
                let raw_tid = i32::from_le_bytes([raw[0], raw[1], raw[2], raw[3]]);
                if raw_tid < 0 {
                    return Ok(());
                }
                let tid = raw_tid as usize;
                let cvars = match by_contig.get(tid) {
                    Some(v) if !v.is_empty() => v,
                    _ => return Ok(()),
                };

                let raw_pos = i32::from_le_bytes([raw[4], raw[5], raw[6], raw[7]]);
                if raw_pos < 0 {
                    return Ok(());
                }
                let align_start = raw_pos as usize + 1;

                if tid != cur_ref {
                    cur_ref = tid;
                    cur_cursor = cvars.partition_point(|&vi| {
                        variants[vi].pos.saturating_add(max_span) < align_start
                    });
                } else {
                    while cur_cursor < cvars.len()
                        && variants[cvars[cur_cursor]].pos.saturating_add(max_span) < align_start
                    {
                        cur_cursor += 1;
                    }
                }

                if cur_cursor >= cvars.len() {
                    return Ok(());
                }

                let first_v = &variants[cvars[cur_cursor]];
                let Some(align_end_pos) = rec.alignment_end_fast().transpose()? else {
                    return Ok(());
                };
                let align_end = align_end_pos.get();
                if first_v.pos > align_end {
                    return Ok(());
                }

                let seq = rec.sequence();
                let seq_raw = seq.as_bytes();
                let seq_len = seq.len();
                let qual_raw = rec.quality_scores().as_bytes();
                let cigar_raw = rec.cigar().as_bytes();
                let flags = rec.flags();

                for &vi in &cvars[cur_cursor..] {
                    let var = &variants[vi];
                    if var.pos > align_end {
                        break;
                    }
                    if var.span_end >= align_start {
                        if scratch.seen[vi] != stamp {
                            scratch.seen[vi] = stamp;
                            scratch.counts[vi] = VarCount::default();
                            scratch.touched.push(vi);
                        }
                        tally_variant_read(
                            var,
                            align_start,
                            flags,
                            seq_raw,
                            seq_len,
                            qual_raw,
                            cigar_raw,
                            min_baseq,
                            &mut scratch.counts[vi],
                        )?;
                    }
                }
                Ok(())
            })?;

            let mut sparse = Vec::with_capacity(scratch.touched.len());
            for &idx in &scratch.touched {
                sparse.push((idx, scratch.counts[idx]));
            }
            Ok(sparse)
        },
    )?;

    let mut out = vec![VarCount::default(); total];
    for sparse in per_chunk {
        for (idx, cnt) in sparse {
            out[idx].add_assign(cnt);
        }
    }

    Ok((t0.elapsed().as_secs_f64() * 1000.0, out))
}

fn median(mut v: Vec<f64>) -> f64 {
    v.sort_by(f64::total_cmp);
    v[v.len() / 2]
}

fn peak_rss_mb() -> Option<f64> {
    let status = fs::read_to_string("/proc/self/status").ok()?;
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb: f64 = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb / 1024.0);
        }
    }
    None
}

fn summarize_counts(counts: &[VarCount]) -> (u64, u64, u64, u64) {
    counts.iter().fold((0, 0, 0, 0), |acc, c| {
        (
            acc.0 + u64::from(c.ref_cnt),
            acc.1 + u64::from(c.alt_cnt),
            acc.2 + u64::from(c.other_cnt),
            acc.3 + u64::from(c.depth),
        )
    })
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let mut bam_path: Option<String> = None;
    let mut saw_bench = false;

    let mut target_count = 10_000usize;
    let mut tsv_path: Option<String> = None;
    let mut vcf_path: Option<String> = None;
    let mut threads: Option<usize> = None;
    let mut iters = 3usize;
    let mut min_mapq = 20u8;
    let mut min_baseq = 20u8;
    let mut io_mode = IoMode::Pread;
    let mut skip_stock_1t = false;
    let mut skip_whole_scan = false;

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--bench" => saw_bench = true,
            "--count" => target_count = args.next().expect("missing --count").parse()?,
            "--tsv" => tsv_path = Some(args.next().expect("missing --tsv")),
            "--vcf" => vcf_path = Some(args.next().expect("missing --vcf")),
            "--threads" => threads = Some(args.next().expect("missing --threads").parse()?),
            "--iters" => {
                iters = args
                    .next()
                    .expect("missing --iters")
                    .parse::<usize>()?
                    .max(1)
            }
            "--min-mapq" => min_mapq = args.next().expect("missing --min-mapq").parse()?,
            "--min-baseq" => min_baseq = args.next().expect("missing --min-baseq").parse()?,
            "--mmap" => io_mode = IoMode::Mmap,
            "--skip-stock-1t" => skip_stock_1t = true,
            "--skip-whole-scan" => skip_whole_scan = true,
            other if !other.starts_with('-') && bam_path.is_none() => {
                bam_path = Some(arg);
            }
            other => return Err(format!("unknown flag: {other}").into()),
        }
    }

    let Some(bam_path) = bam_path else {
        if saw_bench {
            eprintln!("skipping bam_par_vcf_count bench (pass `<bam_path> [flags...]` after `--`)");
            return Ok(());
        }
        return Err("usage: bam_par_vcf_count <bam_path> [--count N] [--tsv FILE] [--vcf FILE] [--threads N] [--iters N] [--min-mapq Q] [--min-baseq Q] [--mmap] [--skip-stock-1t] [--skip-whole-scan]".into());
    };

    let n_threads = threads.unwrap_or_else(rayon::current_num_threads);
    let filter = RecordFilter::mapped_primary().min_mapq(min_mapq);
    let index = discover_associated_index(&bam_path)?
        .ok_or("associated .bai or .csi index is required for VCF variant benchmark")?;

    let par_reader = ParallelReader::builder(&bam_path)
        .threads(n_threads)
        .io_mode(io_mode)
        .filter(filter)
        .plan_config(PlanConfig::default())
        .build()?;

    let variants = if let Some(p) = vcf_path.as_deref() {
        load_variants_from_file(p, true, par_reader.header())?
    } else if let Some(p) = tsv_path.as_deref() {
        load_variants_from_file(p, false, par_reader.header())?
    } else {
        generate_covered_variants(par_reader.header(), &index, target_count)?
    };
    let regions: Vec<Region> = variants.iter().map(|v| v.region.clone()).collect();

    println!(
        "[setup] bam={bam_path} | variants={} | threads={n_threads} | mapq>={min_mapq} baseq>={min_baseq}",
        variants.len()
    );

    if iters > 1 {
        if !skip_stock_1t {
            let _ = run_stock_1t(&bam_path, &index, &variants, filter, min_baseq)?;
        }
        let _ = run_stock_12t_naive(&bam_path, n_threads, &index, &variants, filter, min_baseq)?;
        let _ = run_par_fetch(&par_reader, &variants, &regions, min_baseq)?;
        if !skip_whole_scan {
            let _ = run_par_whole_scan_cursor_exact(&par_reader, &variants, min_baseq)?;
        }
    }

    let mut s1_times = Vec::with_capacity(iters);
    let mut s12_times = Vec::with_capacity(iters);
    let mut pf_times = Vec::with_capacity(iters);
    let mut pw_times = Vec::with_capacity(iters);

    let mut expected_opt: Option<Vec<VarCount>> = None;
    let mut pf_last = Vec::new();
    let mut pw_last = Vec::new();

    for _ in 0..iters {
        if !skip_stock_1t {
            let (ms, c) = run_stock_1t(&bam_path, &index, &variants, filter, min_baseq)?;
            s1_times.push(ms);
            expected_opt = Some(c);
        }
        let (ms12, c12) =
            run_stock_12t_naive(&bam_path, n_threads, &index, &variants, filter, min_baseq)?;
        s12_times.push(ms12);
        if let Some(exp) = &expected_opt {
            assert_eq!(&c12, exp, "parity mismatch between stock 1T and stock 12T!");
        } else {
            expected_opt = Some(c12);
        }

        let (mspf, cpf) = run_par_fetch(&par_reader, &variants, &regions, min_baseq)?;
        pf_times.push(mspf);
        if let Some(exp) = &expected_opt {
            assert_eq!(&cpf, exp, "parity mismatch in par_fetch_regions!");
        }
        pf_last = cpf;

        if !skip_whole_scan {
            let (mspw, cpw) = run_par_whole_scan_cursor_exact(&par_reader, &variants, min_baseq)?;
            pw_times.push(mspw);
            if let Some(exp) = &expected_opt {
                assert_eq!(&cpw, exp, "parity mismatch in par_map_chunks cursor!");
            }
            pw_last = cpw;
        }
    }

    let summary = summarize_counts(&pf_last);
    let s12_med = median(s12_times);
    let pf_med = median(pf_times);

    if !s1_times.is_empty() {
        let s1_med = median(s1_times);
        println!(
            "[stock 1T query.read_record] median={s1_med:.1} ms | vs par_fetch={:.2}x",
            s1_med / pf_med
        );
    }
    println!(
        "[stock {n_threads}T naive Rayon]   median={s12_med:.1} ms | vs par_fetch={:.2}x",
        s12_med / pf_med
    );
    println!(
        "[par_fetch_regions {n_threads}T]     median={pf_med:.1} ms | ref={} alt={} other={} depth={} | EXACT PARITY",
        summary.0, summary.1, summary.2, summary.3
    );
    if !pw_times.is_empty() {
        let pw_med = median(pw_times);
        let pw_sum = summarize_counts(&pw_last);
        println!(
            "[par_map_chunks {n_threads}T cursor] median={pw_med:.1} ms | vs stock_12t={:.2}x | ref={} alt={} depth={}",
            s12_med / pw_med,
            pw_sum.0,
            pw_sum.1,
            pw_sum.3
        );
    }
    if let Some(rss) = peak_rss_mb() {
        println!("[rss] peak_rss={rss:.1} MB");
    }

    Ok(())
}
