//! Generates a coordinate-sorted, truly deep (2k-12k x) targeted-sequencing-like BAM plus BAI and VCF-style
//! site lists, to measure sparse 1-bp site pileups at the default `max_depth` cap (8000).
//!
//! Model: one contig `chr1` (50 Mbp) with a seeded random reference; ~400 targets (150-250 bp) ~100 kb apart;
//! each target has a depth class (2000x / 8000x / 12000x) and a design, amplicon (forward reads start at the
//! target start +-3 bp, reverse reads end at the target end +-3 bp, so the middle of the target is covered by
//! both: depth ~= class depth there, half of it at the flanks) or capture (read starts uniform in
//! [start-150, end), depth ~= class depth everywhere inside the target). Reads: 150 bp copied from the
//! reference with 1% mismatches, 2% carry one 1-3 bp I/D in the middle, qualities uniform 20-40, MAPQ 60,
//! 3% duplicates (0x400), strand from the design (amplicon) or random (capture). One of the three sparse
//! sites of each target is a "variant": ~30% of the reads covering it carry the alt base. Sites inside an
//! amplicon target are placed in its doubly covered middle. 10% extra sites sit between targets (depth 0).
//!
//! Usage: gen_deep_sites <out_prefix> [seed=20261215]
//! Writes <out_prefix>.bam, <out_prefix>.bam.bai, <out_prefix>.tsv (sparse sites) and
//! <out_prefix>.dense.tsv (dense sites); columns `chrom pos(1-based) ref alt`.

use std::{env, fs::File, io::Write as _, path::Path, time::Instant};

use noodles_bam_par::ParallelWriter;
use noodles_sam as sam;
use rayon::prelude::*;
use rust_htslib::bam::index as hts_index;
use sam::header::record::value::{
    Map,
    map::{self, ReferenceSequence, header::Version},
};

const CONTIG_LEN: usize = 50_000_000;
const N_TARGETS: usize = 400;
const READ_LEN: usize = 150;
const DEPTHS: [usize; 3] = [2_000, 8_000, 12_000];
const BASES: [u8; 4] = *b"ACGT";

struct XorShift(u64);
impl XorShift {
    fn seeded(seed: u64) -> Self {
        // splitmix64 scramble so nearby seeds give unrelated streams
        let mut z = seed.wrapping_add(0x9e37_79b9_7f4a_7c15);
        z = (z ^ (z >> 30)).wrapping_mul(0xbf58_476d_1ce4_e5b9);
        z = (z ^ (z >> 27)).wrapping_mul(0x94d0_49bb_1331_11eb);
        z ^= z >> 31;
        Self(if z == 0 { 0x1234_5678_9abc_def1 } else { z })
    }
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        // high bits are better than the low bits of xorshift
        x.wrapping_mul(0x2545_f491_4f6c_dd1d) >> 11
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n as u64) as usize
    }
    fn other_base(&mut self, b: u8) -> u8 {
        loop {
            let c = BASES[self.below(4)];
            if c != b {
                return c;
            }
        }
    }
}

#[derive(Clone, Copy)]
struct Target {
    start: usize, // 0-based
    len: usize,
    depth: usize,
    amplicon: bool,
}

impl Target {
    fn end(&self) -> usize {
        self.start + self.len // exclusive
    }
    /// 0-based half-open range where sites are placed (amplicon: the doubly covered middle).
    fn site_zone(&self) -> (usize, usize) {
        if self.amplicon {
            (self.end() + 6 - READ_LEN, self.start + READ_LEN - 6)
        } else {
            (self.start, self.end())
        }
    }
}

struct TargetOut {
    records: Vec<(i32, Vec<u8>)>, // (pos, raw record), sorted by pos
    dups: usize,
    sparse: Vec<(usize, u8, u8)>, // (pos0, ref, alt)
    dense: Vec<(usize, u8, u8)>,
}

fn reg2bin(beg: i32, end: i32) -> u16 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if beg >> 26 == end >> 26 {
        return (1 + (beg >> 26)) as u16; // the offset of the 8 bins of level 1 is ((1 << 3) - 1) / 7
    }
    0
}

fn nibble(b: u8) -> u8 {
    match b {
        b'A' => 1,
        b'C' => 2,
        b'G' => 4,
        _ => 8,
    }
}

/// One raw BAM record (without the block_size prefix). `variant` = (0-based ref pos, alt base).
fn make_read(
    rng: &mut XorShift,
    refseq: &[u8],
    pos0: usize,
    flag: u16,
    name: &str,
    variant: Option<(usize, u8)>,
) -> (Vec<u8>, i32) {
    let mut seq = [0u8; READ_LEN];
    let mut cigar: Vec<u32> = Vec::with_capacity(3);
    // ref offset -> query index (None inside a deletion), built lazily through this closure data
    let (mut k, mut n, mut kind) = (0usize, 0usize, 0u8); // kind 0 none, 1 ins, 2 del
    if rng.below(100) < 2 {
        n = 1 + rng.below(3);
        k = 30 + rng.below(90);
        kind = 1 + (rng.next() & 1) as u8;
    }
    let ref_span = match kind {
        0 => {
            seq.copy_from_slice(&refseq[pos0..pos0 + READ_LEN]);
            cigar.push((READ_LEN as u32) << 4);
            READ_LEN
        }
        1 => {
            seq[..k].copy_from_slice(&refseq[pos0..pos0 + k]);
            for b in &mut seq[k..k + n] {
                *b = BASES[rng.below(4)];
            }
            let rest = READ_LEN - k - n;
            seq[k + n..].copy_from_slice(&refseq[pos0 + k..pos0 + k + rest]);
            cigar.extend([(k as u32) << 4, ((n as u32) << 4) | 1, (rest as u32) << 4]);
            READ_LEN - n
        }
        _ => {
            seq[..k].copy_from_slice(&refseq[pos0..pos0 + k]);
            let rest = READ_LEN - k;
            seq[k..].copy_from_slice(&refseq[pos0 + k + n..pos0 + k + n + rest]);
            cigar.extend([(k as u32) << 4, ((n as u32) << 4) | 2, (rest as u32) << 4]);
            READ_LEN + n
        }
    };
    // 1% random mismatches
    for b in &mut seq {
        if rng.below(100) == 0 {
            *b = rng.other_base(*b);
        }
    }
    // variant: ~30% of reads whose alignment covers the site
    if let Some((vpos, alt)) = variant
        && vpos >= pos0
        && vpos < pos0 + ref_span
    {
        let off = vpos - pos0;
        let q = match kind {
            0 => Some(off),
            1 => Some(if off < k { off } else { off + n }),
            _ => {
                if off < k {
                    Some(off)
                } else if off < k + n {
                    None
                } else {
                    Some(off - n)
                }
            }
        };
        if let Some(q) = q
            && rng.below(100) < 30
        {
            seq[q] = alt;
        }
    }

    let l_read_name = name.len() + 1;
    let mut r = Vec::with_capacity(32 + l_read_name + cigar.len() * 4 + READ_LEN * 3 / 2 + 8);
    r.extend_from_slice(&0i32.to_le_bytes());
    r.extend_from_slice(&(pos0 as i32).to_le_bytes());
    r.push(l_read_name as u8);
    r.push(60);
    r.extend_from_slice(&reg2bin(pos0 as i32, (pos0 + ref_span) as i32).to_le_bytes());
    r.extend_from_slice(&(cigar.len() as u16).to_le_bytes());
    r.extend_from_slice(&flag.to_le_bytes());
    r.extend_from_slice(&(READ_LEN as u32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&0i32.to_le_bytes());
    r.extend_from_slice(name.as_bytes());
    r.push(0);
    for c in &cigar {
        r.extend_from_slice(&c.to_le_bytes());
    }
    for pair in seq.chunks(2) {
        r.push((nibble(pair[0]) << 4) | nibble(pair[1]));
    }
    for _ in 0..READ_LEN {
        r.push(20 + rng.below(21) as u8);
    }
    (r, pos0 as i32)
}

fn distinct_positions(rng: &mut XorShift, zone: (usize, usize), n: usize) -> Vec<usize> {
    let mut v: Vec<usize> = Vec::with_capacity(n);
    while v.len() < n {
        let p = zone.0 + rng.below(zone.1 - zone.0);
        if !v.contains(&p) {
            v.push(p);
        }
    }
    v
}

fn gen_target(seed: u64, idx: usize, t: Target, refseq: &[u8]) -> TargetOut {
    let mut rng = XorShift::seeded(seed ^ ((idx as u64 + 1).wrapping_mul(0xa24b_aed4_963e_e407)));

    // sites first: three sparse (the first is the variant), plus 17 more for the dense list
    let zone = t.site_zone();
    let dense_pos = distinct_positions(&mut rng, zone, 20);
    let mut sparse = Vec::with_capacity(3);
    let mut dense = Vec::with_capacity(20);
    let mut variant: Option<(usize, u8)> = None;
    for (i, &p) in dense_pos.iter().enumerate() {
        let rb = refseq[p];
        let alt = rng.other_base(rb);
        if i == 0 {
            variant = Some((p, alt));
        }
        if i < 3 {
            sparse.push((p, rb, alt));
        }
        dense.push((p, rb, alt));
    }

    let mut records: Vec<(i32, Vec<u8>)> = Vec::new();
    let mut dups = 0usize;
    let mut emit = |rng: &mut XorShift, pos0: usize, strand: u16, i: usize, records: &mut Vec<(i32, Vec<u8>)>| {
        let mut flag = strand;
        if rng.below(100) < 3 {
            flag |= 0x400;
            dups += 1;
        }
        let name = format!("t{idx:03}_{i:06}");
        let (rec, pos) = make_read(rng, refseq, pos0, flag, &name, variant);
        records.push((pos, rec));
    };
    if t.amplicon {
        let n_each = t.depth / 2;
        for i in 0..n_each {
            let pos0 = t.start + rng.below(7) - 3;
            emit(&mut rng, pos0, 0, i, &mut records);
        }
        for i in 0..n_each {
            let pos0 = t.end() + rng.below(7) - 3 - READ_LEN;
            emit(&mut rng, pos0, 16, n_each + i, &mut records);
        }
    } else {
        let n = t.depth * (t.len + READ_LEN) / READ_LEN;
        for i in 0..n {
            let pos0 = t.start - READ_LEN + rng.below(t.len + READ_LEN);
            let strand = if rng.next() & 1 == 0 { 0 } else { 16 };
            emit(&mut rng, pos0, strand, i, &mut records);
        }
    }
    records.sort_by_key(|r| r.0); // stable: ties keep generation order
    TargetOut { records, dups, sparse, dense }
}

fn write_tsv(path: &str, sites: &[(usize, u8, u8)]) -> std::io::Result<()> {
    let mut f = std::io::BufWriter::new(File::create(path)?);
    for &(p, r, a) in sites {
        writeln!(f, "chr1\t{}\t{}\t{}", p + 1, r as char, a as char)?;
    }
    Ok(())
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let t0 = Instant::now();
    let args: Vec<String> = env::args().collect();
    let prefix = args.get(1).expect("usage: gen_deep_sites <out_prefix> [seed=20261215]");
    let seed: u64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(20_261_215);
    let (bam_path, bai_path) = (format!("{prefix}.bam"), format!("{prefix}.bam.bai"));
    println!("seed={seed}");

    // reference
    let mut rng = XorShift::seeded(seed);
    let refseq: Vec<u8> = (0..CONTIG_LEN).map(|_| BASES[rng.below(4)]).collect();

    // targets
    let targets: Vec<Target> = (0..N_TARGETS)
        .map(|i| Target {
            start: 100_000 * (i + 1) + rng.below(2_000),
            len: 150 + rng.below(101),
            depth: DEPTHS[rng.below(3)],
            amplicon: rng.next() & 1 == 0,
        })
        .collect();

    // off-target sites: 10% of the sparse count, in the gaps between targets (no reads within ~90 kb)
    let n_off = (N_TARGETS * 3).div_ceil(10);
    let mut off: Vec<(usize, u8, u8)> = Vec::with_capacity(n_off);
    for _ in 0..n_off {
        let i = rng.below(N_TARGETS - 1);
        let (lo, hi) = (targets[i].end() + 1_000, targets[i + 1].start - 1_000);
        let p = lo + rng.below(hi - lo);
        let rb = refseq[p];
        off.push((p, rb, rng.other_base(rb)));
    }

    let mut header = Map::<map::Header>::new(Version::new(1, 6));
    header
        .other_fields_mut()
        .insert(map::header::tag::SORT_ORDER, "coordinate".into());
    let header = sam::Header::builder()
        .set_header(header)
        .add_reference_sequence("chr1", Map::<ReferenceSequence>::new(CONTIG_LEN.try_into()?))
        .build();
    let mut pw = ParallelWriter::builder().compression_level(6).threads(12).build_from_path(&bam_path)?;
    pw.write_header(&header)?;

    let (mut reads, mut dups) = (0usize, 0usize);
    let mut sparse: Vec<(usize, u8, u8)> = Vec::new();
    let mut dense: Vec<(usize, u8, u8)> = Vec::new();
    // class -> (targets, amplicon targets, reads)
    let mut by_class = [(0usize, 0usize, 0usize); 3];
    for (b, chunk) in targets.chunks(24).enumerate() {
        let outs: Vec<TargetOut> = chunk
            .par_iter()
            .enumerate()
            .map(|(j, t)| gen_target(seed, b * 24 + j, *t, &refseq))
            .collect();
        for (t, o) in chunk.iter().zip(outs) {
            let c = DEPTHS.iter().position(|&d| d == t.depth).unwrap();
            by_class[c].0 += 1;
            by_class[c].1 += usize::from(t.amplicon);
            by_class[c].2 += o.records.len();
            reads += o.records.len();
            dups += o.dups;
            for (_, rec) in &o.records {
                pw.write_raw_record(rec)?;
            }
            sparse.extend(o.sparse);
            dense.extend(o.dense);
        }
    }
    pw.finish()?;

    let n_sparse_on = sparse.len();
    sparse.extend_from_slice(&off);
    dense.extend_from_slice(&off);
    for v in [&mut sparse, &mut dense] {
        v.sort_by_key(|s| s.0);
        v.dedup_by_key(|s| s.0);
    }
    write_tsv(&format!("{prefix}.tsv"), &sparse)?;
    write_tsv(&format!("{prefix}.dense.tsv"), &dense)?;

    hts_index::build(Path::new(&bam_path), Some(Path::new(&bai_path)), hts_index::Type::Bai, 4)?;

    let amplicon: usize = by_class.iter().map(|c| c.1).sum();
    println!("targets={N_TARGETS} (amplicon={amplicon}, capture={})", N_TARGETS - amplicon);
    for (c, &d) in DEPTHS.iter().enumerate() {
        println!(
            "  depth class {d:>6}x: targets={:>3} (amplicon={:>3}) reads={}",
            by_class[c].0, by_class[c].1, by_class[c].2
        );
    }
    println!("reads={reads} duplicates={dups} ({:.2}%)", 100.0 * dups as f64 / reads as f64);
    println!(
        "sparse sites={} ({n_sparse_on} on-target + {} off-target) dense sites={}",
        sparse.len(),
        off.len(),
        dense.len()
    );
    println!("wrote {bam_path}, {bai_path}, {prefix}.tsv, {prefix}.dense.tsv in {:.1}s", t0.elapsed().as_secs_f64());
    Ok(())
}
