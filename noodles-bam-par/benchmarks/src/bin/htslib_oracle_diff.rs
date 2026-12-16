//! Differential check of `noodles-bam-par` pileups against C htslib (via rust-htslib).
//!
//! Default mode (FETCH): every region set is compared with htslib run per region: overlapping (and
//! identical) regions are merged into unions, touching regions stay separate, and every resulting
//! region is `fetch(region)` + `pileup()` with `set_max_depth(depth)` from a fresh iterator, keeping only
//! the columns inside that region.  Prints mismatch counts per API and depth and a TOTAL line.
//! `--whole-contig`: the previous mode (htslib over a fixed `chr:1-150000` fetch, asserts equality).
//!
//! usage: htslib_oracle_diff [--whole-contig] [--cases N]
use std::{
    collections::BTreeMap,
    fs::{self, File},
    io,
    num::NonZero,
    path::PathBuf,
    time::Instant,
};

use noodles_bam::io::Writer;
use noodles_bam_par::{
    Indel, IoMode, ParallelReader, PileupColumn, PileupConfig, PlanConfig, RecordFilter,
};
use noodles_core::{Position, Region};
use noodles_sam::{
    self as sam,
    alignment::{
        RecordBuf,
        io::Write as _,
        record::{
            Flags, MappingQuality,
            cigar::{Op, op::Kind},
        },
        record_buf::{QualityScores, Sequence},
    },
    header::record::value::{
        Map,
        map::{
            ReferenceSequence,
            header::{Header as SamHeaderRecord, sort_order::COORDINATE, tag::SORT_ORDER},
        },
    },
};
use rust_htslib::bam::{self as hts_bam, Read as HtsRead, pileup::Indel as HtsIndel};

struct DiffRng(u64);
impl DiffRng {
    fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }
    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
    fn gen_range(&mut self, bound: usize) -> usize {
        (self.next_u64() % (bound as u64)) as usize
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct DiffSeg {
    name: Vec<u8>,
    qpos: Option<usize>,
    base: Option<u8>,
    qual: Option<u8>,
    is_del: bool,
    is_refskip: bool,
    is_head: bool,
    is_tail: bool,
    indel: (u8, usize), // 0=None, 1=Ins(len), 2=Del(len)
}

fn make_header() -> sam::Header {
    let mut hdr_map = Map::<SamHeaderRecord>::default();
    hdr_map
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());

    sam::Header::builder()
        .set_header(hdr_map)
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(250_000).unwrap() }),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(const { NonZero::new(180_000).unwrap() }),
        )
        .build()
}

fn build_adversarial_records(seed: u64) -> Vec<RecordBuf> {
    let mut rng = DiffRng::new(seed);
    let bases = *b"ACGT";
    let mut recs = Vec::with_capacity(900);

    for i in 0..850usize {
        let tid = usize::from(i % 4 == 3);
        let cluster = rng.gen_range(5);
        let pos = if cluster == 0 {
            1_000 + rng.gen_range(80) // deep exon pileup for indel + max_depth tests
        } else {
            500 + cluster * 25_000 + rng.gen_range(600)
        };

        let (cigar, qlen) = match i % 7 {
            0 => (
                vec![
                    Op::new(Kind::SoftClip, 3),
                    Op::new(Kind::Match, 22),
                    Op::new(Kind::Insertion, 2),
                    Op::new(Kind::Match, 15),
                ],
                42usize,
            ),
            1 => (
                vec![
                    Op::new(Kind::HardClip, 4),
                    Op::new(Kind::Match, 12),
                    Op::new(Kind::Deletion, 3),
                    Op::new(Kind::SequenceMatch, 10),
                    Op::new(Kind::SequenceMismatch, 4),
                ],
                26usize,
            ),
            2 => (
                vec![
                    Op::new(Kind::Match, 10),
                    Op::new(Kind::Skip, 8),
                    Op::new(Kind::Match, 12),
                    Op::new(Kind::Pad, 2),
                    Op::new(Kind::Match, 8),
                ],
                30usize,
            ),
            3 => (
                vec![
                    Op::new(Kind::Insertion, 2),
                    Op::new(Kind::Match, 18),
                    Op::new(Kind::Deletion, 4),
                ],
                20usize,
            ),
            4 => (
                vec![
                    Op::new(Kind::Match, 8),
                    Op::new(Kind::Deletion, 2),
                    Op::new(Kind::Insertion, 3),
                    Op::new(Kind::Match, 9),
                ],
                20usize,
            ),
            5 => (
                vec![Op::new(Kind::SoftClip, 5), Op::new(Kind::Insertion, 3)],
                8usize,
            ),
            _ => {
                let l = 35 + rng.gen_range(40);
                (vec![Op::new(Kind::Match, l)], l)
            }
        };

        let seq: Vec<u8> = (0..qlen).map(|j| bases[(j + rng.gen_range(4)) & 3]).collect();
        let qual: Vec<u8> = (0..qlen).map(|j| 5 + ((j * 7 + i) % 35) as u8).collect();
        let mut flags = Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED;
        if i % 11 == 0 {
            flags |= Flags::SECONDARY;
        } else if i % 13 == 0 {
            flags |= Flags::SUPPLEMENTARY;
        } else if i % 17 == 0 {
            flags |= Flags::DUPLICATE;
        } else if i % 19 == 0 {
            flags |= Flags::QC_FAIL;
        }

        let mut b = RecordBuf::builder()
            .set_name(format!("d_{seed:02x}_{i:04}"))
            .set_flags(flags)
            .set_reference_sequence_id(tid)
            .set_alignment_start(Position::try_from(pos).unwrap())
            .set_mapping_quality(MappingQuality::new(50).unwrap())
            .set_cigar(cigar.into_iter().collect());

        // Inject rare missing-quality or missing-sequence records when compatible with CIGAR.
        if i % 29 == 0 && i % 7 == 6 {
            // Missing quals (`0xFF`)
            b = b.set_sequence(Sequence::from(seq));
        } else {
            b = b
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual));
        }
        recs.push(b.build());
    }

    // Placed unmapped reads at target positions.
    for i in 0..6usize {
        recs.push(
            RecordBuf::builder()
                .set_name(format!("p_unmap_{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(1_010 + i * 5).unwrap())
                .build(),
        );
    }

    recs.sort_by_key(|r| {
        (
            r.reference_sequence_id().unwrap_or(usize::MAX),
            r.alignment_start().map(usize::from).unwrap_or(usize::MAX),
        )
    });
    recs
}

fn htslib_collect_region(
    bam_path: &PathBuf,
    tid: u32,
    start1: usize,
    end1: usize,
    max_depth: u32,
    min_bq: u8,
) -> BTreeMap<usize, Vec<DiffSeg>> {
    let mut reader = hts_bam::IndexedReader::from_path(bam_path).expect("hts open");
    reader
        .fetch((tid, (start1 - 1) as u64, end1 as u64))
        .expect("hts fetch");
    let mut plp = reader.pileup();
    plp.set_max_depth(max_depth);

    let mut cols: BTreeMap<usize, Vec<DiffSeg>> = BTreeMap::new();
    for col_res in plp {
        let col = col_res.expect("hts col");
        let pos1 = (col.pos() + 1) as usize;
        if pos1 < start1 {
            continue;
        }
        if pos1 > end1 {
            break;
        }
        let mut segs = Vec::new();
        for aln in col.alignments() {
            let rec = aln.record();
            let is_refskip = aln.is_refskip();
            let is_del = aln.is_del() && !is_refskip;
            let qpos = if is_del || is_refskip {
                None
            } else {
                aln.qpos()
            };
            let (base, qual) = if let Some(qp) = qpos {
                let qslice = rec.qual();
                let qual_opt = if qp < qslice.len() && qslice[qp] != 0xFF {
                    Some(qslice[qp])
                } else {
                    None
                };
                // samtools: skip when `bam_get_qual(b)[qpos] < min_baseQ`, so a missing quality
                // (`0xFF`) passes every threshold.
                if min_bq > 0 && qp < qslice.len() && qslice[qp] < min_bq {
                    continue;
                }
                let seq = rec.seq();
                let b_opt = if qp < seq.len() { Some(seq[qp]) } else { None };
                (b_opt, qual_opt)
            } else {
                (None, None)
            };
            let indel = match aln.indel() {
                HtsIndel::Ins(n) => (1u8, n as usize),
                HtsIndel::Del(n) => (2u8, n as usize),
                HtsIndel::None => (0u8, 0usize),
            };
            segs.push(DiffSeg {
                name: rec.qname().to_vec(),
                qpos,
                base,
                qual,
                is_del,
                is_refskip,
                is_head: aln.is_head(),
                is_tail: aln.is_tail(),
                indel,
            });
        }
        if !segs.is_empty() {
            cols.insert(pos1, segs);
        }
    }
    cols
}

fn col_to_diff_segs(col: &noodles_bam_par::PileupColumn<'_>) -> Vec<DiffSeg> {
    col.segments()
        .map(|s| DiffSeg {
            name: s
                .record()
                .name()
                .map(|n| {
                    let b: &[u8] = n.as_ref();
                    b.to_vec()
                })
                .unwrap_or_default(),
            qpos: s.query_pos(),
            base: s.base(),
            qual: s.qual(),
            is_del: s.is_del(),
            is_refskip: s.is_refskip(),
            is_head: s.is_head(),
            is_tail: s.is_tail(),
            indel: match s.indel() {
                Indel::None => (0, 0),
                Indel::Insertion(n) => (1, n),
                Indel::Deletion(n) => (2, n),
            },
        })
        .collect()
}

fn run_whole_contig() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("htslib_oracle_diff_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let header = make_header();
    let t0 = Instant::now();
    let mut total_cols_checked = 0usize;
    let mut total_segs_checked = 0usize;

    for case_idx in 0..30usize {
        let seed = 0x5A17_0001u64 + (case_idx as u64) * 0x1357_9BDF;
        let recs = build_adversarial_records(seed);
        let bam_path = dir.join(format!("adv_{case_idx:02}.bam"));
        let use_csi = case_idx % 2 == 1;

        let mut writer = Writer::new(File::create(&bam_path)?);
        writer.write_header(&header)?;
        for rec in &recs {
            writer.write_alignment_record(&header, rec)?;
        }
        writer.finish(&header)?;
        drop(writer);

        if use_csi {
            let csi_path = bam_path.with_added_extension("csi");
            hts_bam::index::build(&bam_path, Some(&csi_path), hts_bam::index::Type::Csi(14), 1)
                .map_err(|e| io::Error::other(format!("csi build: {e}")))?;
        } else {
            let bai_path = bam_path.with_added_extension("bai");
            hts_bam::index::build(&bam_path, Some(&bai_path), hts_bam::index::Type::Bai, 1)
                .map_err(|e| io::Error::other(format!("bai build: {e}")))?;
        }

        let reg_str = if case_idx % 3 == 2 {
            "chr2:1-150000"
        } else {
            "chr1:1-150000"
        };
        let tid = u32::from(case_idx % 3 == 2);
        let region: Region = reg_str.parse().unwrap();

        let min_bq = if case_idx % 4 == 0 { 15 } else { 0 };
        let cap_test_depth = if case_idx % 5 == 0 { 25 } else { 8_000 };
        let mode = if case_idx % 2 == 0 {
            IoMode::Pread
        } else {
            IoMode::Mmap
        };
        let target_bytes = match case_idx % 3 {
            0 => 512,
            1 => 4096,
            _ => 4 * 1024 * 1024,
        };
        // Mirror htslib `bam_plp_push` default: only `UNMAPPED` excluded, keep all other flags to verify full flag parity.
        let par = ParallelReader::builder(&bam_path)
            .threads(if cap_test_depth < 100 { 1 } else { 4 })
            .io_mode(mode)
            .filter(RecordFilter::all().exclude_flags(Flags::UNMAPPED))
            .plan_config(PlanConfig::default().with_target_chunk_bytes(target_bytes))
            .build()?;
        let pcfg = PileupConfig::default()
            .with_max_depth(8_000)
            .with_min_base_quality(min_bq)
            .with_skip_empty(true);

        // 1. Exact full-region `pileup` parity against C htslib, at the default `max_depth` and,
        //    on high-depth cases, at a small one (htslib's rule: a column may exceed it).
        let depths: &[usize] = if cap_test_depth < 100 { &[8_000, cap_test_depth] } else { &[8_000] };
        for &depth in depths {
        let hts_cols = htslib_collect_region(&bam_path, tid, 1, 150_000, depth as u32, min_bq);
        let par_parts: Vec<Vec<(usize, Vec<DiffSeg>)>> = par
            .pileup(&region)
            .config(pcfg.with_max_depth(depth))
            .windows(Vec::new, |acc, _, col| {
                acc.push((col.pos(), col_to_diff_segs(&col)));
                Ok(())
            })?;
        let mut par_cols: BTreeMap<usize, Vec<DiffSeg>> = BTreeMap::new();
        for part in par_parts {
            for (pos, segs) in part {
                par_cols.insert(pos, segs);
            }
        }
        assert_eq!(
            par_cols.len(),
            hts_cols.len(),
            "case={case_idx} csi={use_csi} mode={mode:?} depth={depth} column count mismatch"
        );
        for (&pos, p_segs) in &par_cols {
            let h_segs = &hts_cols[&pos];
            assert_eq!(
                p_segs, h_segs,
                "case={case_idx} csi={use_csi} mode={mode:?} depth={depth} pos={pos} segment mismatch"
            );
            total_cols_checked += 1;
            total_segs_checked += p_segs.len();
        }
        }
        let hts_cols = htslib_collect_region(&bam_path, tid, 1, 150_000, 8_000, min_bq);

        // 2. Discrete clustered/sparse `par_pileup_sites` differential parity against C htslib.
        {
            let chrom = if tid == 0 { "chr1" } else { "chr2" };
            let site_pos: Vec<usize> = hts_cols.keys().copied().step_by(7).take(60).collect();
            let site_regions: Vec<Region> = site_pos
                .iter()
                .map(|p| format!("{chrom}:{p}-{p}").parse().unwrap())
                .collect();
            let par_site_parts =
                par.par_pileup_sites(&site_regions, pcfg, Vec::new, |acc, col| {
                    acc.push((col.pos(), col_to_diff_segs(&col)));
                    Ok(())
                })?;
            let mut par_site_map: BTreeMap<usize, Vec<DiffSeg>> = BTreeMap::new();
            for part in par_site_parts {
                for (pos, segs) in part {
                    par_site_map.insert(pos, segs);
                }
            }
            for &p in &site_pos {
                assert_eq!(
                    par_site_map.get(&p),
                    hts_cols.get(&p),
                    "case={case_idx} par_pileup_sites mismatch at pos={p}"
                );
            }
        }
    }

    let _ = fs::remove_dir_all(&dir);
    println!(
        "htslib_oracle_diff PASS: 30/30 adversarial BAMs (BAI+CSI, Pread+Mmap, indels/skips/missing-qual/max-depth), {total_cols_checked} columns, {total_segs_checked} segments verified with 0 mismatches in {:.2}s!",
        t0.elapsed().as_secs_f64()
    );
    Ok(())
}

// ------------------------------------------------------------------------------------------
// FETCH mode: htslib `fetch(region)` + `pileup()` per merged region
// ------------------------------------------------------------------------------------------

/// `(tid, start0, end0)`, 0-based half-open.
type Unit = (usize, usize, usize);
type ColMap = BTreeMap<(usize, usize), Vec<DiffSeg>>; // (tid, 1-based pos) -> segments
type ColParts = Vec<Vec<(usize, usize, Vec<DiffSeg>)>>; // per task: (tid, pos, segments) of each column

const CONTIG_LEN: [usize; 2] = [250_000, 180_000];
const CONTIG_NAME: [&str; 2] = ["chr1", "chr2"];
const FETCH_DEPTHS: [usize; 5] = [0, 1, 25, 8_000, i32::MAX as usize];

/// Overlapping and identical regions are merged into their union, touching regions stay separate
/// (each is its own fetch).  Sorted by `(tid, start)`.
fn merge_fetch_units(list: &[Unit]) -> Vec<Unit> {
    let mut v: Vec<Unit> = list.iter().copied().filter(|u| u.1 < u.2).collect();
    v.sort_unstable();
    let mut out: Vec<Unit> = Vec::new();
    for u in v {
        if let Some(l) = out.last_mut()
            && l.0 == u.0
            && u.1 < l.2
        {
            l.2 = l.2.max(u.2);
            continue;
        }
        out.push(u);
    }
    out
}

fn units_to_regions(list: &[Unit]) -> Vec<Region> {
    list.iter()
        .map(|&(t, s, e)| format!("{}:{}-{}", CONTIG_NAME[t], s + 1, e).parse().unwrap())
        .collect()
}

fn hts_segs(col: &hts_bam::pileup::Pileup, min_bq: u8) -> Vec<DiffSeg> {
    let mut segs = Vec::new();
    for aln in col.alignments() {
        let rec = aln.record();
        let is_refskip = aln.is_refskip();
        let is_del = aln.is_del() && !is_refskip;
        let qpos = if is_del || is_refskip { None } else { aln.qpos() };
        let (base, qual) = if let Some(qp) = qpos {
            let qslice = rec.qual();
            let qual_opt = if qp < qslice.len() && qslice[qp] != 0xFF {
                Some(qslice[qp])
            } else {
                None
            };
            if min_bq > 0 && qp < qslice.len() && qslice[qp] < min_bq {
                continue;
            }
            let seq = rec.seq();
            let b_opt = if qp < seq.len() { Some(seq[qp]) } else { None };
            (b_opt, qual_opt)
        } else {
            (None, None)
        };
        let indel = match aln.indel() {
            HtsIndel::Ins(n) => (1u8, n as usize),
            HtsIndel::Del(n) => (2u8, n as usize),
            HtsIndel::None => (0u8, 0usize),
        };
        segs.push(DiffSeg {
            name: rec.qname().to_vec(),
            qpos,
            base,
            qual,
            is_del,
            is_refskip,
            is_head: aln.is_head(),
            is_tail: aln.is_tail(),
            indel,
        });
    }
    segs
}

/// Expected columns: every unit is fetched and piled up on its own (fresh pileup iterator), and only
/// the columns inside the unit are kept.
fn htslib_collect_units(
    bam_path: &PathBuf,
    units: &[Unit],
    max_depth: u32,
    min_bq: u8,
) -> ColMap {
    let mut reader = hts_bam::IndexedReader::from_path(bam_path).expect("hts open");
    let mut cols = ColMap::new();
    for &(tid, s0, e0) in units {
        reader
            .fetch((tid as u32, s0 as u64, e0 as u64))
            .expect("hts fetch");
        let mut plp = reader.pileup();
        plp.set_max_depth(max_depth);
        for col_res in plp {
            let col = col_res.expect("hts col");
            let pos0 = col.pos() as usize;
            if pos0 < s0 {
                continue;
            }
            if pos0 >= e0 {
                break;
            }
            let segs = hts_segs(&col, min_bq);
            if !segs.is_empty() {
                cols.insert((tid, pos0 + 1), segs);
            }
        }
    }
    cols
}

fn ours_cols(col: &PileupColumn<'_>, out: &mut Vec<(usize, usize, Vec<DiffSeg>)>) {
    out.push((col.reference_sequence_id(), col.pos(), col_to_diff_segs(col)));
}

/// `(columns compared, mismatching columns, first few descriptions)`.
fn diff_cols(
    parts: ColParts,
    hts: &ColMap,
) -> (u64, u64, Vec<String>) {
    let mut ours: ColMap = BTreeMap::new();
    let (mut bad, mut first) = (0u64, Vec::new());
    let mut note = |bad: &mut u64, m: String| {
        *bad += 1;
        if first.len() < 3 {
            first.push(m);
        }
    };
    for (t, p, segs) in parts.into_iter().flatten() {
        if ours.insert((t, p), segs).is_some() {
            note(&mut bad, format!("tid {t} pos {p}: column emitted twice"));
        }
    }
    let mut compared = 0u64;
    for (k, o) in &ours {
        compared += 1;
        match hts.get(k) {
            None => note(&mut bad, format!("tid {} pos {}: extra column in ours (depth {})", k.0, k.1, o.len())),
            Some(h) if h != o => note(
                &mut bad,
                format!("tid {} pos {}: entries differ (ours depth {}, htslib depth {})", k.0, k.1, o.len(), h.len()),
            ),
            Some(_) => {}
        }
    }
    for k in hts.keys() {
        if !ours.contains_key(k) {
            compared += 1;
            note(&mut bad, format!("tid {} pos {}: column missing in ours (htslib depth {})", k.0, k.1, hts[k].len()));
        }
    }
    (compared, bad, first)
}

#[derive(Default)]
struct FetchTally {
    rows: BTreeMap<(String, i64), (u64, u64, u64)>, // (api, depth) -> (columns, mismatches, runs)
    printed: usize,
}

impl FetchTally {
    fn add(&mut self, api: &str, depth: usize, cols: u64, bad: u64) {
        let e = self.rows.entry((api.to_string(), depth as i64)).or_default();
        e.0 += cols;
        e.1 += bad;
        e.2 += 1;
    }

    fn print(&self) {
        println!("\n==== summary: API x max_depth -> columns compared, mismatches (fetch mode) ====");
        println!("{:<44} {:>11} {:>6} {:>12} {:>10}", "api / region set", "max_depth", "runs", "columns", "mismatches");
        let (mut c, mut b, mut r) = (0u64, 0u64, 0u64);
        for ((a, d), (cols, bad, runs)) in &self.rows {
            let ds = if *d == i64::from(i32::MAX) { "unlimited".to_string() } else { d.to_string() };
            println!("{a:<44} {ds:>11} {runs:>6} {cols:>12} {bad:>10}");
            c += cols;
            b += bad;
            r += runs;
        }
        println!("{:<44} {:>11} {r:>6} {c:>12} {b:>10}", "TOTAL", "");
        // per depth
        let mut per: BTreeMap<i64, (u64, u64)> = BTreeMap::new();
        for ((_, d), (cols, bad, _)) in &self.rows {
            let e = per.entry(*d).or_default();
            e.0 += cols;
            e.1 += bad;
        }
        for (d, (cols, bad)) in per {
            let ds = if d == i64::from(i32::MAX) { "unlimited".to_string() } else { d.to_string() };
            println!("  depth {ds:<10} columns {cols:>10} mismatches {bad:>8}");
        }
    }

    fn total_bad(&self) -> u64 {
        self.rows.values().map(|r| r.1).sum()
    }
}

struct RegionSets {
    random: Vec<Unit>,
    touching: Vec<Unit>,
    overlapping: Vec<Unit>,
    whole: Vec<Unit>,
    sparse_sites: Vec<Unit>,
    dense_sites: Vec<Unit>,
}

fn build_region_sets(rng: &mut DiffRng, recs: &[RecordBuf]) -> RegionSets {
    let mapped: Vec<(usize, usize)> = recs
        .iter()
        .filter_map(|r| Some((r.reference_sequence_id()?, usize::from(r.alignment_start()?))))
        .collect();
    let anchor = |rng: &mut DiffRng| {
        let (t, p) = mapped[rng.gen_range(mapped.len())];
        (t, (p + rng.gen_range(600)).saturating_sub(300).min(CONTIG_LEN[t] - 1))
    };
    const SIZES: [usize; 10] = [1, 1, 2, 5, 30, 100, 1_000, 5_000, 20_000, 50_000];
    let window = |rng: &mut DiffRng| -> Unit {
        let (t, s) = anchor(rng);
        let l = SIZES[rng.gen_range(SIZES.len())];
        (t, s, (s + l).min(CONTIG_LEN[t]))
    };
    let random: Vec<Unit> = (0..60).map(|_| window(rng)).collect();

    let mut touching = Vec::new();
    for _ in 0..30 {
        let (t, s) = anchor(rng);
        let l1 = SIZES[rng.gen_range(SIZES.len())];
        let l2 = SIZES[rng.gen_range(SIZES.len())];
        let m = (s + l1).min(CONTIG_LEN[t] - 1);
        touching.push((t, s, m));
        touching.push((t, m, (m + l2).min(CONTIG_LEN[t])));
    }

    let mut overlapping = Vec::new();
    for k in 0..30 {
        let (t, s) = anchor(rng);
        let l1 = SIZES[rng.gen_range(SIZES.len())].max(2);
        let l2 = SIZES[rng.gen_range(SIZES.len())].max(2);
        let e1 = (s + l1).min(CONTIG_LEN[t]);
        let s2 = s + rng.gen_range(l1.max(1)); // starts inside the first region
        overlapping.push((t, s, e1));
        overlapping.push((t, s2.min(CONTIG_LEN[t] - 1), (s2 + l2).min(CONTIG_LEN[t])));
        if k % 5 == 0 {
            overlapping.push((t, s, e1)); // identical copy
        }
    }

    let whole: Vec<Unit> = (0..2).map(|t| (t, 0, CONTIG_LEN[t])).collect();

    let site = |t: usize, p: usize| (t, p, p + 1);
    let mut sparse_sites: Vec<Unit> = (0..300)
        .map(|_| {
            let (t, p) = anchor(rng);
            site(t, p)
        })
        .collect();
    for i in (1..sparse_sites.len()).rev() {
        let j = rng.gen_range(i + 1);
        sparse_sites.swap(i, j);
    }

    // adjacent positions (touching 1 bp regions), some repeated, in shuffled order
    let mut dense_sites: Vec<Unit> = Vec::new();
    for _ in 0..8 {
        let (t, s) = anchor(rng);
        for p in s..(s + 60).min(CONTIG_LEN[t]) {
            dense_sites.push(site(t, p));
            if p % 11 == 0 {
                dense_sites.push(site(t, p));
            }
        }
    }
    for i in (1..dense_sites.len()).rev() {
        let j = rng.gen_range(i + 1);
        dense_sites.swap(i, j);
    }

    RegionSets { random, touching, overlapping, whole, sparse_sites, dense_sites }
}

fn run_fetch() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("htslib_oracle_diff_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let header = make_header();
    let t0 = Instant::now();
    let mut tally = FetchTally::default();

    for case_idx in 0..30usize {
        let seed = 0x5A17_0001u64 + (case_idx as u64) * 0x1357_9BDF;
        let recs = build_adversarial_records(seed);
        let bam_path = dir.join(format!("adv_{case_idx:02}.bam"));
        let use_csi = case_idx % 2 == 1;

        let mut writer = Writer::new(File::create(&bam_path)?);
        writer.write_header(&header)?;
        for rec in &recs {
            writer.write_alignment_record(&header, rec)?;
        }
        writer.finish(&header)?;
        drop(writer);
        if use_csi {
            let csi_path = bam_path.with_added_extension("csi");
            hts_bam::index::build(&bam_path, Some(&csi_path), hts_bam::index::Type::Csi(14), 1)
                .map_err(|e| io::Error::other(format!("csi build: {e}")))?;
        } else {
            let bai_path = bam_path.with_added_extension("bai");
            hts_bam::index::build(&bam_path, Some(&bai_path), hts_bam::index::Type::Bai, 1)
                .map_err(|e| io::Error::other(format!("bai build: {e}")))?;
        }

        let min_bq = if case_idx % 4 == 0 { 15 } else { 0 };
        let mode = if case_idx % 2 == 0 { IoMode::Pread } else { IoMode::Mmap };
        let target_bytes = match case_idx % 3 {
            0 => 512,
            1 => 4096,
            _ => 4 * 1024 * 1024,
        };
        let threads = if case_idx % 5 == 0 { 1 } else { 4 };
        // Mirror htslib `bam_plp_push` default: only `UNMAPPED` excluded.
        let par = ParallelReader::builder(&bam_path)
            .threads(threads)
            .io_mode(mode)
            .filter(RecordFilter::all().exclude_flags(Flags::UNMAPPED))
            .plan_config(PlanConfig::default().with_target_chunk_bytes(target_bytes))
            .build()?;
        let mut rng = DiffRng::new(seed ^ 0xFE7C_4001);
        let sets = build_region_sets(&mut rng, &recs);

        for &depth in &FETCH_DEPTHS {
            let cfg = PileupConfig::default()
                .with_max_depth(if depth == i32::MAX as usize { usize::MAX } else { depth })
                .with_min_base_quality(min_bq)
                .with_skip_empty(true);
            let hts_depth = depth as u32;

            let check = |tally: &mut FetchTally,
                             api: &str,
                             set: &str,
                             list: &[Unit],
                             run: &dyn Fn() -> io::Result<ColParts>|
             -> io::Result<()> {
                let units = merge_fetch_units(list);
                let hts = htslib_collect_units(&bam_path, &units, hts_depth, min_bq);
                let (cols, bad, first) = diff_cols(run()?, &hts);
                let label = format!("{api} [{set}]");
                tally.add(&label, depth, cols, bad);
                if bad > 0 && tally.printed < 12 {
                    tally.printed += 1;
                    println!(
                        "  MISMATCH case={case_idx} {label} depth={depth} threads={threads}: {bad} of {cols} columns; e.g. {}",
                        first.join(" | ")
                    );
                }
                Ok(())
            };

            for (set, list) in [
                ("random windows", &sets.random),
                ("touching pairs", &sets.touching),
                ("overlapping pairs", &sets.overlapping),
                ("whole contig", &sets.whole),
                ("sparse 1bp sites", &sets.sparse_sites),
                ("dense 1bp sites", &sets.dense_sites),
            ] {
                let regions = units_to_regions(list);
                check(&mut tally, "pileup_regions", set, list, &|| {
                    par.pileup_regions(&regions).config(cfg).windows(Vec::new, |acc, _t, col| {
                        ours_cols(&col, acc);
                        Ok(())
                    })
                })?;
                check(&mut tally, "par_pileup_windows(Some)", set, list, &|| {
                    par.par_pileup_windows(Some(&regions), cfg, Vec::new, |acc, _t, col| {
                        ours_cols(&col, acc);
                        Ok(())
                    })
                })?;
                if set.contains("sites") {
                    check(&mut tally, "par_pileup_sites", set, list, &|| {
                        par.par_pileup_sites(&regions, cfg, Vec::new, |acc, col| {
                            ours_cols(&col, acc);
                            Ok(())
                        })
                    })?;
                }
                if set == "whole contig" {
                    // no regions: every contig is one fetch
                    check(&mut tally, "par_pileup_windows(None)", set, list, &|| {
                        par.par_pileup_windows(None, cfg, Vec::new, |acc, _t, col| {
                            ours_cols(&col, acc);
                            Ok(())
                        })
                    })?;
                }
            }
        }
    }

    let _ = fs::remove_dir_all(&dir);
    tally.print();
    println!(
        "htslib_oracle_diff FETCH mode: 30 adversarial BAMs, {} mismatching columns in {:.2}s",
        tally.total_bad(),
        t0.elapsed().as_secs_f64()
    );
    std::process::exit(i32::from(tally.total_bad() > 0));
}

fn main() -> io::Result<()> {
    if std::env::args().any(|a| a == "--whole-contig") {
        run_whole_contig()
    } else {
        run_fetch()
    }
}
