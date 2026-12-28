//! Cycle 7 batch B: pileup correctness (cancelled pileups never emit wrong columns, contig-length
//! checks of `MultiBamReader`, missing base qualities, zero-length CIGAR ops, regions beyond the
//! contig end, unindexed record-start plausibility).

use super::*;
use crate::writer::{BGZF_EOF, compress_bgzf_block, parse_compression_level};
use std::{
    collections::HashMap,
    io::Read,
    sync::atomic::{AtomicUsize, Ordering as AtomicOrdering},
};

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap(),
    )
}

/// Rewrites `bam` (a whole BAM file) with BGZF blocks of at most `block` uncompressed bytes, so a
/// small file has many blocks (cancellation is only observed at block boundaries).
pub(super) fn reblock(bam: &[u8], block: usize) -> Vec<u8> {
    let mut data = Vec::new();
    bgzf::io::Reader::new(Cursor::new(bam))
        .read_to_end(&mut data)
        .unwrap();
    bgzf_blocks(&data, block)
}

/// BGZF-compresses `data` into blocks of at most `block` uncompressed bytes plus an EOF block.
fn bgzf_blocks(data: &[u8], block: usize) -> Vec<u8> {
    let mut comp = libdeflater::Compressor::new(parse_compression_level(1).unwrap());
    let mut out = Vec::new();
    let mut blk = Vec::new();
    for c in data.chunks(block) {
        let n = compress_bgzf_block(&mut comp, c, &mut blk).unwrap();
        out.extend_from_slice(&blk[..n]);
    }
    out.extend_from_slice(&BGZF_EOF);
    out
}

/// Writes `records` as a BAM with small BGZF blocks plus its `.bai`.
fn small_block_fixture(
    header: &sam::Header,
    records: &[RecordBuf],
    block: usize,
) -> io::Result<TempBamFixture> {
    let fix = TempBamFixture::create(header, records, false)?;
    let bytes = reblock(&fs::read(&fix.bam_path)?, block);
    fs::write(&fix.bam_path, &bytes)?;
    bai::fs::write(&fix.bai_path, &build_bai_index(Cursor::new(&bytes))?)?;
    Ok(fix)
}

/// Rewrites the record payloads (`refID..aux`) of a BAM file through `f(index, payload)`; `f`
/// may change bytes but not lengths. Used to write what `noodles-bam`'s encoder refuses (e.g.
/// per-base `0xFF` qualities).
fn patch_records(fix: &TempBamFixture, block: usize, mut f: impl FnMut(usize, &mut [u8])) {
    let mut data = Vec::new();
    bgzf::io::Reader::new(Cursor::new(fs::read(&fix.bam_path).unwrap()))
        .read_to_end(&mut data)
        .unwrap();
    let l_text = u32::from_le_bytes(data[4..8].try_into().unwrap()) as usize;
    let mut off = 8 + l_text;
    let n_ref = u32::from_le_bytes(data[off..off + 4].try_into().unwrap()) as usize;
    off += 4;
    for _ in 0..n_ref {
        let l_name = u32::from_le_bytes(data[off..off + 4].try_into().unwrap()) as usize;
        off += 4 + l_name + 4;
    }
    let mut idx = 0;
    while off < data.len() {
        let bs = u32::from_le_bytes(data[off..off + 4].try_into().unwrap()) as usize;
        f(idx, &mut data[off + 4..off + 4 + bs]);
        idx += 1;
        off += 4 + bs;
    }
    let bam = bgzf_blocks(&data, block);
    fs::write(&fix.bam_path, &bam).unwrap();
    bai::fs::write(&fix.bai_path, &build_bai_index(Cursor::new(&bam)).unwrap()).unwrap();
}

/// Offset of the quality bytes inside a record payload.
fn qual_offset(raw: &[u8]) -> usize {
    let l_name = usize::from(raw[8]);
    let n_cigar = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
    let l_seq = u32::from_le_bytes(raw[16..20].try_into().unwrap()) as usize;
    32 + l_name + 4 * n_cigar + l_seq.div_ceil(2)
}

fn one_contig_header(len: usize) -> sam::Header {
    sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(len).unwrap()),
        )
        .build()
}

// ---------------------------------------------------------------------------------------------
// B1: a cancelled pileup never emits columns built from the reads admitted so far only
// ---------------------------------------------------------------------------------------------

/// Everything observable of a column: position and per-segment read name / query position /
/// flags / quality / indel.
type Fp = Vec<(Vec<u8>, Option<usize>, bool, bool, Option<u8>, Indel)>;

fn fingerprint(col: &crate::PileupColumn<'_>) -> (usize, Fp) {
    let fp = col
        .segments()
        .map(|s| {
            (
                s.raw_name_bytes().to_vec(),
                s.query_pos(),
                s.is_del(),
                s.is_refskip(),
                s.qual(),
                s.indel(),
            )
        })
        .collect();
    (col.pos(), fp)
}

/// `n` reads of 60 bases (some with a deletion or an insertion) starting every 1..=24 bases:
/// a depth of about 5 over about 40 kb, so `max_depth = 3` drops reads.
fn cancel_fixture(n: usize, seed: u64) -> io::Result<TempBamFixture> {
    let header = one_contig_header(1_000_000);
    let mut rng = TestRng::new(seed);
    let mut pos = 1usize;
    let mut records = Vec::new();
    for i in 0..n {
        pos += 1 + rng.gen_range(24);
        let (cigar, l_seq) = match i % 5 {
            0 => (vec![Op::new(Kind::Match, 60)], 60),
            1 => (
                vec![
                    Op::new(Kind::Match, 20),
                    Op::new(Kind::Deletion, 3),
                    Op::new(Kind::Match, 40),
                ],
                60,
            ),
            2 => (
                vec![
                    Op::new(Kind::Match, 30),
                    Op::new(Kind::Insertion, 2),
                    Op::new(Kind::Match, 30),
                ],
                62,
            ),
            _ => (vec![Op::new(Kind::Match, 60)], 60),
        };
        let seq: Vec<u8> = (0..l_seq).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
        let qual: Vec<u8> = (0..l_seq).map(|_| (rng.gen_range(40) + 2) as u8).collect();
        records.push(
            RecordBuf::builder()
                .set_name(format!("r{i:05}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(cigar.into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build(),
        );
    }
    small_block_fixture(&header, &records, 1500)
}

#[derive(Clone, Copy, Debug)]
enum CancelMode {
    Windows,
    WindowsFold,
    Sites,
    SitesFold,
    MultiWindows,
    MultiWindowsFold,
    MultiSites,
    MultiSitesFold,
}

const CANCEL_MODES: [CancelMode; 8] = [
    CancelMode::Windows,
    CancelMode::WindowsFold,
    CancelMode::Sites,
    CancelMode::SitesFold,
    CancelMode::MultiWindows,
    CancelMode::MultiWindowsFold,
    CancelMode::MultiSites,
    CancelMode::MultiSitesFold,
];

/// Runs one pileup call (cancelling the token when the `cancel_at`-th column is delivered) and
/// returns the delivered columns by position.
fn run_cancel_mode(
    mode: CancelMode,
    paths: &[PathBuf],
    pool: &Arc<rayon::ThreadPool>,
    chunk: u64,
    max_depth: usize,
    cancel_at: Option<usize>,
) -> io::Result<Vec<(usize, Vec<Fp>)>> {
    let token = CancelToken::new();
    let plan = PlanConfig::default().with_target_chunk_bytes(chunk);
    let readers: Vec<ParallelReader> = paths
        .iter()
        .map(|p| {
            ParallelReader::builder(p)
                .plan_config(plan)
                .thread_pool(pool.clone())
                .cancel_token(token.clone())
                .build()
        })
        .collect::<io::Result<_>>()?;
    let config = PileupConfig::default().with_max_depth(max_depth);
    let counter = AtomicUsize::new(0);
    let hit = || {
        let n = counter.fetch_add(1, AtomicOrdering::Relaxed);
        if Some(n) == cancel_at {
            token.cancel();
        }
    };
    let region: Region = "chr1".parse().unwrap();
    let sites: Vec<Region> = (0..400)
        .map(|i| format!("chr1:{}-{}", 30 + i * 97, 30 + i * 97 + (i % 3) * 20))
        .map(|s| s.parse().unwrap())
        .collect();
    let regions = [region];
    type Acc = Vec<(usize, Vec<Fp>)>;
    let single = |col: &crate::PileupColumn<'_>| {
        let (pos, fp) = fingerprint(col);
        (pos, vec![fp])
    };
    let multi = |col: &crate::MultiPileupColumn<'_>| {
        (
            col.pos(),
            (0..col.len())
                .map(|i| fingerprint(&col.sample(i)).1)
                .collect(),
        )
    };
    let parts: Vec<Acc> = match mode {
        CancelMode::Windows => readers[0].par_pileup_windows(
            Some(&regions),
            config,
            Vec::new,
            |acc: &mut Acc, _t, col| {
                hit();
                acc.push(single(&col));
                Ok(())
            },
        )?,
        CancelMode::WindowsFold => readers[0].par_pileup_windows_fold(
            Some(&regions),
            config,
            Vec::new,
            |acc: &mut Acc, _t, col| {
                hit();
                acc.push(single(&col));
                Ok(())
            },
        )?,
        CancelMode::Sites => {
            readers[0].par_pileup_sites(&sites, config, Vec::new, |acc: &mut Acc, col| {
                hit();
                acc.push(single(&col));
                Ok(())
            })?
        }
        CancelMode::SitesFold => {
            readers[0].par_pileup_sites_fold(&sites, config, Vec::new, |acc: &mut Acc, col| {
                hit();
                acc.push(single(&col));
                Ok(())
            })?
        }
        m => {
            let mr = MultiBamReader::new(readers)?;
            match m {
                CancelMode::MultiWindows => mr.par_pileup_windows(
                    Some(&regions),
                    config,
                    Vec::new,
                    |acc: &mut Acc, _t, col| {
                        hit();
                        acc.push(multi(&col));
                        Ok(())
                    },
                )?,
                CancelMode::MultiWindowsFold => mr.par_pileup_windows_fold(
                    Some(&regions),
                    config,
                    Vec::new,
                    |acc: &mut Acc, _t, col| {
                        hit();
                        acc.push(multi(&col));
                        Ok(())
                    },
                )?,
                CancelMode::MultiSites => {
                    mr.par_pileup_sites(&sites, config, Vec::new, |acc: &mut Acc, col| {
                        hit();
                        acc.push(multi(&col));
                        Ok(())
                    })?
                }
                _ => mr.par_pileup_sites_fold(&sites, config, Vec::new, |acc: &mut Acc, col| {
                    hit();
                    acc.push(multi(&col));
                    Ok(())
                })?,
            }
        }
    };
    Ok(parts.into_iter().flatten().collect())
}

#[test]
fn b1_cancelled_pileup_delivers_only_columns_equal_to_the_complete_run() -> io::Result<()> {
    let fx_a = cancel_fixture(1500, 11)?;
    let fx_b = cancel_fixture(1500, 12)?;
    let paths = [fx_a.bam_path.clone(), fx_b.bam_path.clone()];
    let mut truncated_runs = 0usize;
    let mut checked_columns = 0usize;
    let mut wrong: Vec<String> = Vec::new();
    for threads in [1usize, 3] {
        let pool = pool(threads);
        for chunk in [2_000u64, 30_000] {
            for max_depth in [3usize, 8000] {
                for mode in CANCEL_MODES {
                    // One sample for the single-BAM modes, two for the multi-BAM ones.
                    let paths: &[PathBuf] = match mode {
                        CancelMode::Windows
                        | CancelMode::WindowsFold
                        | CancelMode::Sites
                        | CancelMode::SitesFold => &paths[..1],
                        _ => &paths,
                    };
                    let full = run_cancel_mode(mode, paths, &pool, chunk, max_depth, None)?;
                    assert!(full.len() > 1000, "{mode:?}: only {} columns", full.len());
                    let reference: HashMap<usize, &Vec<Fp>> =
                        full.iter().map(|(p, f)| (*p, f)).collect();
                    assert_eq!(reference.len(), full.len(), "{mode:?}: duplicate columns");
                    for cancel_at in [0usize, 40, 400, 1500] {
                        let got =
                            run_cancel_mode(mode, paths, &pool, chunk, max_depth, Some(cancel_at))?;
                        truncated_runs += usize::from(got.len() < full.len());
                        for (pos, fp) in &got {
                            checked_columns += 1;
                            if reference.get(pos).copied() != Some(fp) {
                                wrong.push(format!(
                                    "{mode:?} threads={threads} chunk={chunk} \
                                     max_depth={max_depth} cancel_at={cancel_at}: column {pos} \
                                     differs from the complete run"
                                ));
                                break;
                            }
                        }
                    }
                }
            }
        }
    }
    let modes: std::collections::BTreeSet<_> =
        wrong.iter().map(|w| w.split(' ').next().unwrap()).collect();
    assert!(
        wrong.is_empty(),
        "{modes:?}: {} bad runs, first: {}",
        wrong.len(),
        wrong[0]
    );
    // The cancellation must actually have cut runs short, or the test proves nothing.
    assert!(truncated_runs > 60, "only {truncated_runs} truncated runs");
    assert!(checked_columns > 5_000);
    Ok(())
}

// ---------------------------------------------------------------------------------------------
// B2: MultiBamReader rejects a contig whose length differs between samples
// ---------------------------------------------------------------------------------------------

fn header_with(contigs: &[(&str, usize)]) -> sam::Header {
    let mut b = sam::Header::builder();
    for &(name, len) in contigs {
        b = b.add_reference_sequence(
            name,
            Map::<ReferenceSequence>::new(NonZero::new(len).unwrap()),
        );
    }
    b.build()
}

fn reader_for(contigs: &[(&str, usize)]) -> io::Result<(TempBamFixture, ParallelReader)> {
    let fix = TempBamFixture::create(&header_with(contigs), &[], true)?;
    let reader = ParallelReader::builder(&fix.bam_path).threads(1).build()?;
    Ok((fix, reader))
}

#[test]
fn b2_multi_bam_reader_rejects_a_contig_with_different_lengths() -> io::Result<()> {
    let c0: &[(&str, usize)] = &[("chr1", 1000), ("chr2", 500)];
    let c1: &[(&str, usize)] = &[("chr2", 500), ("chr1", 1000), ("chrX", 70)];
    let c2: &[(&str, usize)] = &[("chrX", 71)];
    let c3: &[(&str, usize)] = &[("chr1", 1001)];
    let build = |sets: &[&[(&str, usize)]]| -> io::Result<io::Result<MultiBamReader>> {
        let mut fixes = Vec::new();
        let mut readers = Vec::new();
        for set in sets {
            let (f, r) = reader_for(set)?;
            fixes.push(f);
            readers.push(r);
        }
        Ok(MultiBamReader::new(readers))
    };

    // Different order and missing contigs stay allowed.
    build(&[c0, c1])??;

    let err = build(&[c0, c1, c2])?.expect_err("chrX has two lengths");
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    let msg = err.to_string();
    assert!(
        msg.contains("chrX") && msg.contains("70") && msg.contains("71"),
        "{msg}"
    );
    assert!(
        msg.contains("reader 1") && msg.contains("reader 2"),
        "{msg}"
    );

    let err = build(&[c0, c1, c3])?.expect_err("chr1 has two lengths");
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
    let msg = err.to_string();
    assert!(
        msg.contains("chr1") && msg.contains("1000") && msg.contains("1001"),
        "{msg}"
    );
    assert!(
        msg.contains("reader 0") && msg.contains("reader 2"),
        "{msg}"
    );
    Ok(())
}

// ---------------------------------------------------------------------------------------------
// B3: a missing base quality (0xFF) passes every `min_base_quality`
// ---------------------------------------------------------------------------------------------

#[test]
fn b3_missing_base_quality_passes_min_base_quality() -> io::Result<()> {
    let header = one_contig_header(10_000);
    let mut rng = TestRng::new(77);
    // 40 M-only reads of 30 bases with qualities drawn from {0xFF, 0, 10, 19, 20, 30, 254}.
    let palette = [0xFFu8, 0xFF, 0, 10, 19, 20, 30, 93];
    let mut reads: Vec<(usize, Vec<u8>)> = Vec::new();
    let mut records = Vec::new();
    for i in 0..40usize {
        let start = 100 + i * 3;
        let qual: Vec<u8> = (0..30)
            .map(|_| palette[rng.gen_range(palette.len())])
            .collect();
        records.push(
            RecordBuf::builder()
                .set_name(format!("q{i:02}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 30)].into_iter().collect())
                .set_sequence(Sequence::from(vec![b'A'; 30]))
                // The encoder refuses `0xFF`: write 0, patch the real qualities in below.
                .set_quality_scores(QualityScores::from(vec![0u8; 30]))
                .build(),
        );
        reads.push((start, qual));
    }
    // One record without QUAL at all (`*`): every base is missing.
    records.push(
        RecordBuf::builder()
            .set_name("noqual")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(150).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 30)].into_iter().collect())
            .set_sequence(Sequence::from(vec![b'C'; 30]))
            .build(),
    );
    reads.push((150, vec![0xFF; 30]));
    records.sort_by_key(|r| r.alignment_start());
    reads.sort_by_key(|r| r.0);
    let fix = TempBamFixture::create(&header, &records, true)?;
    patch_records(&fix, 4096, |i, raw| {
        let q = qual_offset(raw);
        let qual = &reads[i].1;
        raw[q..q + qual.len()].copy_from_slice(qual);
    });
    let region: Region = "chr1:90-300".parse().unwrap();

    // Expected: (pos, [(read start, qpos)]) of the bases whose quality is missing or >= min.
    let expected = |min: u8| -> Vec<(usize, Vec<(usize, usize)>)> {
        (90..=300usize)
            .filter_map(|pos| {
                let segs: Vec<_> = reads
                    .iter()
                    .filter(|(s, _)| pos >= *s && pos < s + 30)
                    .filter(|(s, q)| {
                        let b = q[pos - s];
                        b == 0xFF || b >= min
                    })
                    .map(|(s, _)| (*s, pos - s))
                    .collect();
                (!segs.is_empty()).then_some((pos, segs))
            })
            .collect()
    };
    let key = |col: &crate::PileupColumn<'_>| -> (usize, Vec<(usize, usize)>) {
        let mut v: Vec<_> = col
            .segments()
            .map(|s| (s.alignment_start().unwrap().get(), s.query_pos().unwrap()))
            .collect();
        v.sort_unstable();
        (col.pos(), v)
    };
    let sorted = |mut v: Vec<(usize, Vec<(usize, usize)>)>| {
        v.sort_unstable();
        v
    };

    for min in [0u8, 1, 20, 31, 93, 94, 255] {
        let want = sorted(expected(min));
        let cfg = PileupConfig::default().with_min_base_quality(min);
        for threads in [1usize, 3] {
            let reader = ParallelReader::builder(&fix.bam_path)
                .thread_pool(pool(threads))
                .plan_config(
                    PlanConfig::default()
                        .with_target_chunk_bytes(300)
                        .with_max_window_bp(40),
                )
                .build()?;
            let got: Vec<_> = reader
                .par_pileup_windows(
                    Some(std::slice::from_ref(&region)),
                    cfg,
                    Vec::new,
                    |a: &mut Vec<_>, _, c| {
                        a.push(key(&c));
                        Ok(())
                    },
                )?
                .into_iter()
                .flatten()
                .collect();
            assert_eq!(sorted(got), want, "windows min={min} threads={threads}");

            let sites: Vec<Region> = (90..=300usize)
                .step_by(7)
                .map(|p| format!("chr1:{p}-{}", p + 3).parse().unwrap())
                .collect();
            let got: Vec<_> = reader
                .par_pileup_sites(&sites, cfg, Vec::new, |a: &mut Vec<_>, c| {
                    a.push(key(&c));
                    Ok(())
                })?
                .into_iter()
                .flatten()
                .collect();
            let want_sites: Vec<_> = want
                .iter()
                .filter(|(p, _)| (90..=300usize).step_by(7).any(|s| (s..=s + 3).contains(p)))
                .cloned()
                .collect();
            assert_eq!(sorted(got), want_sites, "sites min={min} threads={threads}");

            let multi = MultiBamReader::new(vec![
                ParallelReader::builder(&fix.bam_path)
                    .thread_pool(pool(threads))
                    .build()?,
                ParallelReader::builder(&fix.bam_path)
                    .thread_pool(pool(threads))
                    .build()?,
            ])?;
            let got: Vec<_> = multi
                .par_pileup_windows(
                    Some(std::slice::from_ref(&region)),
                    cfg,
                    Vec::new,
                    |a: &mut Vec<_>, _, c| {
                        let (p0, v0) = key(&c.sample(0));
                        let (_, v1) = key(&c.sample(1));
                        assert_eq!(v0, v1);
                        a.push((p0, v0));
                        Ok(())
                    },
                )?
                .into_iter()
                .flatten()
                .collect();
            assert_eq!(sorted(got), want, "multi min={min} threads={threads}");
        }
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------------
// B4: zero-length CIGAR ops behave exactly like htslib's `resolve_cigar2`
// ---------------------------------------------------------------------------------------------

/// `(pos, query pos, is_del, is_refskip, indel, is_head, is_tail)`; `indel` is `(kind, len)` with
/// kind `b'-'`, `b'I'` or `b'D'`.
type ZCol = (usize, Option<usize>, bool, bool, (u8, usize), bool, bool);

/// BAM CIGAR op codes of `MIDNSHP=X`.
fn parse_cigar(s: &str) -> Vec<(u8, usize)> {
    let mut v = Vec::new();
    let mut n = 0usize;
    for ch in s.bytes() {
        if ch.is_ascii_digit() {
            n = n * 10 + usize::from(ch - b'0');
        } else {
            v.push((b"MIDNSHP=X".iter().position(|&o| o == ch).unwrap() as u8, n));
            n = 0;
        }
    }
    v
}

/// Literal column-by-column port of htslib's `resolve_cigar2` (sam.c): the reference the engine
/// is checked against. `start` is the 1-based alignment start.
fn htslib_columns(cigar: &[(u8, usize)], start: usize) -> Vec<ZCol> {
    let aligned = |c: u8| matches!(c, 0 | 7 | 8);
    let ref_op = |c: u8| matches!(c, 0 | 2 | 3 | 7 | 8);
    let span: usize = cigar.iter().filter(|o| ref_op(o.0)).map(|o| o.1).sum();
    let end = start + span; // exclusive
    let (mut k, mut x, mut y) = (usize::MAX, start as i64, 0i64);
    let mut out = Vec::new();
    for pos in start..end {
        let t = pos as i64;
        if k == usize::MAX {
            let mut i = 0;
            while i < cigar.len() {
                let (op, l) = cigar[i];
                if ref_op(op) {
                    break;
                } else if op == 1 || op == 4 {
                    y += l as i64;
                }
                i += 1;
            }
            k = i;
        } else if t - x >= cigar[k].1 as i64 {
            let l = cigar[k].1 as i64;
            if aligned(cigar[k].0) {
                y += l;
            }
            x += l;
            let mut i = k + 1;
            while i < cigar.len() && !ref_op(cigar[i].0) {
                if cigar[i].0 == 1 || cigar[i].0 == 4 {
                    y += cigar[i].1 as i64;
                }
                i += 1;
            }
            k = i;
        }
        let (op, l) = cigar[k];
        let mut indel = (b'-', 0usize);
        if x + l as i64 - 1 == t && k + 1 < cigar.len() {
            let (op2, l2) = cigar[k + 1];
            if op2 == 2 && op != 2 {
                let mut n = l2;
                for &(c, l) in &cigar[k + 2..] {
                    if c == 2 {
                        n += l;
                    } else {
                        break;
                    }
                }
                indel = (b'D', n);
            } else if op2 == 1 {
                let mut n = l2;
                for &(c, l) in &cigar[k + 2..] {
                    if c == 1 {
                        n += l;
                    } else if c != 6 {
                        break;
                    }
                }
                indel = (b'I', n);
            } else if op2 == 6 && k + 2 < cigar.len() {
                let mut n = 0;
                for &(c, l) in &cigar[k + 2..] {
                    if c == 1 {
                        n += l;
                    } else if ref_op(c) {
                        break;
                    }
                }
                if n > 0 {
                    indel = (b'I', n);
                }
            }
            if indel.1 == 0 {
                indel = (b'-', 0);
            }
        }
        let (qpos, del, skip) = if aligned(op) {
            (Some((y + (t - x)) as usize), false, false)
        } else {
            (None, op == 2, op == 3)
        };
        out.push((pos, qpos, del, skip, indel, pos == start, pos == end - 1));
    }
    out
}

fn zero_len_records(cigars: &[String], gap: usize) -> (sam::Header, Vec<RecordBuf>) {
    let header = one_contig_header(1_000_000);
    let records = cigars
        .iter()
        .enumerate()
        .map(|(i, c)| {
            let ops = parse_cigar(c);
            let l_seq: usize = ops
                .iter()
                .filter(|o| matches!(o.0, 0 | 1 | 4 | 7 | 8))
                .map(|o| o.1)
                .sum();
            let kinds = [
                Kind::Match,
                Kind::Insertion,
                Kind::Deletion,
                Kind::Skip,
                Kind::SoftClip,
                Kind::HardClip,
                Kind::Pad,
                Kind::SequenceMatch,
                Kind::SequenceMismatch,
            ];
            RecordBuf::builder()
                .set_name(format!("z{i:04}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(100 + i * gap).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(
                    ops.iter()
                        .map(|&(c, l)| Op::new(kinds[usize::from(c)], l))
                        .collect(),
                )
                .set_sequence(Sequence::from(vec![b'A'; l_seq]))
                .set_quality_scores(QualityScores::from(vec![30u8; l_seq]))
                .build()
        })
        .collect();
    (header, records)
}

fn zcol_of(seg: &crate::PileupSegment<'_>, pos: usize) -> ZCol {
    let indel = match seg.indel() {
        Indel::None => (b'-', 0),
        Indel::Insertion(n) => (b'I', n),
        Indel::Deletion(n) => (b'D', n),
    };
    (
        pos,
        seg.query_pos(),
        seg.is_del() && !seg.is_refskip(),
        seg.is_refskip(),
        indel,
        seg.is_head(),
        seg.is_tail(),
    )
}

/// Runs every pileup mode over `cigars` (one read each, 100 bases apart) and returns the columns
/// per read name for each mode: whole-contig windows, tiny windows (reads enter mid-window),
/// sites on every second column, and a two-sample multi-BAM.
fn zero_len_runs(cigars: &[String]) -> io::Result<Vec<HashMap<Vec<u8>, Vec<ZCol>>>> {
    let (header, records) = zero_len_records(cigars, 100);
    let fix = TempBamFixture::create(&header, &records, true)?;
    let region: Region = "chr1".parse().unwrap();
    let cfg = PileupConfig::default().with_max_depth(1_000_000);
    let group = |parts: Vec<Vec<(Vec<u8>, ZCol)>>| {
        let mut m: HashMap<Vec<u8>, Vec<ZCol>> = HashMap::new();
        for (name, c) in parts.into_iter().flatten() {
            m.entry(name).or_default().push(c);
        }
        for v in m.values_mut() {
            v.sort_by_key(|c| c.0);
        }
        m
    };
    type Acc = Vec<(Vec<u8>, ZCol)>;
    let push = |acc: &mut Acc, col: &crate::PileupColumn<'_>| {
        for s in col.segments() {
            acc.push((s.raw_name_bytes().to_vec(), zcol_of(&s, col.pos())));
        }
    };
    let mut runs = Vec::new();
    for plan in [
        PlanConfig::default(),
        PlanConfig::default()
            .with_target_chunk_bytes(64)
            .with_max_window_bp(3),
    ] {
        let reader = ParallelReader::builder(&fix.bam_path)
            .thread_pool(pool(2))
            .plan_config(plan)
            .build()?;
        runs.push(group(reader.par_pileup_windows(
            Some(std::slice::from_ref(&region)),
            cfg,
            Vec::new,
            |a: &mut Acc, _, c| {
                push(a, &c);
                Ok(())
            },
        )?));
    }
    // Sites on every second column of the covered range: columns are skipped.
    let reader = ParallelReader::builder(&fix.bam_path)
        .thread_pool(pool(2))
        .build()?;
    let last = 100 + cigars.len() * 100;
    let sites: Vec<Region> = (100..last)
        .step_by(2)
        .map(|p| format!("chr1:{p}-{p}").parse().unwrap())
        .collect();
    let sites_run = group(
        reader.par_pileup_sites(&sites, cfg, Vec::new, |a: &mut Acc, c| {
            push(a, &c);
            Ok(())
        })?,
    );
    runs.push(sites_run);
    let multi = MultiBamReader::new(vec![
        ParallelReader::builder(&fix.bam_path)
            .thread_pool(pool(2))
            .build()?,
        ParallelReader::builder(&fix.bam_path)
            .thread_pool(pool(2))
            .build()?,
    ])?;
    runs.push(group(multi.par_pileup_windows(
        Some(&[region]),
        cfg,
        Vec::new,
        |a: &mut Acc, _, c| {
            push(a, &c.sample(1));
            Ok(())
        },
    )?));
    Ok(runs)
}

#[test]
fn b4_zero_length_cigar_ops_match_htslib() -> io::Result<()> {
    // Observed with real htslib (`rust-htslib` pileup; 1-based columns, read starts at column
    // 101, `qpos` of the aligned base, `D`/`N` columns have none).
    let col = |pos: usize, q: Option<usize>| (pos, q, false, false, (b'-', 0), false, false);
    let table: Vec<(&str, Vec<ZCol>)> = vec![
        // The zero-length op takes the first column of what follows, reporting its own type.
        ("5M0D5M", {
            let mut v: Vec<ZCol> = (101..=110).map(|p| col(p, Some(p - 101))).collect();
            v[5] = (106, None, true, false, (b'-', 0), false, false);
            v
        }),
        ("5M0N5M", {
            let mut v: Vec<ZCol> = (101..=110).map(|p| col(p, Some(p - 101))).collect();
            v[5] = (106, None, false, true, (b'-', 0), false, false);
            v
        }),
        // No-ops: `0M`, `0=`, `0X` between aligned ops, `0I`, `0S`, `0H`, `0P`.
        (
            "5M0M5M",
            (101..=110).map(|p| col(p, Some(p - 101))).collect(),
        ),
        (
            "5M0I5M",
            (101..=110).map(|p| col(p, Some(p - 101))).collect(),
        ),
        (
            "5M0S5M",
            (101..=110).map(|p| col(p, Some(p - 101))).collect(),
        ),
        (
            "5M0H5M",
            (101..=110).map(|p| col(p, Some(p - 101))).collect(),
        ),
        (
            "5M0P5M",
            (101..=110).map(|p| col(p, Some(p - 101))).collect(),
        ),
        // Trailing zero-length indels are not indels.
        ("5M0D", (101..=105).map(|p| col(p, Some(p - 101))).collect()),
        ("5M0I", (101..=105).map(|p| col(p, Some(p - 101))).collect()),
        // A leading zero-length `D` is current at the first column.
        ("0D5M", {
            let mut v: Vec<ZCol> = (101..=105).map(|p| col(p, Some(p - 101))).collect();
            v[0] = (101, None, true, false, (b'-', 0), true, false);
            v
        }),
    ];
    let mut cigars: Vec<String> = table.iter().map(|t| t.0.to_string()).collect();
    // Every op kind of zero length at every position of several bases, and chains of two.
    let kinds = ["M", "I", "D", "N", "S", "H", "P", "=", "X"];
    for base in [
        "5M", "5M5M", "5M3D5M", "5M2I5M", "5M4N5M", "3S5M2S", "5M2P2I5M", "2I5M3D2M", "1M1M1M1M",
    ] {
        let ops: Vec<String> = {
            let mut v = Vec::new();
            let mut cur = String::new();
            for ch in base.chars() {
                cur.push(ch);
                if !ch.is_ascii_digit() {
                    v.push(std::mem::take(&mut cur));
                }
            }
            v
        };
        for k in kinds {
            for at in 0..=ops.len() {
                let mut v = ops.clone();
                v.insert(at, format!("0{k}"));
                cigars.push(v.concat());
            }
        }
    }
    for a in kinds {
        for b in kinds {
            cigars.push(format!("5M0{a}0{b}5M"));
        }
    }
    cigars.sort();
    cigars.dedup();

    let runs = zero_len_runs(&cigars)?;
    for (ci, cigar) in cigars.iter().enumerate() {
        let name = format!("z{ci:04}").into_bytes();
        let start = 100 + ci * 100;
        let want = htslib_columns(&parse_cigar(cigar), start);
        for (mode, run) in ["windows", "tiny windows", "sites", "multi"]
            .iter()
            .zip(&runs)
        {
            let mut got = run.get(&name).cloned().unwrap_or_default();
            let mut want = want.clone();
            if *mode == "sites" {
                want.retain(|c| (c.0 - 100) % 2 == 0);
            }
            got.sort_by_key(|c| c.0);
            assert_eq!(got, want, "{cigar} ({mode})");
            assert!(
                got.iter().all(|c| c.4.1 > 0 || c.4.0 == b'-'),
                "{cigar} ({mode}): zero-length indel"
            );
        }
    }
    // The hand-written rows, from real htslib (the literal port above must agree too).
    for (cigar, want) in &table {
        let ci = cigars.iter().position(|x| x == cigar).unwrap();
        let name = format!("z{ci:04}").into_bytes();
        let mut got = runs[0].get(&name).cloned().unwrap();
        got.sort_by_key(|c| c.0);
        let shift = 100 + ci * 100 - 101;
        let got: Vec<_> = got
            .iter()
            .map(|c| (c.0 - shift, c.1, c.2, c.3, c.4))
            .collect();
        let want: Vec<_> = want.iter().map(|c| (c.0, c.1, c.2, c.3, c.4)).collect();
        assert_eq!(got, want, "{cigar}");
    }
    Ok(())
}

/// `par_depth` / `par_depth_windows` count the columns htslib reports as `M`/`=`/`X`, so a
/// zero-length `D`/`N` removes the column it takes over (`samtools depth` parity).
#[test]
fn b4_par_depth_matches_htslib_columns_with_zero_length_ops() -> io::Result<()> {
    let kinds = ["M", "I", "D", "N", "S", "H", "P", "=", "X"];
    let mut cigars: Vec<String> = Vec::new();
    for base in ["5M", "5M3D5M", "3S5M2S", "2I5M3D2M"] {
        let mut ops: Vec<String> = Vec::new();
        let mut cur = String::new();
        for ch in base.chars() {
            cur.push(ch);
            if !ch.is_ascii_digit() {
                ops.push(std::mem::take(&mut cur));
            }
        }
        for k in kinds {
            for at in 0..=ops.len() {
                let mut v = ops.clone();
                v.insert(at, format!("0{k}"));
                cigars.push(v.concat());
            }
        }
    }
    for a in kinds {
        for b in kinds {
            cigars.push(format!("5M0{a}0{b}5M"));
        }
    }
    cigars.sort();
    cigars.dedup();
    let (header, records) = zero_len_records(&cigars, 100);
    let fix = TempBamFixture::create(&header, &records, true)?;
    let mut want = vec![0u32; 100 + cigars.len() * 100 + 100];
    for (ci, c) in cigars.iter().enumerate() {
        for col in htslib_columns(&parse_cigar(c), 100 + ci * 100) {
            if col.1.is_some() && !col.2 && !col.3 {
                want[col.0 - 1] += 1;
            }
        }
    }
    let region: Region = format!("chr1:1-{}", want.len()).parse().unwrap();
    for (threads, plan) in [
        (1, PlanConfig::default()),
        (
            3,
            PlanConfig::default()
                .with_target_chunk_bytes(64)
                .with_max_window_bp(37),
        ),
    ] {
        let reader = ParallelReader::builder(&fix.bam_path)
            .thread_pool(pool(threads))
            .plan_config(plan)
            .build()?;
        assert_eq!(reader.par_depth(&region)?, want, "par_depth");
        let windows =
            reader.par_depth_windows(Some(std::slice::from_ref(&region)), |_, d| Ok(d.to_vec()))?;
        let flat: Vec<u32> = windows.into_iter().flatten().collect();
        assert_eq!(flat, want, "par_depth_windows");
    }
    Ok(())
}

// ---------------------------------------------------------------------------------------------
// B5: a region that starts beyond its contig selects nothing (stock `noodles-bam` `query` and
// `htslib` `fetch` agree), it does not fail the call
// ---------------------------------------------------------------------------------------------

#[test]
fn b5_region_beyond_the_contig_end_is_empty_in_every_region_api() -> io::Result<()> {
    let header = header_with(&[("chr1", 5000), ("chr2", 3000)]);
    let mut records = Vec::new();
    for (tid, name) in [(0usize, "a"), (1, "b")] {
        for i in 0..60usize {
            records.push(
                RecordBuf::builder()
                    .set_name(format!("{name}{i:02}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(tid)
                    .set_alignment_start(
                        Position::try_from(1 + i * if tid == 0 { 80 } else { 50 }).unwrap(),
                    )
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar([Op::new(Kind::Match, 40)].into_iter().collect())
                    .set_sequence(Sequence::from(vec![b'A'; 40]))
                    .set_quality_scores(QualityScores::from(vec![30u8; 40]))
                    .build(),
            );
        }
    }
    let fix = TempBamFixture::create(&header, &records, true)?;
    let parse = |v: &[&str]| -> Vec<Region> { v.iter().map(|s| s.parse().unwrap()).collect() };
    // Indices 1, 3, 5 and 6 start beyond their contig (5000 and 3000 bases).
    let mix = parse(&[
        "chr1:100-400",
        "chr1:5001-6000",
        "chr2:2500-2999",
        "chr2:3001-3001",
        "chr1:4000-5200",
        "chr2:9999999-99999999",
        "chr1:6000", // open-ended
    ]);
    let keep = [0usize, 2, 4];
    let inside: Vec<Region> = keep.iter().map(|&i| mix[i].clone()).collect();
    let reader = ParallelReader::builder(&fix.bam_path)
        .thread_pool(pool(3))
        .plan_config(PlanConfig::default().with_target_chunk_bytes(512))
        .build()?;

    // plan_regions / plan_sites / plan_windows: only the real regions, original indices kept.
    let idx_of = |tasks: &[crate::RegionTask]| {
        let mut v: Vec<usize> = tasks
            .iter()
            .flat_map(|t| t.targets.iter().map(|x| x.original_index))
            .collect();
        v.sort_unstable();
        v
    };
    assert_eq!(idx_of(&reader.plan_regions(&mix)?), keep);
    assert_eq!(idx_of(&reader.plan_sites(&mix)?).len(), keep.len());
    let wins = |regions: &[Region]| -> io::Result<Vec<(usize, usize, usize)>> {
        Ok(reader
            .plan_windows(Some(regions))?
            .iter()
            .map(|w| {
                let (s, e) = w.emit_range();
                (w.reference_sequence_id, s, e)
            })
            .collect())
    };
    assert_eq!(wins(&mix)?, wins(&inside)?);

    // par_fetch_regions: the records per original region index.
    let fetch = |regions: &[Region]| -> io::Result<Vec<(usize, Vec<u8>)>> {
        let mut v: Vec<(usize, Vec<u8>)> = reader
            .par_fetch_regions(regions, |_t, s| {
                let mut got = Vec::new();
                s.for_each_raw_record(|idx, raw, _| {
                    got.push((idx, raw[32..32 + usize::from(raw[8]) - 1].to_vec()));
                    Ok(())
                })?;
                Ok(got)
            })?
            .into_iter()
            .flatten()
            .collect();
        v.sort();
        Ok(v)
    };
    let mut want: Vec<_> = fetch(&inside)?
        .into_iter()
        .map(|(i, n)| (keep[i], n))
        .collect();
    want.sort();
    assert!(want.len() > 10);
    assert_eq!(fetch(&mix)?, want);
    // Only regions beyond the end: nothing, no error.
    assert!(fetch(&[mix[1].clone(), mix[3].clone()])?.is_empty());

    // Pileup windows and sites.
    let cfg = PileupConfig::default();
    let cols = |regions: &[Region], sites: bool| -> io::Result<Vec<(usize, usize)>> {
        let parts = if sites {
            reader.par_pileup_sites(regions, cfg, Vec::new, |a: &mut Vec<_>, c| {
                a.push((c.reference_sequence_id(), c.pos()));
                Ok(())
            })?
        } else {
            reader.par_pileup_windows(Some(regions), cfg, Vec::new, |a: &mut Vec<_>, _, c| {
                a.push((c.reference_sequence_id(), c.pos()));
                Ok(())
            })?
        };
        let mut v: Vec<_> = parts.into_iter().flatten().collect();
        v.sort();
        Ok(v)
    };
    for sites in [false, true] {
        let want = cols(&inside, sites)?;
        assert!(want.len() > 500);
        assert_eq!(cols(&mix, sites)?, want, "sites={sites}");
    }
    // Multi-BAM.
    let multi = MultiBamReader::new(vec![
        ParallelReader::builder(&fix.bam_path)
            .thread_pool(pool(2))
            .build()?,
        ParallelReader::builder(&fix.bam_path)
            .thread_pool(pool(2))
            .build()?,
    ])?;
    let mcols = |regions: &[Region], sites: bool| -> io::Result<Vec<usize>> {
        let parts = if sites {
            multi.par_pileup_sites(regions, cfg, Vec::new, |a: &mut Vec<_>, c| {
                a.push(c.pos());
                Ok(())
            })?
        } else {
            multi.par_pileup_windows(Some(regions), cfg, Vec::new, |a: &mut Vec<_>, _, c| {
                a.push(c.pos());
                Ok(())
            })?
        };
        let mut v: Vec<_> = parts.into_iter().flatten().collect();
        v.sort();
        Ok(v)
    };
    for sites in [false, true] {
        assert_eq!(
            mcols(&mix, sites)?,
            mcols(&inside, sites)?,
            "multi sites={sites}"
        );
    }

    // par_depth / par_depth_windows.
    assert!(reader.par_depth(&mix[1])?.is_empty());
    assert!(reader.par_depth(&mix[5])?.is_empty());
    assert_eq!(reader.par_depth(&mix[4])?.len(), 1001); // end clamped to the contig: 4000..=5000
    let dw = |regions: &[Region]| -> io::Result<Vec<u64>> {
        reader.par_depth_windows(Some(regions), |_t, d| {
            Ok(d.iter().map(|&x| u64::from(x)).sum())
        })
    };
    assert_eq!(dw(&mix)?, dw(&inside)?);

    // par_query_to_writer: skipped; only beyond-the-end regions write nothing.
    let write = |regions: &[Region]| -> io::Result<(u64, Vec<u8>)> {
        let sink = SharedSink::default();
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .threads(2)
            .build(sink.clone())?;
        pw.write_header(reader.header())?;
        let n = reader.par_query_to_writer(regions, &mut pw, |_| Ok(true))?;
        pw.try_finish()?;
        let mut data = Vec::new();
        bgzf::io::Reader::new(Cursor::new(sink.bytes())).read_to_end(&mut data)?;
        Ok((n, data))
    };
    let (n, bytes) = write(&inside)?;
    assert!(n > 10);
    assert_eq!(write(&mix)?, (n, bytes));
    assert_eq!(write(&[mix[1].clone(), mix[3].clone()])?.0, 0);

    // Still errors: an unknown contig, and a reversed region (also beyond the end).
    for bad in ["chr9:1-10", "chr1:6000-5500"] {
        let mut regions = mix.clone();
        regions.push(match bad {
            "chr1:6000-5500" => Region::new(
                "chr1",
                Position::try_from(6000).unwrap()..=Position::try_from(5500).unwrap(),
            ),
            _ => bad.parse().unwrap(),
        });
        for e in [
            reader.plan_regions(&regions).map(|_| ()),
            reader
                .par_depth_windows(Some(&regions), |_, _| Ok(()))
                .map(|_| ()),
            reader
                .par_pileup_sites(&regions, cfg, || (), |_, _| Ok(()))
                .map(|_| ()),
        ] {
            assert_eq!(
                e.expect_err(bad).kind(),
                io::ErrorKind::InvalidInput,
                "{bad}"
            );
        }
    }
    Ok(())
}

/// Collects every byte written (shared with the `ParallelWriter`).
#[derive(Clone, Default)]
struct SharedSink(Arc<std::sync::Mutex<Vec<u8>>>);

impl SharedSink {
    fn bytes(&self) -> Vec<u8> {
        self.0.lock().unwrap().clone()
    }
}

impl io::Write for SharedSink {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.0.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// B6: unindexed record-start plausibility accepts CG placeholders and zero-length ops
// ---------------------------------------------------------------------------------------------

mod b6 {
    use super::*;
    use crate::sync::{ChainStatus, chain_status, is_plausible_bam_record};

    /// A framed record: `(op code, len)` stored CIGAR words, `l_seq` bases of quality 30 (or
    /// none if `l_seq == 0`), and raw aux bytes.
    fn framed(
        name: &str,
        ref_id: i32,
        pos: i32,
        cigar: &[(u32, u32)],
        l_seq: usize,
        aux: &[u8],
    ) -> Vec<u8> {
        let mut r = Vec::new();
        r.extend(ref_id.to_le_bytes());
        r.extend(pos.to_le_bytes());
        r.push(name.len() as u8 + 1);
        r.push(60);
        r.extend(4681u16.to_le_bytes());
        r.extend((cigar.len() as u16).to_le_bytes());
        r.extend(0u16.to_le_bytes());
        r.extend((l_seq as u32).to_le_bytes());
        r.extend((-1i32).to_le_bytes());
        r.extend((-1i32).to_le_bytes());
        r.extend(0i32.to_le_bytes());
        r.extend(name.as_bytes());
        r.push(0);
        for &(code, len) in cigar {
            r.extend(((len << 4) | code).to_le_bytes());
        }
        r.extend(std::iter::repeat_n(0x12u8, l_seq.div_ceil(2)));
        r.extend(std::iter::repeat_n(30u8, l_seq));
        r.extend_from_slice(aux);
        let mut out = (r.len() as u32).to_le_bytes().to_vec();
        out.extend(r);
        out
    }

    /// `CG:B,<subtype>` aux field with `count` ops.
    fn cg_tag(subtype: u8, count: usize) -> Vec<u8> {
        let mut t = b"CGB".to_vec();
        t.push(subtype);
        t.extend((count as u32).to_le_bytes());
        for i in 0..count {
            t.extend((((i as u32 % 5 + 1) << 4) | (i as u32 % 2)).to_le_bytes());
        }
        t
    }

    fn status(records: impl Fn(usize) -> Vec<u8>) -> ChainStatus {
        let buf: Vec<u8> = (0..4).flat_map(&records).collect();
        chain_status(&buf, 0, &[100_000], false)
    }

    const S: u32 = 4;
    const M: u32 = 0;
    const D: u32 = 2;
    const N: u32 = 3;

    #[test]
    fn b6_cg_placeholders_and_zero_length_ops_are_plausible() {
        let name = |i: usize| format!("r{i}");
        // Zero-length ops, and the `0S mN` placeholder of an empty SEQ.
        let zero = |i: usize| framed(&name(i), 0, 5, &[(M, 4), (D, 0), (M, 6)], 10, &[]);
        assert_eq!(status(zero), ChainStatus::Valid);
        let empty_seq =
            |i: usize| framed(&name(i), 0, 5, &[(S, 0), (N, 1234)], 0, &cg_tag(b'I', 3));
        assert_eq!(status(empty_seq), ChainStatus::Valid);
        // Any stored CIGAR is accepted when the CG tag applies: here three `I`/`D` ops that do
        // not add up to `l_seq` (single op, two ops, many ops; `B,I` and `B,i`).
        for (cigar, sub, count) in [
            (vec![(S, 10)], b'I', 1),
            (vec![(S, 10), (N, 7)], b'I', 2),
            (vec![(S, 10), (D, 3), (D, 4), (N, 1)], b'i', 9),
            (vec![(S, 10), (M, 99), (13, 5)], b'I', 3),
        ] {
            let rec = |i: usize| framed(&name(i), 0, 5, &cigar, 10, &cg_tag(sub, count));
            assert_eq!(
                status(rec),
                ChainStatus::Valid,
                "{cigar:?} CG:B,{}",
                sub as char
            );
        }
        // ... and not otherwise: the tag must be a `B,I`/`B,i` array with at least `n_cigar_op`
        // elements, the first stored op must be `l_seq S`, and the record must be placed.
        let bad_cigar = vec![(S, 10), (M, 99), (13, 5)];
        type Case<'a> = (&'a str, Box<dyn Fn(usize) -> Vec<u8> + 'a>);
        let cases: Vec<Case<'_>> = vec![
            (
                "no CG tag",
                Box::new(|i| framed(&name(i), 0, 5, &bad_cigar, 10, &[])),
            ),
            (
                "CG:B,C",
                Box::new(|i| framed(&name(i), 0, 5, &bad_cigar, 10, &cg_tag(b'C', 3))),
            ),
            (
                "CG:B,I shorter than n_cigar_op",
                Box::new(|i| framed(&name(i), 0, 5, &bad_cigar, 10, &cg_tag(b'I', 2))),
            ),
            (
                "first op is not l_seq S",
                Box::new(|i| {
                    framed(
                        &name(i),
                        0,
                        5,
                        &[(S, 9), (M, 99), (13, 5)],
                        10,
                        &cg_tag(b'I', 3),
                    )
                }),
            ),
            (
                "unplaced (ref_id -1)",
                Box::new(|i| framed(&name(i), -1, -1, &bad_cigar, 10, &cg_tag(b'I', 3))),
            ),
            (
                "placed without position",
                Box::new(|i| framed(&name(i), 0, -1, &bad_cigar, 10, &cg_tag(b'I', 3))),
            ),
            (
                "op code above 8 without CG",
                Box::new(|i| framed(&name(i), 0, 5, &[(M, 10), (9, 3)], 10, &[])),
            ),
            (
                "query length differs without CG",
                Box::new(|i| framed(&name(i), 0, 5, &[(M, 4), (D, 0), (M, 5)], 10, &[])),
            ),
        ];
        for (what, rec) in &cases {
            assert_eq!(status(rec), ChainStatus::Invalid, "{what}");
        }
    }

    #[test]
    fn b6_random_bytes_are_never_a_valid_chain() {
        let mut rng = TestRng::new(0xB6);
        let mut valid = 0usize;
        let mut single_valid = 0usize;
        for round in 0..150_000usize {
            let n = 64 + rng.gen_range(600);
            let mut buf: Vec<u8> = (0..n).map(|_| rng.next_u64() as u8).collect();
            match round % 3 {
                // Pure random bytes.
                0 => {}
                // A plausible block size and a plausible fixed head (placed, `n_cigar_op` ops of
                // random bits), the rest random: the weakest prefix the check can be given.
                1 => {
                    let bs = 40 + rng.gen_range(n.saturating_sub(44).max(1));
                    buf[..4].copy_from_slice(&(bs as u32).to_le_bytes());
                    buf[4..8].copy_from_slice(&0i32.to_le_bytes());
                    buf[8..12].copy_from_slice(&(rng.gen_range(1000) as i32).to_le_bytes());
                    buf[12] = 3;
                    buf[16..18].copy_from_slice(&((1 + rng.gen_range(4)) as u16).to_le_bytes());
                    buf[20..24].copy_from_slice(&((1 + rng.gen_range(20)) as u32).to_le_bytes());
                    buf[24..28].copy_from_slice(&(-1i32).to_le_bytes());
                    buf[28..32].copy_from_slice(&(-1i32).to_le_bytes());
                    buf[36..39].copy_from_slice(b"ab\0");
                }
                // The same with zero-length ops (the newly accepted shape) and qualities <= 93.
                _ => {
                    let bs = 60 + rng.gen_range(n.saturating_sub(64).max(1));
                    buf[..4].copy_from_slice(&(bs as u32).to_le_bytes());
                    buf[4..8].copy_from_slice(&0i32.to_le_bytes());
                    buf[8..12].copy_from_slice(&(rng.gen_range(1000) as i32).to_le_bytes());
                    buf[12] = 3;
                    buf[16..18].copy_from_slice(&2u16.to_le_bytes());
                    buf[20..24].copy_from_slice(&4u32.to_le_bytes());
                    buf[24..28].copy_from_slice(&(-1i32).to_le_bytes());
                    buf[28..32].copy_from_slice(&(-1i32).to_le_bytes());
                    buf[36..39].copy_from_slice(b"ab\0");
                    buf[39..43].copy_from_slice(&4u32.to_le_bytes()); // 0S
                    buf[43..47]
                        .copy_from_slice(&(((rng.gen_range(5) as u32) << 4) | 3).to_le_bytes());
                }
            }
            if chain_status(&buf, 0, &[100_000], true) == ChainStatus::Valid {
                valid += 1;
            }
            if chain_status(&buf, 0, &[100_000], false) == ChainStatus::Valid {
                single_valid += 1;
            }
        }
        assert_eq!((valid, single_valid), (0, 0));
    }

    /// Records with a valid head, valid `SEQ`/`QUAL`, no aux data and CIGAR words of random bits
    /// (zero-length ops and CG-looking first ops are now legal) are practically never plausible:
    /// the query length of random ops equals `l_seq` with probability about `2^-28` per op.
    #[test]
    fn b6_random_cigars_are_not_plausible() {
        let mut rng = TestRng::new(0xC16);
        let mut accepted = 0usize;
        let total = 400_000usize;
        for _ in 0..total {
            let l_seq = 1 + rng.gen_range(12);
            let n = 1 + rng.gen_range(4);
            let cigar: Vec<(u32, u32)> = (0..n)
                .map(|_| (rng.next_u64() as u32 & 0xF, rng.next_u64() as u32 >> 4))
                .collect();
            let framed = framed("q", 0, 5, &cigar, l_seq, &[]);
            if is_plausible_bam_record(&framed[4..], &[100_000]) {
                accepted += 1;
            }
        }
        assert_eq!(accepted, 0, "{accepted} of {total}");
        // The shapes this batch newly accepts still need everything else to be right.
        let ok = framed("q", 0, 5, &[(M, 3), (D, 0), (M, 2)], 5, &[]);
        assert!(is_plausible_bam_record(&ok[4..], &[100_000]));
        let mut bad_qual = ok.clone();
        let q = bad_qual.len() - 2;
        bad_qual[q] = 200;
        assert!(!is_plausible_bam_record(&bad_qual[4..], &[100_000]));
        let bad_aux = framed("q", 0, 5, &[(M, 3), (D, 0), (M, 2)], 5, b"XXZ");
        assert!(!is_plausible_bam_record(&bad_aux[4..], &[100_000]));
        let no_cg_tag = framed("q", 0, 5, &[(S, 5), (M, 2)], 5, &cg_tag(b'C', 2));
        assert!(!is_plausible_bam_record(&no_cg_tag[4..], &[100_000]));
    }

    /// An unindexed BAM whose records all carry a zero-length op is still split at record
    /// boundaries (before, no start was plausible and it stayed one chunk), with identical
    /// records.
    #[test]
    fn b6_unindexed_bam_with_zero_length_ops_is_split_into_chunks() -> io::Result<()> {
        let header = one_contig_header(1_000_000);
        let mut rng = TestRng::new(5);
        let records: Vec<RecordBuf> = (0..6000usize)
            .map(|i| {
                let seq: Vec<u8> = (0..40).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
                let qual: Vec<u8> = (0..40).map(|_| (rng.gen_range(40) + 2) as u8).collect();
                RecordBuf::builder()
                    .set_name(format!("z{i:05}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(1 + i * 7).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar(
                        [
                            Op::new(Kind::Match, 20),
                            Op::new(Kind::Deletion, 0),
                            Op::new(Kind::Match, 20),
                        ]
                        .into_iter()
                        .collect(),
                    )
                    .set_sequence(Sequence::from(seq))
                    .set_quality_scores(QualityScores::from(qual))
                    .build()
            })
            .collect();
        let fix = TempBamFixture::create(&header, &records, false)?;
        let reader = ParallelReader::builder(&fix.bam_path)
            .allow_unindexed(true)
            .threads(3)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(20 * 1024))
            .build()?;
        let chunks = reader.plan_whole_file_chunks(&CancelToken::new())?;
        assert!(chunks.len() > 2, "{} chunks", chunks.len());
        let mut names: Vec<Vec<u8>> =
            reader.par_filter_map_records(|rec| Ok(Some(rec.name().unwrap().to_vec())))?;
        names.sort();
        let want: Vec<Vec<u8>> = (0..6000usize)
            .map(|i| format!("z{i:05}").into_bytes())
            .collect();
        assert_eq!(names, want);
        Ok(())
    }
}
