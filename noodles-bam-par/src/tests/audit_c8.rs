//! Audit round on the Cycle 8 pull pipeline (`ParallelRawRecords`, `Query`, `ParRecords`,
//! `StreamReader` cancellation). Every test here failed on the code it was written against;
//! expected values come from stock `noodles-bam` or the spec.

use super::cycle8_query::{assert_same, bgzf_blocks, oracle, small};
use super::*;
use crate::ParallelReaderBuilder;

type Stream = StreamReader<Cursor<Vec<u8>>>;

fn stream_of(bytes: &[u8], token: &CancelToken, batch_blocks: usize, read_ahead: usize) -> Stream {
    StreamReader::builder()
        .threads(2)
        .cancel_token(token.clone())
        .batch_blocks(batch_blocks)
        .read_ahead_batches(read_ahead)
        .build(Cursor::new(bytes.to_vec()))
        .unwrap()
}

/// The small file with the CRC32 of its final (empty, EOF) BGZF block damaged.
fn small_with_bad_eof_crc() -> Vec<u8> {
    let s = small();
    let blocks = bgzf_blocks(&s.bytes);
    let (start, len) = *blocks.last().unwrap();
    assert_eq!(len, 28, "the last block is the BGZF EOF marker");
    let mut bad = s.bytes.clone();
    bad[start + len - 8] ^= 0xFF;
    bad
}

#[test]
fn stock_reports_a_bad_crc_of_the_empty_eof_block() {
    // The oracle for the next test: stock `noodles-bam` fails when it reads past the last record
    // of a file whose EOF block has a bad CRC32.
    let bad = small_with_bad_eof_crc();
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(&bad));
    reader.read_header().unwrap();
    let mut rec = Record::default();
    let mut n = 0;
    let err = loop {
        match reader.read_record(&mut rec) {
            Ok(0) => panic!("stock accepted the bad EOF block after {n} records"),
            Ok(_) => n += 1,
            Err(e) => break e,
        }
    };
    assert_eq!(n, small().all.len());
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn stream_reader_without_a_cancel_reports_the_bad_crc_of_the_eof_block() {
    // The precondition of the next test: the same file, the same shapes, no cancel.
    let s = small();
    let bad = small_with_bad_eof_crc();
    for (batch_blocks, read_ahead) in [(1, 64), (3, 64)] {
        let token = CancelToken::new();
        let mut sr = stream_of(&bad, &token, batch_blocks, read_ahead);
        let mut n = 0;
        let err = sr
            .for_each_record(|_| {
                n += 1;
                Ok(())
            })
            .unwrap_err();
        assert_eq!(n, s.all.len());
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    }
}

/// Classifies the two calls around a cancel and a reset: the damage of the file must be reported
/// exactly once (`InvalidData`), either by the cancelled call or by the call after the reset, and
/// the cancelled call may otherwise only be `Interrupted`.
fn damage_reported_once(
    label: &str,
    cancelled: io::Result<usize>,
    after: io::Result<usize>,
) -> Option<String> {
    let kind = |r: &io::Result<usize>| match r {
        Ok(n) => format!("Ok({n})"),
        Err(e) => format!("{:?}", e.kind()),
    };
    let (c, a) = (kind(&cancelled), kind(&after));
    let ok = matches!(
        (c.as_str(), a.as_str()),
        ("Interrupted", "InvalidData") | ("InvalidData", "Ok(0)")
    );
    (!ok).then(|| {
        format!("{label}: cancelled call {c}, call after the reset {a}; want Interrupted then InvalidData, or InvalidData then Ok(0)")
    })
}

#[test]
fn a_cancel_after_the_last_record_never_hides_a_bad_crc_in_the_eof_block() {
    // Without a cancel the call after the last record is an `InvalidData` error (CRC32 of the EOF
    // block, see the tests above). With a cancel and a reader that has already read the whole
    // file ahead, the EOF block is an in-flight empty batch that was taken for "nothing left", so
    // the damaged file ended cleanly, also after `CancelToken::reset`.
    let s = small();
    let bad = small_with_bad_eof_crc();
    let mut failures = Vec::new();
    for (batch_blocks, read_ahead) in [(1, 64), (3, 64)] {
        let label = format!("shape {batch_blocks}/{read_ahead}");
        // read_record, cancelled between the last record and the call that finds the end.
        let token = CancelToken::new();
        let mut sr = stream_of(&bad, &token, batch_blocks, read_ahead);
        let mut rec = Record::default();
        for _ in 0..s.all.len() {
            assert!(sr.read_record(&mut rec).unwrap() != 0, "{label}");
        }
        token.cancel();
        let cancelled = sr.read_record(&mut rec);
        token.reset();
        let after = sr.read_record(&mut rec);
        failures.extend(damage_reported_once(
            &format!("{label} read_record"),
            cancelled,
            after,
        ));

        // for_each_record, cancelled by the callback of the last record.
        let token = CancelToken::new();
        let mut sr = stream_of(&bad, &token, batch_blocks, read_ahead);
        let mut n = 0;
        let cancelled = sr.for_each_record(|_| {
            n += 1;
            if n == s.all.len() {
                token.cancel();
            }
            Ok(())
        });
        token.reset();
        let after = sr.for_each_record(|_| Ok(()));
        failures.extend(damage_reported_once(
            &format!("{label} for_each_record"),
            cancelled.map(|()| 0),
            after.map(|()| 0),
        ));
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn a_cancel_after_the_last_record_of_an_intact_file_is_still_a_clean_end_with_the_eof_block_in_flight()
 {
    // The documented promise that the check above must not break.
    let s = small();
    for (batch_blocks, read_ahead) in [(1, 64), (3, 64)] {
        let token = CancelToken::new();
        let mut sr = stream_of(&s.bytes, &token, batch_blocks, read_ahead);
        let mut rec = Record::default();
        for _ in 0..s.all.len() {
            assert!(sr.read_record(&mut rec).unwrap() != 0);
        }
        token.cancel();
        assert_eq!(
            sr.read_record(&mut rec).unwrap(),
            0,
            "{batch_blocks}/{read_ahead}"
        );
        token.reset();
        assert_eq!(
            sr.read_record(&mut rec).unwrap(),
            0,
            "{batch_blocks}/{read_ahead}"
        );
    }
}

#[test]
fn the_eof_block_check_of_a_cancelled_stream_reader_works_inside_a_worker_of_its_own_one_thread_pool()
 {
    // The wait for the empty batches must keep executing pool work on a worker of the pool that
    // inflates them, or it would wait for a job that needs its own thread.
    let s = small();
    let bad = small_with_bad_eof_crc();
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap(),
    );
    let outcome = pool.install(|| {
        let token = CancelToken::new();
        let mut sr = StreamReader::builder()
            .thread_pool(Arc::clone(&pool))
            .cancel_token(token.clone())
            .batch_blocks(1)
            .read_ahead_batches(64)
            .build(Cursor::new(bad.clone()))
            .unwrap();
        let mut rec = Record::default();
        for _ in 0..s.all.len() {
            assert!(sr.read_record(&mut rec).unwrap() != 0);
        }
        token.cancel();
        let cancelled = sr.read_record(&mut rec);
        token.reset();
        (cancelled, sr.read_record(&mut rec))
    });
    assert_eq!(
        damage_reported_once("one-thread pool", outcome.0, outcome.1),
        None
    );
}

#[test]
fn a_cancel_racing_the_first_read_of_a_stream_reader_never_gives_a_clean_end() {
    // Gap coverage for the pattern fixed in `ParallelRawRecords::refill`: `advance` is safe
    // because a reader that has not seen the end of the source answers `Interrupted`.
    use std::sync::atomic::AtomicBool;
    let s = small();
    let mut rng = TestRng::new(0xA0D1_7006);
    let token = CancelToken::new();
    let stop = AtomicBool::new(false);
    let ready = AtomicUsize::new(0);
    let ack = AtomicUsize::new(0);
    let delay = AtomicUsize::new(0);
    let mut clean_ends = 0;
    std::thread::scope(|sc| {
        sc.spawn(|| {
            let mut seen = 0;
            while !stop.load(Ordering::SeqCst) {
                let g = ready.load(Ordering::SeqCst);
                if g == seen {
                    std::hint::spin_loop();
                    continue;
                }
                seen = g;
                ack.store(g, Ordering::SeqCst);
                for _ in 0..delay.load(Ordering::SeqCst) {
                    std::hint::spin_loop();
                }
                token.cancel();
            }
        });
        for attempt in 1..=3_000usize {
            token.reset();
            let mut sr = stream_of(&s.bytes, &token, 3, 2);
            delay.store(rng.gen_range([4, 30, 300][attempt % 3]), Ordering::SeqCst);
            ready.store(attempt, Ordering::SeqCst);
            while ack.load(Ordering::SeqCst) != attempt {
                std::hint::spin_loop();
            }
            if sr.read_record(&mut Record::default()).is_ok_and(|n| n == 0) {
                clean_ends += 1;
            }
            drop(sr);
            while !token.is_cancelled() {
                std::hint::spin_loop();
            }
        }
        stop.store(true, Ordering::SeqCst);
    });
    assert_eq!(clean_ends, 0);
}

// ---------------------------------------------------------------------------------------------
// Gap coverage: these pass on the current code (see the report of the audit)
// ---------------------------------------------------------------------------------------------

fn whole_regions() -> Vec<Region> {
    vec![
        "chr1".parse().unwrap(),
        "chr2".parse().unwrap(),
        "chr3".parse().unwrap(),
    ]
}

#[test]
fn whole_contig_query_with_tiny_pieces_and_parts_equals_a_linear_scan() {
    let s = small();
    for (label, index) in [("bai", &s.bai), ("csi", &s.csi)] {
        for threads in [1, 2, 12] {
            let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
                .index(Arc::clone(index))
                .threads(threads)
                .build()
                .unwrap();
            for r in whole_regions() {
                let want = oracle(&s.header, &s.all, &r);
                for piece in [700u64, 4_000, 20_000, 1 << 30] {
                    for first in [1usize, 300, 5_000] {
                        let mut it = fast.query(&r).unwrap().raw_records();
                        it.set_piece_bytes(piece);
                        it.set_first_part_bytes(first);
                        let got: Vec<Record> =
                            it.map(|x| x.unwrap().to_bam_record().unwrap()).collect();
                        assert_same(
                            &format!("{label} t{threads} {r} piece {piece} first {first}"),
                            &got,
                            &want,
                        );
                    }
                }
            }
        }
    }
}

#[test]
fn a_cancel_from_another_thread_gives_an_exact_prefix_then_interrupted_or_the_whole_result() {
    use std::sync::atomic::AtomicUsize;
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want = oracle(&s.header, &s.all, &r);
    let mut rng = TestRng::new(0xA0D1_7001);
    for threads in [0usize, 1, 2, 12] {
        let token = CancelToken::new();
        let mut b = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
            .index(Arc::clone(&s.bai))
            .cancel_token(token.clone());
        if threads > 0 {
            b = b.threads(threads);
        }
        let fast = b.build().unwrap();
        for round in 0..300 {
            token.reset();
            let k = rng.gen_range(want.len());
            let first = [1usize, 200, 4000][rng.gen_range(3)];
            let pulled = AtomicUsize::new(0);
            let mut it = fast.query(&r).unwrap().raw_records();
            it.set_first_part_bytes(first);
            let mut got = Vec::new();
            let mut err = None;
            std::thread::scope(|sc| {
                sc.spawn(|| {
                    while pulled.load(Ordering::SeqCst) < k {
                        std::thread::yield_now();
                    }
                    token.cancel();
                });
                loop {
                    match it.next() {
                        Some(Ok(rec)) => {
                            got.push(rec.to_bam_record().unwrap());
                            pulled.fetch_add(1, Ordering::SeqCst);
                        }
                        Some(Err(e)) => {
                            err = Some(e);
                            // let the canceller finish if it has not yet
                            pulled.store(usize::MAX / 2, Ordering::SeqCst);
                            break;
                        }
                        None => {
                            pulled.store(usize::MAX / 2, Ordering::SeqCst);
                            break;
                        }
                    }
                }
            });
            let ctx = format!("threads {threads} round {round} k {k} first {first}");
            assert_same(&ctx, &got, &want[..got.len()]);
            match err {
                Some(e) => assert_eq!(e.kind(), io::ErrorKind::Interrupted, "{ctx}"),
                None => assert_eq!(got.len(), want.len(), "{ctx}: silent short end"),
            }
            assert!(it.next().is_none(), "{ctx}");
            drop(it);
            token.reset();
            let all = query_all(&fast, &r);
            assert_same(&format!("{ctx} after reset"), &all, &want);
        }
    }
}

fn query_all(fast: &ParallelReader, r: &Region) -> Vec<Record> {
    fast.query(r)
        .unwrap()
        .records()
        .collect::<io::Result<_>>()
        .unwrap()
}

#[test]
fn par_records_cancelled_from_inside_never_gives_a_short_result_without_an_error() {
    use rayon::prelude::*;
    use std::sync::atomic::AtomicUsize;
    let s = small();
    let mut rng = TestRng::new(0xA0D1_7002);
    let r: Region = "chr1".parse().unwrap();
    let want_q = oracle(&s.header, &s.all, &r);
    for threads in [0usize, 1, 2, 12] {
        let token = CancelToken::new();
        let mut b = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
            .index(Arc::clone(&s.bai))
            .cancel_token(token.clone());
        if threads > 0 {
            b = b.threads(threads);
        }
        let fast = b.build().unwrap();
        for round in 0..200 {
            token.reset();
            let whole = round % 2 == 0;
            let want: &[Record] = if whole { &s.all } else { &want_q };
            let k = rng.gen_range(want.len());
            let seen = AtomicUsize::new(0);
            let res: io::Result<Vec<Record>> = {
                let it = if whole {
                    fast.par_records()
                } else {
                    fast.query(&r).unwrap().par_records()
                };
                it.inspect(|_| {
                    if seen.fetch_add(1, Ordering::SeqCst) == k {
                        token.cancel();
                    }
                })
                .collect()
            };
            let ctx = format!("threads {threads} round {round} whole {whole} k {k}");
            match res {
                Ok(v) => assert_same(&ctx, &v, want),
                Err(e) => assert_eq!(e.kind(), io::ErrorKind::Interrupted, "{ctx}"),
            }
        }
    }
}

// ---------------------------------------------------------------------------------------------
// query_unmapped with filters, over a tail of many chunks
// ---------------------------------------------------------------------------------------------

struct Tail {
    bytes: Vec<u8>,
    bai: Arc<noodles_bam::Index>,
    stock_bai: bai::Index,
}

fn tail_fixture() -> &'static Tail {
    use std::sync::OnceLock;
    static T: OnceLock<Tail> = OnceLock::new();
    T.get_or_init(|| {
        let header = sam::Header::builder()
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(NonZero::new(2_000_000).unwrap()),
            )
            .add_reference_sequence(
                "chr2",
                Map::<ReferenceSequence>::new(NonZero::new(1_000_000).unwrap()),
            )
            .build();
        let mut rng = TestRng::new(0xA0D1_7003);
        let flag_pool: [u16; 10] = [
            0x4,
            0x4 | 0x1,
            0x4 | 0x1 | 0x8,
            0x4 | 0x100,
            0x4 | 0x200,
            0x4 | 0x400,
            0x4 | 0x800,
            0x4 | 0x1 | 0x40,
            0x4 | 0x1 | 0x80 | 0x8,
            0x4 | 0x200 | 0x400,
        ];
        let mut recs: Vec<RecordBuf> = Vec::new();
        // Mapped and placed-unmapped reads on both contigs (the placed unmapped ones on chr2
        // come after the first mapped read of the last contig, so stock returns them).
        for (tid, n) in [(0usize, 300usize), (1, 300)] {
            for i in 0..n {
                let start = 1 + i * 150 + rng.gen_range(100);
                let name = format!("m{tid}_{i}");
                let mut b = RecordBuf::builder()
                    .set_name(name)
                    .set_reference_sequence_id(tid)
                    .set_alignment_start(Position::try_from(start).unwrap());
                if i % 7 == 3 {
                    b = b.set_flags(Flags::from_bits_truncate(
                        flag_pool[rng.gen_range(flag_pool.len())],
                    ));
                } else {
                    let seq: Vec<u8> = (0..100).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
                    b = b
                        .set_flags(Flags::from_bits_truncate(
                            [0u16, 1, 0x100, 0x400, 0x2 | 0x1][rng.gen_range(5)],
                        ))
                        .set_mapping_quality(
                            MappingQuality::try_from(rng.gen_range(61) as u8).unwrap(),
                        )
                        .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
                        .set_sequence(Sequence::from(seq))
                        .set_quality_scores(QualityScores::from(
                            (0..100)
                                .map(|_| 2 + rng.gen_range(40) as u8)
                                .collect::<Vec<_>>(),
                        ));
                }
                recs.push(b.build());
            }
        }
        // chr1 reads come first, then chr2: sort by (tid, start).
        recs.sort_by_key(|r| {
            (
                r.reference_sequence_id().unwrap(),
                usize::from(r.alignment_start().unwrap()),
            )
        });
        // The unplaced tail: many reads of random content so that it is several chunks long.
        for i in 0..9000 {
            let seq: Vec<u8> = (0..150).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
            let qual: Vec<u8> = (0..150).map(|_| 2 + rng.gen_range(40) as u8).collect();
            let flags = flag_pool[rng.gen_range(flag_pool.len())];
            recs.push(
                RecordBuf::builder()
                    .set_name(format!("u{i}"))
                    .set_flags(Flags::from_bits_truncate(flags))
                    .set_mapping_quality(MappingQuality::try_from(rng.gen_range(61) as u8).unwrap())
                    .set_sequence(Sequence::from(seq))
                    .set_quality_scores(QualityScores::from(qual))
                    .build(),
            );
        }
        let mut writer = Writer::new(Vec::new());
        writer.write_header(&header).unwrap();
        for rec in &recs {
            writer.write_alignment_record(&header, rec).unwrap();
        }
        let bytes = writer.into_inner().finish().unwrap();
        let stock_bai = build_bai_index(Cursor::new(&bytes)).unwrap();
        Tail {
            bytes,
            bai: Arc::new(noodles_bam::Index::Bai(stock_bai.clone())),
            stock_bai,
        }
    })
}

/// A filter and the naive rule it stands for.
type FlagRule = (&'static str, RecordFilter, fn(&Record) -> bool);

fn flag_filters() -> Vec<FlagRule> {
    vec![
        ("all", RecordFilter::all(), |_| true),
        (
            "exclude duplicates",
            RecordFilter::all().exclude_flags(Flags::DUPLICATE),
            |r| !r.flags().is_duplicate(),
        ),
        (
            "require paired",
            RecordFilter::all().include_flags(Flags::SEGMENTED),
            |r| r.flags().is_segmented(),
        ),
        (
            "require paired and mate unmapped, exclude secondary",
            RecordFilter::all()
                .include_flags(Flags::SEGMENTED | Flags::MATE_UNMAPPED)
                .exclude_flags(Flags::SECONDARY),
            |r| {
                r.flags().is_segmented()
                    && r.flags().is_mate_unmapped()
                    && !r.flags().is_secondary()
            },
        ),
        ("min mapq 30", RecordFilter::all().min_mapq(30), |r| {
            r.mapping_quality().is_some_and(|q| u8::from(q) >= 30)
        }),
    ]
}

#[test]
fn query_unmapped_with_flag_filters_equals_stock_then_the_filter_over_many_tail_chunks() {
    let t = tail_fixture();
    let mut stock = noodles_bam::io::Reader::new(Cursor::new(&t.bytes));
    stock.read_header().unwrap();
    let all_unmapped: Vec<Record> = stock
        .query_unmapped(&t.stock_bai)
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert!(all_unmapped.len() > 9000);
    let source: Arc<dyn ReadAt> = Arc::new(t.bytes.clone());
    for (label, filter, rule) in flag_filters() {
        let want: Vec<Record> = all_unmapped.iter().filter(|r| rule(r)).cloned().collect();
        for threads in [1usize, 2, 12] {
            let fast = ParallelReaderBuilder::from_source(Arc::clone(&source))
                .index(Arc::clone(&t.bai))
                .threads(threads)
                .filter(filter)
                .build()
                .unwrap();
            let got: Vec<Record> = fast
                .query_unmapped()
                .unwrap()
                .collect::<io::Result<_>>()
                .unwrap();
            assert_same(&format!("{label}, {threads} threads"), &got, &want);
        }
    }
}

#[test]
fn damage_after_the_eof_block_is_not_a_clean_end_under_cancel() {
    let s = small();
    for garbage in [
        vec![0x1fu8, 0x8b, 0x08],
        vec![0u8; 40],
        vec![
            0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff, 6, 0, 0x42, 0x43, 2, 0, 0x1b, 0, 3, 0, 0,
            0, 0, 0, 0, 0, 0, 0xFF,
        ],
    ] {
        let mut bytes = s.bytes.clone();
        bytes.extend_from_slice(&garbage);
        // Without a cancel the damage is an error after the last record.
        let token = CancelToken::new();
        let mut sr = stream_of(&bytes, &token, 1, 64);
        let mut rec = Record::default();
        for _ in 0..s.all.len() {
            assert!(sr.read_record(&mut rec).unwrap() != 0);
        }
        let err = sr.read_record(&mut rec);
        assert!(
            err.is_err(),
            "garbage {} bytes: uncancelled gives {err:?}",
            garbage.len()
        );
        let token = CancelToken::new();
        let mut sr = stream_of(&bytes, &token, 1, 64);
        for _ in 0..s.all.len() {
            assert!(sr.read_record(&mut rec).unwrap() != 0);
        }
        token.cancel();
        let got = sr.read_record(&mut rec);
        assert!(
            got.is_err(),
            "garbage {} bytes: cancelled gives {got:?}",
            garbage.len()
        );
    }
}

#[test]
fn whole_contig_query_over_noodles_built_indexes_equals_stock() {
    use noodles_bam::index::{Format, Indexer as BamIdx};
    let s = small();
    let bai_idx = build_bai_index(Cursor::new(&s.bytes)).unwrap();
    // The same, as a CSI built by the noodles-bam indexer.
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(&s.bytes));
    let header = reader.read_header().unwrap();
    let mut csi_indexer = BamIdx::builder().set_format(Format::Csi).build().unwrap();
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut rec = Record::default();
    while reader.read_record(&mut rec).unwrap() != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let ctx = match (
            rec.reference_sequence_id().transpose().unwrap(),
            rec.alignment_start().transpose().unwrap(),
            rec.alignment_end().transpose().unwrap(),
        ) {
            (Some(id), Some(start), Some(end)) => {
                Some((id, start, end, !rec.flags().is_unmapped()))
            }
            _ => None,
        };
        csi_indexer
            .add_record(ctx, Chunk::new(chunk_start, chunk_end))
            .unwrap();
        chunk_start = chunk_end;
    }
    let csi_idx = csi_indexer.build(header.reference_sequences().len());
    let mut stock = noodles_bam::io::Reader::new(Cursor::new(&s.bytes));
    stock.read_header().unwrap();
    for (label, index) in [
        ("bai", noodles_bam::Index::Bai(bai_idx.clone())),
        ("csi", csi_idx),
    ] {
        let index = Arc::new(index);
        for r in whole_regions() {
            let want: Vec<Record> = match &*index {
                noodles_bam::Index::Bai(i) => stock
                    .query(&s.header, i, &r)
                    .unwrap()
                    .records()
                    .collect::<io::Result<_>>()
                    .unwrap(),
                noodles_bam::Index::Csi(i) => stock
                    .query(&s.header, i, &r)
                    .unwrap()
                    .records()
                    .collect::<io::Result<_>>()
                    .unwrap(),
            };
            for threads in [1usize, 2, 12] {
                let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
                    .index(Arc::clone(&index))
                    .threads(threads)
                    .build()
                    .unwrap();
                let got = query_all(&fast, &r);
                assert_same(&format!("{label} {r} {threads} threads"), &got, &want);
            }
        }
    }
}

/// Runs `attempts` first pulls of `region` while another thread cancels after about `spins`
/// spin-loop iterations, started together with the pull. Returns how many ended cleanly (`None`)
/// and how many gave an error that was not `Interrupted`.
fn race_first_pull(
    fast: &ParallelReader,
    token: &CancelToken,
    region: &Region,
    spins: usize,
    attempts: u64,
    rng: &mut TestRng,
) -> (usize, usize) {
    use std::sync::atomic::{AtomicBool, AtomicU64};
    let ready = AtomicU64::new(0);
    let ack = AtomicU64::new(0);
    let delay = AtomicU64::new(0);
    let quit = AtomicBool::new(false);
    let (mut clean_ends, mut bad_kinds) = (0usize, 0usize);
    std::thread::scope(|sc| {
        sc.spawn(|| {
            let mut seen = 0;
            while !quit.load(Ordering::SeqCst) {
                let g = ready.load(Ordering::SeqCst);
                if g == seen {
                    std::hint::spin_loop();
                    continue;
                }
                seen = g;
                ack.store(g, Ordering::SeqCst);
                for _ in 0..delay.load(Ordering::SeqCst) {
                    std::hint::spin_loop();
                }
                token.cancel();
            }
        });
        for attempt in 1..=attempts {
            token.reset();
            let mut it = fast.query(region).unwrap().records();
            delay.store(rng.gen_range(spins) as u64, Ordering::SeqCst);
            ready.store(attempt, Ordering::SeqCst);
            while ack.load(Ordering::SeqCst) != attempt {
                std::hint::spin_loop();
            }
            match it.next() {
                None => clean_ends += 1,
                Some(Ok(_)) => {}
                Some(Err(e)) => bad_kinds += usize::from(e.kind() != io::ErrorKind::Interrupted),
            }
            drop(it);
            // The canceller cancels once per attempt: wait for it before the next reset.
            while !token.is_cancelled() {
                std::hint::spin_loop();
            }
        }
        quit.store(true, Ordering::SeqCst);
    });
    (clean_ends, bad_kinds)
}

#[test]
fn a_cancel_racing_the_first_pull_never_gives_a_clean_end() {
    // The first pull of a non-empty query must return a record or `Interrupted`. `refill` checks
    // the token, then `fill_inflight` checks it again and dispatches nothing if the cancel landed
    // in between, and `refill` then reports "no more records" (`Ok(false)`) for a query that has
    // not read a single record.
    let s = small();
    let r: Region = "chr3".parse().unwrap();
    let mut rng = TestRng::new(0xA0D1_7004);
    let mut failures = Vec::new();
    for threads in [0usize, 1, 12] {
        let token = CancelToken::new();
        let mut b = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
            .index(Arc::clone(&s.bai))
            .cancel_token(token.clone());
        if threads > 0 {
            b = b.threads(threads);
        }
        let fast = b.build().unwrap();
        let (mut clean, mut bad, mut total) = (0, 0, 0);
        for spins in [2usize, 4, 8, 16, 32, 100, 300, 1_000, 3_000] {
            let (c, k) = race_first_pull(&fast, &token, &r, spins, 1_500, &mut rng);
            clean += c;
            bad += k;
            total += 1_500;
        }
        if clean + bad != 0 {
            failures.push(format!(
                "{threads} threads (0 = global pool): {clean} clean ends (None) and {bad} errors \
                 that are not Interrupted in {total} first pulls"
            ));
        }
    }
    assert!(failures.is_empty(), "{failures:#?}");
}

#[test]
fn a_cancel_pulse_never_gives_a_silent_short_result() {
    use std::sync::atomic::{AtomicBool, AtomicU64};
    let s = small();
    let r: Region = "chr1".parse().unwrap();
    let want_q = oracle(&s.header, &s.all, &r);
    let mut rng = TestRng::new(0xA0D1_7005);
    for threads in [0usize, 1, 2, 12] {
        let token = CancelToken::new();
        let mut b = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
            .index(Arc::clone(&s.bai))
            .cancel_token(token.clone());
        if threads > 0 {
            b = b.threads(threads);
        }
        let fast = b.build().unwrap();
        let ready = AtomicU64::new(0);
        let ack = AtomicU64::new(0);
        let delay = AtomicU64::new(0);
        let quit = AtomicBool::new(false);
        let done = AtomicU64::new(0);
        let mut bad = Vec::new();
        std::thread::scope(|sc| {
            sc.spawn(|| {
                let mut seen = 0;
                while !quit.load(Ordering::SeqCst) {
                    let g = ready.load(Ordering::SeqCst);
                    if g == seen {
                        std::hint::spin_loop();
                        continue;
                    }
                    seen = g;
                    ack.store(g, Ordering::SeqCst);
                    for _ in 0..delay.load(Ordering::SeqCst) {
                        std::hint::spin_loop();
                    }
                    token.cancel();
                    token.reset();
                    done.store(g, Ordering::SeqCst);
                }
            });
            for attempt in 1..=4000u64 {
                let kind = attempt % 3;
                let spins = [4usize, 16, 64, 300, 3000][rng.gen_range(5)];
                let first = [1usize, 500, 20000][rng.gen_range(3)];
                delay.store(rng.gen_range(spins) as u64, Ordering::SeqCst);
                let mut it = match kind {
                    0 => fast.query(&r).unwrap().raw_records(),
                    1 => {
                        let mut it = fast.query(&r).unwrap().raw_records();
                        it.set_first_part_bytes(first);
                        it
                    }
                    _ => fast.raw_records().unwrap(),
                };
                let want: Vec<Record> = if kind == 2 {
                    s.all.clone()
                } else {
                    want_q.clone()
                };
                ready.store(attempt, Ordering::SeqCst);
                while ack.load(Ordering::SeqCst) != attempt {
                    std::hint::spin_loop();
                }
                let mut got = Vec::new();
                let mut err = None;
                for item in it.by_ref() {
                    match item {
                        Ok(rec) => got.push(rec.to_bam_record().unwrap()),
                        Err(e) => {
                            err = Some(e);
                            break;
                        }
                    }
                }
                let extra = it.next().is_some();
                while done.load(Ordering::SeqCst) != attempt {
                    std::hint::spin_loop();
                }
                let ctx = format!("threads {threads} attempt {attempt} kind {kind} first {first}");
                match &err {
                    Some(e) if e.kind() == io::ErrorKind::Interrupted => {
                        if got != want[..got.len()] {
                            bad.push(format!("{ctx}: prefix is not exact"));
                        }
                    }
                    Some(e) => bad.push(format!("{ctx}: unexpected error {e}")),
                    None => {
                        if got != want {
                            bad.push(format!(
                                "{ctx}: silent short result {} of {}",
                                got.len(),
                                want.len()
                            ));
                        }
                    }
                }
                if extra {
                    bad.push(format!("{ctx}: item after the end"));
                }
            }
            quit.store(true, Ordering::SeqCst);
        });
        assert!(bad.is_empty(), "{:#?}", &bad[..bad.len().min(10)]);
    }
}
