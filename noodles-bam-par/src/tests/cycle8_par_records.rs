//! Cycle 8, batch C1: `par_records()`, the rayon iterator of `ParallelReader` and `Query`.
//!
//! The fixtures and the oracle are the ones of `cycle8_query`: stock `noodles-bam` reads of the
//! whole file, and the overlap rule of stock `query` applied to a linear scan.

use super::{
    csi_loffset,
    cycle8_query::{FailAfterOpen, assert_same, oracle, small, source_bytes, stock_records},
    *,
};
use crate::ParallelReaderBuilder;
use noodles_bam::Index as BamIndex;
use rayon::prelude::*;
use std::sync::atomic::AtomicBool;

fn region(name: &str, start: usize, end: usize) -> Region {
    format!("{name}:{start}-{end}").parse().unwrap()
}

fn reader(index: Option<&Arc<BamIndex>>, threads: usize) -> ParallelReader {
    let s = small();
    let b = ParallelReaderBuilder::from_source(Arc::clone(&s.source)).threads(threads);
    match index {
        Some(index) => b.index(Arc::clone(index)),
        None => b.allow_unindexed(true),
    }
    .build()
    .unwrap()
}

fn collect_all(fast: &ParallelReader) -> io::Result<Vec<Record>> {
    fast.par_records().collect()
}

#[test]
fn par_records_collect_returns_every_record_in_file_order() {
    let s = small();
    for threads in [1, 2, 4, 12] {
        for index in [Some(&s.bai), Some(&s.csi), None] {
            let got = collect_all(&reader(index, threads)).unwrap();
            assert_same(&format!("{threads} threads"), &got, &s.all);
        }
    }
}

#[test]
fn par_records_of_the_loffset_file_returns_every_record_in_file_order() {
    let fixture = csi_loffset::fixture();
    let (_, all) = stock_records(&source_bytes(&fixture.source));
    for index in [&fixture.bai, &fixture.noodles_csi, &fixture.spec_csi] {
        let fast = ParallelReaderBuilder::from_source(Arc::clone(&fixture.source))
            .index(Arc::clone(index))
            .threads(4)
            .build()
            .unwrap();
        assert_same("loffset", &collect_all(&fast).unwrap(), &all);
    }
}

#[test]
fn par_records_returns_the_same_records_for_every_plan_target() {
    let s = small();
    for kib in [8u64, 64, 4096] {
        let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
            .index(Arc::clone(&s.bai))
            .threads(4)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(kib * 1024))
            .build()
            .unwrap();
        assert_same(&format!("{kib} KiB"), &collect_all(&fast).unwrap(), &s.all);
    }
}

#[test]
fn par_records_of_queries_equal_the_oracle_for_random_regions() {
    let s = small();
    let mut rng = TestRng::new(0xC8C1_0200);
    for threads in [1, 2, 4, 12] {
        for plan in [
            PlanConfig::default(),
            PlanConfig::default().with_target_chunk_bytes(16 * 1024),
        ] {
            for index in [&s.bai, &s.csi] {
                let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
                    .index(Arc::clone(index))
                    .threads(threads)
                    .plan_config(plan)
                    .build()
                    .unwrap();
                let mut regions: Vec<Region> =
                    vec!["chr1".parse().unwrap(), "chr2".parse().unwrap()];
                for _ in 0..15 {
                    let start = 1 + rng.gen_range(400_000);
                    regions.push(region(
                        "chr1",
                        start,
                        (start + 1 + rng.gen_range(300_000)).min(400_000),
                    ));
                }
                for r in regions {
                    let got: Vec<Record> = fast
                        .query(&r)
                        .unwrap()
                        .par_records()
                        .collect::<io::Result<_>>()
                        .unwrap();
                    assert_same(
                        &format!("{threads} threads, {r}"),
                        &got,
                        &oracle(&s.header, &s.all, &r),
                    );
                }
            }
        }
    }
}

#[test]
fn par_records_applies_the_filter_of_the_reader() {
    let s = small();
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .threads(4)
        .filter(RecordFilter::all().exclude_flags(Flags::UNMAPPED))
        .build()
        .unwrap();
    let want: Vec<Record> = s
        .all
        .iter()
        .filter(|r| !r.flags().is_unmapped())
        .cloned()
        .collect();
    assert_same("whole file", &collect_all(&fast).unwrap(), &want);

    let r: Region = "chr1".parse().unwrap();
    let want: Vec<Record> = oracle(&s.header, &s.all, &r)
        .into_iter()
        .filter(|r| !r.flags().is_unmapped())
        .collect();
    let got: Vec<Record> = fast
        .query(&r)
        .unwrap()
        .par_records()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_same("region", &got, &want);
}

#[test]
fn par_records_of_a_header_only_file_is_empty() {
    let bytes = super::cycle8_query::source_bytes(&{
        let b: Arc<dyn ReadAt> = Arc::new({
            let header = sam::Header::default();
            let mut w = Writer::new(Vec::new());
            w.write_header(&header).unwrap();
            w.into_inner().finish().unwrap()
        });
        b
    });
    let source: Arc<dyn ReadAt> = Arc::new(bytes);
    let fast = ParallelReaderBuilder::from_source(source)
        .allow_unindexed(true)
        .threads(2)
        .build()
        .unwrap();
    assert!(collect_all(&fast).unwrap().is_empty());
}

#[test]
fn par_records_of_an_empty_region_is_empty() {
    let s = small();
    let fast = reader(Some(&s.bai), 4);
    let got: Vec<Record> = fast
        .query(&"chr2".parse().unwrap())
        .unwrap()
        .par_records()
        .collect::<io::Result<_>>()
        .unwrap();
    assert!(got.is_empty());
}

#[test]
fn par_records_try_for_each_stops_early_on_an_error() {
    let fixture = csi_loffset::fixture();
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&fixture.source))
        .index(Arc::clone(&fixture.bai))
        .threads(4)
        .build()
        .unwrap();
    let total = fast.records().count();
    let seen = AtomicUsize::new(0);
    let err = fast
        .par_records()
        .try_for_each(|rec| {
            rec?;
            if seen.fetch_add(1, Ordering::SeqCst) == 5 {
                return Err(io::Error::new(io::ErrorKind::BrokenPipe, "stop"));
            }
            Ok(())
        })
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
    let seen = seen.load(Ordering::SeqCst);
    assert!(
        seen < total / 2,
        "{seen} of {total} records were read after the error"
    );
}

#[test]
fn par_records_any_stops_early() {
    let fixture = csi_loffset::fixture();
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&fixture.source))
        .index(Arc::clone(&fixture.bai))
        .threads(4)
        .build()
        .unwrap();
    let total = fast.records().count();
    let seen = AtomicUsize::new(0);
    let found = fast.par_records().any(|rec| {
        rec.unwrap();
        seen.fetch_add(1, Ordering::SeqCst) >= 3
    });
    assert!(found);
    assert!(seen.load(Ordering::SeqCst) < total / 2);
}

#[test]
fn par_records_find_any_finds_a_record_by_name() {
    let s = small();
    let fast = reader(Some(&s.bai), 4);
    let found = fast
        .par_records()
        .find_any(|rec| {
            rec.as_ref()
                .is_ok_and(|r| r.name().is_some_and(|n| n == "cg1"))
        })
        .unwrap()
        .unwrap();
    assert_eq!(found.name().unwrap().to_string(), "cg1");
}

fn corrupted(block_of: fn(usize) -> usize) -> (Arc<dyn ReadAt>, usize) {
    let s = small();
    let mut blocks = Vec::new();
    let mut at = 0;
    while at + 18 <= s.bytes.len() {
        let bsize = usize::from(u16::from_le_bytes([s.bytes[at + 16], s.bytes[at + 17]])) + 1;
        blocks.push((at, bsize));
        at += bsize;
    }
    let (start, len) = blocks[block_of(blocks.len())];
    let mut bad = s.bytes.clone();
    bad[start + len - 8] ^= 0xFF;
    (Arc::new(bad), start)
}

#[test]
fn par_records_never_hides_a_bad_crc() {
    let s = small();
    let (source, _) = corrupted(|n| n / 2);
    for threads in [1, 4] {
        for index in [Some(&s.bai), None] {
            let b = ParallelReaderBuilder::from_source(Arc::clone(&source)).threads(threads);
            let fast = match index {
                Some(i) => b.index(Arc::clone(i)),
                None => b.allow_unindexed(true),
            }
            .build()
            .unwrap();
            let err = fast
                .par_records()
                .collect::<io::Result<Vec<_>>>()
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            let items: Vec<io::Result<Record>> = fast.par_records().collect();
            let errors = items.iter().filter(|i| i.is_err()).count();
            assert!(errors >= 1);
            // The records before the damage are items too, and they are the real ones.
            let ok: Vec<&Record> = items.iter().filter_map(|i| i.as_ref().ok()).collect();
            for rec in ok {
                assert!(s.all.contains(rec));
            }
            assert!(fast.par_records().any(|r| r.is_err()));
        }
    }
}

#[test]
fn par_records_of_a_query_never_hides_a_bad_crc() {
    let s = small();
    let (source, _) = corrupted(|n| n / 2);
    let fast = ParallelReaderBuilder::from_source(source)
        .index(Arc::clone(&s.bai))
        .threads(4)
        .build()
        .unwrap();
    let r: Region = "chr1".parse().unwrap();
    let err = fast
        .query(&r)
        .unwrap()
        .par_records()
        .collect::<io::Result<Vec<_>>>()
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
}

#[test]
fn par_records_planning_error_is_the_first_item() {
    let fixture = csi_loffset::fixture();
    let log = Arc::new(FailAfterOpen {
        bytes: source_bytes(&fixture.source),
        fail: AtomicBool::new(false),
    });
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&log) as Arc<dyn ReadAt>)
        .allow_unindexed(true)
        .threads(2)
        .build()
        .unwrap();
    log.fail.store(true, Ordering::SeqCst);
    let items: Vec<io::Result<Record>> = fast.par_records().collect();
    assert_eq!(items.len(), 1);
    assert_eq!(
        items[0].as_ref().unwrap_err().kind(),
        io::ErrorKind::PermissionDenied
    );
    assert_eq!(
        fast.par_records()
            .collect::<io::Result<Vec<_>>>()
            .unwrap_err()
            .kind(),
        io::ErrorKind::PermissionDenied
    );
}

fn cancellable(token: &CancelToken, threads: usize) -> ParallelReader {
    let fixture = csi_loffset::fixture();
    ParallelReaderBuilder::from_source(Arc::clone(&fixture.source))
        .index(Arc::clone(&fixture.bai))
        .threads(threads)
        .cancel_token(token.clone())
        .build()
        .unwrap()
}

#[test]
fn par_records_cancelled_before_gives_interrupted() {
    for threads in [1, 4] {
        let token = CancelToken::new();
        let fast = cancellable(&token, threads);
        token.cancel();
        let err = fast
            .par_records()
            .collect::<io::Result<Vec<_>>>()
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::Interrupted);
        let items: Vec<io::Result<Record>> = fast.par_records().collect();
        assert!(!items.is_empty());
        assert!(items.iter().all(|i| {
            i.as_ref()
                .is_err_and(|e| e.kind() == io::ErrorKind::Interrupted)
        }));
    }
}

#[test]
fn par_records_cancelled_during_gives_interrupted_never_a_short_result() {
    let fixture = csi_loffset::fixture();
    let (_, all) = stock_records(&source_bytes(&fixture.source));
    for threads in [1, 4] {
        let token = CancelToken::new();
        let fast = cancellable(&token, threads);
        let seen = AtomicUsize::new(0);
        let result = fast
            .par_records()
            .map(|rec| {
                let rec = rec?;
                if seen.fetch_add(1, Ordering::SeqCst) == 10 {
                    token.cancel();
                }
                Ok(rec)
            })
            .collect::<io::Result<Vec<_>>>();
        assert_eq!(
            result.unwrap_err().kind(),
            io::ErrorKind::Interrupted,
            "{threads} threads"
        );
        // After a reset the same reader reads everything.
        token.reset();
        assert_same("again", &collect_all(&fast).unwrap(), &all);
    }
}

#[test]
fn par_records_of_a_query_cancelled_before_gives_interrupted() {
    let token = CancelToken::new();
    let fast = cancellable(&token, 4);
    let r = region("chr1", 100_000, 900_000);
    let q = fast.query(&r).unwrap();
    token.cancel();
    let err = q.par_records().collect::<io::Result<Vec<_>>>().unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::Interrupted);
}

#[test]
fn par_records_a_panic_in_the_closure_reaches_the_caller_and_the_reader_stays_usable() {
    let s = small();
    for threads in [1, 4] {
        let fast = reader(Some(&s.bai), threads);
        let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            fast.par_records().for_each(|rec| {
                if rec.unwrap().name().is_some_and(|n| n == "r100") {
                    panic!("boom in the closure");
                }
            });
        }));
        let payload = outcome.expect_err("the panic must reach the caller");
        assert_eq!(
            payload.downcast_ref::<&str>().copied(),
            Some("boom in the closure")
        );
        assert_same("after", &collect_all(&fast).unwrap(), &s.all);
    }
}

#[test]
fn par_records_a_panic_in_a_query_closure_reaches_the_caller() {
    let s = small();
    let fast = reader(Some(&s.bai), 4);
    let r: Region = "chr1".parse().unwrap();
    let outcome = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        fast.query(&r)
            .unwrap()
            .par_records()
            .for_each(|_| panic!("boom in a query"));
    }));
    let payload = outcome.expect_err("the panic must reach the caller");
    assert_eq!(
        payload.downcast_ref::<&str>().copied(),
        Some("boom in a query")
    );
    assert_eq!(
        fast.query(&r).unwrap().records().count(),
        oracle(&s.header, &s.all, &r).len()
    );
}

#[test]
fn par_records_not_driven_and_dropped_reads_nothing() {
    let s = small();
    let fast = reader(Some(&s.bai), 4);
    let it = fast.par_records();
    drop(it);
    assert_same("after", &collect_all(&fast).unwrap(), &s.all);
}

fn pool_named(prefix: &'static str, threads: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .thread_name(move |i| format!("{prefix}-{i}"))
            .build()
            .unwrap(),
    )
}

fn thread_prefix() -> String {
    std::thread::current().name().unwrap_or("").to_string()
}

#[test]
fn par_records_runs_on_the_pool_of_the_reader_from_any_context() {
    let s = small();
    let own = pool_named("own-pool", 3);
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .thread_pool(Arc::clone(&own))
        .build()
        .unwrap();
    let other = pool_named("other-pool", 2);

    let run = |label: &str| {
        let names: Vec<String> = fast
            .par_records()
            .map(|rec| rec.map(|_| thread_prefix()))
            .collect::<io::Result<_>>()
            .unwrap();
        assert_eq!(names.len(), s.all.len(), "{label}");
        assert!(
            names.iter().all(|n| n.starts_with("own-pool-")),
            "{label}: {:?}",
            names.iter().collect::<std::collections::BTreeSet<_>>()
        );
    };
    run("no pool");
    other.install(|| run("inside another pool"));
    own.install(|| run("inside its own pool"));
}

#[test]
fn par_records_of_a_query_runs_on_the_pool_of_the_reader_from_another_pool() {
    let s = small();
    let own = pool_named("own-q", 3);
    let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .thread_pool(Arc::clone(&own))
        .build()
        .unwrap();
    let other = pool_named("other-q", 2);
    let r: Region = "chr1".parse().unwrap();
    let names: Vec<String> = other.install(|| {
        fast.query(&r)
            .unwrap()
            .par_records()
            .map(|rec| rec.map(|_| thread_prefix()))
            .collect::<io::Result<_>>()
            .unwrap()
    });
    assert!(!names.is_empty());
    assert!(names.iter().all(|n| n.starts_with("own-q-")));
}

#[test]
fn par_records_works_on_the_global_pool_and_a_shared_pool() {
    let s = small();
    let global = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .build()
        .unwrap();
    assert_same("global", &collect_all(&global).unwrap(), &s.all);

    let pool = pool_named("shared", 3);
    for _ in 0..2 {
        let fast = ParallelReaderBuilder::from_source(Arc::clone(&s.source))
            .index(Arc::clone(&s.bai))
            .thread_pool(Arc::clone(&pool))
            .build()
            .unwrap();
        assert_same("shared", &collect_all(&fast).unwrap(), &s.all);
    }
}

#[test]
fn par_records_debug_names_the_type() {
    let s = small();
    let fast = reader(Some(&s.bai), 1);
    assert!(format!("{:?}", fast.par_records()).starts_with("ParRecords"));
}

#[test]
fn par_records_chained_with_filter_and_map_keeps_file_order() {
    let s = small();
    let fast = reader(Some(&s.bai), 4);
    let got: Vec<String> = fast
        .par_records()
        .map(|rec| rec.map(|r| r.name().map(|n| n.to_string()).unwrap_or_default()))
        .filter(|name| name.as_ref().map_or(true, |n| n.starts_with('r')))
        .collect::<io::Result<_>>()
        .unwrap();
    let want: Vec<String> = s
        .all
        .iter()
        .filter_map(|r| r.name().map(|n| n.to_string()))
        .filter(|n| n.starts_with('r'))
        .collect();
    assert_eq!(got, want);
}
