//! Cycle 8, batch C2: a BAM without an index opens, and every call that needs an index returns
//! `NotFound` that says what to do.
//!
//! The readers under test are built four ways (a path, an open file, a custom source and a path
//! whose index is ignored). A damaged index, an unreadable index and `MultiBamReader` are checked
//! separately. The whole-file scans of an unindexed reader return the stock records.

use super::cycle8_query::{assert_same, small};
use super::*;
use crate::ParallelReaderBuilder;
use rayon::iter::ParallelIterator;

static DIR_COUNTER: AtomicUsize = AtomicUsize::new(0);

/// A fresh directory for one test.
fn temp_dir() -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "noodles_bam_par_c8c2_open_{}_{}",
        std::process::id(),
        DIR_COUNTER.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&dir).unwrap();
    dir
}

/// A BAM without an index and a copy of it with a `.bai` next to it.
struct Files {
    dir: PathBuf,
    plain: PathBuf,
    indexed: PathBuf,
}

impl Files {
    fn new() -> Self {
        let s = small();
        let dir = temp_dir();
        let plain = dir.join("plain.bam");
        fs::write(&plain, &s.bytes).unwrap();
        let indexed = dir.join("indexed.bam");
        fs::write(&indexed, &s.bytes).unwrap();
        let mut bai_bytes = Vec::new();
        noodles_bam::bai::io::Writer::new(&mut bai_bytes)
            .write_index(&s.stock_bai)
            .unwrap();
        fs::write(dir.join("indexed.bam.bai"), bai_bytes).unwrap();
        Self {
            dir,
            plain,
            indexed,
        }
    }
}

impl Drop for Files {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

/// The readers without an index, by how they were opened.
fn unindexed_readers(files: &Files) -> Vec<(&'static str, ParallelReader)> {
    let s = small();
    vec![
        ("path", ParallelReader::open(&files.plain).unwrap()),
        (
            "from_path",
            ParallelReader::from_path(&files.plain).unwrap(),
        ),
        (
            "builder",
            ParallelReader::builder(&files.plain)
                .threads(2)
                .build()
                .unwrap(),
        ),
        (
            "file",
            ParallelReaderBuilder::from_file(Arc::new(File::open(&files.plain).unwrap()))
                .build()
                .unwrap(),
        ),
        (
            "source",
            ParallelReaderBuilder::from_source(Arc::clone(&s.source))
                .build()
                .unwrap(),
        ),
        (
            "ignore_index",
            ParallelReader::builder(&files.indexed)
                .ignore_index(true)
                .build()
                .unwrap(),
        ),
    ]
}

#[track_caller]
fn assert_not_found<T: std::fmt::Debug>(label: &str, what: &str, r: io::Result<T>) {
    let e = r.expect_err(&format!("{label}: {what} must fail without an index"));
    assert_eq!(e.kind(), io::ErrorKind::NotFound, "{label}: {what}: {e}");
    let msg = e.to_string();
    assert!(
        msg.contains("samtools index") && msg.contains("index("),
        "{label}: {what}: the message does not say what to do: {msg}"
    );
}

fn region(s: &str) -> Region {
    s.parse().unwrap()
}

#[test]
fn a_bam_without_an_index_opens() {
    let files = Files::new();
    let readers = unindexed_readers(&files);
    assert_eq!(readers.len(), 6);
    for (label, reader) in &readers {
        assert!(reader.index().is_none(), "{label}");
        assert_eq!(reader.header().reference_sequences().len(), 3, "{label}");
    }
    // The old spellings keep working.
    ParallelReader::from_path_unindexed(&files.plain).unwrap();
    ParallelReader::from_source_unindexed(Arc::clone(&small().source)).unwrap();
    ParallelReader::builder(&files.plain)
        .allow_unindexed(true)
        .build()
        .unwrap();
    ParallelReader::builder(&files.plain)
        .allow_unindexed(false)
        .build()
        .unwrap();
}

#[test]
fn the_whole_file_scans_of_a_reader_without_an_index_return_the_stock_records() {
    let files = Files::new();
    let s = small();
    for (label, reader) in unindexed_readers(&files) {
        let got: Vec<Record> = reader.records().collect::<io::Result<_>>().unwrap();
        assert_same(label, &got, &s.all);
        let raw: Vec<RawRecord> = reader
            .raw_records()
            .unwrap()
            .collect::<io::Result<_>>()
            .unwrap();
        assert_eq!(raw.len(), s.all.len(), "{label}");
        let par: Vec<Record> = reader.par_records().collect::<io::Result<_>>().unwrap();
        assert_same(label, &par, &s.all);
        let counted = AtomicUsize::new(0);
        reader
            .par_for_each_record(|_| {
                counted.fetch_add(1, Ordering::Relaxed);
                Ok(())
            })
            .unwrap();
        assert_eq!(counted.load(Ordering::Relaxed), s.all.len(), "{label}");
    }
}

#[test]
fn every_call_that_needs_an_index_returns_not_found_without_one() {
    let files = Files::new();
    let r1 = region("chr1:1-5000");
    let regions = [r1.clone(), region("chr2:1-5000")];
    let config = PileupConfig::default();
    for (label, reader) in unindexed_readers(&files) {
        let label = label.to_string();
        let l = label.as_str();
        // Planning.
        assert_not_found(l, "plan_regions", reader.plan_regions(&regions));
        assert_not_found(l, "plan_regions []", reader.plan_regions(&[]));
        assert_not_found(l, "plan_sites", reader.plan_sites(&regions));
        assert_not_found(l, "plan_windows", reader.plan_windows(None));
        assert_not_found(
            l,
            "plan_windows regions",
            reader.plan_windows(Some(&regions)),
        );
        // Regions.
        assert_not_found(l, "query", reader.query(&r1));
        assert_not_found(l, "query_unmapped", reader.query_unmapped());
        assert_not_found(l, "par_query", reader.par_query(&r1, |_| Ok(())));
        assert_not_found(
            l,
            "par_query_fold",
            reader.par_query_fold(&r1, || 0u64, |_, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_query_filter_map",
            reader.par_query_filter_map(&r1, |_| Ok(Some(1u8))),
        );
        assert_not_found(
            l,
            "par_query_reduce",
            reader.par_query_reduce(&r1, || 0u64, |_, _| Ok(()), |a, b| a + b),
        );
        assert_not_found(
            l,
            "par_fetch_regions",
            reader.par_fetch_regions(&regions, |_, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_fetch_regions []",
            reader.par_fetch_regions(&[], |_, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_fetch_regions_with",
            reader.par_fetch_regions_with(&regions, || (), |_, _, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_fetch_regions_fold",
            reader.par_fetch_regions_fold(&regions, || 0u64, |_, _, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_fetch_regions_fold []",
            reader.par_fetch_regions_fold(&[], || 0u64, |_, _, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_fetch_regions_ordered",
            reader.par_fetch_regions_ordered(&regions, 2, || (), |_, _, _| Ok(()), |_, ()| Ok(())),
        );
        assert_not_found(
            l,
            "par_query_ordered",
            reader.par_query_ordered(&r1, 2, || (), |_, _, _| Ok(()), |_, ()| Ok(())),
        );
        // Windows.
        assert_not_found(l, "par_windows", reader.par_windows(None, |_, _| Ok(())));
        assert_not_found(
            l,
            "par_windows regions",
            reader.par_windows(Some(&regions), |_, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_windows_with",
            reader.par_windows_with(None, || (), |_, _, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_windows_ordered",
            reader.par_windows_ordered(None, 2, || (), |_, _, _| Ok(()), |_, ()| Ok(())),
        );
        assert_not_found(l, "par_depth", reader.par_depth(&r1));
        assert_not_found(
            l,
            "par_depth_windows",
            reader.par_depth_windows(None, |_, _| Ok(())),
        );
        // Unmapped reads.
        assert_not_found(l, "par_unmapped", reader.par_unmapped(|_, _| Ok(())));
        assert_not_found(
            l,
            "par_unmapped_with",
            reader.par_unmapped_with(|| (), |_, _, _| Ok(())),
        );
        // Pileups.
        assert_not_found(l, "par_pileup", reader.par_pileup(&r1, |_| Ok(())));
        assert_not_found(
            l,
            "par_pileup_with",
            reader.par_pileup_with(&r1, config, |_| Ok(())),
        );
        assert_not_found(l, "par_pileup_map", reader.par_pileup_map(&r1, |_| Ok(1u8)));
        assert_not_found(
            l,
            "par_pileup_filter_map",
            reader.par_pileup_filter_map(&r1, |_| Ok(Some(1u8))),
        );
        assert_not_found(
            l,
            "par_pileup_reduce",
            reader.par_pileup_reduce(&r1, || 0u64, |_, _| Ok(()), |a, b| a + b),
        );
        assert_not_found(
            l,
            "par_pileup_windows",
            reader.par_pileup_windows(Some(&regions), config, || 0u64, |_, _, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_pileup_windows None",
            reader.par_pileup_windows(None, config, || 0u64, |_, _, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_pileup_windows_fold",
            reader.par_pileup_windows_fold(Some(&regions), config, || 0u64, |_, _, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_pileup_sites",
            reader.par_pileup_sites(&regions, config, || 0u64, |_, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_pileup_sites []",
            reader.par_pileup_sites(&[], config, || 0u64, |_, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_pileup_sites_fold",
            reader.par_pileup_sites_fold(&regions, config, || 0u64, |_, _| Ok(())),
        );
        assert_not_found(
            l,
            "par_pileup_sites_fold []",
            reader.par_pileup_sites_fold(&[], config, || 0u64, |_, _| Ok(())),
        );
        assert_not_found(
            l,
            "pileup().for_each",
            reader.pileup(&r1).for_each(|_| Ok(())),
        );
        assert_not_found(l, "pileup().map", reader.pileup(&r1).map(|_| Ok(1u8)));
        assert_not_found(
            l,
            "pileup().filter_map",
            reader.pileup(&r1).filter_map(|_| Ok(Some(1u8))),
        );
        assert_not_found(
            l,
            "pileup().reduce",
            reader
                .pileup(&r1)
                .reduce(|| 0u64, |_, _| Ok(()), |a, b| a + b),
        );
        assert_not_found(
            l,
            "pileup().windows",
            reader.pileup(&r1).windows(|| 0u64, |_, _, _| Ok(())),
        );
        assert_not_found(
            l,
            "pileup_regions([])",
            reader.pileup_regions(&[]).for_each(|_| Ok(())),
        );
        // Writing the records of regions.
        let mut writer = ParallelWriter::new(Vec::new());
        writer.write_header(reader.header()).unwrap();
        assert_not_found(
            l,
            "par_query_to_writer",
            reader.par_query_to_writer(&regions, &mut writer, |_| Ok(true)),
        );
        assert_not_found(
            l,
            "par_query_to_writer []",
            reader.par_query_to_writer(&[], &mut writer, |_| Ok(true)),
        );
        // The writer is still usable: nothing was written.
        writer.finish().unwrap();
    }
}

#[test]
fn a_reader_with_an_index_still_answers_the_calls_that_need_one() {
    let files = Files::new();
    let s = small();
    let reader = ParallelReader::open(&files.indexed).unwrap();
    assert!(reader.index().is_some());
    let r1 = region("chr1:1-5000");
    let got: Vec<Record> = reader
        .query(&r1)
        .unwrap()
        .records()
        .collect::<io::Result<_>>()
        .unwrap();
    assert!(!got.is_empty());
    assert!(got.len() < s.all.len());
}

#[test]
fn a_damaged_index_is_still_an_error() {
    let files = Files::new();
    fs::write(files.dir.join("indexed.bam.bai"), b"not an index").unwrap();
    let err = ParallelReader::open(&files.indexed).expect_err("a damaged index");
    assert_ne!(err.kind(), io::ErrorKind::NotFound, "{err}");
    let err = ParallelReader::builder(&files.indexed)
        .build()
        .expect_err("a damaged index");
    assert_ne!(err.kind(), io::ErrorKind::NotFound, "{err}");
    // `allow_unindexed` does not hide it either (it never did).
    ParallelReader::from_path_unindexed(&files.indexed).expect_err("a damaged index");
    // `ignore_index` never reads it.
    ParallelReader::builder(&files.indexed)
        .ignore_index(true)
        .build()
        .unwrap();
}

#[cfg(unix)]
#[test]
fn an_unreadable_index_is_still_an_error() {
    use std::os::unix::fs::PermissionsExt;

    let files = Files::new();
    let bai = files.dir.join("indexed.bam.bai");
    fs::set_permissions(&bai, fs::Permissions::from_mode(0o000)).unwrap();
    if File::open(&bai).is_ok() {
        // Running as a user that ignores permissions (root): the case cannot be made.
        fs::set_permissions(&bai, fs::Permissions::from_mode(0o644)).unwrap();
        return;
    }
    let err = ParallelReader::open(&files.indexed).expect_err("an unreadable index");
    assert_eq!(err.kind(), io::ErrorKind::PermissionDenied, "{err}");
    fs::set_permissions(&bai, fs::Permissions::from_mode(0o644)).unwrap();
}

#[test]
fn a_multi_bam_reader_still_requires_an_index() {
    let files = Files::new();
    let indexed = ParallelReader::open(&files.indexed).unwrap();
    let plain = ParallelReader::open(&files.plain).unwrap();
    let err = MultiBamReader::new(vec![indexed, plain]).expect_err("no index");
    assert_eq!(err.kind(), io::ErrorKind::NotFound, "{err}");
    let plain = ParallelReader::open(&files.plain).unwrap();
    let err = MultiBamReader::new(vec![plain]).expect_err("no index");
    assert_eq!(err.kind(), io::ErrorKind::NotFound, "{err}");
}
