//! Cycle 8, batch B: `io::Reader`, `io::IndexedReader` and `io::Writer`, the drop-in types for
//! `noodles_bam::io`.
//!
//! The fixture is the in-memory BAM of `csi_loffset` (one contig, dense and sparse leaves, long
//! reads in high bins, placed unmapped reads) with its BAI, `noodles-csi` CSI and htslib-style
//! CSI. Expected values come from stock `noodles-bam` (a linear scan or a stock reader on the
//! same bytes). Region sets are random but fixed by their seeds.

use super::csi_loffset::{Fixture, fixture};
use super::*;
use crate::{
    ParallelReaderBuilder, bgzf as pbgzf,
    io::{IndexedReader, Reader as IoReader, Writer as IoWriter, indexed_reader, reader},
    writer::BGZF_EOF,
};
use csi::binning_index::BinningIndex;
use noodles_bam::Index as BamIndex;
use std::{
    io::{Read, Seek, Write},
    panic::{AssertUnwindSafe, catch_unwind},
    sync::{Mutex, mpsc},
    time::Duration,
};

const CONTIG_LEN: usize = 2_000_000;
const LEAF: usize = 16_384;

pub(super) fn bytes() -> Vec<u8> {
    static BYTES: std::sync::OnceLock<Vec<u8>> = std::sync::OnceLock::new();
    BYTES
        .get_or_init(|| {
            let src = &fixture().source;
            let mut out = vec![0u8; src.len() as usize];
            let mut at = 0;
            while at < out.len() {
                let n = src.read_at(at as u64, &mut out[at..]).unwrap();
                assert!(n > 0);
                at += n;
            }
            out
        })
        .clone()
}

pub(super) fn header() -> sam::Header {
    noodles_bam::io::Reader::new(&bytes()[..])
        .read_header()
        .unwrap()
}

fn region(start: usize, end: usize) -> Region {
    format!("chr1:{start}-{end}").parse().unwrap()
}

fn watchdog<T: Send + 'static>(label: &str, f: impl FnOnce() -> T + Send + 'static) -> T {
    let (tx, rx) = mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(catch_unwind(AssertUnwindSafe(f)));
    });
    match rx.recv_timeout(Duration::from_secs(120)) {
        Ok(Ok(v)) => v,
        Ok(Err(p)) => std::panic::resume_unwind(p),
        Err(_) => panic!("{label}: no result within 120 s (hang)"),
    }
}

fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap(),
    )
}

/// A fresh directory for one test.
fn temp_dir() -> PathBuf {
    let dir = std::env::temp_dir().join(format!(
        "noodles_bam_par_c8b_io_{}_{}",
        std::process::id(),
        TEST_COUNTER.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&dir).unwrap();
    dir
}

fn stock_records(bytes: &[u8]) -> Vec<Record> {
    let mut r = noodles_bam::io::Reader::new(bytes);
    r.read_header().unwrap();
    r.records().collect::<io::Result<_>>().unwrap()
}

/// What a query of `r` must return: a stock linear scan with the overlap rule of stock `query`.
fn scan(r: &Region) -> Vec<Record> {
    let interval = r.interval();
    stock_records(&bytes())
        .into_iter()
        .filter(|record| {
            let (Some(start), Some(end)) = (
                record.alignment_start().transpose().unwrap(),
                record.alignment_end().transpose().unwrap(),
            ) else {
                return false;
            };
            interval.intersects((start..=end).into())
        })
        .collect()
}

/// What stock `noodles-bam` returns for `r` over `index`.
pub(super) fn stock_query(index: &BamIndex, r: &Region) -> Vec<Record> {
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(bytes()));
    let header = reader.read_header().unwrap();
    reader
        .query(&header, index, r)
        .unwrap()
        .records()
        .collect::<io::Result<_>>()
        .unwrap()
}

#[derive(Clone, Copy, Debug)]
pub(super) enum Idx {
    Bai,
    NoodlesCsi,
    SpecCsi,
}

pub(super) fn index_of(idx: Idx) -> BamIndex {
    let f: &Fixture = fixture();
    match idx {
        Idx::Bai => &f.bai,
        Idx::NoodlesCsi => &f.noodles_csi,
        Idx::SpecCsi => &f.spec_csi,
    }
    .as_ref()
    .clone()
}

const ALL_INDEXES: [Idx; 3] = [Idx::Bai, Idx::NoodlesCsi, Idx::SpecCsi];

/// Random regions from `seed`, and regions that start where a leaf starts.
pub(super) fn regions(seed: u64, n: usize) -> Vec<Region> {
    let mut rng = TestRng::new(seed);
    let mut out: Vec<Region> = (0..n)
        .map(|_| {
            let start = 1 + rng.gen_range(CONTIG_LEN - 1);
            let width = [1usize, 100, 2_000, 30_000, 150_000, 1_500_000][rng.gen_range(6)];
            region(start, (start + width).min(CONTIG_LEN))
        })
        .collect();
    for j in [0usize, 1, 2, 5, 9, 13, 14, 40, 90] {
        out.push(region(j * LEAF + 1, j * LEAF + 40));
        out.push(region((j * LEAF).max(1), j * LEAF + 1));
    }
    out
}

fn collect<I: Iterator<Item = io::Result<Record>>>(it: I) -> Vec<Record> {
    it.collect::<io::Result<_>>().unwrap()
}

fn indexed(idx: Idx) -> IndexedReader<pbgzf::Reader<Cursor<Vec<u8>>>> {
    IndexedReader::new(Cursor::new(bytes()), index_of(idx))
}

// ---------------------------------------------------------------------------------------------
// io::Reader
// ---------------------------------------------------------------------------------------------

#[test]
fn the_fixture_spans_many_blocks_and_has_records_across_block_ends() {
    let b = bytes();
    let mut blocks = 0usize;
    let mut off = 0usize;
    while off + 18 <= b.len() {
        off += usize::from(u16::from_le_bytes([b[off + 16], b[off + 17]])) + 1;
        blocks += 1;
    }
    assert!(blocks > 30, "{blocks} blocks");
    // A record is over 100 bytes and the data is cut every 64 KiB: some record spans a cut.
    let mut r = noodles_bam::io::Reader::new(&b[..]);
    r.read_header().unwrap();
    let mut rec = Record::default();
    let mut spanning = 0;
    let mut last_block = 0;
    while r.read_record(&mut rec).unwrap() != 0 {
        let pos = r.get_ref().virtual_position().compressed();
        if pos != last_block && r.get_ref().virtual_position().uncompressed() != 0 {
            spanning += 1;
        }
        last_block = pos;
    }
    assert!(
        spanning > 10,
        "{spanning} records start in one block and end in the next"
    );
}

#[test]
fn the_random_regions_have_both_hits_and_empty_answers() {
    let sizes: Vec<usize> = regions(0xC8B1_0010, 150)
        .iter()
        .map(|g| scan(g).len())
        .collect();
    assert!(sizes.iter().filter(|&&n| n == 0).count() > 5, "{sizes:?}");
    assert!(sizes.iter().filter(|&&n| n > 20).count() > 20, "{sizes:?}");
}

macro_rules! whole_file_tests {
    ($($name:ident: $threads:expr),*) => {$(
        #[test]
        fn $name() {
            let want = stock_records(&bytes());
            let inner = pbgzf::Builder::default()
                .threads($threads)
                .build_from_reader(Cursor::new(bytes()))
                .unwrap();
            let mut r = IoReader::from(inner);
            r.read_header().unwrap();
            assert_eq!(collect(r.records()), want);
        }
    )*};
}

whole_file_tests!(
    records_of_the_whole_file_equal_stock_with_1_thread: 1,
    records_of_the_whole_file_equal_stock_with_2_threads: 2,
    records_of_the_whole_file_equal_stock_with_4_threads: 4,
    records_of_the_whole_file_equal_stock_with_12_threads: 12
);

#[test]
fn read_record_of_the_whole_file_equals_stock_and_ends_with_zero() {
    let want = stock_records(&bytes());
    let mut r = IoReader::new(Cursor::new(bytes()));
    r.read_header().unwrap();
    let mut got = Vec::new();
    let mut rec = Record::default();
    while r.read_record(&mut rec).unwrap() != 0 {
        got.push(rec.clone());
    }
    assert_eq!(got, want);
    assert_eq!(r.read_record(&mut rec).unwrap(), 0);
}

#[test]
fn a_reader_inside_its_own_one_thread_pool_does_not_deadlock_on_the_whole_file() {
    let want = stock_records(&bytes());
    watchdog("reader in a one-thread pool", move || {
        let p = pool(1);
        let inner = pbgzf::Builder::default()
            .thread_pool(Arc::clone(&p))
            .build_from_reader(Cursor::new(bytes()))
            .unwrap();
        let got = p.install(|| {
            let mut r = IoReader::from(inner);
            r.read_header().unwrap();
            collect(r.records())
        });
        assert_eq!(got, want);
    });
}

#[test]
fn an_indexed_reader_inside_a_one_thread_pool_does_not_deadlock_on_queries() {
    watchdog("indexed reader in a one-thread pool", move || {
        let p = pool(1);
        p.install(|| {
            let header = header();
            let mut r = indexed(Idx::Bai);
            for g in regions(0xC8B1_0003, 8) {
                assert_eq!(collect(r.query(&header, &g).unwrap().records()), scan(&g));
            }
        });
    });
}

#[test]
fn a_reader_that_reads_one_byte_at_a_time_gives_the_same_records() {
    struct OneByte(Cursor<Vec<u8>>);
    impl Read for OneByte {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            let n = buf.len().min(1);
            self.0.read(&mut buf[..n])
        }
    }
    let want = stock_records(&bytes());
    let mut r = IoReader::new(OneByte(Cursor::new(bytes())));
    r.read_header().unwrap();
    assert_eq!(collect(r.records()), want);
}

#[test]
fn the_header_and_the_position_after_it_equal_stock() {
    let mut want = noodles_bam::io::Reader::new(Cursor::new(bytes()));
    let want_header = want.read_header().unwrap();
    let mut got = IoReader::new(Cursor::new(bytes()));
    assert_eq!(got.read_header().unwrap(), want_header);
    assert_eq!(
        got.get_ref().virtual_position(),
        want.get_ref().virtual_position()
    );
}

#[test]
fn dropping_a_query_iterator_early_leaves_the_reader_usable() {
    let header = header();
    let mut r = IoReader::new(Cursor::new(bytes()));
    r.read_header().unwrap();
    let index = index_of(Idx::Bai);
    for g in regions(0xC8B1_0004, 30) {
        let it = r.query(&header, &index, &g).unwrap().records();
        let first: Vec<_> = it.take(2).collect();
        assert!(first.iter().all(Result::is_ok));
        // The next query starts from a fresh seek whatever the read-ahead was doing.
        let want = stock_query(&index, &g);
        assert_eq!(
            collect(r.query(&header, &index, &g).unwrap().records()),
            want
        );
    }
}

#[test]
fn seeking_back_in_the_middle_of_the_read_ahead_gives_the_stock_records() {
    let want = stock_records(&bytes());
    let mut stock = noodles_bam::io::Reader::new(Cursor::new(bytes()));
    stock.read_header().unwrap();
    let mut r = IoReader::new(Cursor::new(bytes()));
    r.read_header().unwrap();
    let mut rec = Record::default();
    for _ in 0..5_000 {
        stock.read_record(&mut rec).unwrap();
        r.read_record(&mut rec).unwrap();
    }
    let mark = r.get_ref().virtual_position();
    assert_eq!(mark, stock.get_ref().virtual_position());
    for _ in 0..8_000 {
        r.read_record(&mut rec).unwrap();
    }
    r.get_mut().seek(mark).unwrap();
    let mut got = Vec::new();
    for _ in 0..300 {
        r.read_record(&mut rec).unwrap();
        got.push(rec.clone());
    }
    assert_eq!(got, want[5_000..5_300]);
}

#[test]
fn query_over_a_bai_gives_the_scan_for_random_regions() {
    let header = header();
    let index = index_of(Idx::Bai);
    let mut r = IoReader::new(Cursor::new(bytes()));
    r.read_header().unwrap();
    for g in regions(0xC8B1_0001, 120) {
        assert_eq!(
            collect(r.query(&header, &index, &g).unwrap().records()),
            scan(&g),
            "{g}"
        );
    }
}

#[test]
fn query_over_a_spec_style_csi_gives_the_scan_for_random_regions() {
    let header = header();
    let index = index_of(Idx::SpecCsi);
    let mut r = IoReader::new(Cursor::new(bytes()));
    r.read_header().unwrap();
    for g in regions(0xC8B1_0002, 120) {
        assert_eq!(
            collect(r.query(&header, &index, &g).unwrap().records()),
            scan(&g),
            "{g}"
        );
    }
}

/// Stock `query` over a `noodles-csi` CSI loses reads (its loffsets are not the ones of the
/// spec), and `Reader::query` takes any index, so it gives what stock gives.
#[test]
fn reader_query_over_a_noodles_csi_gives_what_stock_query_gives() {
    let header = header();
    let index = index_of(Idx::NoodlesCsi);
    let mut r = IoReader::new(Cursor::new(bytes()));
    r.read_header().unwrap();
    for g in regions(0xC8B1_0005, 120) {
        assert_eq!(
            collect(r.query(&header, &index, &g).unwrap().records()),
            stock_query(&index, &g),
            "{g}"
        );
    }
}

#[test]
fn query_with_a_custom_index_type_gives_the_scan() {
    struct Mine(bai::Index);
    impl BinningIndex for Mine {
        fn min_shift(&self) -> u8 {
            self.0.min_shift()
        }
        fn depth(&self) -> u8 {
            self.0.depth()
        }
        fn header(&self) -> Option<&csi::binning_index::index::Header> {
            self.0.header()
        }
        fn reference_sequences(
            &self,
        ) -> Box<dyn Iterator<Item = &dyn csi::binning_index::ReferenceSequence> + '_> {
            BinningIndex::reference_sequences(&self.0)
        }
        fn unplaced_unmapped_record_count(&self) -> Option<u64> {
            self.0.unplaced_unmapped_record_count()
        }
        fn query(
            &self,
            id: usize,
            interval: noodles_core::region::Interval,
        ) -> io::Result<Vec<Chunk>> {
            self.0.query(id, interval)
        }
        fn last_first_record_start_position(&self) -> Option<bgzf::VirtualPosition> {
            self.0.last_first_record_start_position()
        }
    }
    let BamIndex::Bai(inner) = index_of(Idx::Bai) else {
        unreachable!()
    };
    let header = header();
    let mut r = IndexedReader::new(Cursor::new(bytes()), Mine(inner));
    for g in regions(0xC8B1_0006, 60) {
        assert_eq!(
            collect(r.query(&header, &g).unwrap().records()),
            scan(&g),
            "{g}"
        );
    }
}

/// Regions whose query has several chunks, from a fixed seed.
fn multi_chunk_regions() -> Vec<Region> {
    let index = index_of(Idx::Bai);
    let found: Vec<Region> = regions(0xC8B1_0040, 300)
        .into_iter()
        .filter(|g| index.query(0, g.interval()).unwrap().len() >= 3)
        .take(30)
        .collect();
    assert!(
        found.len() >= 10,
        "only {} regions have several chunks",
        found.len()
    );
    found
}

type StockReader = noodles_bam::io::Reader<bgzf::io::Reader<Cursor<Vec<u8>>>>;
type OurReader = IoReader<pbgzf::Reader<Cursor<Vec<u8>>>>;

fn stock_and_ours() -> (StockReader, OurReader, sam::Header) {
    let mut stock = noodles_bam::io::Reader::new(Cursor::new(bytes()));
    let header = stock.read_header().unwrap();
    let mut ours = IoReader::new(Cursor::new(bytes()));
    ours.read_header().unwrap();
    (stock, ours, header)
}

#[test]
fn records_after_a_fully_read_query_continue_as_stock_does() {
    let index = index_of(Idx::Bai);
    let (mut stock, mut ours, header) = stock_and_ours();
    for g in multi_chunk_regions() {
        let want = collect(stock.query(&header, &index, &g).unwrap().records());
        let got = collect(ours.query(&header, &index, &g).unwrap().records());
        assert_eq!(got, want, "{g}");
        assert_eq!(
            ours.get_ref().virtual_position(),
            stock.get_ref().virtual_position(),
            "{g}: position after the query"
        );
        let want: Vec<_> = stock.records().take(20).collect::<io::Result<_>>().unwrap();
        let got: Vec<_> = ours.records().take(20).collect::<io::Result<_>>().unwrap();
        assert_eq!(got, want, "{g}: records after the query");
        assert_eq!(
            ours.get_ref().virtual_position(),
            stock.get_ref().virtual_position(),
            "{g}: position after reading on"
        );
    }
}

#[test]
fn records_after_a_query_that_was_dropped_early_continue_as_stock_does() {
    let index = index_of(Idx::Bai);
    let (mut stock, mut ours, header) = stock_and_ours();
    for (i, g) in multi_chunk_regions().into_iter().enumerate() {
        let take = [1usize, 2, 5, 40][i % 4];
        let want_n = stock
            .query(&header, &index, &g)
            .unwrap()
            .records()
            .take(take)
            .count();
        let got_n = ours
            .query(&header, &index, &g)
            .unwrap()
            .records()
            .take(take)
            .count();
        assert_eq!(got_n, want_n, "{g}");
        assert_eq!(
            ours.get_ref().virtual_position(),
            stock.get_ref().virtual_position(),
            "{g}: position after the dropped query"
        );
        let want: Vec<_> = stock.records().take(20).collect::<io::Result<_>>().unwrap();
        let got: Vec<_> = ours.records().take(20).collect::<io::Result<_>>().unwrap();
        assert_eq!(got, want, "{g}: records after the dropped query");
        assert_eq!(
            ours.get_ref().virtual_position(),
            stock.get_ref().virtual_position(),
            "{g}: position after reading on"
        );
    }
}

// ---------------------------------------------------------------------------------------------
// io::IndexedReader
// ---------------------------------------------------------------------------------------------

macro_rules! indexed_scan_tests {
    ($($name:ident: $idx:expr, $seed:expr),*) => {$(
        #[test]
        fn $name() {
            const SEED: u64 = $seed;
            let header = header();
            let mut r = indexed($idx);
            for g in regions(SEED, 150) {
                assert_eq!(collect(r.query(&header, &g).unwrap().records()), scan(&g), "seed {SEED:#x}, {g}");
            }
        }
    )*};
}

indexed_scan_tests!(
    indexed_reader_query_over_a_bai_gives_the_scan_for_random_regions: Idx::Bai, 0xC8B1_0010,
    indexed_reader_query_over_a_noodles_csi_gives_the_scan_for_random_regions: Idx::NoodlesCsi, 0xC8B1_0011,
    indexed_reader_query_over_a_spec_style_csi_gives_the_scan_for_random_regions: Idx::SpecCsi, 0xC8B1_0012
);

#[test]
fn indexed_reader_query_equals_stock_over_a_bai_and_a_spec_style_csi() {
    let header = header();
    for idx in [Idx::Bai, Idx::SpecCsi] {
        let index = index_of(idx);
        let mut r = indexed(idx);
        for g in regions(0xC8B1_0013, 60) {
            assert_eq!(
                collect(r.query(&header, &g).unwrap().records()),
                stock_query(&index, &g),
                "{idx:?} {g}"
            );
        }
    }
}

#[test]
fn indexed_reader_query_of_a_whole_contig_gives_every_mapped_record() {
    let header = header();
    for idx in ALL_INDEXES {
        let mut r = indexed(idx);
        let g: Region = "chr1".parse().unwrap();
        let got = collect(r.query(&header, &g).unwrap().records());
        let want: Vec<_> = stock_records(&bytes());
        assert_eq!(got.len(), want.len(), "{idx:?}");
        assert_eq!(got, want, "{idx:?}");
    }
}

#[test]
fn indexed_reader_gives_the_same_records_for_the_same_region_asked_twice() {
    let header = header();
    let mut r = indexed(Idx::Bai);
    let g = region(300_000, 330_000);
    let a = collect(r.query(&header, &g).unwrap().records());
    let b = collect(r.query(&header, &g).unwrap().records());
    assert!(!a.is_empty());
    assert_eq!(a, b);
}

/// Sorted regions of 200 bp, one every 2 kbp: the next query often starts in the block that the
/// last one ended in.
fn nearby_regions() -> impl Iterator<Item = Region> {
    (0..500).map(|i| region(1 + i * 2_000, 200 + i * 2_000))
}

#[test]
fn reader_queries_of_sorted_nearby_regions_equal_stock() {
    let index = index_of(Idx::Bai);
    let (mut stock, mut ours, header) = stock_and_ours();
    let mut found = 0;
    for g in nearby_regions() {
        let want = collect(stock.query(&header, &index, &g).unwrap().records());
        let got = collect(ours.query(&header, &index, &g).unwrap().records());
        assert_eq!(got, want, "{g}");
        found += usize::from(!want.is_empty());
    }
    assert!(found >= 100, "only {found} regions have records");
}

#[test]
fn indexed_reader_queries_of_sorted_nearby_regions_equal_stock() {
    for idx in [Idx::Bai, Idx::SpecCsi] {
        let index = index_of(idx);
        let (mut stock, _, header) = stock_and_ours();
        let mut ours = indexed(idx);
        for g in nearby_regions() {
            let want = collect(stock.query(&header, &index, &g).unwrap().records());
            let got = collect(ours.query(&header, &g).unwrap().records());
            assert_eq!(got, want, "{idx:?} {g}");
        }
    }
}

#[test]
fn indexed_reader_dropping_a_query_early_leaves_it_usable() {
    let header = header();
    let mut r = indexed(Idx::Bai);
    for g in regions(0xC8B1_0014, 40) {
        let _ = r.query(&header, &g).unwrap().records().take(1).count();
        assert_eq!(
            collect(r.query(&header, &g).unwrap().records()),
            scan(&g),
            "{g}"
        );
    }
}

#[test]
fn indexed_reader_records_continue_after_a_partly_read_query_as_stock_does() {
    let header = header();
    let index = index_of(Idx::Bai);
    let g = region(100_000, 120_000);

    let mut want = noodles_bam::io::IndexedReader::new(
        Cursor::new(bytes()),
        match index.clone() {
            BamIndex::Bai(b) => b,
            BamIndex::Csi(_) => unreachable!(),
        },
    );
    let mut got = indexed(Idx::Bai);
    let n_want = want.query(&header, &g).unwrap().records().take(3).count();
    let n_got = got.query(&header, &g).unwrap().records().take(3).count();
    assert_eq!(n_got, n_want);
    let rest_want: Vec<_> = want.records().take(5).map(Result::unwrap).collect();
    let rest_got: Vec<_> = got.records().take(5).map(Result::unwrap).collect();
    assert_eq!(rest_got, rest_want);
}

#[test]
fn indexed_reader_returns_the_index_it_was_given() {
    for idx in ALL_INDEXES {
        let index = index_of(idx);
        let r = indexed(idx);
        let held = r.index();
        assert_eq!(held.min_shift(), index.min_shift(), "{idx:?}");
        assert_eq!(held.depth(), index.depth(), "{idx:?}");
        let iv = (Position::try_from(1).unwrap()..=Position::try_from(CONTIG_LEN).unwrap()).into();
        assert_eq!(
            held.query(0, iv).unwrap(),
            index.query(0, iv).unwrap(),
            "{idx:?}"
        );
    }
}

#[test]
fn indexed_reader_accepts_a_bai_a_csi_and_the_bam_index_enum_with_the_same_results() {
    let header = header();
    let BamIndex::Bai(bai) = index_of(Idx::Bai) else {
        unreachable!()
    };
    let BamIndex::Csi(csi) = index_of(Idx::SpecCsi) else {
        unreachable!()
    };
    let g = region(250_000, 400_000);
    let want = scan(&g);
    let mut a = IndexedReader::new(Cursor::new(bytes()), bai.clone());
    let mut b = IndexedReader::new(Cursor::new(bytes()), csi.clone());
    let mut c = IndexedReader::new(Cursor::new(bytes()), BamIndex::Bai(bai));
    let mut d = IndexedReader::new(Cursor::new(bytes()), Box::new(csi));
    assert_eq!(collect(a.query(&header, &g).unwrap().records()), want);
    assert_eq!(collect(b.query(&header, &g).unwrap().records()), want);
    assert_eq!(collect(c.query(&header, &g).unwrap().records()), want);
    assert_eq!(collect(d.query(&header, &g).unwrap().records()), want);
}

#[test]
fn indexed_reader_errors_have_the_kinds_stock_gives() {
    let header = header();
    let index = match index_of(Idx::Bai) {
        BamIndex::Bai(b) => b,
        BamIndex::Csi(_) => unreachable!(),
    };
    let mut want = noodles_bam::io::IndexedReader::new(Cursor::new(bytes()), index);
    let mut got = indexed(Idx::Bai);
    let unknown: Region = "chrX:1-10".parse().unwrap();
    let past = region(CONTIG_LEN * 100, CONTIG_LEN * 100 + 5);
    let reversed = Region::new(
        "chr1",
        Position::try_from(900).unwrap()..=Position::try_from(100).unwrap(),
    );
    for (what, g) in [("unknown", unknown), ("past", past), ("reversed", reversed)] {
        let w = want.query(&header, &g).map(|it| it.records().count());
        let o = got.query(&header, &g).map(|it| it.records().count());
        match (w, o) {
            (Ok(a), Ok(b)) => assert_eq!(a, b, "{what}"),
            (Err(a), Err(b)) => assert_eq!(a.kind(), b.kind(), "{what}"),
            (a, b) => panic!("{what}: stock {a:?}, ours {b:?}"),
        }
    }
}

/// Upstream's rule since `noodles-bam` 0.101.0 (its issue 541): a header that ends before the
/// length it promises is `UnexpectedEof`, also where the part that is there is a line that parses.
#[test]
fn a_bam_header_that_ends_early_is_unexpected_eof_in_every_reader() {
    // The bytes of a header with text lines, two contigs and, as some writers leave it, NUL
    // padding after the text.
    let header: sam::Header =
        "@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:chr1\tLN:900\n@SQ\tSN:chr2\tLN:70\n@CO\tab\n"
            .parse()
            .unwrap();
    let mut whole = Vec::new();
    noodles_bam::io::Writer::from(&mut whole)
        .write_header(&header)
        .unwrap();
    let text_len = u32::from_le_bytes(whole[4..8].try_into().unwrap());
    whole[4..8].copy_from_slice(&(text_len + 3).to_le_bytes());
    let text_end = 8 + text_len as usize;
    whole.splice(text_end..text_end, [0; 3]);

    // Complete blocks: only the BAM data is cut.
    let compress = |data: &[u8]| {
        let mut writer = bgzf::io::Writer::new(Vec::new());
        writer.write_all(data).unwrap();
        writer.finish().unwrap()
    };
    let dir = temp_dir();
    let path = dir.join("cut.bam");
    let index = || match index_of(Idx::Bai) {
        BamIndex::Bai(index) => index,
        BamIndex::Csi(_) => unreachable!(),
    };
    let read = |file: Vec<u8>| {
        fs::write(&path, &file).unwrap();
        let source: Arc<dyn ReadAt> = Arc::new(file.clone());
        [
            (
                "stock",
                noodles_bam::io::Reader::new(&file[..]).read_header(),
            ),
            ("io::Reader", IoReader::new(&file[..]).read_header()),
            (
                "io::IndexedReader",
                IndexedReader::new(&file[..], index()).read_header(),
            ),
            (
                "StreamReader",
                StreamReader::new(&file[..]).map(|r| r.header().clone()),
            ),
            (
                "ParallelReader of a source",
                ParallelReaderBuilder::from_source(source)
                    .build()
                    .map(|r| r.header().clone()),
            ),
            (
                "ParallelReader of a path",
                ParallelReader::builder(&path)
                    .build()
                    .map(|r| r.header().clone()),
            ),
        ]
    };

    for (what, got) in read(compress(&whole)) {
        assert_eq!(got.unwrap(), header, "{what}, whole header");
    }
    let mut wrong = Vec::new();
    for end in 0..whole.len() {
        for (what, got) in read(compress(&whole[..end])) {
            let got = got.map(|_| "a header").map_err(|e| e.kind());
            if got != Err(io::ErrorKind::UnexpectedEof) {
                wrong.push(format!("{what}, {end} of {} bytes: {got:?}", whole.len()));
            }
        }
    }
    fs::remove_dir_all(&dir).unwrap();
    assert!(wrong.is_empty(), "{} wrong: {wrong:#?}", wrong.len());
}

/// What a query gave: its records, then the kind of the error that ended it, if any.
type Outcome = (Vec<Record>, Option<io::ErrorKind>);

fn outcome(records: impl Iterator<Item = io::Result<Record>>) -> Outcome {
    let mut got = Vec::new();
    for result in records {
        match result {
            Ok(record) => got.push(record),
            Err(e) => return (got, Some(e.kind())),
        }
    }
    (got, None)
}

/// The query of `r` by stock `noodles-bam`, and the compressed offset where its reader stopped.
fn stock_outcome(bytes: &[u8], index: &bai::Index, r: &Region) -> (Outcome, u64) {
    let mut reader = noodles_bam::io::IndexedReader::new(Cursor::new(bytes), index.clone());
    let header = reader.read_header().unwrap();
    let got = outcome(reader.query(&header, r).unwrap().records());
    (got, reader.get_ref().position())
}

fn our_outcome(bytes: &[u8], index: &bai::Index, r: &Region) -> Outcome {
    let mut reader = IndexedReader::new(Cursor::new(bytes), index.clone());
    let header = reader.read_header().unwrap();
    outcome(reader.query(&header, r).unwrap().records())
}

/// `bytes` with a flipped CRC32 bit in the block that ends at compressed offset `end`.
fn with_bad_crc_before(bytes: &[u8], end: u64) -> Vec<u8> {
    let mut bytes = bytes.to_vec();
    bytes[end as usize - 8] ^= 1;
    bytes
}

/// A difference from stock: its index chunks go on behind the region, so it fails on damage
/// there. The ranges of the chunk planner end at the region.
#[test]
fn a_query_ends_cleanly_when_the_damage_is_behind_its_region_where_stock_fails() {
    let BamIndex::Bai(index) = index_of(Idx::Bai) else {
        unreachable!()
    };
    let r = region(172_126, 174_126);
    let want = scan(&r);
    assert_eq!(want.len(), 90);
    let (whole, stop) = stock_outcome(&bytes(), &index, &r);
    assert_eq!(whole, (want.clone(), None));

    // The last block that stock reads for this region.
    let damaged = with_bad_crc_before(&bytes(), stop);
    let (stock, _) = stock_outcome(&damaged, &index, &r);
    assert_eq!(stock, (want.clone(), Some(io::ErrorKind::InvalidData)));
    assert_eq!(our_outcome(&damaged, &index, &r), (want, None));
}

/// A difference from stock: with placed unmapped reads on the contig, the chunk planner starts
/// one step of the linear index earlier (htslib takes those offsets from mapped reads only), so
/// it can meet damage before the region that stock does not read. That is an error, not a
/// shorter answer.
#[test]
fn a_query_reports_damage_before_its_region_that_stock_does_not_read() {
    let mut rng = TestRng::new(0xC8B0_0021);
    let mut spliced = |start: usize, skip: usize| {
        let seq: Vec<u8> = (0..100).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
        let cigar = [(Kind::Match, 50), (Kind::Skip, skip), (Kind::Match, 50)];
        RecordBuf::builder()
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(start).unwrap())
            .set_cigar(
                cigar
                    .map(|(kind, len)| Op::new(kind, len))
                    .into_iter()
                    .collect(),
            )
            .set_sequence(Sequence::from(seq))
            .set_quality_scores(QualityScores::from(vec![30; 100]))
            .build()
    };
    // One placed unmapped read, then two groups of reads with a splice. The first group spans
    // index windows 0 and 1 and the second 5 to 9, so they are in different bins (of 128 kb and
    // 1 Mb), and a query of window 6 looks at both bins. The first group is large enough that the
    // indexer does not fold its bin into the parent (it does below 64 KiB of compressed data).
    let mut records = vec![
        RecordBuf::builder()
            .set_flags(Flags::UNMAPPED)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::MIN)
            .build(),
    ];
    records.extend((1..=4_000).map(|start| spliced(start, LEAF)));
    records.extend((1..=50).map(|i| spliced(5 * LEAF + i, 4 * LEAF)));

    let header = header();
    let mut writer = Writer::new(Vec::new());
    writer.write_header(&header).unwrap();
    for record in &records {
        writer.write_alignment_record(&header, record).unwrap();
    }
    let bytes = writer.into_inner().finish().unwrap();
    let index = build_bai_index(Cursor::new(&bytes)).unwrap();

    // Only the second group reaches into this window.
    let r = region(6 * LEAF + 1, 7 * LEAF);
    let want = stock_records(&bytes)[4_001..].to_vec();
    assert_eq!(want.len(), 50);
    assert_eq!(our_outcome(&bytes, &index, &r), (want.clone(), None));

    // The second block of the file holds reads of the first group only.
    let block_end = |start: usize| {
        start + usize::from(u16::from_le_bytes([bytes[start + 16], bytes[start + 17]])) + 1
    };
    let damaged = with_bad_crc_before(&bytes, block_end(block_end(0)) as u64);
    let (stock, _) = stock_outcome(&damaged, &index, &r);
    assert_eq!(stock, (want, None));
    let (records, error) = our_outcome(&damaged, &index, &r);
    assert_eq!(records, []);
    assert_eq!(error, Some(io::ErrorKind::InvalidData));
}

#[test]
fn indexed_reader_unmapped_records_equal_stock() {
    let BamIndex::Bai(index) = index_of(Idx::Bai) else {
        unreachable!()
    };
    let mut want = noodles_bam::io::IndexedReader::new(Cursor::new(bytes()), index);
    let mut got = indexed(Idx::Bai);
    let w = collect(want.query_unmapped().unwrap());
    let g = collect(got.query_unmapped().unwrap());
    assert_eq!(g, w);
}

#[test]
fn indexed_reader_builder_without_an_index_says_so() {
    let e = indexed_reader::Builder::default()
        .build_from_reader(Cursor::new(bytes()))
        .map(|_| ())
        .unwrap_err();
    assert_eq!(e.kind(), io::ErrorKind::InvalidInput);
}

#[test]
fn indexed_reader_builder_reads_the_index_next_to_the_file() {
    let dir = temp_dir();
    let path = dir.join("fx.bam");
    fs::write(&path, bytes()).unwrap();
    let BamIndex::Bai(bai) = index_of(Idx::Bai) else {
        unreachable!()
    };
    bai::fs::write(dir.join("fx.bam.bai"), &bai).unwrap();
    let header = header();
    let mut r = indexed_reader::Builder::default()
        .build_from_path(&path)
        .unwrap();
    let g = region(500_000, 520_000);
    assert_eq!(collect(r.query(&header, &g).unwrap().records()), scan(&g));
    fs::remove_file(dir.join("fx.bam.bai")).unwrap();
    let missing = indexed_reader::Builder::default().build_from_path(&path);
    assert_eq!(
        missing.map(|_| ()).unwrap_err().kind(),
        io::ErrorKind::NotFound
    );
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn readers_on_several_threads_with_one_shared_pool_give_the_scan() {
    let p = pool(3);
    let handles: Vec<_> = (0..6u64)
        .map(|t| {
            let p = Arc::clone(&p);
            std::thread::spawn(move || {
                p.install(|| {
                    let header = header();
                    let mut r = indexed(ALL_INDEXES[(t % 3) as usize]);
                    for g in regions(0xC8B1_0020 + t, 20) {
                        assert_eq!(
                            collect(r.query(&header, &g).unwrap().records()),
                            scan(&g),
                            "thread {t}"
                        );
                    }
                });
            })
        })
        .collect();
    for h in handles {
        h.join().unwrap();
    }
}

// ---------------------------------------------------------------------------------------------
// A long CIGAR (the CG tag)
// ---------------------------------------------------------------------------------------------

fn long_cigar_bam() -> (sam::Header, Vec<RecordBuf>, Vec<u8>) {
    const OPS: usize = 70_000;
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(CONTIG_LEN).unwrap()),
        )
        .build();
    let mk = |name: &str, start: usize, ops: usize| {
        let cigar: Vec<Op> = (0..ops)
            .map(|i| {
                Op::new(
                    if i % 2 == 0 {
                        Kind::Match
                    } else {
                        Kind::Insertion
                    },
                    1,
                )
            })
            .collect();
        RecordBuf::builder()
            .set_name(name)
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(start).unwrap())
            .set_mapping_quality(MappingQuality::try_from(60).unwrap())
            .set_cigar(cigar.into_iter().collect())
            .set_sequence(Sequence::from(vec![b'A'; ops]))
            .set_quality_scores(QualityScores::from(vec![30u8; ops]))
            .build()
    };
    let records = vec![
        mk("short", 100, 4),
        mk("long", 200, OPS),
        mk("after", 50_000, 4),
    ];
    let mut w = Writer::new(Vec::new());
    w.write_header(&header).unwrap();
    for r in &records {
        w.write_alignment_record(&header, r).unwrap();
    }
    let bytes = w.into_inner().finish().unwrap();
    (header, records, bytes)
}

#[test]
fn a_record_with_a_long_cigar_reads_as_stock_reads_it() {
    let (header, records, bytes) = long_cigar_bam();
    let want = stock_records(&bytes);
    let mut r = IoReader::new(Cursor::new(bytes.clone()));
    r.read_header().unwrap();
    let got = collect(r.records());
    assert_eq!(got, want);
    // And the long CIGAR is whole: 70,000 operations through the record buffer.
    let mut r = IoReader::new(Cursor::new(bytes));
    let h = r.read_header().unwrap();
    assert_eq!(h, header);
    let bufs: Vec<RecordBuf> = r.record_bufs(&h).collect::<io::Result<_>>().unwrap();
    assert_eq!(bufs.len(), records.len());
    assert_eq!(bufs[1].cigar().as_ref().len(), 70_000);
    assert_eq!(bufs[1].cigar(), records[1].cigar());
}

#[test]
fn a_record_with_a_long_cigar_is_found_by_a_query_inside_it() {
    let (header, _, bytes) = long_cigar_bam();
    let BamIndex::Bai(bai) = common_index(&bytes) else {
        unreachable!()
    };
    let mut r = IndexedReader::new(Cursor::new(bytes.clone()), bai);
    let g = region(20_000, 20_010);
    let names: Vec<String> = collect(r.query(&header, &g).unwrap().records())
        .iter()
        .map(|x| x.name().unwrap().to_string())
        .collect();
    assert_eq!(names, ["long"]);
}

fn common_index(bytes: &[u8]) -> BamIndex {
    BamIndex::Bai(build_bai_index(Cursor::new(bytes)).unwrap())
}

// ---------------------------------------------------------------------------------------------
// parallel()
// ---------------------------------------------------------------------------------------------

#[cfg(unix)]
mod parallel {
    use super::*;

    fn fixture_file() -> (PathBuf, PathBuf) {
        let dir = temp_dir();
        let path = dir.join("fx.bam");
        fs::write(&path, bytes()).unwrap();
        (dir, path)
    }

    type Key = (String, usize, usize);

    fn par_query(par: &ParallelReader, g: &Region) -> Vec<Key> {
        let parts = par
            .par_query_fold(g, Vec::new, |acc: &mut Vec<Key>, rec| {
                let start = usize::from(rec.alignment_start().transpose()?.unwrap());
                let end = rec.alignment_end().transpose()?.map_or(start, usize::from);
                let name = rec.name().map(|n| n.to_string()).unwrap_or_default();
                acc.push((name, start, end));
                Ok(())
            })
            .unwrap();
        parts.into_iter().flatten().collect()
    }

    fn raw(records: &[Record]) -> Vec<Key> {
        records
            .iter()
            .map(|r| {
                let start = usize::from(r.alignment_start().transpose().unwrap().unwrap());
                let end = r
                    .alignment_end()
                    .transpose()
                    .unwrap()
                    .map_or(start, usize::from);
                let name = r.name().map(|n| n.to_string()).unwrap_or_default();
                (name, start, end)
            })
            .collect()
    }

    #[test]
    fn parallel_of_an_indexed_reader_over_a_bai_gives_the_scan_and_keeps_the_file_offset() {
        let (dir, path) = fixture_file();
        let BamIndex::Bai(bai) = index_of(Idx::Bai) else {
            unreachable!()
        };
        let header = header();
        let mut r = indexed_reader::Builder::default()
            .set_index(bai)
            .build_from_path(&path)
            .unwrap();
        r.read_header().unwrap();
        let mut file = r.get_ref().get_ref().try_clone().unwrap();
        let before = file.stream_position().unwrap();
        let par = r.parallel().unwrap();
        for g in regions(0xC8B1_0030, 25) {
            assert_eq!(par_query(&par, &g), raw(&scan(&g)), "{g}");
        }
        assert_eq!(file.stream_position().unwrap(), before);
        // The reader goes on as if nothing had happened.
        let g = region(700_000, 760_000);
        assert_eq!(collect(r.query(&header, &g).unwrap().records()), scan(&g));
        drop(par);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn parallel_of_an_indexed_reader_over_a_csi_gives_the_scan() {
        let (dir, path) = fixture_file();
        for idx in [Idx::NoodlesCsi, Idx::SpecCsi] {
            let BamIndex::Csi(csi) = index_of(idx) else {
                unreachable!()
            };
            let r = indexed_reader::Builder::default()
                .set_index(csi)
                .build_from_path(&path)
                .unwrap();
            let par = r.parallel().unwrap();
            for g in regions(0xC8B1_0031, 25) {
                assert_eq!(par_query(&par, &g), raw(&scan(&g)), "{idx:?} {g}");
            }
        }
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn parallel_of_a_reader_reads_the_whole_file_without_an_index() {
        let (dir, path) = fixture_file();
        let mut r = IoReader::new(File::open(&path).unwrap());
        r.read_header().unwrap();
        let mut rec = Record::default();
        for _ in 0..100 {
            r.read_record(&mut rec).unwrap();
        }
        let mut file = r.get_ref().get_ref().try_clone().unwrap();
        let before = file.stream_position().unwrap();
        let par = r.parallel().unwrap();
        let counts = par
            .par_fold_records(
                || 0usize,
                |n: &mut usize, _| {
                    *n += 1;
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(counts.iter().sum::<usize>(), stock_records(&bytes()).len());
        assert_eq!(file.stream_position().unwrap(), before);
        // The reader goes on with record 101.
        let want = stock_records(&bytes());
        r.read_record(&mut rec).unwrap();
        assert_eq!(rec, want[100]);
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn parallel_of_a_reader_that_was_already_read_to_the_end_still_reads_the_whole_file() {
        let (dir, path) = fixture_file();
        let mut r = IoReader::new(File::open(&path).unwrap());
        r.read_header().unwrap();
        assert!(r.records().count() > 1_000);
        let par = r.parallel().unwrap();
        let counts = par
            .par_fold_records(
                || 0usize,
                |n: &mut usize, _| {
                    *n += 1;
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(counts.iter().sum::<usize>(), stock_records(&bytes()).len());
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn parallel_of_a_reader_on_a_file_that_is_not_bam_fails_with_the_header_error() {
        let dir = temp_dir();
        let path = dir.join("junk.bam");
        fs::write(&path, vec![7u8; 1_000]).unwrap();
        let r = IoReader::new(File::open(&path).unwrap());
        let e = r.parallel().map(|_| ()).unwrap_err();
        assert!(
            matches!(
                e.kind(),
                io::ErrorKind::InvalidData | io::ErrorKind::UnexpectedEof
            ),
            "{e:?}"
        );
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn parallel_of_an_indexed_reader_over_a_custom_index_is_unsupported() {
        struct Mine(bai::Index);
        impl BinningIndex for Mine {
            fn min_shift(&self) -> u8 {
                self.0.min_shift()
            }
            fn depth(&self) -> u8 {
                self.0.depth()
            }
            fn header(&self) -> Option<&csi::binning_index::index::Header> {
                self.0.header()
            }
            fn reference_sequences(
                &self,
            ) -> Box<dyn Iterator<Item = &dyn csi::binning_index::ReferenceSequence> + '_>
            {
                BinningIndex::reference_sequences(&self.0)
            }
            fn unplaced_unmapped_record_count(&self) -> Option<u64> {
                self.0.unplaced_unmapped_record_count()
            }
            fn query(
                &self,
                id: usize,
                interval: noodles_core::region::Interval,
            ) -> io::Result<Vec<Chunk>> {
                self.0.query(id, interval)
            }
            fn last_first_record_start_position(&self) -> Option<bgzf::VirtualPosition> {
                self.0.last_first_record_start_position()
            }
        }
        let (dir, path) = fixture_file();
        let BamIndex::Bai(bai) = index_of(Idx::Bai) else {
            unreachable!()
        };
        let r = indexed_reader::Builder::default()
            .set_index(Mine(bai))
            .build_from_path(&path)
            .unwrap();
        assert_eq!(
            r.parallel().map(|_| ()).unwrap_err().kind(),
            io::ErrorKind::Unsupported
        );
        fs::remove_dir_all(&dir).unwrap();
    }

    #[test]
    fn parallel_checks_the_crc_when_the_reader_does() {
        let (dir, path) = fixture_file();
        // Damage the CRC of a block in the middle of the file.
        let mut b = bytes();
        let mut off = 0usize;
        let mut blocks = Vec::new();
        while off + 18 <= b.len() {
            let len = usize::from(u16::from_le_bytes([b[off + 16], b[off + 17]])) + 1;
            blocks.push((off, len));
            off += len;
        }
        let (o, l) = blocks[blocks.len() / 2];
        b[o + l - 8] ^= 1;
        fs::write(&path, &b).unwrap();
        let mut r = IoReader::new(File::open(&path).unwrap());
        r.read_header().unwrap();
        let par = r.parallel().unwrap();
        let e = par
            .par_fold_records(
                || 0usize,
                |n: &mut usize, _| {
                    *n += 1;
                    Ok(())
                },
            )
            .unwrap_err();
        assert_eq!(e.kind(), io::ErrorKind::InvalidData);
        fs::remove_dir_all(&dir).unwrap();
    }
}

#[cfg(not(unix))]
#[test]
fn parallel_is_unsupported_off_unix() {
    let dir = temp_dir();
    let path = dir.join("fx.bam");
    fs::write(&path, bytes()).unwrap();
    let r = IoReader::new(File::open(&path).unwrap());
    assert_eq!(
        r.parallel().map(|_| ()).unwrap_err().kind(),
        io::ErrorKind::Unsupported
    );
    fs::remove_dir_all(&dir).unwrap();
}

// ---------------------------------------------------------------------------------------------
// io::Writer
// ---------------------------------------------------------------------------------------------

/// A sink that fails once, on its `fail_at`-th `write` call, and works before and after.
#[derive(Clone)]
struct FailsOnce {
    out: Arc<Mutex<Vec<u8>>>,
    calls: Arc<AtomicUsize>,
    fail_at: usize,
}

impl Write for FailsOnce {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        if self.calls.fetch_add(1, Ordering::SeqCst) == self.fail_at {
            return Err(io::Error::other("injected sink failure"));
        }
        self.out.lock().unwrap().extend_from_slice(buf);
        Ok(buf.len())
    }

    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn a_writer_whose_sink_failed_is_never_sealed_with_an_eof_marker() {
    let header = header();
    let records = stock_records(&bytes());
    for fail_at in [0usize, 1, 3, 10] {
        let sink = FailsOnce {
            out: Arc::default(),
            calls: Arc::default(),
            fail_at,
        };
        let out = Arc::clone(&sink.out);
        {
            let mut w = IoWriter::new(sink);
            let mut failed = w.write_header(&header).is_err();
            for rec in &records {
                if failed {
                    break;
                }
                failed = w.write_record(&header, rec).is_err();
            }
            let finished = w.try_finish();
            assert!(
                finished.is_err(),
                "fail_at {fail_at}: the failure must reach try_finish"
            );
        }
        let out = out.lock().unwrap();
        assert!(
            !out.ends_with(&BGZF_EOF),
            "fail_at {fail_at}: a truncated file must not end with the EOF marker"
        );
    }
}

#[test]
fn a_finished_writer_ends_with_one_eof_marker_and_reads_back() {
    let header = header();
    let records = stock_records(&bytes());
    let mut w = IoWriter::new(Vec::new());
    w.write_header(&header).unwrap();
    for rec in &records {
        w.write_record(&header, rec).unwrap();
    }
    let out = w.into_inner().finish().unwrap();
    assert!(out.ends_with(&BGZF_EOF));
    assert!(!out[..out.len() - BGZF_EOF.len()].ends_with(&BGZF_EOF));
    assert_eq!(stock_records(&out), records);
}

#[test]
fn a_writer_inside_its_own_one_thread_pool_does_not_deadlock() {
    let header = header();
    let records = Arc::new(stock_records(&bytes()));
    let r2 = Arc::clone(&records);
    watchdog("writer in a one-thread pool", move || {
        let p = pool(1);
        let pw = ParallelWriter::builder()
            .thread_pool(Arc::clone(&p))
            .build(Vec::new())
            .unwrap();
        let out = p.install(|| {
            let mut w = IoWriter::from(pw);
            w.write_header(&header).unwrap();
            for rec in r2.iter() {
                w.write_record(&header, rec).unwrap();
            }
            w.into_inner().finish().unwrap()
        });
        assert_eq!(stock_records(&out), *records);
    });
}

#[test]
fn the_writer_builder_creates_a_file_that_stock_reads() {
    let header = header();
    let records = stock_records(&bytes());
    let dir = temp_dir();
    let path = dir.join("out.bam");
    let mut w = crate::io::writer::Builder.build_from_path(&path).unwrap();
    w.write_header(&header).unwrap();
    for rec in &records {
        w.write_record(&header, rec).unwrap();
    }
    w.into_inner().finish().unwrap();
    assert_eq!(stock_records(&fs::read(&path).unwrap()), records);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn the_reader_builder_reads_a_file_and_reports_a_missing_one() {
    let dir = temp_dir();
    let path = dir.join("fx.bam");
    fs::write(&path, bytes()).unwrap();
    let mut r = reader::Builder.build_from_path(&path).unwrap();
    r.read_header().unwrap();
    assert_eq!(collect(r.records()), stock_records(&bytes()));
    let missing = reader::Builder.build_from_path(dir.join("none.bam"));
    assert_eq!(
        missing.map(|_| ()).unwrap_err().kind(),
        io::ErrorKind::NotFound
    );
    fs::remove_dir_all(&dir).unwrap();
}
