//! Cycle 8, batch B: `bgzf::Reader`, the threaded drop-in for `noodles_bgzf::io::Reader`.
//!
//! Every expected value comes from the stock `noodles_bgzf` reader on the same bytes, or from the
//! payload the fixture was built from. The fixtures are BGZF files written block by block with the
//! stock writer, so the block layout (sizes, empty blocks, EOF marker) is known.

use super::*;
use crate::{bgzf as pbgzf, writer::BGZF_EOF};
use bgzf::{VirtualPosition, gzi, io::Seek as _};
use std::{
    io::{BufRead, Read, SeekFrom, Write},
    panic::{AssertUnwindSafe, catch_unwind},
    sync::mpsc,
    time::Duration,
};

type Stock = bgzf::io::Reader<Cursor<Vec<u8>>>;
type Ours = pbgzf::Reader<Cursor<Vec<u8>>>;

// ---------------------------------------------------------------------------------------------
// Fixtures
// ---------------------------------------------------------------------------------------------

/// A BGZF file with a known layout.
struct Layout {
    bytes: Vec<u8>,
    /// All the uncompressed data, in order.
    data: Vec<u8>,
    /// `(compressed offset, compressed length, uncompressed start, uncompressed length)`.
    blocks: Vec<(u64, usize, usize, usize)>,
}

impl Layout {
    /// A virtual position `upos` bytes into block `i`.
    fn vpos(&self, i: usize, upos: u16) -> VirtualPosition {
        VirtualPosition::try_from((self.blocks[i].0, upos)).unwrap()
    }

    /// The gzi index of the nonempty blocks that do not start the file.
    fn gzi(&self) -> gzi::Index {
        gzi::Index::from(
            self.blocks
                .iter()
                .filter(|b| b.3 > 0 && b.0 > 0)
                .map(|b| (b.0, b.2 as u64))
                .collect::<Vec<_>>(),
        )
    }
}

fn payload(rng: &mut TestRng, n: usize) -> Vec<u8> {
    if rng.gen_range(2) == 0 {
        (0..n).map(|_| rng.gen_range(256) as u8).collect()
    } else {
        let w = 1 + rng.gen_range(9);
        (0..n).map(|i| b"ACGTN"[(i / w) % 5]).collect()
    }
}

/// Writes one block per entry of `sizes` with the stock writer; a size of 0 is an empty block.
fn layout(seed: u64, sizes: &[usize], eof: bool) -> Layout {
    let mut rng = TestRng::new(seed);
    let mut bytes = Vec::new();
    let mut data = Vec::new();
    let mut blocks = Vec::new();
    for &n in sizes {
        let start = bytes.len();
        let block = payload(&mut rng, n);
        if n == 0 {
            bytes.extend_from_slice(&BGZF_EOF);
        } else {
            let mut w = bgzf::io::Writer::new(Vec::new());
            w.write_all(&block).unwrap();
            w.flush().unwrap();
            bytes.extend_from_slice(&w.into_inner());
        }
        blocks.push((start as u64, bytes.len() - start, data.len(), n));
        data.extend_from_slice(&block);
    }
    if eof {
        bytes.extend_from_slice(&BGZF_EOF);
    }
    Layout {
        bytes,
        data,
        blocks,
    }
}

/// Empty blocks at the start, in a row, in the middle and at the end, and a block of the largest
/// size the stock writer makes.
fn mixed(eof: bool) -> Layout {
    layout(
        0xC8B0_0001,
        &[0, 100, 0, 0, 5_000, 65_280, 1, 0, 300, 65_280, 7, 0],
        eof,
    )
}

/// 300 small and mid-size blocks: enough for the read-ahead to grow and be dropped.
fn many() -> Layout {
    let mut rng = TestRng::new(0xC8B0_0002);
    let sizes: Vec<usize> = (0..300).map(|_| 1 + rng.gen_range(20_000)).collect();
    layout(0xC8B0_0003, &sizes, true)
}

fn stock(bytes: &[u8]) -> Stock {
    bgzf::io::Reader::new(Cursor::new(bytes.to_vec()))
}

fn ours(bytes: &[u8]) -> Ours {
    pbgzf::Reader::new(Cursor::new(bytes.to_vec()))
}

fn ours_with(bytes: &[u8], b: pbgzf::Builder) -> Ours {
    b.build_from_reader(Cursor::new(bytes.to_vec())).unwrap()
}

fn pool(threads: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(threads)
            .build()
            .unwrap(),
    )
}

/// Runs `f` on its own thread and fails, instead of hanging the suite, if it does not return.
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

/// What reading a stream with `read` calls of `step` bytes gives.
#[derive(Debug, PartialEq)]
struct Trace {
    data: Vec<u8>,
    /// The virtual position before the first read and after each read.
    positions: Vec<VirtualPosition>,
    /// The kind of the error that ended the reading, if any.
    error: Option<io::ErrorKind>,
}

fn drive<R: Read + bgzf::io::Read>(r: &mut R, step: usize) -> Trace {
    let mut t = Trace {
        data: Vec::new(),
        positions: vec![r.virtual_position()],
        error: None,
    };
    let mut buf = vec![0; step];
    loop {
        match r.read(&mut buf) {
            Ok(0) => break,
            Ok(n) => {
                t.data.extend_from_slice(&buf[..n]);
                t.positions.push(r.virtual_position());
            }
            Err(e) => {
                t.error = Some(e.kind());
                break;
            }
        }
    }
    t
}

/// The sizes of what `fill_buf` returns, until the end or an error.
fn fill_buf_sizes<R: BufRead>(r: &mut R) -> (Vec<usize>, Option<io::ErrorKind>) {
    let mut sizes = Vec::new();
    loop {
        match r.fill_buf() {
            Ok([]) => return (sizes, None),
            Ok(b) => {
                sizes.push(b.len());
                let n = b.len();
                r.consume(n);
            }
            Err(e) => return (sizes, Some(e.kind())),
        }
    }
}

/// Flips a bit of the CRC32 in the trailer of block `i`.
fn with_bad_crc(l: &Layout, i: usize) -> Vec<u8> {
    let (c, len, _, _) = l.blocks[i];
    let mut b = l.bytes.clone();
    b[c as usize + len - 8] ^= 0x01;
    b
}

/// The reader that gives one byte per `read` call and cannot seek.
struct OneByteNoSeek(Cursor<Vec<u8>>);

impl Read for OneByteNoSeek {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let n = buf.len().min(1);
        self.0.read(&mut buf[..n])
    }
}

fn assert_send_sync<T: Send + Sync>() {}

// ---------------------------------------------------------------------------------------------
// Same bytes and same virtual positions as stock
// ---------------------------------------------------------------------------------------------

fn assert_same_as_stock(l: &Layout, steps: &[usize]) {
    for &step in steps {
        let want = drive(&mut stock(&l.bytes), step);
        assert_eq!(want.error, None, "the stock reader failed on the fixture");
        let got = drive(&mut ours(&l.bytes), step);
        assert_eq!(got, want, "step {step}");
    }
}

#[test]
fn reads_the_payload_and_gives_the_stock_positions_with_an_eof_marker() {
    let l = mixed(true);
    assert_same_as_stock(&l, &[1, 7, 4_096, 65_536]);
    assert_eq!(drive(&mut ours(&l.bytes), 8_192).data, l.data);
}

#[test]
fn reads_the_payload_and_gives_the_stock_positions_without_an_eof_marker() {
    let l = mixed(false);
    assert_same_as_stock(&l, &[1, 7, 4_096, 65_536]);
    assert_eq!(drive(&mut ours(&l.bytes), 8_192).data, l.data);
}

#[test]
fn an_empty_file_reads_nothing_and_has_the_stock_position() {
    assert_same_as_stock(&layout(1, &[], false), &[1, 100]);
}

#[test]
fn a_file_of_only_the_eof_marker_reads_nothing_and_has_the_stock_position() {
    assert_same_as_stock(&layout(1, &[], true), &[1, 100]);
}

#[test]
fn a_file_of_only_empty_blocks_has_the_stock_positions() {
    assert_same_as_stock(&layout(1, &[0, 0, 0], false), &[1, 100]);
    assert_same_as_stock(&layout(1, &[0, 0, 0], true), &[1, 100]);
}

#[test]
fn many_blocks_read_the_same_as_stock() {
    let l = many();
    assert_same_as_stock(&l, &[1_000, 65_536]);
}

#[test]
fn fill_buf_returns_one_block_at_a_time_like_stock() {
    for l in [mixed(true), mixed(false), many()] {
        let want = fill_buf_sizes(&mut stock(&l.bytes));
        let nonempty: Vec<usize> = l.blocks.iter().map(|b| b.3).filter(|&n| n > 0).collect();
        assert_eq!(
            want,
            (nonempty, None),
            "the stock reader differs from the layout"
        );
        assert_eq!(fill_buf_sizes(&mut ours(&l.bytes)), want);
    }
}

#[test]
fn a_partial_fill_buf_then_read_continues_in_the_block() {
    let l = mixed(true);
    let mut r = ours(&l.bytes);
    let n = r.fill_buf().unwrap().len();
    assert_eq!(n, 100);
    r.consume(40);
    assert_eq!(r.virtual_position(), l.vpos(1, 40));
    let mut buf = [0; 60];
    r.read_exact(&mut buf).unwrap();
    assert_eq!(&buf[..], &l.data[40..100]);
    assert_eq!(r.virtual_position(), l.vpos(2, 0));
}

#[test]
fn read_exact_across_blocks_reads_the_payload() {
    let l = mixed(true);
    let mut r = ours(&l.bytes);
    let mut buf = vec![0; l.data.len()];
    r.read_exact(&mut buf).unwrap();
    assert_eq!(buf, l.data);
}

#[test]
fn read_exact_at_the_end_fails_with_unexpected_eof_like_stock() {
    let l = mixed(true);
    let mut want = stock(&l.bytes);
    let mut got = ours(&l.bytes);
    let mut buf = vec![0; l.data.len() + 1];
    let want_err = want.read_exact(&mut buf).unwrap_err().kind();
    let got_err = got.read_exact(&mut buf).unwrap_err().kind();
    assert_eq!(want_err, io::ErrorKind::UnexpectedEof);
    assert_eq!(got_err, want_err);
    assert_eq!(got.virtual_position(), want.virtual_position());
}

#[test]
fn the_position_counts_compressed_bytes_read_like_stock() {
    let l = mixed(true);
    let mut want = stock(&l.bytes);
    let mut got = ours(&l.bytes);
    let mut buf = vec![0; 5_050];
    want.read_exact(&mut buf).unwrap();
    got.read_exact(&mut buf).unwrap();
    assert_eq!(got.position(), want.position());
    assert_eq!(got.virtual_position(), want.virtual_position());
}

// ---------------------------------------------------------------------------------------------
// Sources, threads and pools
// ---------------------------------------------------------------------------------------------

#[test]
fn a_source_that_gives_one_byte_per_read_and_cannot_seek_reads_the_payload() {
    let l = mixed(true);
    let mut r = pbgzf::Reader::new(OneByteNoSeek(Cursor::new(l.bytes.clone())));
    let t = drive(&mut r, 1_000);
    assert_eq!(t.error, None);
    assert_eq!(t.data, l.data);
}

#[test]
fn a_byte_at_a_time_source_gives_the_stock_positions() {
    let l = mixed(true);
    let want = drive(&mut stock(&l.bytes), 333);
    let got = drive(
        &mut pbgzf::Reader::new(OneByteNoSeek(Cursor::new(l.bytes.clone()))),
        333,
    );
    assert_eq!(got, want);
}

macro_rules! thread_tests {
    ($($name:ident: $threads:expr),*) => {$(
        #[test]
        fn $name() {
            let l = many();
            let want = drive(&mut stock(&l.bytes), 4_000);
            let b = pbgzf::Builder::default().threads($threads);
            let got = drive(&mut ours_with(&l.bytes, b), 4_000);
            assert_eq!(got, want);
            assert_eq!(got.data, l.data);
        }
    )*};
}

thread_tests!(
    reads_the_same_as_stock_with_1_thread: 1,
    reads_the_same_as_stock_with_2_threads: 2,
    reads_the_same_as_stock_with_4_threads: 4,
    reads_the_same_as_stock_with_12_threads: 12
);

#[test]
fn readers_that_share_one_pool_read_the_payload_at_the_same_time() {
    let l = Arc::new(many());
    let shared = pool(3);
    let handles: Vec<_> = (0..6)
        .map(|_| {
            let (l, shared) = (Arc::clone(&l), Arc::clone(&shared));
            std::thread::spawn(move || {
                let b = pbgzf::Builder::default().thread_pool(shared);
                drive(&mut ours_with(&l.bytes, b), 3_000).data == l.data
            })
        })
        .collect();
    for h in handles {
        assert!(h.join().unwrap());
    }
}

#[test]
fn the_default_reader_uses_the_global_pool_and_reads_the_payload() {
    let l = many();
    let t = drive(&mut ours(&l.bytes), 5_000);
    assert_eq!(t.data, l.data);
}

#[test]
fn a_reader_used_inside_its_own_one_thread_pool_does_not_deadlock() {
    let l = Arc::new(many());
    watchdog("one-thread pool", move || {
        let p = pool(1);
        let b = pbgzf::Builder::default().thread_pool(Arc::clone(&p));
        let mut r = ours_with(&l.bytes, b);
        let got = p.install(|| drive(&mut r, 2_500));
        assert_eq!(got.data, l.data);
    });
}

#[test]
fn a_reader_used_inside_a_worker_of_a_wider_pool_does_not_deadlock() {
    let l = Arc::new(many());
    watchdog("four-thread pool", move || {
        let p = pool(4);
        let b = pbgzf::Builder::default().thread_pool(Arc::clone(&p));
        let mut r = ours_with(&l.bytes, b);
        let got = p.install(|| drive(&mut r, 2_500));
        assert_eq!(got.data, l.data);
    });
}

#[test]
fn a_default_reader_used_inside_a_worker_of_another_pool_does_not_deadlock() {
    let l = Arc::new(many());
    watchdog("current pool", move || {
        let p = pool(1);
        let got = p.install(|| drive(&mut ours(&l.bytes), 2_500));
        assert_eq!(got.data, l.data);
    });
}

#[test]
fn many_readers_inside_the_workers_of_one_pool_do_not_deadlock() {
    let l = Arc::new(many());
    watchdog("nested readers", move || {
        let p = pool(2);
        let l2 = Arc::clone(&l);
        let p2 = Arc::clone(&p);
        let ok = p.install(move || {
            use rayon::prelude::*;
            (0..8).into_par_iter().all(|_| {
                let b = pbgzf::Builder::default().thread_pool(Arc::clone(&p2));
                drive(&mut ours_with(&l2.bytes, b), 4_000).data == l2.data
            })
        });
        assert!(ok);
    });
}

#[test]
fn the_reader_is_send_and_sync_for_a_send_and_sync_source() {
    assert_send_sync::<pbgzf::Reader<Cursor<Vec<u8>>>>();
    assert_send_sync::<pbgzf::Builder>();
}

#[test]
fn dropping_a_reader_with_read_ahead_leaves_the_pool_usable() {
    let l = Arc::new(many());
    watchdog("early drop", move || {
        let p = pool(2);
        for _ in 0..50 {
            let b = pbgzf::Builder::default().thread_pool(Arc::clone(&p));
            let mut r = ours_with(&l.bytes, b);
            let mut buf = [0; 10];
            r.read_exact(&mut buf).unwrap();
            drop(r);
        }
        assert_eq!(p.install(|| 6 * 7), 42);
    });
}

#[test]
fn dropping_a_reader_that_was_never_read_is_fine() {
    let l = many();
    drop(ours(&l.bytes));
}

// ---------------------------------------------------------------------------------------------
// Damaged input
// ---------------------------------------------------------------------------------------------

/// Reads `bytes` with both readers and compares what was delivered and the error kind.
fn assert_same_delivery_and_error(bytes: &[u8], what: &str) {
    for step in [1_000, 65_536] {
        let want = drive(&mut stock(bytes), step);
        let got = drive(&mut ours(bytes), step);
        assert_eq!(got.data, want.data, "{what}, step {step}: delivered bytes");
        assert_eq!(got.error, want.error, "{what}, step {step}: error kind");
    }
}

#[test]
fn a_bad_crc_in_the_first_block_fails_like_stock() {
    let l = mixed(true);
    let bytes = with_bad_crc(&l, 1);
    let want = drive(&mut stock(&bytes), 1_000);
    assert_eq!(want.error, Some(io::ErrorKind::InvalidData));
    assert!(want.data.is_empty());
    assert_same_delivery_and_error(&bytes, "first block");
}

#[test]
fn a_bad_crc_in_a_middle_block_delivers_the_blocks_before_it_then_fails() {
    let l = many();
    let bad = 150;
    let bytes = with_bad_crc(&l, bad);
    let before = l.blocks[bad].2;
    let got = drive(&mut ours(&bytes), 777);
    assert_eq!(got.data, l.data[..before]);
    assert_eq!(got.error, Some(io::ErrorKind::InvalidData));
    assert_same_delivery_and_error(&bytes, "middle block");
}

#[test]
fn a_bad_crc_in_the_last_block_delivers_the_blocks_before_it_then_fails() {
    let l = many();
    let bad = l.blocks.len() - 1;
    let bytes = with_bad_crc(&l, bad);
    let before = l.blocks[bad].2;
    let got = drive(&mut ours(&bytes), 777);
    assert_eq!(got.data, l.data[..before]);
    assert_eq!(got.error, Some(io::ErrorKind::InvalidData));
    assert_same_delivery_and_error(&bytes, "last block");
}

#[test]
fn a_bad_crc_is_ignored_when_the_check_is_off() {
    let l = many();
    let bytes = with_bad_crc(&l, 77);
    let b = pbgzf::Builder::default().verify_crc(false);
    let got = drive(&mut ours_with(&bytes, b), 4_000);
    assert_eq!(got.error, None);
    assert_eq!(got.data, l.data);
}

#[test]
fn a_bad_crc_is_found_with_the_default_builder() {
    let l = many();
    let bytes = with_bad_crc(&l, 77);
    let got = drive(&mut ours_with(&bytes, pbgzf::Builder::default()), 4_000);
    assert_eq!(got.error, Some(io::ErrorKind::InvalidData));
}

#[test]
fn a_wrong_magic_in_a_block_header_fails_like_stock() {
    let l = many();
    for &i in &[0usize, 120, 299] {
        let mut bytes = l.bytes.clone();
        bytes[l.blocks[i].0 as usize] ^= 0xff;
        assert_same_delivery_and_error(&bytes, &format!("magic of block {i}"));
        let got = drive(&mut ours(&bytes), 999);
        assert_eq!(got.data, l.data[..l.blocks[i].2]);
        assert_eq!(got.error, Some(io::ErrorKind::InvalidData));
    }
}

/// A difference from stock: stock reads a frame of the length the junk header names and fails
/// with `UnexpectedEof` or `InvalidData`, depending on that length. This reader checks the magic
/// first, as the format says, so random bytes are always `InvalidData`.
#[test]
fn input_that_is_not_bgzf_fails_with_invalid_data() {
    for seed in 0..20u64 {
        let mut rng = TestRng::new(0xC8B0_0010 + seed);
        let mut junk: Vec<u8> = (0..4_096).map(|_| rng.gen_range(256) as u8).collect();
        junk[0] = 0x1f; // not the magic of a gzip member with the BGZF extra field
        junk[1] = 0x00;
        let got = drive(&mut ours(&junk), 100);
        assert_eq!(got.error, Some(io::ErrorKind::InvalidData), "seed {seed}");
        assert!(got.data.is_empty(), "seed {seed}");
    }
}

#[test]
fn plain_gzip_without_the_bgzf_extra_field_fails_with_invalid_data_like_stock() {
    let mut gz = vec![0x1f, 0x8b, 8, 0, 0, 0, 0, 0, 0, 0xff];
    gz.extend_from_slice(&[3, 0]);
    gz.extend_from_slice(&[0; 8]);
    assert_eq!(
        drive(&mut stock(&gz), 100).error,
        Some(io::ErrorKind::InvalidData)
    );
    assert_same_delivery_and_error(&gz, "plain gzip");
}

#[test]
fn a_cut_in_a_block_body_delivers_the_blocks_before_it_then_fails_like_stock() {
    let l = many();
    for &i in &[0usize, 1, 40, 299] {
        let (c, len, ustart, _) = l.blocks[i];
        for cut in [
            c as usize + 18 + 1,
            c as usize + len / 2,
            c as usize + len - 9,
        ] {
            let bytes = l.bytes[..cut].to_vec();
            assert_same_delivery_and_error(&bytes, &format!("body of block {i}, cut {cut}"));
            let got = drive(&mut ours(&bytes), 5_000);
            assert_eq!(got.data, l.data[..ustart]);
            assert_eq!(got.error, Some(io::ErrorKind::UnexpectedEof));
        }
    }
}

#[test]
fn a_cut_in_a_trailer_delivers_the_blocks_before_it_then_fails_like_stock() {
    let l = many();
    for &i in &[0usize, 150, 299] {
        let (c, len, ustart, _) = l.blocks[i];
        for cut in [c as usize + len - 7, c as usize + len - 1] {
            let bytes = l.bytes[..cut].to_vec();
            assert_same_delivery_and_error(&bytes, &format!("trailer of block {i}, cut {cut}"));
            let got = drive(&mut ours(&bytes), 5_000);
            assert_eq!(got.data, l.data[..ustart]);
            assert_eq!(got.error, Some(io::ErrorKind::UnexpectedEof));
        }
    }
}

#[test]
fn a_cut_at_a_block_boundary_reads_like_stock_without_an_error() {
    let l = many();
    for &i in &[0usize, 1, 150, 299] {
        let cut = l.blocks[i].0 as usize;
        let bytes = l.bytes[..cut].to_vec();
        let want = drive(&mut stock(&bytes), 4_000);
        assert_eq!(want.error, None);
        assert_eq!(drive(&mut ours(&bytes), 4_000), want);
    }
}

/// A difference from stock: a file that ends inside a block header is an error here, where stock
/// reports a clean end for 1 to 17 bytes.
#[test]
fn a_cut_inside_a_block_header_delivers_the_blocks_before_it_then_fails() {
    let l = many();
    for &i in &[1usize, 150, 299] {
        let (c, _, ustart, _) = l.blocks[i];
        for extra in [1usize, 5, 17] {
            let bytes = l.bytes[..c as usize + extra].to_vec();
            let got = drive(&mut ours(&bytes), 4_000);
            assert_eq!(got.data, l.data[..ustart], "block {i}, {extra} bytes");
            assert_eq!(got.error, Some(io::ErrorKind::UnexpectedEof));
        }
    }
}

/// A difference from stock: bytes that do not start with the BGZF magic are `InvalidData` here,
/// also where their size field runs past the end of the file. Stock reads the size field first
/// and reports `UnexpectedEof` there.
#[test]
fn a_seek_into_a_block_fails_with_invalid_data_where_stock_reports_unexpected_eof() {
    let l = mixed(true);
    // One byte into the EOF marker block: the size field of those bytes reads 0x0300, a frame of
    // 769 bytes, but 27 are left.
    let at = (l.bytes.len() - BGZF_EOF.len() + 1) as u64;
    let pos = VirtualPosition::try_from((at, 0)).unwrap();
    let want = stock(&l.bytes).seek(pos).unwrap_err();
    assert_eq!(want.kind(), io::ErrorKind::UnexpectedEof);
    let got = ours(&l.bytes).seek(pos).unwrap_err();
    assert_eq!(got.kind(), io::ErrorKind::InvalidData);
}

/// The same difference when reading on: garbage after the EOF marker block.
#[test]
fn garbage_after_the_last_block_fails_with_invalid_data_where_stock_reports_unexpected_eof() {
    let l = mixed(true);
    let mut bytes = l.bytes.clone();
    // Not a block header; its size field reads 0xabab, past the end of the file.
    bytes.extend_from_slice(&[0xab; 20]);
    let want = drive(&mut stock(&bytes), 4_000);
    assert_eq!(want.data, l.data);
    assert_eq!(want.error, Some(io::ErrorKind::UnexpectedEof));
    let got = drive(&mut ours(&bytes), 4_000);
    assert_eq!(got.data, l.data);
    assert_eq!(got.error, Some(io::ErrorKind::InvalidData));
}

/// A difference from stock: a block that inflates to fewer bytes than its `ISIZE` field says is
/// `InvalidData` here. Stock ignores the inflated length and computes the CRC32 over the rest of
/// its buffer too, which holds zeros in a new reader.
#[test]
fn a_block_that_inflates_to_less_than_its_size_fails_where_stock_can_accept_it() {
    let written = b"noodles\0";
    let mut writer = bgzf::io::Writer::new(Vec::new());
    writer.write_all(&written[..7]).unwrap();
    let mut bytes = writer.finish().unwrap();
    // The trailer of a block that lost the last byte, a zero, to damage: the CRC32 and the size
    // (`ISIZE`, RFC 1952) are those of the 8 bytes that were written.
    let end = bytes.len() - BGZF_EOF.len();
    let mut crc = libdeflater::Crc::new();
    crc.update(written);
    bytes[end - 8..end - 4].copy_from_slice(&crc.sum().to_le_bytes());
    bytes[end - 4..end].copy_from_slice(&(written.len() as u32).to_le_bytes());

    let want = drive(&mut stock(&bytes), 100);
    assert_eq!((want.data.as_slice(), want.error), (&written[..], None));
    let got = drive(&mut ours(&bytes), 100);
    assert_eq!(got.data, b"");
    assert_eq!(got.error, Some(io::ErrorKind::InvalidData));
}

#[test]
fn a_reader_that_failed_reports_the_end_until_the_next_seek() {
    let l = many();
    let bad = 100;
    let bytes = with_bad_crc(&l, bad);
    let mut r = ours(&bytes);
    let first = drive(&mut r, 1_000);
    assert_eq!(first.error, Some(io::ErrorKind::InvalidData));
    let mut buf = [0; 10];
    for _ in 0..3 {
        assert_eq!(r.read(&mut buf).unwrap(), 0);
    }
    assert_eq!(r.virtual_position(), l.vpos(bad, 0));
    r.seek(l.vpos(3, 5)).unwrap();
    let again = drive(&mut r, 1_000);
    assert_eq!(again.error, Some(io::ErrorKind::InvalidData));
    assert_eq!(again.data, l.data[l.blocks[3].2 + 5..l.blocks[bad].2]);
}

#[test]
fn an_isize_over_the_block_limit_fails_with_invalid_data_after_the_blocks_before_it() {
    let l = many();
    let i = 60;
    let (c, len, ustart, _) = l.blocks[i];
    let mut bytes = l.bytes.clone();
    bytes[c as usize + len - 4..c as usize + len].copy_from_slice(&u32::MAX.to_le_bytes());
    let got = drive(&mut ours(&bytes), 3_000);
    assert_eq!(got.data, l.data[..ustart]);
    assert_eq!(got.error, Some(io::ErrorKind::InvalidData));
}

#[test]
fn an_isize_that_does_not_match_the_block_fails_with_invalid_data() {
    let l = many();
    let i = 60;
    let (c, len, ustart, ulen) = l.blocks[i];
    let mut bytes = l.bytes.clone();
    bytes[c as usize + len - 4..c as usize + len].copy_from_slice(&(ulen as u32 + 1).to_le_bytes());
    let got = drive(&mut ours(&bytes), 3_000);
    assert_eq!(got.data, l.data[..ustart]);
    assert_eq!(got.error, Some(io::ErrorKind::InvalidData));
}

#[test]
fn a_bsize_larger_than_the_file_fails_with_unexpected_eof_without_a_huge_read() {
    let l = many();
    let i = 299;
    let (c, _, ustart, _) = l.blocks[i];
    let mut bytes = l.bytes.clone();
    // BSIZE is the u16 at header offset 16; 65535 means a 64 KiB frame, but the file is shorter.
    let at = c as usize + 16;
    bytes[at..at + 2].copy_from_slice(&u16::MAX.to_le_bytes());
    bytes.truncate(c as usize + 100);
    let got = drive(&mut ours(&bytes), 3_000);
    assert_eq!(got.data, l.data[..ustart]);
    assert_eq!(got.error, Some(io::ErrorKind::UnexpectedEof));
}

// ---------------------------------------------------------------------------------------------
// Seeking
// ---------------------------------------------------------------------------------------------

#[test]
fn seeking_inside_the_read_ahead_reads_the_payload_from_there() {
    let l = many();
    let mut r = ours(&l.bytes);
    let mut sink = vec![0; l.blocks[40].2 + 123];
    r.read_exact(&mut sink).unwrap();
    for &(b, u) in &[(2usize, 17u16), (1, 0), (200, 9), (41, 0), (299, 0)] {
        let pos = l.vpos(b, u);
        assert_eq!(r.seek(pos).unwrap(), pos);
        assert_eq!(r.virtual_position(), pos);
        let from = l.blocks[b].2 + usize::from(u);
        let mut buf = vec![0; 3_000.min(l.data.len() - from)];
        r.read_exact(&mut buf).unwrap();
        assert_eq!(buf, l.data[from..from + buf.len()], "block {b}");
    }
}

#[test]
fn seeking_then_reading_to_the_end_gives_the_rest_of_the_payload() {
    let l = many();
    let mut r = ours(&l.bytes);
    let mut sink = vec![0; 100_000];
    r.read_exact(&mut sink).unwrap();
    r.seek(l.vpos(120, 3)).unwrap();
    let t = drive(&mut r, 10_000);
    assert_eq!(t.error, None);
    assert_eq!(t.data, l.data[l.blocks[120].2 + 3..]);
}

#[test]
fn seeking_matches_stock_for_every_block_start_and_the_same_positions_after_reading() {
    let l = mixed(true);
    for (i, b) in l.blocks.iter().enumerate() {
        if b.3 == 0 {
            continue;
        }
        let pos = l.vpos(i, 0);
        let mut want = stock(&l.bytes);
        let mut got = ours(&l.bytes);
        assert_eq!(
            got.seek(pos).unwrap(),
            want.seek_to_virtual_position(pos).unwrap()
        );
        assert_eq!(got.virtual_position(), want.virtual_position());
        assert_eq!(drive(&mut got, 1_234), drive(&mut want, 1_234), "block {i}");
    }
}

#[test]
fn seeking_to_the_end_of_a_block_matches_stock() {
    let l = mixed(true);
    for (i, b) in l.blocks.iter().enumerate() {
        if b.3 == 0 || b.3 > usize::from(u16::MAX) {
            continue;
        }
        let pos = l.vpos(i, b.3 as u16);
        let mut want = stock(&l.bytes);
        let mut got = ours(&l.bytes);
        assert_eq!(
            got.seek(pos).unwrap(),
            want.seek_to_virtual_position(pos).unwrap()
        );
        assert_eq!(got.virtual_position(), want.virtual_position(), "block {i}");
        assert_eq!(drive(&mut got, 1_234), drive(&mut want, 1_234), "block {i}");
    }
}

#[test]
fn seeking_past_the_end_of_a_block_fails_with_invalid_input_like_stock() {
    let l = mixed(true);
    let pos = l.vpos(1, 101);
    let want = stock(&l.bytes)
        .seek_to_virtual_position(pos)
        .unwrap_err()
        .kind();
    assert_eq!(want, io::ErrorKind::InvalidInput);
    assert_eq!(ours(&l.bytes).seek(pos).unwrap_err().kind(), want);
}

#[test]
fn seeking_to_the_eof_marker_matches_stock() {
    let l = mixed(true);
    let pos = VirtualPosition::try_from((l.bytes.len() as u64 - 28, 0)).unwrap();
    let mut want = stock(&l.bytes);
    let mut got = ours(&l.bytes);
    assert_eq!(
        got.seek(pos).unwrap(),
        want.seek_to_virtual_position(pos).unwrap()
    );
    assert_eq!(got.virtual_position(), want.virtual_position());
    assert_eq!(drive(&mut got, 100), drive(&mut want, 100));
}

#[test]
fn seeking_past_the_end_of_the_file_matches_stock() {
    let l = mixed(true);
    let pos = VirtualPosition::try_from((l.bytes.len() as u64 + 1_000, 0)).unwrap();
    let mut want = stock(&l.bytes);
    let mut got = ours(&l.bytes);
    let want_r = want.seek_to_virtual_position(pos);
    let got_r = got.seek(pos);
    assert_eq!(got_r.is_ok(), want_r.is_ok());
    assert_eq!(got.virtual_position(), want.virtual_position());
    assert_eq!(drive(&mut got, 100), drive(&mut want, 100));
}

#[test]
fn the_seek_trait_method_and_the_inherent_method_do_the_same() {
    let l = many();
    let pos = l.vpos(10, 4);
    let mut a = ours(&l.bytes);
    let mut b = ours(&l.bytes);
    a.seek_to_virtual_position(pos).unwrap();
    b.seek(pos).unwrap();
    assert_eq!(drive(&mut a, 999), drive(&mut b, 999));
}

#[test]
fn seeking_back_to_the_current_block_start_rereads_from_there() {
    let l = many();
    let mut r = ours(&l.bytes);
    r.seek(l.vpos(5, 50)).unwrap();
    let mut buf = [0; 100];
    r.read_exact(&mut buf).unwrap();
    r.seek(l.vpos(5, 20)).unwrap();
    assert_eq!(r.virtual_position(), l.vpos(5, 20));
    r.read_exact(&mut buf).unwrap();
    let from = l.blocks[5].2 + 20;
    assert_eq!(&buf[..], &l.data[from..from + 100]);
}

#[test]
fn a_seek_to_the_loaded_block_after_get_mut_reads_the_source_again() {
    let first = layout(0xC8B0_0098, &[500, 500], true);
    let other = layout(0xC8B0_0099, &[500, 500], true);
    let mut r = ours(&first.bytes);
    r.seek(first.vpos(0, 0)).unwrap();
    // The source is replaced behind the reader's back: the seek must read the block again.
    *r.get_mut() = Cursor::new(other.bytes.clone());
    r.seek(first.vpos(0, 0)).unwrap();
    let mut buf = [0; 500];
    r.read_exact(&mut buf).unwrap();
    assert_eq!(&buf[..], &other.data[..500]);
}

#[test]
fn seeking_by_a_gzi_index_matches_stock() {
    let l = mixed(true);
    let index = l.gzi();
    for &u in &[
        0usize,
        1,
        99,
        100,
        101,
        5_099,
        5_100,
        70_000,
        70_380,
        l.data.len() - 1,
    ] {
        let mut want = stock(&l.bytes);
        let mut got = ours(&l.bytes);
        let w = want
            .seek_with_index(&index, SeekFrom::Start(u as u64))
            .unwrap();
        let g = got
            .seek_with_index(&index, SeekFrom::Start(u as u64))
            .unwrap();
        assert_eq!(g, w);
        assert_eq!(got.virtual_position(), want.virtual_position(), "u {u}");
        let mut buf = vec![0; 2_000.min(l.data.len() - u)];
        got.read_exact(&mut buf).unwrap();
        assert_eq!(buf, l.data[u..u + buf.len()], "u {u}");
    }
}

#[test]
fn seeking_by_a_gzi_index_from_the_end_or_the_current_position_is_unsupported() {
    let l = mixed(true);
    let index = l.gzi();
    let mut r = ours(&l.bytes);
    for from in [SeekFrom::End(0), SeekFrom::Current(1)] {
        assert_eq!(
            r.seek_with_index(&index, from).unwrap_err().kind(),
            io::ErrorKind::Unsupported
        );
    }
}

#[test]
fn seek_by_uncompressed_position_reads_the_payload_from_there() {
    let l = many();
    let index = l.gzi();
    let mut r = ours(&l.bytes);
    for &u in &[0usize, 12_345, 1_000_000] {
        assert_eq!(
            r.seek_by_uncompressed_position(&index, u as u64).unwrap(),
            u as u64
        );
        let mut buf = [0; 400];
        r.read_exact(&mut buf).unwrap();
        assert_eq!(&buf[..], &l.data[u..u + 400]);
    }
}

// ---------------------------------------------------------------------------------------------
// The range hint is only a hint
// ---------------------------------------------------------------------------------------------

fn hint_then_read_on(l: &Layout, from: usize, to: usize) {
    let mut r = ours_with(&l.bytes, pbgzf::Builder::default().threads(3));
    let start = l.vpos(from, 7);
    let end = l.vpos(to, 3);
    r.hints().set(vec![
        csi::binning_index::index::reference_sequence::bin::Chunk::new(start, end),
    ]);
    r.seek(start).unwrap();
    let t = drive(&mut r, 6_000);
    assert_eq!(t.error, None, "hint {from}..{to}");
    assert_eq!(t.data, l.data[l.blocks[from].2 + 7..], "hint {from}..{to}");
}

#[test]
fn a_small_range_hint_does_not_end_the_data() {
    let l = many();
    hint_then_read_on(&l, 10, 10);
    hint_then_read_on(&l, 10, 11);
}

#[test]
fn a_large_range_hint_does_not_end_the_data() {
    let l = many();
    hint_then_read_on(&l, 10, 90);
    hint_then_read_on(&l, 0, 299);
}

#[test]
fn a_range_hint_in_front_of_the_start_is_ignored() {
    let l = many();
    hint_then_read_on(&l, 50, 40);
}

// ---------------------------------------------------------------------------------------------
// Panics in a job
// ---------------------------------------------------------------------------------------------

#[test]
fn a_panic_in_an_inflate_job_reaches_the_caller_and_ends_the_reader() {
    use crate::stream_reader::test_hooks::arm_inflate_panic;

    let l = Arc::new(many());
    for (threads, k) in [(1usize, 0usize), (2, 1), (3, 2)] {
        let l = Arc::clone(&l);
        watchdog(&format!("panic, threads {threads}, k {k}"), move || {
            let calls = Arc::new(AtomicUsize::new(0));
            let c2 = Arc::clone(&calls);
            let p = Arc::new(
                rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .start_handler(move |_| arm_inflate_panic(Arc::clone(&c2), k))
                    .build()
                    .unwrap(),
            );
            let b = pbgzf::Builder::default().thread_pool(p);
            let mut r = ours_with(&l.bytes, b);
            let res = catch_unwind(AssertUnwindSafe(|| {
                let mut buf = vec![0; 8_192];
                while r.read(&mut buf).unwrap() > 0 {}
            }));
            let payload = res.expect_err("the job panic must reach the caller");
            let msg = payload
                .downcast_ref::<&str>()
                .map(|s| s.to_string())
                .or_else(|| payload.downcast_ref::<String>().cloned())
                .unwrap_or_default();
            assert!(msg.contains("injected inflate_batch panic"), "{msg}");
            // The reader is finished, it does not hang and gives no more data.
            let mut buf = [0; 16];
            for _ in 0..3 {
                assert_eq!(r.read(&mut buf).unwrap(), 0);
            }
        });
    }
}

// ---------------------------------------------------------------------------------------------
// Builder
// ---------------------------------------------------------------------------------------------

#[test]
fn the_read_ahead_limit_does_not_change_the_data() {
    let l = many();
    for n in [1usize, 2, 16, 64] {
        let b = pbgzf::Builder::default().threads(2).read_ahead_batches(n);
        let t = drive(&mut ours_with(&l.bytes, b), 4_321);
        assert_eq!(t.data, l.data, "read_ahead_batches {n}");
    }
}

#[test]
fn building_from_a_path_reads_the_payload() {
    let l = mixed(true);
    let dir = std::env::temp_dir().join(format!(
        "noodles_bam_par_c8b_bgzf_{}_{}",
        std::process::id(),
        TEST_COUNTER.fetch_add(1, Ordering::Relaxed)
    ));
    fs::create_dir_all(&dir).unwrap();
    let path = dir.join("x.gz");
    fs::write(&path, &l.bytes).unwrap();
    let mut r = pbgzf::Builder::default().build_from_path(&path).unwrap();
    assert_eq!(drive(&mut r, 3_000).data, l.data);
    let missing = pbgzf::Builder::default().build_from_path(dir.join("none.gz"));
    assert_eq!(missing.unwrap_err().kind(), io::ErrorKind::NotFound);
    fs::remove_dir_all(&dir).unwrap();
}

#[test]
fn get_ref_get_mut_and_into_inner_give_the_source() {
    let l = mixed(true);
    let mut r = ours(&l.bytes);
    assert_eq!(r.get_ref().get_ref().len(), l.bytes.len());
    assert_eq!(r.get_mut().get_ref().len(), l.bytes.len());
    assert_eq!(r.into_inner().get_ref().len(), l.bytes.len());
}

#[test]
fn the_source_of_a_seekable_reader_can_be_read_through_a_stock_bgzf_seek_trait() {
    let l = many();
    let mut r = ours(&l.bytes);
    let pos = l.vpos(30, 2);
    bgzf::io::Seek::seek_to_virtual_position(&mut r, pos).unwrap();
    let mut b = [0; 8];
    r.read_exact(&mut b).unwrap();
    let from = l.blocks[30].2 + 2;
    assert_eq!(&b[..], &l.data[from..from + 8]);
}

// ---------------------------------------------------------------------------------------------
// The fast paths: the same-block seek, the inline inflate of a small hinted range, and the hints
// ---------------------------------------------------------------------------------------------

use csi::binning_index::index::reference_sequence::bin::Chunk;
use std::sync::Mutex;

/// What the reader did to its source.
#[derive(Clone, Debug, PartialEq)]
pub(super) enum Ev {
    Seek(u64),
    /// The position a `read` started at, and the bytes it returned.
    Read(u64, usize),
}

#[derive(Clone, Default)]
pub(super) struct Log(Arc<Mutex<Vec<Ev>>>);

impl Log {
    pub(super) fn len(&self) -> usize {
        self.0.lock().unwrap().len()
    }

    pub(super) fn since(&self, mark: usize) -> Vec<Ev> {
        self.0.lock().unwrap()[mark..].to_vec()
    }
}

/// A source that logs every seek and read.
pub(super) struct Spy {
    cur: Cursor<Vec<u8>>,
    log: Log,
}

impl Read for Spy {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let at = self.cur.position();
        let n = self.cur.read(buf)?;
        self.log.0.lock().unwrap().push(Ev::Read(at, n));
        Ok(n)
    }
}

impl std::io::Seek for Spy {
    fn seek(&mut self, from: SeekFrom) -> io::Result<u64> {
        let at = self.cur.seek(from)?;
        self.log.0.lock().unwrap().push(Ev::Seek(at));
        Ok(at)
    }
}

pub(super) type SpyReader = pbgzf::Reader<Spy>;

pub(super) fn spy(bytes: &[u8]) -> (Spy, Log) {
    let log = Log::default();
    let spy = Spy {
        cur: Cursor::new(bytes.to_vec()),
        log: log.clone(),
    };
    (spy, log)
}

pub(super) fn spy_reader(bytes: &[u8], b: pbgzf::Builder) -> (SpyReader, Log) {
    let (spy, log) = spy(bytes);
    (b.build_from_reader(spy).unwrap(), log)
}

/// A pool of `threads` workers and the number of `inflate_batch` jobs that ran on it. The inline
/// path does not run one.
pub(super) fn counting_pool(threads: usize) -> (Arc<rayon::ThreadPool>, Arc<AtomicUsize>) {
    use crate::stream_reader::test_hooks::arm_inflate_panic;
    let calls = Arc::new(AtomicUsize::new(0));
    let c2 = Arc::clone(&calls);
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(threads)
        .start_handler(move |_| arm_inflate_panic(Arc::clone(&c2), usize::MAX))
        .build()
        .unwrap();
    (Arc::new(pool), calls)
}

fn hint(r: &SpyReader, l: &Layout, from: usize, to: usize) {
    r.hints()
        .set(vec![Chunk::new(l.vpos(from, 0), l.vpos(to, 0))]);
}

/// The compressed bytes of the blocks `from..to`.
fn span(l: &Layout, from: usize, to: usize) -> u64 {
    l.blocks[to].0 - l.blocks[from].0
}

/// Like [`drive`], but stops after `limit` bytes.
fn drive_n<R: Read + bgzf::io::Read>(r: &mut R, step: usize, limit: usize) -> Trace {
    let mut t = Trace {
        data: Vec::new(),
        positions: vec![r.virtual_position()],
        error: None,
    };
    let mut buf = vec![0; step];
    while t.data.len() < limit {
        let want = step.min(limit - t.data.len());
        match r.read(&mut buf[..want]) {
            Ok(0) => break,
            Ok(n) => {
                t.data.extend_from_slice(&buf[..n]);
                t.positions.push(r.virtual_position());
            }
            Err(e) => {
                t.error = Some(e.kind());
                break;
            }
        }
    }
    t
}

/// The end block of a range that starts at block `from` and has at most 128 KiB of compressed
/// data (`small`), or the first end block that makes it more than that.
fn range_of(l: &Layout, from: usize, small: bool) -> usize {
    let limit = 128 * 1024;
    let mut to = from + 2;
    while span(l, from, to) <= limit {
        to += 1;
    }
    if small { to - 1 } else { to }
}

fn stock_trace_of_range(l: &Layout, from: usize, to: usize) -> Trace {
    let mut s = stock(&l.bytes);
    s.seek_to_virtual_position(l.vpos(from, 0)).unwrap();
    drive_n(&mut s, 700, l.blocks[to].2 - l.blocks[from].2)
}

#[test]
fn a_small_hinted_range_is_inflated_on_the_calling_thread_and_reads_like_stock() {
    let l = many();
    let (from, to) = (10, range_of(&l, 10, true));
    assert!(to - from >= 3);
    let (pool, calls) = counting_pool(2);
    let (mut r, _) = spy_reader(&l.bytes, pbgzf::Builder::default().thread_pool(pool));
    hint(&r, &l, from, to);
    r.seek(l.vpos(from, 0)).unwrap();
    let got = drive_n(&mut r, 700, l.blocks[to].2 - l.blocks[from].2);
    assert_eq!(got, stock_trace_of_range(&l, from, to));
    assert_eq!(got.data, l.data[l.blocks[from].2..l.blocks[to].2]);
    assert_eq!(
        calls.load(Ordering::SeqCst),
        0,
        "a pool job ran for a small range"
    );
}

#[test]
fn a_large_hinted_range_is_inflated_by_the_pool_and_reads_like_stock() {
    let l = many();
    let (from, to) = (10, range_of(&l, 10, false));
    let (pool, calls) = counting_pool(2);
    let (mut r, _) = spy_reader(&l.bytes, pbgzf::Builder::default().thread_pool(pool));
    hint(&r, &l, from, to);
    r.seek(l.vpos(from, 0)).unwrap();
    let got = drive_n(&mut r, 700, l.blocks[to].2 - l.blocks[from].2);
    assert_eq!(got, stock_trace_of_range(&l, from, to));
    assert!(
        calls.load(Ordering::SeqCst) >= 1,
        "no pool job ran for a large range"
    );
}

/// Reads blocks `from..` of a damaged copy of the file with a hint that is small or large, and
/// returns what came out, the final position and the number of pool jobs.
fn damaged_range(
    bytes: &[u8],
    l: &Layout,
    from: usize,
    small: bool,
) -> (Trace, VirtualPosition, usize) {
    let to = range_of(l, from, small);
    let (pool, calls) = counting_pool(2);
    let (mut r, _) = spy_reader(bytes, pbgzf::Builder::default().thread_pool(pool));
    hint(&r, l, from, to);
    r.seek(l.vpos(from, 0)).unwrap();
    let t = drive_n(&mut r, 900, l.data.len());
    (t, r.virtual_position(), calls.load(Ordering::SeqCst))
}

#[test]
fn the_inline_and_the_pool_path_agree_on_a_bad_crc_inside_the_range() {
    let l = many();
    let (from, bad) = (10, 13);
    let bytes = with_bad_crc(&l, bad);
    let (small, small_pos, small_jobs) = damaged_range(&bytes, &l, from, true);
    let (large, large_pos, large_jobs) = damaged_range(&bytes, &l, from, false);
    let want = &l.data[l.blocks[from].2..l.blocks[bad].2];
    assert_eq!(small.data, want);
    assert_eq!(large.data, want);
    assert_eq!(small.error, Some(io::ErrorKind::InvalidData));
    assert_eq!(large.error, Some(io::ErrorKind::InvalidData));
    assert_eq!(small_pos, large_pos);
    assert_eq!(small_pos, l.vpos(bad, 0));
    assert_eq!(small_jobs, 0);
    assert!(large_jobs >= 1);
}

#[test]
fn the_inline_and_the_pool_path_agree_on_a_truncated_block_inside_the_range() {
    let l = many();
    let (from, cut_in) = (10, 13);
    let (c, len, _, _) = l.blocks[cut_in];
    let bytes = l.bytes[..c as usize + len / 2].to_vec();
    let (small, small_pos, small_jobs) = damaged_range(&bytes, &l, from, true);
    let (large, large_pos, large_jobs) = damaged_range(&bytes, &l, from, false);
    let want = &l.data[l.blocks[from].2..l.blocks[cut_in].2];
    assert_eq!(small.data, want);
    assert_eq!(large.data, want);
    assert_eq!(small.error, Some(io::ErrorKind::UnexpectedEof));
    assert_eq!(large.error, Some(io::ErrorKind::UnexpectedEof));
    assert_eq!(small_pos, large_pos);
    assert_eq!(small_jobs, 0);
    assert!(large_jobs >= 1);
}

#[test]
fn reading_on_past_a_small_hint_lifts_it_and_reads_like_stock() {
    let l = many();
    let (from, to) = (10, range_of(&l, 10, true));
    let (mut r, log) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    hint(&r, &l, from, to);
    r.seek(l.vpos(from, 0)).unwrap();
    let got = drive(&mut r, 1_500);
    let mut s = stock(&l.bytes);
    s.seek_to_virtual_position(l.vpos(from, 0)).unwrap();
    assert_eq!(got, drive(&mut s, 1_500));
    assert_eq!(got.data, l.data[l.blocks[from].2..]);
    let end_of_hint = l.blocks[to].0;
    let beyond = log
        .since(0)
        .into_iter()
        .any(|e| matches!(e, Ev::Read(at, n) if n > 0 && at + n as u64 > end_of_hint));
    assert!(beyond, "the source was never read past the hinted range");
}

#[test]
fn reading_on_past_a_large_hint_lifts_it_and_reads_like_stock() {
    let l = many();
    let (from, to) = (10, range_of(&l, 10, false));
    let (mut r, _) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    hint(&r, &l, from, to);
    r.seek(l.vpos(from, 0)).unwrap();
    let got = drive(&mut r, 1_500);
    let mut s = stock(&l.bytes);
    s.seek_to_virtual_position(l.vpos(from, 0)).unwrap();
    assert_eq!(got, drive(&mut s, 1_500));
}

#[test]
fn a_new_hint_replaces_the_old_one_while_read_ahead_is_in_flight() {
    let l = many();
    let (mut r, _) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(3));
    // A long hinted range: the read-ahead is deep as soon as the seek is done.
    hint(&r, &l, 5, 200);
    r.seek(l.vpos(5, 0)).unwrap();
    let mut buf = vec![0; 20_000];
    r.read_exact(&mut buf).unwrap();
    // The next query hints another place. The old read-ahead must not decide what is read.
    hint(&r, &l, 250, 253);
    r.seek(l.vpos(250, 3)).unwrap();
    let got = drive(&mut r, 3_000);
    let mut s = stock(&l.bytes);
    s.seek_to_virtual_position(l.vpos(250, 3)).unwrap();
    assert_eq!(got, drive(&mut s, 3_000));
    assert_eq!(got.data, l.data[l.blocks[250].2 + 3..]);
    // A third query hints nothing at all.
    r.hints().set(Vec::new());
    r.seek(l.vpos(20, 0)).unwrap();
    assert_eq!(drive(&mut r, 5_000).data, l.data[l.blocks[20].2..]);
}

#[test]
fn a_hint_for_another_start_does_not_limit_a_seek() {
    let l = many();
    let (mut r, _) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    hint(&r, &l, 30, 32);
    // 31 is not the start of a hinted chunk: the read goes on to the end of the file.
    r.seek(l.vpos(31, 0)).unwrap();
    assert_eq!(drive(&mut r, 4_000).data, l.data[l.blocks[31].2..]);
}

// Blocks of a known range are kept and used again (round 24).

/// Queries the blocks `from..to` as a region query does and reads them all.
fn read_range(r: &mut SpyReader, l: &Layout, from: usize, to: usize) -> Trace {
    hint(r, l, from, to);
    r.seek(l.vpos(from, 0)).unwrap();
    drive_n(r, 700, l.blocks[to].2 - l.blocks[from].2)
}

/// The offsets of the reads of the source since `mark` that returned data.
fn reads_since(log: &Log, mark: usize) -> Vec<u64> {
    log.since(mark)
        .into_iter()
        .filter_map(|e| match e {
            Ev::Read(at, n) if n > 0 => Some(at),
            _ => None,
        })
        .collect()
}

/// As by default on 12 threads: ranges of up to 6 x 64 KiB of compressed data are kept.
fn six_batches() -> pbgzf::Builder {
    pbgzf::Builder::default().threads(2).read_ahead_batches(6)
}

fn assert_a_second_query_reads_nothing(small: bool) {
    let l = many();
    let (from, to) = (10, range_of(&l, 10, small));
    let (mut r, log) = spy_reader(&l.bytes, six_batches());
    let want = stock_trace_of_range(&l, from, to);
    assert_eq!(read_range(&mut r, &l, from, to), want);
    let mark = log.len();
    assert_eq!(read_range(&mut r, &l, from, to), want);
    assert_eq!(reads_since(&log, mark), Vec::<u64>::new());
}

#[test]
fn a_second_query_of_a_small_range_reads_nothing_from_the_source() {
    assert_a_second_query_reads_nothing(true);
}

#[test]
fn a_second_query_of_a_large_range_reads_nothing_from_the_source() {
    assert_a_second_query_reads_nothing(false);
}

#[test]
fn a_range_that_starts_inside_the_last_one_reads_only_the_rest_from_the_source() {
    let l = many();
    let (from, to) = (10, range_of(&l, 10, false));
    let (mut r, log) = spy_reader(&l.bytes, six_batches());
    read_range(&mut r, &l, from, to);
    let mark = log.len();
    // The start is a few blocks into a batch, not at the start of one.
    let got = read_range(&mut r, &l, from + 3, to + 8);
    assert_eq!(got, stock_trace_of_range(&l, from + 3, to + 8));
    let reads = reads_since(&log, mark);
    assert_eq!(reads.first(), Some(&l.blocks[to].0));
    assert!(reads.iter().all(|&at| at >= l.blocks[to].0), "{reads:?}");
}

#[test]
fn a_query_releases_the_kept_blocks_that_it_does_not_need() {
    let l = many();
    let (mut r, _) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    let (from, to) = (10, range_of(&l, 10, true));
    read_range(&mut r, &l, from, to);
    let far = to + 5;
    hint(&r, &l, far, far + 2);
    r.seek(l.vpos(far, 0)).unwrap();
    assert_eq!(r.kept_bytes(), 0);
}

#[test]
fn a_second_query_of_a_small_range_after_a_large_one_reads_nothing_from_the_source() {
    // The large range leaves large buffers behind, which are not kept.
    let l = layout(0x2400_0006, &[60_000; 400], true);
    let (mut r, log) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    read_range(&mut r, &l, 0, 390);
    read_range(&mut r, &l, 391, 393);
    let mark = log.len();
    read_range(&mut r, &l, 391, 393);
    assert_eq!(reads_since(&log, mark), Vec::<u64>::new());
}

#[test]
fn queries_create_no_more_slots_than_are_kept_and_in_flight() {
    let l = layout(0x2400_0007, &[60_000; 400], true);
    let (mut r, _) = spy_reader(&l.bytes, six_batches());
    let mut rng = TestRng::new(0x2400_0008);
    for _ in 0..10 {
        for blocks in (1..=60).rev() {
            let from = rng.gen_range(400 - blocks);
            read_range(&mut r, &l, from, from + blocks);
        }
    }
    // One query with 100 short chunks, which take a slot each while they are read.
    let chunk = |i: usize| Chunk::new(l.vpos(4 * i, 0), l.vpos(4 * i + 1, 0));
    r.hints().set((0..100).map(chunk).collect());
    for i in 0..100 {
        r.seek(chunk(i).start()).unwrap();
        drive_n(&mut r, 700, 60_000);
    }
    // 24 kept, 6 in flight and the one being read.
    assert!(r.created_slots() > 0);
    assert!(r.created_slots() <= 31, "{} slots", r.created_slots());
}

#[test]
fn a_series_of_ranges_reads_like_stock() {
    let l = many();
    let last = l.blocks.len() - 1;
    for (threads, read_ahead) in [(1, 1), (2, 2), (3, 6)] {
        let builder = pbgzf::Builder::default()
            .threads(threads)
            .read_ahead_batches(read_ahead);
        let (mut r, _) = spy_reader(&l.bytes, builder);
        let mut s = stock(&l.bytes);
        let mut rng = TestRng::new(0x2400_0001);
        let mut near = 0;
        for step in 0..400 {
            // Mostly close to the last range: before it, over it or after it.
            near = if rng.gen_range(10) == 0 {
                rng.gen_range(last)
            } else {
                (near + rng.gen_range(12)).saturating_sub(6).min(last - 1)
            };
            let to = (near + 1 + rng.gen_range(25)).min(last);
            let start = l.vpos(near, rng.gen_range(l.blocks[near].3 + 1) as u16);
            // One seek in 8 has no known range, as one that no query made.
            let chunks = match rng.gen_range(8) {
                0 => Vec::new(),
                _ => vec![Chunk::new(start, l.vpos(to, 0))],
            };
            r.hints().set(chunks);
            // Left early, read to the end, or read past it.
            let len = (l.blocks[to].2 - l.blocks[near].2) * rng.gen_range(5) / 3;
            assert_eq!(
                r.seek(start).unwrap(),
                s.seek_to_virtual_position(start).unwrap()
            );
            assert_eq!(
                drive_n(&mut r, 1_900, len),
                drive_n(&mut s, 1_900, len),
                "{threads} threads, step {step}, blocks {near}..{to}"
            );
        }
    }
}

#[test]
fn a_range_after_get_mut_reads_the_source_again() {
    let sizes = [500; 6];
    let first = layout(0x2400_0002, &sizes, true);
    let other = layout(0x2400_0003, &sizes, true);
    let mut r = ours(&first.bytes);
    let mut buf = vec![0; 2_000];
    let range = |l: &Layout| vec![Chunk::new(l.vpos(0, 0), l.vpos(4, 0))];
    r.hints().set(range(&first));
    r.seek(first.vpos(0, 0)).unwrap();
    r.read_exact(&mut buf).unwrap();
    assert_eq!(buf, first.data[..2_000]);
    // The source is replaced behind the reader's back, after its blocks were used.
    *r.get_mut() = Cursor::new(other.bytes.clone());
    r.hints().set(range(&other));
    r.seek(other.vpos(0, 0)).unwrap();
    r.read_exact(&mut buf).unwrap();
    assert_eq!(buf, other.data[..2_000]);
}

#[test]
fn a_damaged_block_in_a_range_fails_in_every_query() {
    let l = many();
    let (from, to) = (10, range_of(&l, 10, false));
    let bad = (from + to) / 2;
    let (mut r, _) = spy_reader(&with_bad_crc(&l, bad), six_batches());
    for query in 0..3 {
        let got = read_range(&mut r, &l, from, to);
        assert_eq!(
            got.data,
            l.data[l.blocks[from].2..l.blocks[bad].2],
            "query {query}"
        );
        assert_eq!(got.error, Some(io::ErrorKind::InvalidData), "query {query}");
    }
}

fn assert_no_source_use(log: &Log, mark: usize, what: &str) {
    assert_eq!(log.since(mark), Vec::new(), "{what}: the source was used");
}

#[test]
fn a_seek_inside_the_loaded_block_uses_neither_the_source_nor_the_pool() {
    let l = many();
    let (mut r, log) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    let mut s = stock(&l.bytes);
    let block = 5;
    let len = l.blocks[block].3 as u16;
    r.seek(l.vpos(block, 10)).unwrap();
    s.seek_to_virtual_position(l.vpos(block, 10)).unwrap();
    // Forward, backward, to the start and to the end of the block.
    for upos in [200u16.min(len), 3, 0, len / 2, len] {
        let mark = log.len();
        let want = s.seek_to_virtual_position(l.vpos(block, upos)).unwrap();
        assert_eq!(r.seek(l.vpos(block, upos)).unwrap(), want);
        assert_no_source_use(&log, mark, &format!("upos {upos}"));
        assert_eq!(r.virtual_position(), s.virtual_position(), "upos {upos}");
        let n = 50.min(usize::from(len - upos));
        let mut a = vec![0; n];
        let mut b = vec![0; n];
        r.read_exact(&mut a).unwrap();
        s.read_exact(&mut b).unwrap();
        assert_eq!(a, b, "upos {upos}");
        assert_eq!(
            r.virtual_position(),
            s.virtual_position(),
            "upos {upos} after reading"
        );
    }
}

/// The furthest offset of the source that was read since `mark`.
fn read_to(log: &Log, mark: usize) -> u64 {
    log.since(mark)
        .into_iter()
        .map(|e| match e {
            Ev::Read(at, n) => at + n as u64,
            Ev::Seek(_) => 0,
        })
        .max()
        .unwrap_or(0)
}

/// A reader with block 10 loaded: it was sought there, with a hint for the blocks `10..to` if
/// there is one, and 100 bytes were read.
fn reader_in_block_10(l: &Layout, to: Option<usize>) -> (SpyReader, Log) {
    let (mut r, log) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    if let Some(to) = to {
        hint(&r, l, 10, to);
    }
    r.seek(l.vpos(10, 0)).unwrap();
    r.read_exact(&mut [0; 100]).unwrap();
    (r, log)
}

/// Hints the range from the byte 5 of block 10 to block `to`, and seeks there: inside the loaded
/// block, so without the source.
fn seek_to_a_range_in_block_10(r: &mut SpyReader, log: &Log, l: &Layout, to: usize) {
    let start = l.vpos(10, 5);
    r.hints().set(vec![Chunk::new(start, l.vpos(to, 0))]);
    let mark = log.len();
    r.seek(start).unwrap();
    assert_no_source_use(log, mark, "the seek");
}

/// Reads the blocks `10..100` as a range that starts in the loaded block, after a hint for
/// `10..old_to`, and checks that the source is read no further than that range needs. What was
/// read before the seek does not count.
fn assert_a_range_in_the_loaded_block_has_its_own_end(old_to: Option<usize>) {
    let l = many();
    let to = 100;
    let (mut r, log) = reader_in_block_10(&l, old_to);
    let before = read_to(&log, 0);
    seek_to_a_range_in_block_10(&mut r, &log, &l, to);
    let mark = log.len();
    let len = l.blocks[to].2 - l.blocks[10].2 - 5;
    let got = drive_n(&mut r, 700, len);
    let mut s = stock(&l.bytes);
    s.seek_to_virtual_position(l.vpos(10, 5)).unwrap();
    assert_eq!(got, drive_n(&mut s, 700, len));
    // The end of the range and the 64 KiB buffer of compressed input.
    let limit = before.max(l.blocks[to].0 + 64 * 1024);
    assert!(limit + 256 * 1024 < l.bytes.len() as u64);
    let end = read_to(&log, mark);
    assert!(
        end <= limit,
        "read to {end}, {} bytes past the limit {limit}",
        end.saturating_sub(limit)
    );
}

#[test]
fn a_range_in_the_loaded_block_has_its_own_end_after_reading_with_no_known_end() {
    assert_a_range_in_the_loaded_block_has_its_own_end(None);
}

#[test]
fn a_range_in_the_loaded_block_has_its_own_end_after_a_shorter_range() {
    assert_a_range_in_the_loaded_block_has_its_own_end(Some(12));
}

#[test]
fn a_range_in_the_loaded_block_has_its_own_end_after_a_longer_range() {
    assert_a_range_in_the_loaded_block_has_its_own_end(Some(290));
}

#[test]
fn reading_on_past_a_range_in_the_loaded_block_reads_like_stock() {
    let l = many();
    let mut s = stock(&l.bytes);
    s.seek_to_virtual_position(l.vpos(10, 5)).unwrap();
    let want = drive(&mut s, 1_500);
    assert_eq!(want.data, l.data[l.blocks[10].2 + 5..]);
    // The end of the new range (block 11) was read already, or it (block 100) was not.
    for old_to in [None, Some(12), Some(290)] {
        for to in [11, 100] {
            let (mut r, log) = reader_in_block_10(&l, old_to);
            seek_to_a_range_in_block_10(&mut r, &log, &l, to);
            assert_eq!(drive(&mut r, 1_500), want, "{old_to:?}, then {to}");
        }
    }
}

#[test]
fn a_seek_past_the_end_of_the_loaded_block_fails_like_stock_and_leaves_the_cursor_at_its_start() {
    let l = many();
    let (mut r, log) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    let mut s = stock(&l.bytes);
    let block = 5;
    r.seek(l.vpos(block, 10)).unwrap();
    s.seek_to_virtual_position(l.vpos(block, 10)).unwrap();
    let past = l.vpos(block, l.blocks[block].3 as u16 + 1);
    let mark = log.len();
    let want = s.seek_to_virtual_position(past).unwrap_err().kind();
    assert_eq!(r.seek(past).unwrap_err().kind(), want);
    assert_no_source_use(&log, mark, "past the end");
    assert_eq!(r.virtual_position(), s.virtual_position());
    assert_eq!(drive_n(&mut r, 100, 300), drive_n(&mut s, 100, 300));
}

#[test]
fn a_seek_to_the_start_of_a_block_after_the_end_of_the_data_reads_the_source_again() {
    let l = many();
    let (mut r, log) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    assert_eq!(drive(&mut r, 8_000).data, l.data);
    let mark = log.len();
    let last = l.blocks.len() - 1;
    r.seek(l.vpos(last, 0)).unwrap();
    assert!(log.since(mark).contains(&Ev::Seek(l.blocks[last].0)));
    let mut s = stock(&l.bytes);
    s.seek_to_virtual_position(l.vpos(last, 0)).unwrap();
    assert_eq!(drive(&mut r, 100), drive(&mut s, 100));
}

#[test]
fn a_seek_to_a_block_start_after_an_error_reads_the_source_again() {
    let l = many();
    let bad = 40;
    let bytes = with_bad_crc(&l, bad);
    let (mut r, log) = spy_reader(&bytes, pbgzf::Builder::default().threads(2));
    assert_eq!(drive(&mut r, 6_000).error, Some(io::ErrorKind::InvalidData));
    let mark = log.len();
    r.seek(l.vpos(bad - 1, 0)).unwrap();
    assert!(log.since(mark).contains(&Ev::Seek(l.blocks[bad - 1].0)));
    let mut buf = vec![0; 500];
    r.read_exact(&mut buf).unwrap();
    let from = l.blocks[bad - 1].2;
    assert_eq!(&buf[..], &l.data[from..from + 500]);
}

#[test]
fn a_seek_to_another_block_reads_the_source_again() {
    let l = many();
    let (mut r, log) = spy_reader(&l.bytes, pbgzf::Builder::default().threads(2));
    r.seek(l.vpos(5, 0)).unwrap();
    let mark = log.len();
    r.seek(l.vpos(6, 0)).unwrap();
    assert!(log.since(mark).contains(&Ev::Seek(l.blocks[6].0)));
}
