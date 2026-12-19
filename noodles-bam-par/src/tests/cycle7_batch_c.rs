//! Cycle 7 batch C: pipelined `ParallelWriter` and compressed-block pass-through in
//! `par_filter_to_writer` / `par_query_to_writer`.

use super::*;
use crate::writer::{
    BGZF_EOF, MAX_BGZF_UNCOMPRESSED_SIZE, TEST_ERR_MARK, TEST_PANIC_MARK, compress_bgzf_block,
    parse_compression_level,
};
use std::{
    io::{Read, Write},
    panic::{AssertUnwindSafe, catch_unwind},
    rc::Rc,
    sync::Mutex,
    time::Duration,
};

/// Runs `f` on its own thread and fails (instead of hanging the suite) if it takes too long.
fn watchdog<R: Send + 'static>(label: &str, f: impl FnOnce() -> R + Send + 'static) -> R {
    let (tx, rx) = std::sync::mpsc::channel();
    std::thread::spawn(move || {
        let _ = tx.send(catch_unwind(AssertUnwindSafe(f)));
    });
    match rx.recv_timeout(Duration::from_secs(120)) {
        Ok(Ok(v)) => v,
        Ok(Err(p)) => std::panic::resume_unwind(p),
        Err(_) => panic!("{label}: no completion within 120s (hang)"),
    }
}

fn pool(n: usize) -> Arc<rayon::ThreadPool> {
    Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap(),
    )
}

#[derive(Clone, Default)]
struct SharedSink(Arc<Mutex<Vec<u8>>>);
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
// C1: pipelined writer
// ---------------------------------------------------------------------------------------------

/// Sequential reference of the writer: stage into 65,280-byte blocks, compress each block with a
/// fresh compressor, and cut a (short) block at every `Cut`.
enum Op {
    Rec(Vec<u8>),
    Flush,
    Compressed(Vec<u8>),
}

fn reference_output(level: u32, ops: &[Op]) -> Vec<u8> {
    let mut out = Vec::new();
    let mut staging: Vec<u8> = Vec::new();
    let emit = |staging: &mut Vec<u8>, out: &mut Vec<u8>| {
        for chunk in staging.chunks(MAX_BGZF_UNCOMPRESSED_SIZE) {
            let mut comp = libdeflater::Compressor::new(parse_compression_level(level).unwrap());
            let mut blk = Vec::new();
            let n = compress_bgzf_block(&mut comp, chunk, &mut blk).unwrap();
            out.extend_from_slice(&blk[..n]);
        }
        staging.clear();
    };
    for op in ops {
        match op {
            Op::Rec(raw) => {
                staging.extend_from_slice(&(raw.len() as u32).to_le_bytes());
                staging.extend_from_slice(raw);
                // A full block is cut as soon as it fills (the writer does the same).
                while staging.len() >= MAX_BGZF_UNCOMPRESSED_SIZE {
                    let rest = staging.split_off(MAX_BGZF_UNCOMPRESSED_SIZE);
                    emit(&mut staging, &mut out);
                    staging = rest;
                }
            }
            Op::Flush => emit(&mut staging, &mut out),
            Op::Compressed(bytes) => {
                emit(&mut staging, &mut out);
                out.extend_from_slice(bytes);
            }
        }
    }
    emit(&mut staging, &mut out);
    out.extend_from_slice(&BGZF_EOF);
    out
}

fn random_raw(rng: &mut TestRng, len: usize) -> Vec<u8> {
    let mut v = vec![0u8; len.max(32)];
    for chunk in v.chunks_mut(8) {
        let b = rng.next_u64().to_le_bytes();
        let n = chunk.len();
        chunk.copy_from_slice(&b[..n]);
    }
    v
}

#[test]
fn c1_pipelined_writer_is_byte_identical_to_sequential_reference() -> io::Result<()> {
    let seed = 0xC1_0001u64;
    let mut rng = TestRng::new(seed);
    let n_ops = if cfg!(debug_assertions) { 400 } else { 2_500 };
    for level in [0u32, 1, 6] {
        let mut ops = Vec::new();
        // Compressible and incompressible records of mixed sizes, one record above the block size.
        for i in 0..n_ops {
            let len = match rng.gen_range(40) {
                0 => 70_000 + rng.gen_range(50_000),
                1..=3 => 4_000 + rng.gen_range(30_000),
                _ => 32 + rng.gen_range(900),
            };
            let mut raw = random_raw(&mut rng, len);
            if i % 3 != 0 {
                for b in raw.iter_mut().skip(40) {
                    *b &= 0x03;
                }
            }
            ops.push(Op::Rec(raw));
            match rng.gen_range(150) {
                0 => ops.push(Op::Flush),
                1 => ops.push(Op::Compressed(BGZF_EOF.to_vec())),
                _ => {}
            }
        }
        let want = reference_output(level, &ops);
        for (threads, batch) in [(1usize, 1usize), (1, 3), (2, 2), (3, 7), (8, 16), (12, 2)] {
            let sink = SharedSink::default();
            let mut pw = ParallelWriter::builder()
                .compression_level(level)
                .threads(threads)
                .batch_blocks(batch)
                .build(sink.clone())?;
            for op in &ops {
                match op {
                    Op::Rec(raw) => pw.write_raw_record(raw)?,
                    Op::Flush => {
                        pw.flush()?;
                        // flush() drains every batch in flight: the sink is complete so far.
                        assert_eq!(pw.bytes_written(), sink.bytes().len() as u64);
                    }
                    Op::Compressed(b) => pw.write_compressed_bytes(b)?,
                }
            }
            let (_, window, _) = pw.batch_shape();
            assert!(
                pw.peak_inflight() <= window,
                "threads={threads} batch={batch}: peak {} over the window of {window} batches",
                pw.peak_inflight()
            );
            pw.finish()?;
            let got = sink.bytes();
            assert!(
                got == want,
                "level={level} threads={threads} batch={batch}: output differs from reference \
                 ({} vs {} bytes)",
                got.len(),
                want.len()
            );
        }
    }
    Ok(())
}

#[test]
fn c1_in_flight_window_is_bounded_and_pipelined() -> io::Result<()> {
    let mut rng = TestRng::new(7);
    let mut pw = ParallelWriter::builder()
        .compression_level(1)
        .threads(2)
        .batch_blocks(1)
        .build(Vec::new())?;
    // One-block batches: the window is max(ceil(64 / 1), 4) = 64 batches on 2 threads
    // (`ParallelWriterBuilder::batch_blocks`). Stage three windows' worth of blocks.
    let (_, window, _) = pw.batch_shape();
    assert_eq!(window, 64);
    let records = 3 * window * MAX_BGZF_UNCOMPRESSED_SIZE / 8_000;
    for _ in 0..records {
        pw.write_raw_record(&random_raw(&mut rng, 8_000))?;
    }
    // Many one-block batches were submitted, yet never more than the window at once; the window
    // does fill (the pipeline really overlaps compression with staging).
    assert!(
        pw.peak_inflight() <= window,
        "peak {} over the window of {window} batches",
        pw.peak_inflight()
    );
    assert!(pw.peak_inflight() >= 2, "peak {}", pw.peak_inflight());
    pw.finish()?;
    Ok(())
}

#[test]
fn c1_single_thread_pool_does_not_deadlock_inside_and_outside_the_pool() {
    watchdog("c1 1-thread pool", || {
        let one = pool(1);
        let mut rng = TestRng::new(99);
        let raws: Vec<Vec<u8>> = (0..300)
            .map(|_| {
                let len = 20_000 + rng.gen_range(5_000);
                random_raw(&mut rng, len)
            })
            .collect();
        let write = |pool: Arc<rayon::ThreadPool>| {
            let mut pw = ParallelWriter::builder()
                .compression_level(1)
                .thread_pool(pool)
                .batch_blocks(2)
                .build(Vec::new())
                .unwrap();
            for r in &raws {
                pw.write_raw_record(r).unwrap();
            }
            pw.finish().unwrap()
        };
        let outside = write(Arc::clone(&one));
        // The caller is the pool's only worker: the writer must keep executing pool jobs while it
        // waits for the oldest batch.
        let inside = one.install(|| write(Arc::clone(&one)));
        assert!(outside == inside);
        let mut data = Vec::new();
        bgzf::io::Reader::new(Cursor::new(&outside))
            .read_to_end(&mut data)
            .unwrap();
        let expect: usize = raws.iter().map(|r| r.len() + 4).sum();
        assert_eq!(data.len(), expect);
    });
}

#[test]
fn c1_sink_does_not_need_send_and_writer_stays_sync() -> io::Result<()> {
    // `Rc` is neither Send nor Sync: only the caller touches the sink.
    struct RcSink(Rc<std::cell::RefCell<Vec<u8>>>);
    impl io::Write for RcSink {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.0.borrow_mut().extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    let shared = Rc::new(std::cell::RefCell::new(Vec::new()));
    let mut pw = ParallelWriter::builder()
        .compression_level(1)
        .threads(2)
        .batch_blocks(1)
        .build(RcSink(Rc::clone(&shared)))?;
    let mut rng = TestRng::new(5);
    for _ in 0..50 {
        pw.write_raw_record(&random_raw(&mut rng, 10_000))?;
    }
    pw.finish()?;
    assert!(shared.borrow().ends_with(&BGZF_EOF));

    fn assert_sync<T: Sync>() {}
    fn assert_send<T: Send>() {}
    assert_sync::<ParallelWriter<Vec<u8>>>();
    assert_send::<ParallelWriter<Vec<u8>>>();
    Ok(())
}

/// Fails the `fail_on`-th `write` call (1-based) and every later one.
struct FailFrom {
    sink: SharedSink,
    calls: usize,
    fail_on: usize,
}
impl io::Write for FailFrom {
    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
        self.calls += 1;
        if self.calls >= self.fail_on {
            return Err(io::Error::other("sink broke"));
        }
        self.sink.write(buf)
    }
    fn flush(&mut self) -> io::Result<()> {
        Ok(())
    }
}

#[test]
fn c1_sink_errors_latch_stop_all_writes_and_skip_the_eof_marker() -> io::Result<()> {
    let mut rng = TestRng::new(11);
    let raws: Vec<Vec<u8>> = (0..400).map(|_| random_raw(&mut rng, 12_000)).collect();
    for fail_on in [1usize, 2, 5, 9] {
        for batch in [1usize, 3] {
            let sink = SharedSink::default();
            let mut pw = ParallelWriter::builder()
                .compression_level(1)
                .threads(2)
                .batch_blocks(batch)
                .build(FailFrom {
                    sink: sink.clone(),
                    calls: 0,
                    fail_on,
                })?;
            // The error may surface on any later call (the batch is written in the background).
            let mut first_err = None;
            for r in &raws {
                if let Err(e) = pw.write_raw_record(r) {
                    first_err = Some(e);
                    break;
                }
            }
            let err = match first_err {
                Some(e) => e,
                None => pw.flush().unwrap_err(),
            };
            assert_eq!(
                err.to_string(),
                "sink broke",
                "fail_on={fail_on} batch={batch}"
            );
            let at_error = sink.bytes();
            assert!(pw.write_raw_record(&raws[0]).is_err());
            assert!(pw.flush().is_err());
            assert!(pw.write_compressed_bytes(&BGZF_EOF).is_err());
            assert!(pw.try_finish().is_err());
            drop(pw);
            // Nothing after the failure, and in particular no EOF marker from `Drop`.
            assert!(sink.bytes() == at_error, "bytes written after the error");
            assert!(!at_error.ends_with(&BGZF_EOF));
        }
    }
    Ok(())
}

#[test]
fn c1_compression_error_and_job_panic_latch_without_further_output() -> io::Result<()> {
    let mut rng = TestRng::new(21);
    let mut with_mark = |mark: &[u8]| -> Vec<Vec<u8>> {
        let mut raws: Vec<Vec<u8>> = (0..120).map(|_| random_raw(&mut rng, 9_000)).collect();
        raws[70][100..100 + mark.len()].copy_from_slice(mark);
        raws
    };
    // Both compression paths: each batch on one pool thread (3 threads, 32 batches of 2 blocks in
    // flight) and each batch split across the pool (8 threads, 4 batches of 16 blocks).
    let shapes = [(3usize, 2usize, true), (8, 16, false)];
    for ((mark, is_panic), (threads, batch, serial)) in
        [(TEST_ERR_MARK, false), (TEST_PANIC_MARK, true)]
            .into_iter()
            .flat_map(|m| shapes.map(|s| (m, s)))
    {
        let raws = with_mark(mark);
        let sink = SharedSink::default();
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .threads(threads)
            .batch_blocks(batch)
            .build(sink.clone())?;
        assert_eq!(
            pw.batch_shape().2,
            serial,
            "threads={threads} batch={batch}"
        );
        let outcome = catch_unwind(AssertUnwindSafe(|| -> io::Result<()> {
            for r in &raws {
                pw.write_raw_record(r)?;
            }
            pw.flush()
        }));
        match (outcome, is_panic) {
            (Err(payload), true) => {
                let msg = payload
                    .downcast_ref::<String>()
                    .cloned()
                    .or_else(|| payload.downcast_ref::<&str>().map(|s| s.to_string()))
                    .unwrap_or_default();
                assert!(msg.contains("injected batch panic"), "{msg}");
            }
            (Ok(Err(e)), false) => assert!(e.to_string().contains("injected compression error")),
            (other, _) => panic!(
                "unexpected outcome (panic={is_panic}, threads={threads} batch={batch}): {other:?}"
            ),
        }
        let at_error = sink.bytes();
        // Frames before the failing batch are whole blocks; the writer is latched.
        assert!(pw.write_raw_record(&raws[0]).is_err());
        assert!(pw.try_finish().is_err());
        drop(pw);
        assert!(sink.bytes() == at_error);
        assert!(!at_error.ends_with(&BGZF_EOF));
        // The prefix that did reach the sink is a valid sequence of BGZF blocks.
        let mut data = Vec::new();
        bgzf::io::Reader::new(Cursor::new(&at_error)).read_to_end(&mut data)?;
    }
    Ok(())
}

#[test]
fn c1_drop_drains_in_flight_batches_and_seals_the_output() -> io::Result<()> {
    let mut rng = TestRng::new(31);
    let raws: Vec<Vec<u8>> = (0..200).map(|_| random_raw(&mut rng, 15_000)).collect();
    let ops: Vec<Op> = raws.iter().cloned().map(Op::Rec).collect();
    let want = reference_output(3, &ops);
    let sink = SharedSink::default();
    {
        let mut pw = ParallelWriter::builder()
            .compression_level(3)
            .threads(4)
            .batch_blocks(2)
            .build(sink.clone())?;
        for r in &raws {
            pw.write_raw_record(r)?;
        }
        // Dropped without finish(): everything in flight is written in order, then the EOF marker.
    }
    assert!(sink.bytes() == want);
    Ok(())
}

// ---------------------------------------------------------------------------------------------
// C3: pass-through fixtures
// ---------------------------------------------------------------------------------------------

#[derive(Clone)]
struct Rec {
    raw: Vec<u8>,
    ref_id: i32,
    /// 1-based inclusive alignment span (`0, 0` when unmapped).
    start1: usize,
    end1: usize,
    flag: u16,
    mapq: u8,
    idx: i32,
}

#[allow(clippy::too_many_arguments)]
fn raw_rec(
    rng: &mut TestRng,
    ref_id: i32,
    pos0: i32,
    seq_len: usize,
    mapq: u8,
    flag: u16,
    tlen: i32,
    aux_len: usize,
) -> Vec<u8> {
    let name = format!("r{tlen}\0");
    let mut r = Vec::new();
    r.extend_from_slice(&ref_id.to_le_bytes());
    r.extend_from_slice(&pos0.to_le_bytes());
    r.push(name.len() as u8);
    r.push(mapq);
    r.extend_from_slice(&0u16.to_le_bytes());
    let unmapped = flag & 4 != 0;
    let n_cigar: u16 = u16::from(!unmapped && seq_len > 0);
    r.extend_from_slice(&n_cigar.to_le_bytes());
    r.extend_from_slice(&flag.to_le_bytes());
    r.extend_from_slice(&(seq_len as u32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&tlen.to_le_bytes());
    r.extend_from_slice(name.as_bytes());
    if n_cigar == 1 {
        r.extend_from_slice(&((seq_len as u32) << 4).to_le_bytes());
    }
    let random = rng.gen_range(2) == 0;
    for _ in 0..seq_len.div_ceil(2) {
        r.push(if random { rng.next_u64() as u8 } else { 0x12 });
    }
    for i in 0..seq_len {
        r.push(if random {
            (rng.next_u64() % 41) as u8
        } else {
            (i % 40) as u8
        });
    }
    if aux_len > 0 {
        r.extend_from_slice(b"XZZ");
        for _ in 0..aux_len {
            r.push(if random {
                b'a' + (rng.next_u64() % 26) as u8
            } else {
                b'q'
            });
        }
        r.push(0);
    }
    r
}

/// Coordinate-sorted records on two contigs (plus unplaced unmapped ones), `n` in total.
/// `tlen` carries the global index (the predicates key on it).
fn gen_records(rng: &mut TestRng, n: usize, long_records: bool, huge: bool) -> Vec<Rec> {
    let mut recs = Vec::with_capacity(n);
    let n_unmapped = n / 40;
    let mapped = n - n_unmapped;
    for i in 0..mapped {
        let ref_id = i32::from(i >= mapped / 2);
        let first_of_contig = i == 0 || i == mapped / 2;
        let pos0 = if first_of_contig {
            1 + rng.gen_range(50) as i32
        } else {
            let prev: &Rec = recs.last().unwrap();
            prev.start1 as i32 - 1 + rng.gen_range(400) as i32
        };
        let mut seq_len = match rng.gen_range(100) {
            0..=89 => 50 + rng.gen_range(200),
            90..=97 => 250 + rng.gen_range(1_800),
            _ => 20 + rng.gen_range(50),
        };
        let mut aux_len = rng.gen_range(150);
        if long_records && rng.gen_range(300) == 0 {
            seq_len = 3_000 + rng.gen_range(6_000);
        }
        if huge && rng.gen_range(900) == 0 {
            // Spans several BGZF blocks.
            aux_len = 70_000 + rng.gen_range(140_000);
        }
        let mapq = (rng.gen_range(60)) as u8;
        let flag = match rng.gen_range(30) {
            0 => 0x100,
            1 => 0x400,
            2 => 0x800,
            3 => 0x10,
            _ => 0,
        };
        let idx = recs.len() as i32;
        let raw = raw_rec(rng, ref_id, pos0, seq_len, mapq, flag, idx, aux_len);
        recs.push(Rec {
            raw,
            ref_id,
            start1: pos0 as usize + 1,
            end1: pos0 as usize + seq_len.max(1),
            flag,
            mapq,
            idx,
        });
    }
    for _ in 0..n_unmapped {
        let idx = recs.len() as i32;
        let raw = raw_rec(rng, -1, -1, 30, 0, 4, idx, 0);
        recs.push(Rec {
            raw,
            ref_id: -1,
            start1: 0,
            end1: 0,
            flag: 4,
            mapq: 0,
            idx,
        });
    }
    recs
}

fn pass_header() -> sam::Header {
    let mut hdr_map = Map::<SamHeaderRecord>::default();
    hdr_map
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());
    sam::Header::builder()
        .set_header(hdr_map)
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(5_000_000).unwrap() }),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(const { NonZero::new(5_000_000).unwrap() }),
        )
        .build()
}

fn header_bytes(header: &sam::Header) -> Vec<u8> {
    let mut w = noodles_bam::io::Writer::from(Vec::new());
    w.write_header(header).unwrap();
    w.into_inner()
}

fn framed(recs: impl IntoIterator<Item = impl AsRef<[u8]>>) -> Vec<u8> {
    let mut out = Vec::new();
    for r in recs {
        let r = r.as_ref();
        out.extend_from_slice(&(r.len() as u32).to_le_bytes());
        out.extend_from_slice(r);
    }
    out
}

/// BGZF-compresses `data` into blocks of the sizes in `plan` (cycled), inserting an empty block
/// after every block for which `empty_after(i)` holds, and a final EOF marker.
fn bgzf_with_plan(
    data: &[u8],
    plan: &[usize],
    empty_after: &dyn Fn(usize) -> bool,
    level: u32,
) -> Vec<u8> {
    let mut comp = libdeflater::Compressor::new(parse_compression_level(level).unwrap());
    let (mut out, mut blk) = (Vec::new(), Vec::new());
    let (mut off, mut i) = (0usize, 0usize);
    while off < data.len() {
        let take = plan[i % plan.len()]
            .min(MAX_BGZF_UNCOMPRESSED_SIZE)
            .min(data.len() - off);
        let n = compress_bgzf_block(&mut comp, &data[off..off + take], &mut blk).unwrap();
        out.extend_from_slice(&blk[..n]);
        off += take;
        if empty_after(i) {
            out.extend_from_slice(&BGZF_EOF);
        }
        i += 1;
    }
    out.extend_from_slice(&BGZF_EOF);
    out
}

#[derive(Clone, Debug)]
enum Layout {
    /// This crate's writer (one block per 65,280 bytes, header in its own block).
    Ours(u32),
    /// Stock `noodles-bgzf`.
    Stock,
    /// Fixed-size blocks.
    Fixed(usize),
    /// Random block sizes (some tiny, some full), with empty blocks sprinkled in.
    Random { seed: u64, empties: bool },
}

struct Fx {
    dir: PathBuf,
    path: PathBuf,
    header: sam::Header,
    hdr_bytes: Vec<u8>,
    recs: Vec<Rec>,
    in_frames: Vec<(usize, usize, usize)>,
    in_bytes: Vec<u8>,
    indexed: bool,
}

impl Drop for Fx {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

/// `(offset, frame_len, isize)` of every BGZF frame of `bytes` (hand parsed, strict).
fn split_frames(bytes: &[u8]) -> Vec<(usize, usize, usize)> {
    let mut v = Vec::new();
    let mut off = 0usize;
    while off < bytes.len() {
        let b = &bytes[off..];
        assert!(b.len() >= 28, "truncated frame at {off}");
        assert_eq!(&b[..4], &[0x1f, 0x8b, 0x08, 0x04], "magic at {off}");
        assert_eq!(
            &b[10..16],
            &[6, 0, b'B', b'C', 2, 0],
            "extra field at {off}"
        );
        let total = usize::from(u16::from_le_bytes([b[16], b[17]])) + 1;
        assert!(total >= 28 && total <= b.len(), "BSIZE at {off}");
        let isize = u32::from_le_bytes(b[total - 4..total].try_into().unwrap()) as usize;
        v.push((off, total, isize));
        off += total;
    }
    v
}

fn build_fixture(
    header: &sam::Header,
    recs: &[Rec],
    layout: &Layout,
    index: bool,
    level: u32,
) -> io::Result<Fx> {
    let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
    let dir = std::env::temp_dir().join(format!("noodles_bam_par_c7c_{}_{id}", std::process::id()));
    fs::create_dir_all(&dir)?;
    let path = dir.join("in.bam");
    let hdr_bytes = header_bytes(header);
    let mut unc = hdr_bytes.clone();
    unc.extend_from_slice(&framed(recs.iter().map(|r| &r.raw)));
    let bytes = match layout {
        Layout::Ours(lvl) => {
            let mut pw = ParallelWriter::builder()
                .compression_level(*lvl)
                .threads(2)
                .build(Vec::new())?;
            pw.write_header(header)?;
            for r in recs {
                pw.write_raw_record(&r.raw)?;
            }
            pw.finish()?
        }
        Layout::Stock => {
            let mut w = noodles_bam::io::Writer::new(Vec::new());
            w.write_header(header)?;
            for r in recs {
                w.get_mut().write_all(&(r.raw.len() as u32).to_le_bytes())?;
                w.get_mut().write_all(&r.raw)?;
            }
            w.into_inner().finish()?
        }
        Layout::Fixed(n) => bgzf_with_plan(&unc, &[*n], &|_| false, level),
        Layout::Random { seed, empties } => {
            let mut rng = TestRng::new(*seed);
            let plan: Vec<usize> = (0..64)
                .map(|_| match rng.gen_range(6) {
                    0 => 1 + rng.gen_range(300),
                    1 => 2_000 + rng.gen_range(10_000),
                    2 => 16_000 + rng.gen_range(20_000),
                    _ => 40_000 + rng.gen_range(25_280),
                })
                .collect();
            let empties = *empties;
            bgzf_with_plan(&unc, &plan, &|i| empties && i % 5 == 2, level)
        }
    };
    fs::write(&path, &bytes)?;
    if index {
        let idx = build_bai_index(Cursor::new(&bytes))?;
        bai::fs::write(dir.join("in.bam.bai"), &idx)?;
    }
    let in_frames = split_frames(&bytes);
    Ok(Fx {
        dir,
        path,
        header: header.clone(),
        hdr_bytes,
        recs: recs.to_vec(),
        in_frames,
        in_bytes: bytes,
        indexed: index,
    })
}

#[derive(Clone, Debug)]
enum Pred {
    All,
    /// Drops records whose index is a multiple of `n` (1 of every `n`).
    DropMod(i32),
    /// Drops exactly the record with this index.
    DropIdx(i32),
    /// Drops a pseudo-random `per_mille` of the records.
    Random(u64, u64),
}

impl Pred {
    fn keep(&self, idx: i32) -> bool {
        match self {
            Pred::All => true,
            Pred::DropMod(n) => idx % n != 0,
            Pred::DropIdx(i) => idx != *i,
            Pred::Random(seed, per_mille) => {
                let mut h = (idx as u64 ^ seed).wrapping_mul(0x9E37_79B9_7F4A_7C15);
                h ^= h >> 29;
                h = h.wrapping_mul(0xBF58_476D_1CE4_E5B9);
                (h >> 20) % 1000 >= *per_mille
            }
        }
    }
}

/// The reader-side `RecordFilter` of the tests and its independent raw-field evaluation.
fn test_filter() -> RecordFilter {
    RecordFilter::mapped_primary().min_mapq(20)
}
fn filter_keeps(r: &Rec) -> bool {
    r.flag & (0x4 | 0x100 | 0x800 | 0x400 | 0x200) == 0 && r.mapq >= 20
}

#[derive(Clone, Debug)]
struct Params {
    threads: usize,
    mmap: bool,
    chunk: Option<u64>,
    filter: bool,
}

fn open_reader(fx: &Fx, p: &Params) -> io::Result<ParallelReader> {
    let mut b = ParallelReader::builder(&fx.path)
        .threads(p.threads)
        .allow_unindexed(!fx.indexed)
        .io_mode(if p.mmap { IoMode::Mmap } else { IoMode::Pread });
    if let Some(c) = p.chunk {
        b = b.plan_config(PlanConfig::default().with_target_chunk_bytes(c));
    }
    if p.filter {
        b = b.filter(test_filter());
    }
    b.build()
}

struct Out {
    bytes: Vec<u8>,
    kept: u64,
    copied: u64,
}

fn new_writer(threads: usize, level: u32, recompress: bool) -> io::Result<ParallelWriter<Vec<u8>>> {
    ParallelWriter::builder()
        .compression_level(level)
        .threads(threads)
        .recompress(recompress)
        .build(Vec::new())
}

fn run_filter(fx: &Fx, p: &Params, pred: &Pred, level: u32, recompress: bool) -> io::Result<Out> {
    let reader = open_reader(fx, p)?;
    let mut pw = new_writer(p.threads, level, recompress)?;
    pw.write_header(reader.header())?;
    let kept = reader.par_filter_to_writer(&mut pw, |rec| Ok(pred.keep(rec.template_length())))?;
    let copied = pw.copied_blocks();
    Ok(Out {
        bytes: pw.finish()?,
        kept,
        copied,
    })
}

fn run_query(
    fx: &Fx,
    p: &Params,
    regions: &[Region],
    pred: &Pred,
    level: u32,
    recompress: bool,
) -> io::Result<Out> {
    let reader = open_reader(fx, p)?;
    let mut pw = new_writer(p.threads, level, recompress)?;
    pw.write_header(reader.header())?;
    let kept =
        reader.par_query_to_writer(regions, &mut pw, |rec| Ok(pred.keep(rec.template_length())))?;
    let copied = pw.copied_blocks();
    Ok(Out {
        bytes: pw.finish()?,
        kept,
        copied,
    })
}

/// Closed 1-based `(ref, start, end)` intervals of `regions` (names `chr1` / `chr2`).
fn intervals(regions: &[Region]) -> Vec<(i32, usize, usize)> {
    regions
        .iter()
        .map(|r| {
            let id = if r.name() == b"chr1".as_slice() { 0 } else { 1 };
            let s = r.interval().start().map_or(1, usize::from);
            let e = r.interval().end().map_or(usize::MAX, usize::from);
            (id, s, e)
        })
        .collect()
}

fn expected_filter(fx: &Fx, p: &Params, pred: &Pred) -> Vec<Vec<u8>> {
    fx.recs
        .iter()
        .filter(|r| (!p.filter || filter_keeps(r)) && pred.keep(r.idx))
        .map(|r| r.raw.clone())
        .collect()
}

fn expected_query(fx: &Fx, p: &Params, regions: &[Region], pred: &Pred) -> Vec<Vec<u8>> {
    let iv = intervals(regions);
    fx.recs
        .iter()
        .filter(|r| {
            (!p.filter || filter_keeps(r))
                && pred.keep(r.idx)
                && r.ref_id >= 0
                && iv
                    .iter()
                    .any(|&(id, s, e)| id == r.ref_id && r.end1 >= s && r.start1 <= e)
        })
        .map(|r| r.raw.clone())
        .collect()
}

/// Checks everything a pass-through (or recompressed) output must satisfy.
fn verify_out(fx: &Fx, out: &Out, expect: &[Vec<u8>], out_level: u32, recompress: bool, ctx: &str) {
    // Structure: hand-parsed frames, exactly one EOF marker, at the end, and no other empty block.
    let frames = split_frames(&out.bytes);
    assert!(out.bytes.ends_with(&BGZF_EOF), "{ctx}: missing EOF marker");
    let empties: Vec<usize> = frames
        .iter()
        .enumerate()
        .filter(|(_, f)| f.2 == 0)
        .map(|(i, _)| i)
        .collect();
    assert_eq!(empties, [frames.len() - 1], "{ctx}: empty blocks");
    for &(_, total, isize) in &frames {
        assert!(
            total <= 65_536 && isize <= MAX_BGZF_UNCOMPRESSED_SIZE,
            "{ctx}"
        );
    }

    // Content: the stock BGZF reader sees exactly header + expected records.
    let mut got = Vec::new();
    bgzf::io::Reader::new(Cursor::new(&out.bytes))
        .read_to_end(&mut got)
        .unwrap_or_else(|e| panic!("{ctx}: stock bgzf read failed: {e}"));
    let mut want = fx.hdr_bytes.clone();
    want.extend_from_slice(&framed(expect));
    assert!(
        got == want,
        "{ctx}: decoded bytes differ ({} vs {})",
        got.len(),
        want.len()
    );

    // The stock BAM reader reads it back (header + record count).
    let mut rd = noodles_bam::io::Reader::new(Cursor::new(&out.bytes));
    assert_eq!(rd.read_header().unwrap(), fx.header, "{ctx}");
    let (mut n, mut rec) = (0usize, Record::default());
    while rd.read_record(&mut rec).unwrap() != 0 {
        n += 1;
    }
    assert_eq!(n, expect.len(), "{ctx}");
    assert_eq!(out.kept as usize, expect.len(), "{ctx}: kept count");

    // Copied blocks are byte-identical to input blocks; recompress(true) copies nothing.
    let input: std::collections::HashSet<&[u8]> = fx
        .in_frames
        .iter()
        .filter(|f| f.2 > 0)
        .map(|&(o, t, _)| &fx.in_bytes[o..o + t])
        .collect();
    let identical = frames
        .iter()
        .filter(|&&(o, t, _)| input.contains(&out.bytes[o..o + t]))
        .count() as u64;
    if recompress {
        assert_eq!(out.copied, 0, "{ctx}: recompress(true) must copy nothing");
    } else {
        assert!(
            identical >= out.copied,
            "{ctx}: copied {} identical {identical}",
            out.copied
        );
    }
    let _ = out_level;
}

const LVL_IN: u32 = 3;
const LVL_OUT: u32 = 9;

fn n_records() -> usize {
    if cfg!(debug_assertions) { 1_800 } else { 7_000 }
}

fn standard_params() -> Vec<Params> {
    let mut v = Vec::new();
    for threads in [1usize, 2, 8] {
        for mmap in [false, true] {
            for chunk in [None, Some(40_000u64)] {
                v.push(Params {
                    threads,
                    mmap,
                    chunk,
                    filter: false,
                });
            }
        }
    }
    // Debug builds run the (slow, unoptimised) compressor: sample the grid.
    let step = if cfg!(debug_assertions) { 3 } else { 1 };
    v.into_iter().step_by(step).collect()
}

/// Runs the filter flow with pass-through on and off and verifies both against `expected`.
fn check_filter(fx: &Fx, p: &Params, pred: &Pred, ctx: &str) -> io::Result<Out> {
    let expect = expected_filter(fx, p, pred);
    let on = run_filter(fx, p, pred, LVL_OUT, false)?;
    verify_out(
        fx,
        &on,
        &expect,
        LVL_OUT,
        false,
        &format!("{ctx} pass {p:?} {pred:?}"),
    );
    let off = run_filter(fx, p, pred, LVL_OUT, true)?;
    verify_out(
        fx,
        &off,
        &expect,
        LVL_OUT,
        true,
        &format!("{ctx} recompress {p:?} {pred:?}"),
    );
    Ok(on)
}

fn check_query(fx: &Fx, p: &Params, regions: &[Region], pred: &Pred, ctx: &str) -> io::Result<Out> {
    let expect = expected_query(fx, p, regions, pred);
    let on = run_query(fx, p, regions, pred, LVL_OUT, false)?;
    verify_out(
        fx,
        &on,
        &expect,
        LVL_OUT,
        false,
        &format!("{ctx} pass {p:?} {pred:?}"),
    );
    let off = run_query(fx, p, regions, pred, LVL_OUT, true)?;
    verify_out(
        fx,
        &off,
        &expect,
        LVL_OUT,
        true,
        &format!("{ctx} recompress {p:?} {pred:?}"),
    );
    Ok(on)
}

fn regions_of(specs: &[&str]) -> Vec<Region> {
    specs.iter().map(|s| s.parse().unwrap()).collect()
}

fn standard_fixture(layout: Layout, index: bool, huge: bool) -> io::Result<Fx> {
    let mut rng = TestRng::new(0xB10C_0001);
    let recs = gen_records(&mut rng, n_records(), true, huge);
    build_fixture(&pass_header(), &recs, &layout, index, LVL_IN)
}

fn big_blocks(fx: &Fx) -> u64 {
    fx.in_frames
        .iter()
        .filter(|f| (16 * 1024..=MAX_BGZF_UNCOMPRESSED_SIZE).contains(&f.2))
        .count() as u64
}

#[test]
fn c3_keep_all_copies_blocks_for_every_layout_and_config() -> io::Result<()> {
    for layout in [
        Layout::Ours(LVL_IN),
        Layout::Stock,
        Layout::Random {
            seed: 5,
            empties: true,
        },
    ] {
        let fx = standard_fixture(layout.clone(), true, true)?;
        for p in standard_params() {
            let out = check_filter(&fx, &p, &Pred::All, &format!("{layout:?} filter"))?;
            if matches!(layout, Layout::Ours(_) | Layout::Stock) && p.chunk.is_none() {
                // Pass-through really happens: nearly every full input block is copied.
                assert!(
                    out.copied + 4 > big_blocks(&fx) / p.threads.max(1) as u64 && out.copied > 0,
                    "{layout:?} {p:?}: copied {} of {} big blocks",
                    out.copied,
                    big_blocks(&fx)
                );
            }
            check_query(
                &fx,
                &p,
                &regions_of(&["chr1", "chr2"]),
                &Pred::All,
                &format!("{layout:?} whole contigs"),
            )?;
        }
    }
    Ok(())
}

#[test]
fn c3_single_task_copies_almost_every_block_and_size_matches_recompression_closely()
-> io::Result<()> {
    let fx = standard_fixture(Layout::Ours(LVL_IN), false, true)?;
    let p = Params {
        threads: 1,
        mmap: false,
        chunk: None,
        filter: false,
    };
    let on = run_filter(&fx, &p, &Pred::All, LVL_OUT, false)?;
    let off = run_filter(&fx, &p, &Pred::All, LVL_OUT, true)?;
    let big = big_blocks(&fx);
    assert!(big >= 8, "fixture too small ({big} big blocks)");
    assert!(on.copied + 3 >= big, "copied {} of {big}", on.copied);
    // Copies keep the input's level (3) while recompression uses 9; at most a handful of extra
    // short blocks appear at the ends of the copied run.
    let on_blocks = split_frames(&on.bytes).len();
    let off_blocks = split_frames(&off.bytes).len();
    assert!(on_blocks <= off_blocks + 4, "{on_blocks} vs {off_blocks}");
    Ok(())
}

#[test]
fn c3_recompress_true_copies_nothing_and_matches_pass_through_content() -> io::Result<()> {
    let fx = standard_fixture(Layout::Ours(LVL_IN), true, false)?;
    let p = Params {
        threads: 2,
        mmap: false,
        chunk: None,
        filter: false,
    };
    let on = run_filter(&fx, &p, &Pred::All, LVL_OUT, false)?;
    let off = run_filter(&fx, &p, &Pred::All, LVL_OUT, true)?;
    assert!(on.copied > 0);
    assert_eq!(off.copied, 0);
    let inflate = |b: &[u8]| {
        let mut v = Vec::new();
        bgzf::io::Reader::new(Cursor::new(b))
            .read_to_end(&mut v)
            .unwrap();
        v
    };
    assert!(inflate(&on.bytes) == inflate(&off.bytes));
    // `recompress(true)` honours the writer level: every output block is level-9 deflate, so it
    // differs from the level-3 input blocks.
    let input: std::collections::HashSet<&[u8]> = fx
        .in_frames
        .iter()
        .map(|&(o, t, _)| &fx.in_bytes[o..o + t])
        .collect();
    for (o, t, isz) in split_frames(&off.bytes) {
        if isz > 4096 {
            assert!(!input.contains(&off.bytes[o..o + t]));
        }
    }
    Ok(())
}

#[test]
fn c3_predicates_dropping_one_in_n_and_first_and_last_records() -> io::Result<()> {
    let fx = standard_fixture(Layout::Ours(LVL_IN), true, false)?;
    let last = fx.recs.len() as i32 - 1;
    let mut preds = vec![
        Pred::DropIdx(0),
        Pred::DropIdx(last),
        Pred::DropIdx(last / 2),
        Pred::Random(3, 5),
    ];
    for n in [2, 3, 7, 50, 400, 1_000_003] {
        preds.push(Pred::DropMod(n));
    }
    for pred in &preds {
        for p in [
            Params {
                threads: 1,
                mmap: false,
                chunk: None,
                filter: false,
            },
            Params {
                threads: 2,
                mmap: true,
                chunk: Some(50_000),
                filter: false,
            },
            Params {
                threads: 8,
                mmap: false,
                chunk: Some(30_000),
                filter: false,
            },
        ] {
            check_filter(&fx, &p, pred, "pred")?;
            check_query(&fx, &p, &regions_of(&["chr1", "chr2"]), pred, "pred query")?;
        }
    }
    // Rare drops leave long runs: pass-through still happens.
    let p = Params {
        threads: 1,
        mmap: false,
        chunk: None,
        filter: false,
    };
    let out = run_filter(&fx, &p, &Pred::DropIdx(last / 2), LVL_OUT, false)?;
    assert!(out.copied > 0);
    Ok(())
}

#[test]
fn c3_record_filter_and_unindexed_inputs() -> io::Result<()> {
    for index in [false, true] {
        let fx = standard_fixture(Layout::Stock, index, false)?;
        for threads in [1usize, 2, 8] {
            for pred in [Pred::All, Pred::DropMod(11)] {
                for filter in [true, false] {
                    let p = Params {
                        threads,
                        mmap: threads == 2,
                        chunk: Some(60_000),
                        filter,
                    };
                    check_filter(&fx, &p, &pred, &format!("index={index} filter={filter}"))?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn c3_regions_small_many_overlapping_touching_and_contig_ends() -> io::Result<()> {
    let fx = standard_fixture(Layout::Ours(LVL_IN), true, false)?;
    let sets: Vec<Vec<Region>> = vec![
        // touching / overlapping / nested, and with a gap in between
        regions_of(&[
            "chr1:100-5000",
            "chr1:5001-9000",
            "chr1:8000-20000",
            "chr1:30000-31000",
            "chr1:30500-30600",
            "chr2:1-100000",
            "chr2:50000-400000",
        ]),
        // contig ends (the last position and beyond the last record)
        regions_of(&[
            "chr1:1-1",
            "chr1:4999990-5000000",
            "chr2:1-5000000",
            "chr2:4000000-5000000",
        ]),
        regions_of(&["chr1:1-5000000"]),
    ];
    for regions in &sets {
        for p in standard_params().into_iter().step_by(2) {
            check_query(&fx, &p, regions, &Pred::All, "regions")?;
            check_query(&fx, &p, regions, &Pred::DropMod(9), "regions pred")?;
        }
    }
    // Many small regions (BED-like), unordered input order.
    let mut rng = TestRng::new(77);
    let mut many = Vec::new();
    for _ in 0..if cfg!(debug_assertions) { 60 } else { 400 } {
        let ctg = 1 + rng.gen_range(2);
        let s = 1 + rng.gen_range(900_000);
        many.push(format!("chr{ctg}:{s}-{}", s + 1 + rng.gen_range(300)));
    }
    let many: Vec<Region> = many.iter().map(|s| s.parse().unwrap()).collect();
    for p in standard_params().into_iter().step_by(3) {
        check_query(&fx, &p, &many, &Pred::All, "many small")?;
    }
    // A wide region with a RecordFilter active.
    let p = Params {
        threads: 2,
        mmap: false,
        chunk: Some(50_000),
        filter: true,
    };
    check_query(
        &fx,
        &p,
        &regions_of(&["chr1", "chr2:1-300000"]),
        &Pred::All,
        "filter+regions",
    )?;
    Ok(())
}

#[test]
fn c3_records_straddling_blocks_and_spanning_many_blocks() -> io::Result<()> {
    // Every layout shifts the block edges relative to the records; huge records span 2-4 blocks.
    for (i, layout) in [
        Layout::Fixed(65_280),
        Layout::Fixed(40_000),
        Layout::Fixed(33_333),
        Layout::Random {
            seed: 99,
            empties: false,
        },
        Layout::Random {
            seed: 100,
            empties: true,
        },
    ]
    .into_iter()
    .enumerate()
    {
        let fx = standard_fixture(layout.clone(), true, true)?;
        let longest = fx.recs.iter().map(|r| r.raw.len()).max().unwrap();
        assert!(longest > 100_000, "no long record in the fixture");
        for p in standard_params().into_iter().step_by(1 + i % 3) {
            check_filter(&fx, &p, &Pred::All, &format!("{layout:?}"))?;
            check_filter(&fx, &p, &Pred::DropMod(331), &format!("{layout:?}"))?;
            check_query(
                &fx,
                &p,
                &regions_of(&["chr1:1-300000", "chr2:5-9999"]),
                &Pred::All,
                &format!("{layout:?} q"),
            )?;
        }
    }
    Ok(())
}

#[test]
fn c3_tiny_and_small_input_blocks_are_never_copied() -> io::Result<()> {
    for n in [300usize, 700, 9_000] {
        let fx = standard_fixture(Layout::Fixed(n), true, false)?;
        let p = Params {
            threads: 2,
            mmap: false,
            chunk: None,
            filter: false,
        };
        let out = check_filter(&fx, &p, &Pred::All, &format!("fixed {n}"))?;
        assert_eq!(out.copied, 0, "blocks of {n} bytes must not be copied");
        let out = check_query(
            &fx,
            &p,
            &regions_of(&["chr1", "chr2"]),
            &Pred::All,
            "tiny q",
        )?;
        assert_eq!(out.copied, 0);
        // Recompression repacks them into full blocks.
        let frames = split_frames(&out.bytes);
        assert!(frames.len() < fx.in_frames.len() / 2);
    }
    Ok(())
}

#[test]
fn c3_disabled_crc_verification_disables_pass_through() -> io::Result<()> {
    let fx = standard_fixture(Layout::Ours(LVL_IN), false, false)?;
    let reader = ParallelReader::builder(&fx.path)
        .threads(2)
        .allow_unindexed(true)
        .verify_crc(false)
        .build()?;
    let mut pw = new_writer(2, LVL_OUT, false)?;
    pw.write_header(reader.header())?;
    reader.par_filter_to_writer(&mut pw, |_| Ok(true))?;
    assert_eq!(pw.copied_blocks(), 0);
    Ok(())
}

#[test]
fn c3_failure_and_cancellation_still_never_seal_the_output() -> io::Result<()> {
    let fx = standard_fixture(Layout::Ours(LVL_IN), true, false)?;
    let p = Params {
        threads: 2,
        mmap: false,
        chunk: Some(50_000),
        filter: false,
    };
    // Predicate error in the middle: Err, writer failed, no EOF marker, even with copies pending.
    let reader = open_reader(&fx, &p)?;
    let sink = SharedSink::default();
    let mut pw = ParallelWriter::builder()
        .compression_level(LVL_OUT)
        .threads(2)
        .build(sink.clone())?;
    pw.write_header(reader.header())?;
    let err = reader
        .par_filter_to_writer(&mut pw, |rec| {
            if rec.template_length() == fx.recs.len() as i32 / 2 {
                Err(io::Error::other("pred failed"))
            } else {
                Ok(true)
            }
        })
        .unwrap_err();
    assert_eq!(err.to_string(), "pred failed");
    assert!(pw.finish().is_err());
    assert!(!sink.bytes().ends_with(&BGZF_EOF));

    // Cancelled before the call: Interrupted.
    let token = CancelToken::new();
    let reader = ParallelReader::builder(&fx.path)
        .threads(2)
        .cancel_token(token.clone())
        .build()?;
    token.cancel();
    let mut pw = new_writer(2, LVL_OUT, false)?;
    pw.write_header(reader.header())?;
    let err = reader
        .par_filter_to_writer(&mut pw, |_| Ok(true))
        .unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::Interrupted);
    assert!(pw.finish().is_err());

    // A panicking predicate marks the writer failed before unwinding.
    let reader = open_reader(&fx, &p)?;
    let mut pw = new_writer(2, LVL_OUT, false)?;
    pw.write_header(reader.header())?;
    let r = catch_unwind(AssertUnwindSafe(|| {
        reader.par_query_to_writer(&regions_of(&["chr1"]), &mut pw, |rec| {
            assert!(rec.template_length() != 100, "boom");
            Ok(true)
        })
    }));
    assert!(r.is_err());
    assert!(pw.finish().is_err());
    Ok(())
}

#[test]
fn c3_randomized_pass_through_equals_independent_filter() -> io::Result<()> {
    let seed: u64 = std::env::var("BAM_PAR_C7C_SEED")
        .ok()
        .and_then(|s| s.parse().ok())
        .unwrap_or_else(|| {
            std::time::SystemTime::now()
                .duration_since(std::time::UNIX_EPOCH)
                .map_or(1, |d| d.as_nanos() as u64)
        });
    eprintln!("c3 randomized seed = {seed} (set BAM_PAR_C7C_SEED to replay)");
    let mut rng = TestRng::new(seed);
    let iters = if cfg!(debug_assertions) { 5 } else { 24 };
    for it in 0..iters {
        let n = if cfg!(debug_assertions) {
            700 + rng.gen_range(900)
        } else {
            2_000 + rng.gen_range(5_000)
        };
        let (longs, huge) = (rng.gen_range(2) == 0, rng.gen_range(2) == 0);
        let recs = gen_records(&mut rng, n, longs, huge);
        let layout = match rng.gen_range(5) {
            0 => Layout::Ours(1 + rng.gen_range(9) as u32),
            1 => Layout::Stock,
            2 => Layout::Fixed(1_000 + rng.gen_range(MAX_BGZF_UNCOMPRESSED_SIZE - 1_000)),
            _ => Layout::Random {
                seed: rng.next_u64(),
                empties: rng.gen_range(2) == 0,
            },
        };
        let index = rng.gen_range(3) != 0;
        let fx = build_fixture(
            &pass_header(),
            &recs,
            &layout,
            index,
            1 + rng.gen_range(9) as u32,
        )?;
        let p = Params {
            threads: [1usize, 2, 8][rng.gen_range(3)],
            mmap: rng.gen_range(2) == 0,
            chunk: [None, Some(20_000), Some(120_000), Some(1_000_000)][rng.gen_range(4)],
            filter: rng.gen_range(3) == 0,
        };
        let pred = match rng.gen_range(5) {
            0 => Pred::All,
            1 => Pred::DropMod(2 + rng.gen_range(500) as i32),
            2 => Pred::DropIdx(rng.gen_range(n) as i32),
            3 => Pred::Random(rng.next_u64(), 1 + rng.gen_range(30) as u64),
            _ => Pred::Random(rng.next_u64(), 500),
        };
        let ctx = format!("seed={seed} iter={it} layout={layout:?} index={index}");
        check_filter(&fx, &p, &pred, &ctx)?;
        if index {
            let mut specs = Vec::new();
            for _ in 0..1 + rng.gen_range(6) {
                let ctg = 1 + rng.gen_range(2);
                let s = 1 + rng.gen_range(700_000);
                let span = [200usize, 5_000, 300_000][rng.gen_range(3)];
                let len = 1 + rng.gen_range(span);
                specs.push(format!("chr{ctg}:{s}-{}", s + len));
            }
            let regions: Vec<Region> = specs.iter().map(|s| s.parse().unwrap()).collect();
            check_query(&fx, &p, &regions, &pred, &ctx)?;
        }
    }
    Ok(())
}
