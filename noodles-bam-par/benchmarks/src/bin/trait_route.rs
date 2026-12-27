//! Can noodles' own `bam::io::Reader` be fast if only the BGZF layer is ours?
//! Prototype: pipelined parallel inflate behind `bgzf::io::{Read, BufRead, Seek}`, plugged into
//! `bam::io::Reader::from`. Also the ceiling: noodles parsing already-inflated memory.
//!
//! Usage: trait_route <input.bam> [threads=12]  (needs `<input.bam>.bai`; 7 samples per row at least; the time
//! budget and the row output are described in the package's `src/lib.rs`). Sections are the printed
//! headings, rows the printed labels.

// Measures the deprecated `bam_records()` / `next_into()` of our own record pipeline.
#![allow(deprecated)]

use std::{collections::VecDeque, env, fs::File, hint::black_box, io::{self, BufRead, Read, SeekFrom}, num::NonZero, os::unix::fs::FileExt, sync::{Arc, mpsc}};
use noodles_bam::{self as bam, Index as BamIndex, Record, bai};
use noodles_bam_par::{ParallelReader, PlanConfig, plan_regions};
use noodles_bam_par_benchmarks as bench;
use noodles_csi::{self as csi, BinningIndex, binning_index::index::reference_sequence::bin::Chunk};
use noodles_bgzf::{self as bgzf, VirtualPosition, gzi};
use noodles_core::{Position, Region};

struct Batch { data: Vec<u8>, blocks: Vec<(u64, usize)>, end_c: u64 } // blocks: (coffset, start in data)
struct ParBgzf {
    file: Arc<File>, len: u64, pool: Arc<rayon::ThreadPool>,
    next_c: u64, batch_bytes: usize, max_batch: usize, depth: usize, max_depth: usize,
    q: VecDeque<mpsc::Receiver<io::Result<Batch>>>, cur: Batch, pos: usize, blk: usize, seen: usize, limit: u64, hints: Arc<std::sync::Mutex<Vec<Chunk>>>, stop: Arc<std::sync::atomic::AtomicBool>,
}
impl ParBgzf {
    fn new(path: &str, pool: Arc<rayon::ThreadPool>) -> io::Result<Self> {
        let file = Arc::new(File::open(path)?); let len = file.metadata()?.len();
        Ok(Self { file, len, pool, next_c: 0, batch_bytes: 64 << 10, max_batch: 512 << 10, depth: 1, max_depth: 14, q: VecDeque::new(), cur: Batch { data: vec![], blocks: vec![], end_c: 0 }, pos: 0, blk: 0, seen: 0, limit: u64::MAX, hints: Default::default(), stop: Default::default() })
    }
    fn submit(&mut self) -> io::Result<bool> {
        if self.next_c >= self.len || self.next_c > self.limit { return Ok(false); }
        let want = self.batch_bytes.min((self.len - self.next_c) as usize).min((self.limit - self.next_c).saturating_add(1).min(1 << 30) as usize);
        let mut raw = vec![0u8; (want + (64 << 10)).min((self.len - self.next_c) as usize)];
        self.file.read_exact_at(&mut raw, self.next_c)?;
        let (mut o, mut frames) = (0, vec![]);
        while o < want && o + 18 <= raw.len() {
            let n = u16::from_le_bytes([raw[o + 16], raw[o + 17]]) as usize + 1;
            if o + n > raw.len() { break; }
            frames.push((o, n)); o += n;
        }
        let base = self.next_c; self.next_c += o as u64; let end_c = self.next_c;
        let (tx, rx) = mpsc::channel(); let stop = Arc::clone(&self.stop);
        self.pool.spawn(move || {
            if stop.load(std::sync::atomic::Ordering::Relaxed) { return; }
            thread_local!(static D: std::cell::RefCell<libdeflater::Decompressor> = libdeflater::Decompressor::new().into());
            let r = D.with(|d| {
                let mut d = d.borrow_mut();
                let total: usize = frames.iter().map(|&(o, n)| u32::from_le_bytes(raw[o + n - 4..o + n].try_into().unwrap()) as usize).sum();
                let (mut data, mut blocks, mut at) = (vec![0u8; total], Vec::with_capacity(frames.len()), 0);
                for (o, n) in frames {
                    let f = &raw[o..o + n];
                    let sz = u32::from_le_bytes(f[n - 4..].try_into().unwrap()) as usize;
                    d.deflate_decompress(&f[18..n - 8], &mut data[at..at + sz]).map_err(io::Error::other)?;
                    let mut c = libdeflater::Crc::new(); c.update(&data[at..at + sz]);
                    if c.sum() != u32::from_le_bytes(f[n - 8..n - 4].try_into().unwrap()) { return Err(io::Error::from(io::ErrorKind::InvalidData)); }
                    blocks.push((base + o as u64, at)); at += sz;
                }
                Ok(Batch { data, blocks, end_c })
            });
            let _ = tx.send(r);
        });
        self.q.push_back(rx);
        Ok(true)
    }
}
impl Read for ParBgzf { fn read(&mut self, b: &mut [u8]) -> io::Result<usize> { let mut s = self.fill_buf()?; let n = s.read(b)?; self.consume(n); Ok(n) } }
impl BufRead for ParBgzf {
    fn fill_buf(&mut self) -> io::Result<&[u8]> {
        while self.pos >= self.cur.data.len() {
            while self.q.len() < self.depth && self.submit()? {}
            let Some(rx) = self.q.pop_front() else { if self.limit != u64::MAX { self.limit = u64::MAX; continue; } return Ok(&[]) };
            // Slow start: read further ahead only as the caller really consumes batches.
            if self.seen >= 2 {
                self.batch_bytes = (self.batch_bytes * 2).min(self.max_batch); self.depth = (self.depth * 2).min(self.max_depth);
                while self.q.len() < self.depth && self.submit()? {}
            }
            self.seen += 1;
            self.cur = rx.recv().map_err(io::Error::other)??; self.pos = 0; self.blk = 0;
        }
        // One BGZF block at a time, so that `virtual_position` stays exact for region queries.
        while self.blk + 1 < self.cur.blocks.len() && self.cur.blocks[self.blk + 1].1 <= self.pos { self.blk += 1; }
        let end = self.cur.blocks.get(self.blk + 1).map_or(self.cur.data.len(), |b| b.1);
        Ok(&self.cur.data[self.pos..end])
    }
    fn consume(&mut self, n: usize) { self.pos += n; }
}
impl bgzf::io::Read for ParBgzf {
    fn virtual_position(&self) -> VirtualPosition {
        let mut i = self.blk;
        while i + 1 < self.cur.blocks.len() && self.cur.blocks[i + 1].1 <= self.pos { i += 1; }
        if self.pos >= self.cur.data.len() { return VirtualPosition::new(self.cur.end_c, 0).unwrap(); }
        let (c, s) = self.cur.blocks[i];
        VirtualPosition::new(c, (self.pos - s) as u16).unwrap()
    }
}
impl bgzf::io::BufRead for ParBgzf {}
impl bgzf::io::Seek for ParBgzf {
    fn seek_to_virtual_position(&mut self, p: VirtualPosition) -> io::Result<VirtualPosition> {
        self.q.clear(); self.seen = 0; self.stop.store(true, std::sync::atomic::Ordering::Relaxed); self.stop = Default::default(); self.next_c = p.compressed(); self.batch_bytes = 64 << 10; self.depth = 1; self.limit = u64::MAX;
        if let Some(c) = self.hints.lock().unwrap().iter().find(|c| c.start() == p) { // known range: full speed at once, no waste
            self.limit = c.end().compressed(); self.depth = self.max_depth;
            self.batch_bytes = (((self.limit - self.next_c) / 24) as usize).clamp(32 << 10, self.max_batch);
        }
        self.cur = Batch { data: vec![], blocks: vec![], end_c: p.compressed() }; self.pos = 0; self.blk = 0;
        self.fill_buf()?; self.pos = usize::from(p.uncompressed()); Ok(p)
    }
    fn seek_with_index(&mut self, _: &gzi::Index, _: SeekFrom) -> io::Result<u64> { Err(io::ErrorKind::Unsupported.into()) }
}

/// Our own `BinningIndex`: noodles' `query` calls this, so it can return fewer chunks and hint them.
struct FastIndex { header: noodles_sam::Header, inner: Arc<BamIndex>, hints: Arc<std::sync::Mutex<Vec<Chunk>>> }
impl BinningIndex for FastIndex {
    fn min_shift(&self) -> u8 { 14 }
    fn depth(&self) -> u8 { 5 }
    fn header(&self) -> Option<&csi::binning_index::index::Header> { None }
    fn reference_sequences(&self) -> Box<dyn Iterator<Item = &dyn csi::binning_index::ReferenceSequence> + '_> { Box::new(std::iter::empty()) }
    fn unplaced_unmapped_record_count(&self) -> Option<u64> { None }
    fn last_first_record_start_position(&self) -> Option<VirtualPosition> { None }
    fn query(&self, id: usize, iv: noodles_core::region::Interval) -> io::Result<Vec<Chunk>> {
        let name = self.header.reference_sequences().get_index(id).unwrap().0.to_string();
        let cfg = PlanConfig::default().with_target_chunk_bytes(u64::MAX / 4);
        let chunks: Vec<Chunk> = plan_regions(&self.header, &self.inner, &[Region::new(name, iv)], cfg)?.into_iter().flat_map(|t| t.bgzf_chunks).collect();
        *self.hints.lock().unwrap() = chunks.clone();
        Ok(chunks)
    }
}
type Out = (u64, u64);
fn med(name: &str, want: &mut Option<Out>, mut f: impl FnMut() -> io::Result<Out>) -> io::Result<()> {
    if !bench::want(name) { return Ok(()); }
    f()?;
    let (ts, o) = bench::try_sample(7, || f().map(black_box))?;
    bench::record(name, &ts, format!("{} {}", o.0, o.1));
    println!("  {name:<58} {:8.1} [{:.1}-{:.1}] {}", ts[ts.len() / 2], ts[0], ts[ts.len() - 1], if *want.get_or_insert(o) == o { "" } else { "MISMATCH" }); Ok(())
}
fn add(o: &mut Out, r: &Record) { o.0 += 1; o.1 += u64::from(r.flags().bits()); }
fn main() -> Result<(), Box<dyn std::error::Error>> {
    bench::init();
    let path = env::args().nth(1).unwrap(); let path = path.as_str();
    let threads: usize = env::args().nth(2).and_then(|s| s.parse().ok()).unwrap_or(12);
    let pool = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build()?);
    let nz = NonZero::new(threads).expect("threads > 0");
    let ours = ParallelReader::builder(path).thread_pool(Arc::clone(&pool)).build()?;
    println!("whole file, light work");
    bench::section("whole file, light work");
    let mut w = None;
    macro_rules! both { ($n:expr, $mk:expr) => {
        med(concat!($n, " records()"), &mut w, || { let mut r = $mk; r.read_header()?; let mut o = (0, 0); for x in r.records() { add(&mut o, &x?); } Ok(o) })?;
        med(concat!($n, " read_record()"), &mut w, || { let mut r = $mk; r.read_header()?; let (mut o, mut x) = ((0, 0), Record::default()); while r.read_record(&mut x)? != 0 { add(&mut o, &x); } Ok(o) })?;
    } }
    both!("noodles Reader + noodles MultithreadedReader", bam::io::Reader::from(bgzf::io::MultithreadedReader::with_worker_count(nz, File::open(path)?)));
    both!("noodles Reader + our BGZF layer (prototype)", bam::io::Reader::from(ParBgzf::new(path, Arc::clone(&pool))?));
    med("our own record pipeline: bam_records()", &mut w, || { let mut o = (0, 0); for x in ours.bam_records()? { add(&mut o, &x?); } Ok(o) })?;
    med("our own record pipeline: next_into()", &mut w, || { let (mut o, mut x) = ((0, 0), Record::default()); let mut it = ours.bam_records()?; while it.next_into(&mut x)? { add(&mut o, &x); } Ok(o) })?;
    let mut mem = Vec::new();
    if bench::want_any(["ceiling: noodles Reader + inflated memory records()", "ceiling: noodles Reader + inflated memory read_record()"]) {
        ParBgzf::new(path, Arc::clone(&pool))?.read_to_end(&mut mem)?;
    }
    both!("ceiling: noodles Reader + inflated memory", bam::io::Reader::from(&mem[..]));
    drop(mem);
    let index = bai::fs::read(format!("{path}.bai"))?;
    let header = ours.header().clone();
    let mut s = 0x9e37_79b9_7f4a_7c15u64;
    let mut rnd = move || { s ^= s << 13; s ^= s >> 7; s ^= s << 17; s as usize };
    for (n, l) in [(300usize, 1_000usize), (100, 100_000), (10, 5_000_000), (1, 64_274_006)] {
        let rs: Vec<Region> = (0..n).map(|_| { let a = 60_001 + rnd() % (64_274_007 - l); Region::new("chr20", Position::new(a).unwrap()..=Position::new(a + l).unwrap()) }).collect();
        println!("{n} x {l} bp"); bench::section(format!("{n} x {l} bp")); let mut w = None;
        let mut st = File::open(path).map(bam::io::Reader::new)?; st.read_header()?;
        med("noodles Reader, 1 thread, query().records()", &mut w, || { let mut o = (0, 0); for g in &rs { for x in st.query(&header, &index, g)?.records() { add(&mut o, &x?); } } Ok(o) })?;
        let mut p2 = bam::io::Reader::from(ParBgzf::new(path, Arc::clone(&pool))?); p2.read_header()?;
        let fast = FastIndex { header: header.clone(), inner: Arc::new(noodles_bam_par::discover_associated_index(path)?.unwrap()), hints: Arc::clone(&p2.get_ref().hints) };
        med("noodles Reader + our BGZF layer + our index", &mut w, || { let mut o = (0, 0); for g in &rs { for x in p2.query(&header, &fast, g)?.records() { add(&mut o, &x?); } } Ok(o) })?;
        med("same, read_record()", &mut w, || { let (mut o, mut x) = ((0, 0), Record::default()); for g in &rs { let mut q = p2.query(&header, &fast, g)?; while q.read_record(&mut x)? != 0 { add(&mut o, &x); } } Ok(o) })?;
        med("noodles Reader, 1 thread + our index only", &mut w, || { let mut o = (0, 0); for g in &rs { for x in st.query(&header, &fast, g)?.records() { add(&mut o, &x?); } } Ok(o) })?;
        let mut pr = bam::io::Reader::from(ParBgzf::new(path, Arc::clone(&pool))?); pr.read_header()?;
        med("noodles Reader + our BGZF layer, query().records()", &mut w, || { let mut o = (0, 0); for g in &rs { for x in pr.query(&header, &index, g)?.records() { add(&mut o, &x?); } } Ok(o) })?;
    }
    Ok(())
}
