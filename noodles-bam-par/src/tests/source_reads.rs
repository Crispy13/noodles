//! Round 30: how `StreamReader` and `bgzf::Reader` read their source. `StreamReader` reads it in
//! large pieces, not block by block, as `bgzf::Reader` did before, and what the caller gets does not
//! depend on the size of the pieces or on where the source ends or fails.
//!
//! The expected records, data and block starts come from stock `noodles-bam` and `noodles-bgzf`
//! on the same bytes, or from the block sizes in the file.

use std::{
    io::Read,
    sync::{Arc, OnceLock},
};

use noodles_bgzf::VirtualPosition;

use super::cycle8_query::{assert_same, bgzf_blocks, records_before_block, stock_records};
use super::record_sync::fixture;
use super::*;
use crate::bgzf as pbgzf;

/// The size of the buffer of both readers.
const BUFFER: usize = 64 * 1024;

/// A source that gives at most `step` bytes per call, counts the calls, and at its end reports the
/// end or fails. After that it must not be read again.
struct Source {
    data: Arc<Vec<u8>>,
    pos: usize,
    end: usize,
    step: usize,
    fails: bool,
    over: bool,
    calls: usize,
}

impl Source {
    fn new(data: &Arc<Vec<u8>>, step: usize) -> Self {
        Self {
            data: Arc::clone(data),
            pos: 0,
            end: data.len(),
            step,
            fails: false,
            over: false,
            calls: 0,
        }
    }

    /// A source that has only the first `end` bytes, and then fails if `fails` is set.
    fn cut(data: &Arc<Vec<u8>>, end: usize, fails: bool) -> Self {
        Self {
            end,
            fails,
            ..Self::new(data, usize::MAX)
        }
    }
}

impl Read for Source {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        assert!(!self.over, "read again after its end or its error");
        self.calls += 1;
        let n = (self.end - self.pos).min(buf.len()).min(self.step);
        buf[..n].copy_from_slice(&self.data[self.pos..self.pos + n]);
        self.pos += n;
        if n == 0 && !buf.is_empty() {
            self.over = true;
            if self.fails {
                return Err(io::Error::new(
                    io::ErrorKind::ConnectionReset,
                    "connection lost",
                ));
            }
        }
        Ok(n)
    }
}

/// Short and long reads (3 MB of about 700 BGZF blocks; a long read spans many of them).
struct File {
    bytes: Arc<Vec<u8>>,
    /// The compressed start of each block, and the uncompressed data before it.
    blocks: Vec<(usize, usize)>,
    records: Vec<Record>,
    /// All the uncompressed data.
    data: Vec<u8>,
}

impl File {
    /// The start of the block that holds the byte at `at` (`at` itself at the end of the file),
    /// and the uncompressed data before it.
    fn block_at(&self, at: usize) -> (usize, usize) {
        if at == self.bytes.len() {
            return (at, self.data.len());
        }
        self.blocks[self.blocks.partition_point(|b| b.0 <= at) - 1]
    }
}

/// The compressed start of each block of `bytes`, and the uncompressed data before it (from the
/// `ISIZE` fields).
fn block_starts(bytes: &[u8]) -> Vec<(usize, usize)> {
    let mut before = 0;
    bgzf_blocks(bytes)
        .into_iter()
        .map(|(start, len)| {
            let isize = &bytes[start + len - 4..start + len];
            let block = (start, before);
            before += u32::from_le_bytes(isize.try_into().unwrap()) as usize;
            block
        })
        .collect()
}

fn file() -> &'static File {
    static FILE: OnceLock<File> = OnceLock::new();
    FILE.get_or_init(|| {
        let bytes = cycle7_batch_b::reblock(&fixture().bytes, 6_000);
        let mut data = Vec::new();
        bgzf::io::Reader::new(&bytes[..])
            .read_to_end(&mut data)
            .unwrap();
        let (_, records) = stock_records(&bytes);
        File {
            blocks: block_starts(&bytes),
            bytes: Arc::new(bytes),
            records,
            data,
        }
    })
}

/// Places at which a source ends or fails: around the first multiples of the buffer's size, counted
/// from the start of the file and from the first block after the header, around the start and in
/// the header of a few blocks, and near the end of the file.
fn places(f: &File) -> Vec<usize> {
    let mut places = Vec::new();
    for from in [0, f.blocks[1].0] {
        for k in [1, 2, 3, 8, 16] {
            places.extend((0..3).map(|d| from + k * BUFFER - 1 + d));
        }
    }
    let n = f.blocks.len();
    for block in [1, 2, 17, n / 2, n - 2, n - 1] {
        places.extend([0, 1, 17, 18, 27].map(|d| f.blocks[block].0 + d));
    }
    places.push(f.bytes.len());
    places
}

fn pool() -> Arc<rayon::ThreadPool> {
    static POOL: OnceLock<Arc<rayon::ThreadPool>> = OnceLock::new();
    let pool = POOL.get_or_init(|| {
        let builder = rayon::ThreadPoolBuilder::new().num_threads(4);
        Arc::new(builder.build().unwrap())
    });
    Arc::clone(pool)
}

fn stream(source: Source) -> StreamReader<Source> {
    StreamReader::builder()
        .thread_pool(pool())
        .build(source)
        .unwrap()
}

fn bgzf_reader(source: Source) -> pbgzf::Reader<Source> {
    pbgzf::Builder::default()
        .thread_pool(pool())
        .build_from_reader(source)
        .unwrap()
}

/// The records up to the end or an error, and the kind of the error.
fn records_of(stream: &mut StreamReader<Source>) -> (Vec<Record>, Option<io::ErrorKind>) {
    let mut records = Vec::new();
    for result in stream.records() {
        match result {
            Ok(record) => records.push(record),
            Err(e) => return (records, Some(e.kind())),
        }
    }
    (records, None)
}

/// The data up to the end or an error, and the kind of the error.
fn data_of(reader: &mut pbgzf::Reader<Source>) -> (Vec<u8>, Option<io::ErrorKind>) {
    let mut data = Vec::new();
    let end = reader.read_to_end(&mut data);
    (data, end.err().map(|e| e.kind()))
}

// ---------------------------------------------------------------------------------------------
// The number of calls
// ---------------------------------------------------------------------------------------------

#[test]
fn a_stream_reader_reads_its_source_in_pieces_of_64_kib() {
    let f = file();
    let mut stream = stream(Source::new(&f.bytes, usize::MAX));
    assert_eq!(records_of(&mut stream).1, None);
    // The header's block is read on its own (2 calls); the last call reports the end.
    let most = f.bytes.len().div_ceil(BUFFER) + 3;
    let calls = stream.into_inner().calls;
    assert!(
        calls <= most,
        "{calls} calls for {} bytes in {} blocks, expected at most {most}",
        f.bytes.len(),
        f.blocks.len(),
    );
}

#[test]
fn making_a_stream_reader_takes_only_the_blocks_of_the_header() {
    let f = file();
    // The header is shorter than the first block, which holds records too.
    let source = stream(Source::new(&f.bytes, usize::MAX)).into_inner();
    assert_eq!(source.pos, f.blocks[1].0);
}

// ---------------------------------------------------------------------------------------------
// The size of the pieces that the source gives
// ---------------------------------------------------------------------------------------------

const STEPS: [usize; 6] = [1, 17, 4_096, BUFFER - 1, BUFFER, BUFFER + 1];

#[test]
fn a_stream_reader_gives_the_stock_records_whatever_a_read_returns() {
    let f = file();
    for step in STEPS {
        let (records, error) = records_of(&mut stream(Source::new(&f.bytes, step)));
        assert_eq!(error, None, "{step} bytes per read");
        assert_same(&format!("{step} bytes per read"), &records, &f.records);
    }
}

#[test]
fn a_bgzf_reader_gives_the_stock_data_whatever_a_read_returns() {
    let f = file();
    for step in STEPS {
        let (data, error) = data_of(&mut bgzf_reader(Source::new(&f.bytes, step)));
        assert_eq!(error, None, "{step} bytes per read");
        assert!(data == f.data, "{step} bytes per read: other data");
    }
}

// ---------------------------------------------------------------------------------------------
// Sources that fail or end early
// ---------------------------------------------------------------------------------------------

/// The records of the whole blocks before `at`, and whether a record is cut off after them.
fn records_before(f: &File, at: usize) -> (&[Record], bool) {
    let (start, before) = f.block_at(at);
    let n = if start == f.bytes.len() {
        f.records.len()
    } else {
        records_before_block(&f.bytes, start)
    };
    let mut stock = noodles_bam::io::Reader::from(&f.data[..before]);
    stock.read_header().unwrap();
    let mut record = Record::default();
    for _ in 0..n {
        assert_ne!(stock.read_record(&mut record).unwrap(), 0);
    }
    (&f.records[..n], !stock.get_ref().is_empty())
}

#[test]
fn a_stream_reader_gives_the_records_before_a_failing_read_and_then_its_error() {
    let f = file();
    for at in places(f) {
        let (records, error) = records_of(&mut stream(Source::cut(&f.bytes, at, true)));
        assert_eq!(error, Some(io::ErrorKind::ConnectionReset), "byte {at}");
        assert_same(&format!("byte {at}"), &records, records_before(f, at).0);
    }
}

#[test]
fn a_stream_reader_gives_the_records_before_an_early_end_and_then_an_error() {
    let f = file();
    for at in places(f) {
        let (want, is_cut_off) = records_before(f, at);
        let is_clean = f.block_at(at).0 == at && !is_cut_off;
        let (records, error) = records_of(&mut stream(Source::cut(&f.bytes, at, false)));
        let want_error = (!is_clean).then_some(io::ErrorKind::UnexpectedEof);
        assert_eq!(error, want_error, "byte {at}");
        assert_same(&format!("byte {at}"), &records, want);
    }
}

/// The virtual position of the start of the block at `coffset`.
fn block_start(coffset: usize) -> VirtualPosition {
    VirtualPosition::new(coffset as u64, 0).unwrap()
}

#[test]
fn a_bgzf_reader_gives_the_data_before_a_failing_read_and_then_its_error() {
    let f = file();
    for at in places(f) {
        let (start, before) = f.block_at(at);
        let mut reader = bgzf_reader(Source::cut(&f.bytes, at, true));
        let (data, error) = data_of(&mut reader);
        assert_eq!(error, Some(io::ErrorKind::ConnectionReset), "byte {at}");
        assert!(data == f.data[..before], "byte {at}: other data");
        assert_eq!(reader.virtual_position(), block_start(start), "byte {at}");
    }
}

#[test]
fn a_bgzf_reader_gives_the_data_before_an_early_end_and_then_an_error() {
    let f = file();
    for at in places(f) {
        let (start, before) = f.block_at(at);
        let mut reader = bgzf_reader(Source::cut(&f.bytes, at, false));
        let (data, error) = data_of(&mut reader);
        // A file that ends between two blocks has a clean end.
        let want_error = (start != at).then_some(io::ErrorKind::UnexpectedEof);
        assert_eq!(error, want_error, "byte {at}");
        assert!(data == f.data[..before], "byte {at}: other data");
        assert_eq!(reader.virtual_position(), block_start(start), "byte {at}");
    }
}
