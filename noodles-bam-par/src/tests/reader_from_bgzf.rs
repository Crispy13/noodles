//! Round 22: `io::Reader::from_bgzf`, an `io::Reader` over a `bgzf::Reader` with chosen settings.
//!
//! Its region queries know where their chunks end, as those of `io::Reader::new` do. The chunks
//! come from the stock index, the records from a stock query, and the 128 KiB and 64 KiB below
//! from the documented rules (`INLINE_SPAN_BYTES`, `INPUT_BUF_BYTES` in `src/bgzf.rs`).

use super::cycle8_bgzf::{Ev, counting_pool, spy_reader};
use super::cycle8_io::{Idx, bytes, header, index_of, regions, stock_query};
use super::*;
use crate::{bgzf as pbgzf, io::Reader as IoReader};
use csi::binning_index::{BinningIndex, index::reference_sequence::bin::Chunk};
use std::sync::atomic::Ordering;

/// A chunk of up to this many compressed bytes is inflated on the calling thread.
const INLINE_SPAN: u64 = 128 * 1024;
/// The reader's buffer of compressed input.
const INPUT_BUF: u64 = 64 * 1024;

/// The offset after the last compressed byte that reading `chunk` needs: its end, and the block
/// there if the chunk reaches into it (its size is `BSIZE + 1`, at offset 16 of the block).
fn needed_end(file: &[u8], chunk: &Chunk) -> u64 {
    let end = chunk.end().compressed();
    if chunk.end().uncompressed() == 0 {
        return end;
    }
    let at = end as usize + 16;
    end + u64::from(u16::from_le_bytes([file[at], file[at + 1]])) + 1
}

/// The regions of a fixed seed with the chunks that the stock index gives for them.
fn regions_with_chunks() -> Vec<(Region, Vec<Chunk>)> {
    let index = index_of(Idx::Bai);
    regions(0x2200_0001, 300)
        .into_iter()
        .map(|r| {
            let chunks = index.query(0, r.interval()).unwrap();
            (r, chunks)
        })
        .filter(|(_, chunks)| !chunks.is_empty())
        .collect()
}

#[test]
fn a_query_of_small_chunks_runs_no_job_on_the_pool() {
    let index = index_of(Idx::Bai);
    let file = bytes();
    let small: Vec<Region> = regions_with_chunks()
        .into_iter()
        .filter(|(_, chunks)| {
            chunks
                .iter()
                .all(|c| needed_end(&file, c) - c.start().compressed() <= INLINE_SPAN)
        })
        // No chunk starts in the block that is loaded: a seek inside that block keeps the old
        // end (`TODO.md`). The loaded block is block 0 or the last one of the chunk before.
        .filter(|(_, chunks)| {
            chunks[0].start().compressed() > 0
                && chunks
                    .windows(2)
                    .all(|w| w[0].end().compressed() != w[1].start().compressed())
        })
        .map(|(r, _)| r)
        .collect();
    assert!(small.len() >= 20, "only {} small regions", small.len());

    // One worker runs the jobs in order, so an empty job waits for all those before it.
    let (pool, jobs) = counting_pool(1);
    let builder = pbgzf::Builder::default().thread_pool(Arc::clone(&pool));
    let mut reader = IoReader::from_bgzf(builder.build_from_reader(Cursor::new(file)).unwrap());
    let header = reader.read_header().unwrap();
    for region in &small {
        // Load block 0 and let its read-ahead finish.
        let start = bgzf::VirtualPosition::default();
        reader.get_mut().seek(start).unwrap();
        pool.install(|| ());
        let before = jobs.load(Ordering::SeqCst);
        let query = reader.query(&header, &index, region).unwrap();
        assert!(query.records().all(|record| record.is_ok()));
        pool.install(|| ());
        assert_eq!(jobs.load(Ordering::SeqCst), before, "pool jobs, {region}");
    }
}

/// A BAM of about 1.5 MB with reads evenly over chr1 (`cycle8_io`'s contig, 2 Mbp), with its BAI.
/// Unlike in the shared fixture, a large region can end far from the end of the file. The indexer
/// folds small bins into bins of 128 kbp, which hold about 100 KiB here.
fn even_bam(header: &sam::Header) -> (Vec<u8>, bai::Index) {
    let mut rng = TestRng::new(0x2200_0003);
    let mut writer = Writer::new(Vec::new());
    writer.write_header(header).unwrap();
    for i in 0..14_000 {
        let seq: Vec<u8> = (0..100).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
        let qual: Vec<u8> = (0..100).map(|_| rng.gen_range(40) as u8).collect();
        let record = RecordBuf::builder()
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(1 + i * 140).unwrap())
            .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
            .set_sequence(Sequence::from(seq))
            .set_quality_scores(QualityScores::from(qual))
            .build();
        writer.write_alignment_record(header, &record).unwrap();
    }
    let file = writer.into_inner().finish().unwrap();
    let index = build_bai_index(Cursor::new(&file)).unwrap();
    (file, index)
}

/// Queries `region` of [`even_bam`] and checks how far the source was read.
fn assert_reads_no_further_than_the_last_chunk(region: &str, large: bool) {
    let header = header();
    let (file, index) = even_bam(&header);
    let region: Region = region.parse().unwrap();
    let chunks = index.query(0, region.interval()).unwrap();
    // The case must be the intended one: a chunk on the pool or not, not in block 0 (which is
    // loaded, `TODO.md`), and enough data after it for a reader that does not know the end to
    // read too far.
    assert!(chunks[0].start().compressed() > 0);
    let span = |c: &Chunk| needed_end(&file, c) - c.start().compressed();
    assert_eq!(chunks.iter().any(|c| span(c) > INLINE_SPAN), large);
    let limit = chunks.iter().map(|c| needed_end(&file, c)).max().unwrap() + INPUT_BUF;
    assert!(limit + 8 * INPUT_BUF < file.len() as u64);

    let (decoder, log) = spy_reader(&file, pbgzf::Builder::default().threads(4));
    let mut reader = IoReader::from_bgzf(decoder);
    reader.read_header().unwrap();
    let mark = log.len();
    let query = reader.query(&header, &index, &region).unwrap();
    let records: Vec<Record> = query.records().collect::<io::Result<_>>().unwrap();
    assert!(!records.is_empty());
    let ends = log.since(mark).into_iter().filter_map(|event| match event {
        Ev::Read(at, n) => Some(at + n as u64),
        Ev::Seek(_) => None,
    });
    let read_to = ends.max().unwrap();
    assert!(
        read_to <= limit,
        "read to {read_to}, {} bytes past the limit {limit}",
        read_to.saturating_sub(limit)
    );
}

#[test]
fn a_small_query_reads_no_further_than_its_last_chunk_and_the_input_buffer() {
    assert_reads_no_further_than_the_last_chunk("chr1:400001-401000", false);
}

#[test]
fn a_large_query_reads_no_further_than_its_last_chunk_and_the_input_buffer() {
    assert_reads_no_further_than_the_last_chunk("chr1:300001-1000000", true);
}

#[test]
fn queries_give_the_records_of_stock() {
    let index = index_of(Idx::Bai);
    let builder = pbgzf::Builder::default().threads(3);
    let mut reader = IoReader::from_bgzf(builder.build_from_reader(Cursor::new(bytes())).unwrap());
    let header = reader.read_header().unwrap();
    for region in regions(0x2200_0002, 60) {
        let query = reader.query(&header, &index, &region).unwrap();
        let got: Vec<Record> = query.records().collect::<io::Result<_>>().unwrap();
        assert_eq!(got, stock_query(&index, &region), "{region}");
    }
}
