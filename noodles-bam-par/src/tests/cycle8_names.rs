//! Cycle 8, batch C2: `read_record` and `read_raw_record` return the block size like stock
//! `noodles-bam`, and the old names still forward to them.
//!
//! Expected block sizes are those of stock `noodles_bam::io::Reader::read_record`.

use super::cycle8_query::{assert_same, small};
use super::*;
use crate::ParallelReaderBuilder;

/// The block sizes of stock `read_record`, in file order.
fn stock_block_sizes(bytes: &[u8]) -> Vec<usize> {
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(bytes));
    reader.read_header().unwrap();
    let mut out = Vec::new();
    let mut rec = Record::default();
    loop {
        let n = reader.read_record(&mut rec).unwrap();
        if n == 0 {
            return out;
        }
        out.push(n);
    }
}

fn stream(bytes: &[u8]) -> StreamReader<Cursor<Vec<u8>>> {
    StreamReader::builder()
        .threads(2)
        .build(Cursor::new(bytes.to_vec()))
        .unwrap()
}

fn indexed(files: &str) -> ParallelReader {
    let s = small();
    ParallelReaderBuilder::from_source(Arc::clone(&s.source))
        .index(Arc::clone(&s.bai))
        .threads(2)
        .build()
        .expect(files)
}

#[test]
fn read_record_returns_the_block_size_of_stock_noodles_bam() {
    let s = small();
    let want = stock_block_sizes(&s.bytes);
    assert_eq!(want.len(), s.all.len());
    let fast = indexed("reader");

    let mut rec = Record::default();
    let mut raw = RawRecord::default();

    let mut sr = stream(&s.bytes);
    let got: Vec<usize> = std::iter::from_fn(|| {
        let n = sr.read_record(&mut rec).unwrap();
        (n != 0).then_some(n)
    })
    .collect();
    assert_eq!(got, want, "StreamReader::read_record");
    assert_eq!(sr.read_record(&mut rec).unwrap(), 0, "after the end");

    let mut sr = stream(&s.bytes);
    let got: Vec<usize> = std::iter::from_fn(|| {
        let n = sr.read_raw_record(&mut raw).unwrap();
        (n != 0).then_some(n)
    })
    .collect();
    assert_eq!(got, want, "StreamReader::read_raw_record");
    assert_eq!(raw.as_bytes().len(), *want.last().unwrap());

    let mut it = fast.records();
    let got: Vec<usize> = std::iter::from_fn(|| {
        let n = it.read_record(&mut rec).unwrap();
        (n != 0).then_some(n)
    })
    .collect();
    assert_eq!(got, want, "ParallelBamRecords::read_record");

    let mut it = fast.raw_records().unwrap();
    let got: Vec<usize> = std::iter::from_fn(|| {
        let n = it.read_raw_record(&mut raw).unwrap();
        (n != 0).then_some(n)
    })
    .collect();
    assert_eq!(got, want, "ParallelRawRecords::read_raw_record");

    // A whole contig, so the records without a position come too: the sizes are those of the
    // stock records of the region, in order.
    let region: Region = "chr3".parse().unwrap();
    let in_region: Vec<usize> = s
        .all
        .iter()
        .zip(&want)
        .filter(|(r, _)| r.reference_sequence_id().transpose().unwrap() == Some(2))
        .map(|(_, n)| *n)
        .collect();
    assert!(!in_region.is_empty());
    let mut query = fast.query(&region).unwrap();
    let got: Vec<usize> = std::iter::from_fn(|| {
        let n = query.read_raw_record(&mut raw).unwrap();
        (n != 0).then_some(n)
    })
    .collect();
    assert_eq!(got, in_region, "Query::read_raw_record");
    let mut query = fast.query(&region).unwrap();
    let got: Vec<usize> = std::iter::from_fn(|| {
        let n = query.read_record(&mut rec).unwrap();
        (n != 0).then_some(n)
    })
    .collect();
    assert_eq!(got, in_region, "Query::read_record");
}

#[test]
fn read_raw_record_fills_the_stock_bytes() {
    let s = small();
    let mut sr = stream(&s.bytes);
    let mut raw = RawRecord::default();
    let mut n = 0;
    while sr.read_raw_record(&mut raw).unwrap() != 0 {
        let want = RawRecord::from_alignment_record(&s.header, &s.all[n]).unwrap();
        assert!(raw.as_bytes() == want.as_bytes(), "record {n}");
        n += 1;
    }
    assert_eq!(n, s.all.len());
}

/// The old names, each once. They forward to the new ones and keep their signatures and results.
#[test]
#[expect(deprecated)]
fn the_deprecated_names_forward_to_the_new_ones() {
    let s = small();
    let fast = indexed("reader");
    let mut rec = Record::default();
    let mut raw = RawRecord::default();

    // ParallelReader::bam_records.
    let got: Vec<Record> = fast
        .bam_records()
        .unwrap()
        .collect::<io::Result<_>>()
        .unwrap();
    assert_same("bam_records", &got, &s.all);

    // ParallelBamRecords::next_into and ParallelRawRecords::next_into.
    let mut it = fast.bam_records().unwrap();
    let mut got = Vec::new();
    while it.next_into(&mut rec).unwrap() {
        got.push(rec.clone());
    }
    assert_same("ParallelBamRecords::next_into", &got, &s.all);
    assert!(!it.next_into(&mut rec).unwrap());

    let mut it = fast.raw_records().unwrap();
    let mut count = 0;
    while it.next_into(&mut raw).unwrap() {
        assert_eq!(
            raw.as_bytes(),
            RawRecord::from_alignment_record(&s.header, &s.all[count])
                .unwrap()
                .as_bytes()
        );
        count += 1;
    }
    assert_eq!(count, s.all.len());

    // StreamReader::next_bam_record and StreamReader::next_raw_record_into.
    let mut sr = stream(&s.bytes);
    let mut got = Vec::new();
    while sr.next_bam_record(&mut rec).unwrap() {
        got.push(rec.clone());
    }
    assert_same("StreamReader::next_bam_record", &got, &s.all);
    assert!(!sr.next_bam_record(&mut rec).unwrap());

    let mut sr = stream(&s.bytes);
    let mut count = 0;
    while sr.next_raw_record_into(&mut raw).unwrap() {
        assert_eq!(
            raw.as_bytes(),
            RawRecord::from_alignment_record(&s.header, &s.all[count])
                .unwrap()
                .as_bytes()
        );
        count += 1;
    }
    assert_eq!(count, s.all.len());

    // A cancelled reader is `Interrupted` through the old names too.
    let token = CancelToken::new();
    let mut sr = StreamReader::builder()
        .threads(2)
        .cancel_token(token.clone())
        .build(Cursor::new(s.bytes.clone()))
        .unwrap();
    token.cancel();
    assert_eq!(
        sr.next_bam_record(&mut rec).unwrap_err().kind(),
        io::ErrorKind::Interrupted
    );
    assert_eq!(
        sr.next_raw_record_into(&mut raw).unwrap_err().kind(),
        io::ErrorKind::Interrupted
    );
}
