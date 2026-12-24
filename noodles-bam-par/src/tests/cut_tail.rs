//! The unmapped reads at the end of a BAM file that was cut short (audit round 27).
//!
//! The index of the whole file says where the unmapped reads start. If the file ends before that
//! position, they are missing, and "no unmapped reads" would be a wrong answer. Region calls fail
//! with `UnexpectedEof` when the index points past the end of the file, and so must these.
//!
//! The positions come from the stock index, and the number of unmapped reads that are missing
//! from the records as stock reads them in the whole file.

use super::cycle8_query::small;
use super::*;
use crate::{ParallelReaderBuilder, writer::BGZF_EOF};
use noodles_bam::Index as BamIndex;
use noodles_bgzf::VirtualPosition;
use noodles_csi::{BinningIndex, binning_index::ReferenceSequence as _};

fn reader(bytes: &[u8], index: &Arc<BamIndex>, threads: usize) -> ParallelReader {
    let source: Arc<dyn ReadAt> = Arc::new(bytes.to_vec());
    ParallelReaderBuilder::from_source(source)
        .index(Arc::clone(index))
        .threads(threads)
        .build()
        .unwrap()
}

/// The number of reads that `par_unmapped` passes on.
fn par_unmapped(reader: &ParallelReader) -> io::Result<usize> {
    let per_chunk = reader.par_unmapped(|_, stream| {
        let mut n = 0usize;
        stream.for_each_record(|_| {
            n += 1;
            Ok(())
        })?;
        Ok(n)
    })?;
    Ok(per_chunk.into_iter().sum())
}

fn query_unmapped(reader: &ParallelReader) -> io::Result<usize> {
    reader.query_unmapped()?.try_fold(0, |n, record| {
        record?;
        Ok(n + 1)
    })
}

/// Lengths that cut the file before `start`: where the block of `start` begins, and inside the
/// block before it.
fn cuts_before(start: VirtualPosition) -> [(&'static str, usize); 2] {
    let block = usize::try_from(start.compressed()).unwrap();
    assert!(start.uncompressed() > 0, "the block has data before it");
    [("at a block border", block), ("inside a block", block - 10)]
}

#[track_caller]
fn assert_past_the_end(label: &str, result: io::Result<usize>) {
    match result {
        Ok(n) => panic!("{label}: {n} unmapped reads and no error, but the file was cut"),
        Err(e) => assert_eq!(e.kind(), io::ErrorKind::UnexpectedEof, "{label}: {e}"),
    }
}

#[test]
fn par_unmapped_fails_when_the_file_ends_before_the_unmapped_reads() {
    let s = small();
    let start = s
        .stock_bai
        .reference_sequences()
        .iter()
        .filter_map(|rs| rs.metadata().map(|m| m.end_position()))
        .max()
        .unwrap();
    assert!(par_unmapped(&reader(&s.bytes, &s.bai, 2)).unwrap() > 0);
    for (label, len) in cuts_before(start) {
        for index in [&s.bai, &s.csi] {
            for threads in [1, 4] {
                let result = par_unmapped(&reader(&s.bytes[..len], index, threads));
                assert_past_the_end(&format!("cut {label}, {threads} threads"), result);
            }
        }
    }
}

#[test]
fn query_unmapped_fails_when_the_file_ends_before_the_last_index_position() {
    let s = small();
    let start = s.stock_bai.last_first_record_start_position().unwrap();
    assert!(query_unmapped(&reader(&s.bytes, &s.bai, 2)).unwrap() > 0);
    for (label, len) in cuts_before(start) {
        for index in [&s.bai, &s.csi] {
            for threads in [1, 4] {
                let result = query_unmapped(&reader(&s.bytes[..len], index, threads));
                assert_past_the_end(&format!("cut {label}, {threads} threads"), result);
            }
        }
    }
}

/// `header` and `records` as BGZF without the end marker, and the stock index of it.
fn without_end_marker(records: &[RecordBuf]) -> (Vec<u8>, Arc<BamIndex>) {
    let mut writer = Writer::new(Vec::new());
    writer.write_header(&small().header).unwrap();
    for record in records {
        writer
            .write_alignment_record(&small().header, record)
            .unwrap();
    }
    let mut bytes = writer.into_inner().finish().unwrap();
    let index = build_bai_index(Cursor::new(&bytes)).unwrap();
    assert!(bytes.ends_with(&BGZF_EOF));
    bytes.truncate(bytes.len() - BGZF_EOF.len());
    (bytes, Arc::new(BamIndex::Bai(index)))
}

/// The unmapped reads would start exactly at the end of the file, which is not past it.
#[test]
fn a_file_without_unmapped_reads_and_end_marker_has_no_unmapped_reads() {
    let placed = RecordBuf::builder()
        .set_name("r0")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::MIN)
        .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
        .set_sequence(Sequence::from(b"ACGT".to_vec()))
        .set_quality_scores(QualityScores::from(vec![30; 4]))
        .build();
    for (label, records) in [("one placed read", vec![placed]), ("no reads", vec![])] {
        let (bytes, index) = without_end_marker(&records);
        for threads in [1, 4] {
            let reader = reader(&bytes, &index, threads);
            assert_eq!(par_unmapped(&reader).unwrap(), 0, "{label}");
            assert_eq!(query_unmapped(&reader).unwrap(), 0, "{label}");
        }
    }
}
