use std::{
    fs::{self, File},
    io::{self, Cursor},
    num::NonZero,
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering},
};

use noodles_bam::{Record, bai, io::Writer};
use noodles_core::{Position, Region};
use noodles_csi::binning_index::{Indexer, index::reference_sequence::bin::Chunk};
use noodles_sam::{
    self as sam,
    alignment::{
        Record as _, RecordBuf,
        io::Write as _,
        record::{
            Flags, MappingQuality,
            cigar::{Op, op::Kind},
            data::field::Tag,
        },
        record_buf::{Data, QualityScores, Sequence, data::field::Value},
    },
    header::record::value::{
        Map,
        map::{
            ReferenceSequence,
            header::{Header as SamHeaderRecord, sort_order::COORDINATE, tag::SORT_ORDER},
        },
    },
};

use crate::{IoMode, ParallelReader, PlanConfig, RecordFilter, RecordRefExt};

static TEST_COUNTER: AtomicUsize = AtomicUsize::new(0);

struct TempBamFixture {
    dir: PathBuf,
    bam_path: PathBuf,
    bai_path: PathBuf,
}

impl TempBamFixture {
    fn create(header: &sam::Header, records: &[RecordBuf], write_index: bool) -> io::Result<Self> {
        let id = TEST_COUNTER.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "noodles_bam_par_test_{}_{}",
            std::process::id(),
            id
        ));
        fs::create_dir_all(&dir)?;
        let bam_path = dir.join("test.bam");
        let bai_path = dir.join("test.bam.bai");

        let mut writer = Writer::new(Vec::new());
        writer.write_header(header)?;
        for rec in records {
            writer.write_alignment_record(header, rec)?;
        }
        let raw_bam = writer.into_inner().finish()?;
        fs::write(&bam_path, &raw_bam)?;

        if write_index {
            let index = build_bai_index(Cursor::new(&raw_bam))?;
            bai::fs::write(&bai_path, &index)?;
        }

        Ok(Self {
            dir,
            bam_path,
            bai_path,
        })
    }
}

impl Drop for TempBamFixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

fn build_bai_index<R: io::Read>(src: R) -> io::Result<bai::Index> {
    let mut reader = noodles_bam::io::Reader::new(src);
    let header = reader.read_header()?;

    let mut indexer = Indexer::default();
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut record = Record::default();

    while reader.read_record(&mut record)? != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let alignment_context = match (
            record.reference_sequence_id().transpose()?,
            record.alignment_start().transpose()?,
            record.alignment_end().transpose()?,
        ) {
            (Some(id), Some(start), Some(end)) => {
                let is_mapped = !record.flags().is_unmapped();
                Some((id, start, end, is_mapped))
            }
            _ => None,
        };
        let chunk = Chunk::new(chunk_start, chunk_end);
        indexer
            .add_record(alignment_context, chunk)
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        chunk_start = chunk_end;
    }

    Ok(indexer.build(header.reference_sequences().len()))
}

fn make_coord_sorted_header() -> sam::Header {
    let mut hdr_map = Map::<SamHeaderRecord>::default();
    hdr_map
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());

    sam::Header::builder()
        .set_header(hdr_map)
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(200_000).unwrap() }),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(const { NonZero::new(150_000).unwrap() }),
        )
        .build()
}

fn make_synthetic_records(include_long_read: bool) -> Vec<RecordBuf> {
    let bases = *b"ACGT";
    let mut recs = Vec::new();

    for i in 0..800usize {
        let pos = 100 + i * 180;
        let len = 150usize;
        let seq_bytes: Vec<u8> = (0..len).map(|j| bases[(i + j) & 3]).collect();
        let qual_bytes: Vec<u8> = (0..len).map(|j| 20 + ((i + j) % 20) as u8).collect();
        let cigar = if i % 11 == 0 {
            [
                Op::new(Kind::Match, 70),
                Op::new(Kind::Insertion, 2),
                Op::new(Kind::Deletion, 3),
                Op::new(Kind::Match, 78),
            ]
            .into_iter()
            .collect()
        } else if i % 17 == 0 {
            [
                Op::new(Kind::SoftClip, 5),
                Op::new(Kind::SequenceMatch, 100),
                Op::new(Kind::Skip, 20),
                Op::new(Kind::SequenceMismatch, 45),
            ]
            .into_iter()
            .collect()
        } else {
            [Op::new(Kind::Match, len)].into_iter().collect()
        };

        let mut flags = Flags::SEGMENTED;
        if i % 13 == 0 {
            flags |= Flags::DUPLICATE;
        }
        if i % 19 == 0 {
            flags |= Flags::SECONDARY;
        }
        if i % 23 == 0 {
            flags |= Flags::QC_FAIL;
        }
        let mapq = match i % 7 {
            0 => None,
            1 => Some(MappingQuality::try_from(8).unwrap()),
            _ => Some(MappingQuality::try_from(60).unwrap()),
        };

        let mut data = Data::default();
        data.insert(Tag::from(*b"NM"), Value::from(1i32));
        data.insert(Tag::from(*b"RG"), Value::from("grp1"));
        if i % 9 == 0 {
            data.insert(
                Tag::from(*b"XA"),
                Value::from(vec![10i32, 20, -3]),
            );
        }

        let mut builder = RecordBuf::builder()
            .set_name(format!("r1_{i:04}"))
            .set_flags(flags)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(pos).unwrap())
            .set_cigar(cigar)
            .set_sequence(Sequence::from(seq_bytes))
            .set_quality_scores(QualityScores::from(qual_bytes))
            .set_data(data);
        if let Some(mq) = mapq {
            builder = builder.set_mapping_quality(mq);
        }
        recs.push(builder.build());
    }

    if include_long_read {
        let long_len = 140_000usize;
        let seq_bytes: Vec<u8> = (0..long_len).map(|j| bases[(j * 3) & 3]).collect();
        let qual_bytes: Vec<u8> = (0..long_len).map(|j| 30 + (j % 10) as u8).collect();
        recs.push(
            RecordBuf::builder()
                .set_name("long_multi_block_read")
                .set_flags(Flags::default())
                .set_reference_sequence_id(1)
                .set_alignment_start(Position::try_from(50).unwrap())
                .set_mapping_quality(MappingQuality::try_from(60).unwrap())
                .set_cigar([Op::new(Kind::Match, long_len)].into_iter().collect())
                .set_sequence(Sequence::from(seq_bytes))
                .set_quality_scores(QualityScores::from(qual_bytes))
                .build(),
        );
    }

    for i in 0..350usize {
        let pos = 500 + i * 250;
        let len = 120usize;
        let seq_bytes: Vec<u8> = (0..len).map(|j| bases[(i * 7 + j) & 3]).collect();
        let qual_bytes: Vec<u8> = (0..len).map(|j| 25 + ((i + j) % 15) as u8).collect();
        recs.push(
            RecordBuf::builder()
                .set_name(format!("r2_{i:04}"))
                .set_flags(Flags::REVERSE_COMPLEMENTED)
                .set_reference_sequence_id(1)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::try_from(50).unwrap())
                .set_cigar([Op::new(Kind::Match, len)].into_iter().collect())
                .set_sequence(Sequence::from(seq_bytes))
                .set_quality_scores(QualityScores::from(qual_bytes))
                .build(),
        );
    }

    for i in 0..500usize {
        let len = 100usize;
        let seq_bytes: Vec<u8> = (0..len).map(|j| bases[(i + j * 2) & 3]).collect();
        let qual_bytes: Vec<u8> = vec![15u8; len];
        recs.push(
            RecordBuf::builder()
                .set_name(format!("unmap_{i:03}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(Sequence::from(seq_bytes))
                .set_quality_scores(QualityScores::from(qual_bytes))
                .build(),
        );
    }

    recs
}

fn read_all_stock(path: &Path) -> io::Result<Vec<RecordBuf>> {
    let mut reader = File::open(path).map(noodles_bam::io::Reader::new)?;
    let header = reader.read_header()?;
    let mut out = Vec::new();
    let mut rec = Record::default();
    while reader.read_record(&mut rec)? != 0 {
        out.push(RecordBuf::try_from_alignment_record(&header, &rec)?);
    }
    Ok(out)
}

#[test]
fn test_alignment_end_fast_matches_noodles() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let par = ParallelReader::builder(&fix.bam_path).threads(2).build()?;
    let mismatches = par.par_map_chunks(|_, stream| {
        let mut bad = 0usize;
        stream.for_each_record(|rec| {
            let expected = sam::alignment::Record::alignment_end(&rec).transpose()?;
            let actual = rec.alignment_end_fast().transpose()?;
            if expected != actual {
                bad += 1;
            }
            Ok(())
        })?;
        Ok(bad)
    })?;

    assert_eq!(mismatches.into_iter().sum::<usize>(), 0);
    Ok(())
}

#[test]
fn test_record_filter_pushdown_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let filter = RecordFilter::mapped_primary().min_mapq(20);
    let expected: Vec<RecordBuf> = read_all_stock(&fix.bam_path)?
        .into_iter()
        .filter(|r| filter.matches_fields(r.flags(), r.mapping_quality()))
        .collect();

    for io_mode in [IoMode::Pread, IoMode::Mmap] {
        let par = ParallelReader::builder(&fix.bam_path)
            .threads(4)
            .io_mode(io_mode)
            .filter(filter)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(4096))
            .build()?;

        let per_chunk: Vec<Vec<RecordBuf>> = par.par_map_chunks(|_, stream| {
            let mut v = Vec::new();
            stream.for_each_record(|rec| {
                assert!(rec.matches_filter(filter));
                v.push(RecordBuf::try_from_alignment_record(par.header(), &rec)?);
                Ok(())
            })?;
            Ok(v)
        })?;

        let actual: Vec<RecordBuf> = per_chunk.into_iter().flatten().collect();
        assert_eq!(actual, expected, "filter mismatch for io_mode={io_mode:?}");
    }

    Ok(())
}

#[test]
fn test_whole_file_parity_straddling_long_read_and_unmapped() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(true);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let expected = read_all_stock(&fix.bam_path)?;
    assert_eq!(expected.len(), records.len());

    for io_mode in [IoMode::Pread, IoMode::Mmap] {
        for target_bytes in [1024u64, 16 * 1024] {
            let par = ParallelReader::builder(&fix.bam_path)
                .threads(4)
                .verify_crc(true)
                .io_mode(io_mode)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(target_bytes))
                .build()?;

            let per_chunk: Vec<Vec<RecordBuf>> = par.par_map_chunks(|_, stream| {
                let mut v = Vec::new();
                stream.for_each_record(|rec| {
                    v.push(RecordBuf::try_from_alignment_record(par.header(), &rec)?);
                    Ok(())
                })?;
                Ok(v)
            })?;

            let actual: Vec<RecordBuf> = per_chunk.into_iter().flatten().collect();
            assert_eq!(actual.len(), expected.len());
            assert_eq!(actual, expected);
        }
    }

    Ok(())
}

#[test]
fn test_unindexed_and_unsorted_bam_parity() -> io::Result<()> {
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(200_000).unwrap() }),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(const { NonZero::new(150_000).unwrap() }),
        )
        .build();

    // Intentionally unsorted: interleave chr2 backwards, chr1 forwards, and unmapped reads.
    let mut mapped = make_synthetic_records(false);
    mapped.reverse();
    let fix = TempBamFixture::create(&header, &mapped, false)?;
    assert!(!fix.bai_path.exists());

    let expected = read_all_stock(&fix.bam_path)?;
    assert_eq!(expected.len(), mapped.len());

    for io_mode in [IoMode::Pread, IoMode::Mmap] {
        for target_bytes in [4096u64, 32 * 1024] {
            let par = ParallelReader::builder(&fix.bam_path)
                .allow_unindexed(true)
                .threads(4)
                .verify_crc(true)
                .io_mode(io_mode)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(target_bytes))
                .build()?;

            assert!(par.index().is_none());
            assert!(par.par_windows(None, |_, _| Ok(())).is_err());

            let per_chunk: Vec<Vec<RecordBuf>> = par.par_map_chunks(|_, stream| {
                let mut v = Vec::new();
                stream.for_each_record(|rec| {
                    v.push(RecordBuf::try_from_alignment_record(par.header(), &rec)?);
                    Ok(())
                })?;
                Ok(v)
            })?;

            let actual: Vec<RecordBuf> = per_chunk.into_iter().flatten().collect();
            assert_eq!(
                actual.len(),
                expected.len(),
                "count mismatch for unindexed io_mode={io_mode:?}, target_bytes={target_bytes}"
            );
            assert_eq!(actual, expected);
        }
    }

    Ok(())
}

#[test]
fn test_bgzf_crc32_verification_detects_corruption() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let mut bytes = fs::read(&fix.bam_path)?;
    let xlen = usize::from(u16::from_le_bytes([bytes[10], bytes[11]]));
    let mut epos = 12usize;
    let mut bsize = 0usize;
    while epos + 4 <= 12 + xlen {
        let slen = usize::from(u16::from_le_bytes([bytes[epos + 2], bytes[epos + 3]]));
        if &bytes[epos..epos + 2] == b"BC" && slen == 2 {
            bsize = usize::from(u16::from_le_bytes([bytes[epos + 4], bytes[epos + 5]]));
            break;
        }
        epos += 4 + slen;
    }
    let block0_end = bsize + 1;
    let xlen2 = usize::from(u16::from_le_bytes([bytes[block0_end + 10], bytes[block0_end + 11]]));
    let mut epos2 = block0_end + 12;
    let mut bsize2 = 0usize;
    while epos2 + 4 <= block0_end + 12 + xlen2 {
        let slen = usize::from(u16::from_le_bytes([bytes[epos2 + 2], bytes[epos2 + 3]]));
        if &bytes[epos2..epos2 + 2] == b"BC" && slen == 2 {
            bsize2 = usize::from(u16::from_le_bytes([bytes[epos2 + 4], bytes[epos2 + 5]]));
            break;
        }
        epos2 += 4 + slen;
    }
    let block1_crc_off = block0_end + bsize2 + 1 - 8;
    bytes[block1_crc_off] ^= 0x01;
    fs::write(&fix.bam_path, &bytes)?;

    let strict = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .verify_crc(true)
        .build()?;
    let strict_res = strict.par_for_each_chunk(|_, s| s.for_each_record(|_| Ok(())));
    let err = strict_res.expect_err("corrupted CRC32 must fail when verify_crc=true");
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);

    let unchecked = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .verify_crc(false)
        .build()?;
    let mut total = 0usize;
    for cnt in unchecked.par_map_chunks(|_, s| {
        let mut c = 0usize;
        s.for_each_record(|_| {
            c += 1;
            Ok(())
        })?;
        Ok(c)
    })? {
        total += cnt;
    }
    assert_eq!(total, records.len());

    Ok(())
}

#[test]
fn test_coalesced_and_split_region_fetch_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(true);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let regions: Vec<Region> = vec![
        "chr1:500-20000".parse().unwrap(),
        "chr1:5000-8000".parse().unwrap(),
        "chr1:20100-45000".parse().unwrap(),
        "chr1:10-140000".parse().unwrap(),
        "chr2:1-145000".parse().unwrap(),
        "chr2:90000-149000".parse().unwrap(),
    ];

    let mut stock_reader = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
    let hdr = stock_reader.read_header()?;
    let bai_idx = bai::fs::read(&fix.bai_path)?;
    let mut expected = Vec::new();
    for (ridx, reg) in regions.iter().enumerate() {
        let q = stock_reader.query(&hdr, &bai_idx, reg)?;
        for res in q.records() {
            let r = res?;
            let start = r.alignment_start().transpose()?.map(|p| p.get());
            let name = r.name().map(|n| n.to_vec());
            expected.push((ridx, name, start));
        }
    }
    expected.sort();

    for io_mode in [IoMode::Pread, IoMode::Mmap] {
        let par = ParallelReader::builder(&fix.bam_path)
            .threads(4)
            .io_mode(io_mode)
            .plan_config(
                PlanConfig::default()
                    .with_target_chunk_bytes(2048)
                    .with_merge_gap_bytes(64 * 1024),
            )
            .build()?;

        let per_task = par.par_fetch_regions(&regions, |_, stream| {
            let mut hits = Vec::new();
            stream.for_each_record(|ridx, rec| {
                let start = rec.alignment_start().transpose()?.map(|p| p.get());
                let name = rec.name().map(|n| n.to_vec());
                hits.push((ridx, name, start));
                Ok(())
            })?;
            Ok(hits)
        })?;

        let mut actual: Vec<_> = per_task.into_iter().flatten().collect();
        actual.sort();

        assert_eq!(actual.len(), expected.len());
        assert_eq!(actual, expected);
    }

    Ok(())
}

#[test]
fn test_windowed_pileup_boundary_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let region: Region = "chr1:100-140000".parse().unwrap();
    let reg_start = 100usize;
    let reg_len = 140_000 - reg_start + 1;
    let filter = RecordFilter::mapped_primary();

    let mut expected_counts = vec![[0u32; 5]; reg_len];
    let mut stock_reader = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
    let hdr = stock_reader.read_header()?;
    let bai_idx = bai::fs::read(&fix.bai_path)?;
    for res in stock_reader.query(&hdr, &bai_idx, &region)?.records() {
        let rec = res?;
        if filter.matches_fields(rec.flags(), rec.mapping_quality()) {
            accumulate_record_pileup(&rec, reg_start, 140_000, &mut expected_counts)?;
        }
    }

    for io_mode in [IoMode::Pread, IoMode::Mmap] {
        for halo_bp in [0usize, 200usize] {
            let par = ParallelReader::builder(&fix.bam_path)
                .threads(4)
                .io_mode(io_mode)
                .filter(filter)
                .plan_config(
                    PlanConfig::default()
                        .with_target_chunk_bytes(4096)
                        .with_halo_bp(halo_bp),
                )
                .build()?;

            let win_results = par.par_windows(Some(std::slice::from_ref(&region)), |task, stream| {
                let es = task.emit_interval.start().unwrap().get();
                let ee = task.emit_interval.end().unwrap().get();
                let mut local = vec![[0u32; 5]; ee - es + 1];
                stream.for_each_record(|rec| accumulate_record_pileup(&rec, es, ee, &mut local))?;
                Ok((es, local))
            })?;

            let mut actual_counts = vec![[0u32; 5]; reg_len];
            for (es, local) in win_results {
                let dst_off = es - reg_start;
                for (i, counts) in local.into_iter().enumerate() {
                    for b in 0..5 {
                        actual_counts[dst_off + i][b] += counts[b];
                    }
                }
            }

            assert_eq!(
                actual_counts, expected_counts,
                "mismatch for io_mode={io_mode:?}, halo_bp={halo_bp}"
            );
        }
    }

    Ok(())
}

fn accumulate_record_pileup<R: sam::alignment::Record>(
    rec: &R,
    emit_start: usize,
    emit_end: usize,
    counts: &mut [[u32; 5]],
) -> io::Result<()> {
    let Some(start_pos) = rec.alignment_start().transpose()? else {
        return Ok(());
    };
    let mut ref_pos = start_pos.get();
    let mut read_pos = 0usize;
    let seq = rec.sequence();

    for op_res in rec.cigar().iter() {
        let op = op_res?;
        match op.kind() {
            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                for k in 0..op.len() {
                    let gpos = ref_pos + k;
                    if gpos >= emit_start && gpos <= emit_end {
                        let b = match seq.get(read_pos + k) {
                            Some(b'A' | b'a') => 0,
                            Some(b'C' | b'c') => 1,
                            Some(b'G' | b'g') => 2,
                            Some(b'T' | b't') => 3,
                            _ => 4,
                        };
                        counts[gpos - emit_start][b] += 1;
                    }
                }
                ref_pos += op.len();
                read_pos += op.len();
            }
            Kind::Insertion | Kind::SoftClip => {
                read_pos += op.len();
            }
            Kind::Deletion | Kind::Skip => {
                ref_pos += op.len();
            }
            Kind::HardClip | Kind::Pad => {}
        }
    }

    Ok(())
}
