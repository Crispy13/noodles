use std::{
    fs::{self, File},
    io::{self, Cursor},
    num::NonZero,
    path::{Path, PathBuf},
    sync::atomic::{AtomicUsize, Ordering},
};

use noodles_bam::{
    Record, bai,
    index::{Format as IndexFormat, Indexer as BamIndexer},
    io::Writer,
};
use noodles_bgzf as bgzf;
use noodles_core::{Position, Region};
use noodles_csi::{
    self as csi,
    binning_index::{Indexer, index::reference_sequence::bin::Chunk},
};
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

use crate::{
    AuxValueRef, BlockStream, CancelToken, Indel, IoMode, MultiBamReader, ParallelReader,
    PileupConfig, PlanConfig, Progress, RawRecord, RecordFilter, RecordRefExt,
};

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

    fn create_with_csi(header: &sam::Header, records: &[RecordBuf]) -> io::Result<(Self, PathBuf)> {
        let fix = Self::create(header, records, false)?;
        let raw_bam = fs::read(&fix.bam_path)?;
        let mut reader = noodles_bam::io::Reader::new(Cursor::new(&raw_bam));
        let hdr = reader.read_header()?;
        let mut indexer = BamIndexer::builder()
            .set_format(IndexFormat::Csi)
            .build()
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        let mut chunk_start = reader.get_ref().virtual_position();
        let mut rec = Record::default();
        while reader.read_record(&mut rec)? != 0 {
            let chunk_end = reader.get_ref().virtual_position();
            let ctx = match (
                rec.reference_sequence_id().transpose()?,
                rec.alignment_start().transpose()?,
                rec.alignment_end().transpose()?,
            ) {
                (Some(id), Some(start), Some(end)) => {
                    Some((id, start, end, !rec.flags().is_unmapped()))
                }
                _ => None,
            };
            indexer
                .add_record(ctx, Chunk::new(chunk_start, chunk_end))
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            chunk_start = chunk_end;
        }
        let noodles_bam::Index::Csi(csi_idx) = indexer.build(hdr.reference_sequences().len())
        else {
            return Err(io::Error::other("expected CSI index"));
        };
        let csi_path = fix.dir.join("test.bam.csi");
        csi::fs::write(&csi_path, &csi_idx)?;
        Ok((fix, csi_path))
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

        let mut flags = Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED;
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

        let tlen = if i % 2 == 0 {
            100 + (i % 150) as i32
        } else {
            -(100 + (i % 150) as i32)
        };

        let mut data = Data::default();
        data.insert(Tag::from(*b"NM"), Value::from(1i32));
        data.insert(Tag::from(*b"RG"), Value::from("grp1"));
        data.insert(Tag::from(*b"MD"), Value::from("150"));
        data.insert(Tag::from(*b"XF"), Value::from(0.75f32));
        data.insert(Tag::from(*b"XC"), Value::Character(b'P'));
        if i % 9 == 0 {
            data.insert(Tag::from(*b"XA"), Value::from(vec![10i32, 20, -3]));
        }

        let mut builder = RecordBuf::builder()
            .set_name(format!("r1_{i:04}"))
            .set_flags(flags)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(pos).unwrap())
            .set_template_length(tlen)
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
fn test_aux_tag_scanner_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let par = ParallelReader::builder(&fix.bam_path).threads(2).build()?;
    par.par_for_each_chunk(|_, stream| {
        stream.for_each_record(|rec| {
            let data = rec.data();
            let nm_fast = rec.aux_int(*b"NM")?;
            let nm_ref = data
                .get(&Tag::from(*b"NM"))
                .transpose()?
                .and_then(|v| v.as_int());
            assert_eq!(nm_fast, nm_ref);

            let rg_fast = rec.aux_str(*b"RG")?;
            let rg_ref = match data.get(&Tag::from(*b"RG")).transpose()? {
                Some(sam::alignment::record::data::field::Value::String(s)) => {
                    Some(s.as_ref() as &[u8])
                }
                _ => None,
            };
            assert_eq!(rg_fast, rg_ref);

            let xf_fast = rec.aux_float(*b"XF")?;
            let xf_ref = match data.get(&Tag::from(*b"XF")).transpose()? {
                Some(sam::alignment::record::data::field::Value::Float(f)) => Some(f),
                _ => None,
            };
            assert_eq!(xf_fast, xf_ref);

            if let Some(xa) = rec.aux_raw(*b"XA")? {
                match xa {
                    AuxValueRef::Array {
                        subtype,
                        count,
                        bytes,
                    } => {
                        assert_eq!(subtype, b'i');
                        assert_eq!(count, 3);
                        assert_eq!(bytes.len(), 12);
                    }
                    other => panic!("unexpected XA aux type: {other:?}"),
                }
            }
            assert!(rec.aux_raw(*b"ZZ")?.is_none());
            Ok(())
        })
    })?;

    Ok(())
}

#[test]
fn test_record_filter_pushdown_and_expanded_fields_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let filters = [
        RecordFilter::mapped_primary().min_mapq(20),
        RecordFilter::mapped_primary()
            .proper_pair()
            .min_read_len(140)
            .max_read_len(155)
            .abs_tlen_range(110, 200)
            .only_ref_id(0),
    ];

    let all_stock = read_all_stock(&fix.bam_path)?;

    for filter in filters {
        let expected: Vec<RecordBuf> = all_stock
            .iter()
            .filter(|r| {
                filter.matches_decoded(
                    r.flags(),
                    r.mapping_quality(),
                    r.reference_sequence_id(),
                    r.sequence().len(),
                    r.template_length(),
                )
            })
            .cloned()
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

    let progress = Progress::new();
    for io_mode in [IoMode::Pread, IoMode::Mmap] {
        for target_bytes in [1024u64, 16 * 1024] {
            progress.reset();
            let par = ParallelReader::builder(&fix.bam_path)
                .threads(4)
                .verify_crc(true)
                .io_mode(io_mode)
                .progress(progress.clone())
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

            let snap = progress.snapshot();
            assert_eq!(snap.records_passed, expected.len() as u64);
            assert!(snap.blocks_inflated > 0);

            let actual: Vec<RecordBuf> = per_chunk.into_iter().flatten().collect();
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

    let mut mapped = make_synthetic_records(false);
    mapped.reverse();
    let fix = TempBamFixture::create(&header, &mapped, false)?;
    assert!(!fix.bai_path.exists());

    let expected = read_all_stock(&fix.bam_path)?;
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
            assert_eq!(actual, expected);
        }
    }

    Ok(())
}

#[test]
fn test_csi_index_whole_file_fetch_windows_and_unmapped() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let (fix, csi_path) = TempBamFixture::create_with_csi(&header, &records)?;
    assert!(csi_path.exists());
    assert!(!fix.bai_path.exists());

    let expected_all = read_all_stock(&fix.bam_path)?;
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(2048))
        .build()?;
    assert!(matches!(par.index(), Some(noodles_bam::Index::Csi(_))));

    let actual_all: Vec<RecordBuf> = par
        .par_map_chunks(|_, s| {
            let mut v = Vec::new();
            s.for_each_record(|rec| {
                v.push(RecordBuf::try_from_alignment_record(par.header(), &rec)?);
                Ok(())
            })?;
            Ok(v)
        })?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(actual_all, expected_all);

    let region: Region = "chr1:5000-80000".parse().unwrap();
    let mut stock = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
    let hdr = stock.read_header()?;
    let csi_idx = csi::fs::read(&csi_path)?;
    let mut exp_reg = Vec::new();
    for res in stock.query(&hdr, &csi_idx, &region)?.records() {
        exp_reg.push(RecordBuf::try_from_alignment_record(&hdr, &res?)?);
    }

    let act_reg: Vec<RecordBuf> = par
        .par_fetch_regions(&[region], |_, s| {
            let mut v = Vec::new();
            s.for_each_record(|_, rec| {
                v.push(RecordBuf::try_from_alignment_record(par.header(), rec)?);
                Ok(())
            })?;
            Ok(v)
        })?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(act_reg, exp_reg);

    let act_unmapped: Vec<RecordBuf> = par
        .par_unmapped(|_, s| {
            let mut v = Vec::new();
            s.for_each_record(|rec| {
                v.push(RecordBuf::try_from_alignment_record(par.header(), &rec)?);
                Ok(())
            })?;
            Ok(v)
        })?
        .into_iter()
        .flatten()
        .collect();
    let exp_unmapped: Vec<RecordBuf> = expected_all
        .into_iter()
        .filter(|r| r.reference_sequence_id().is_none())
        .collect();
    assert_eq!(act_unmapped, exp_unmapped);

    Ok(())
}

#[test]
fn test_multi_bam_paired_windows_parity() -> io::Result<()> {
    let header_a = make_coord_sorted_header();
    // Swapped contig order in header_b to verify name-based resolution!
    let mut hdr_b_map = Map::<SamHeaderRecord>::default();
    hdr_b_map
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());
    let header_b = sam::Header::builder()
        .set_header(hdr_b_map)
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(const { NonZero::new(150_000).unwrap() }),
        )
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(200_000).unwrap() }),
        )
        .build();

    let recs_a = make_synthetic_records(false);
    // Subset B: reversed contig order, ~5x shallower on chr1.
    let mut recs_b = Vec::new();
    for r in &recs_a {
        let new_tid = match r.reference_sequence_id() {
            Some(0) => Some(1), // chr1 -> index 1
            Some(1) => Some(0), // chr2 -> index 0
            other => other,
        };
        let mut cloned = r.clone();
        *cloned.reference_sequence_id_mut() = new_tid;
        if cloned.flags().is_unmapped() {
            continue;
        }
        recs_b.push(cloned);
    }
    recs_b.sort_by_key(|r| {
        (
            r.reference_sequence_id().unwrap_or(usize::MAX),
            r.alignment_start().map(usize::from).unwrap_or(usize::MAX),
        )
    });

    let fix_a = TempBamFixture::create(&header_a, &recs_a, true)?;
    let fix_b = TempBamFixture::create(&header_b, &recs_b, true)?;

    let r_a = ParallelReader::builder(&fix_a.bam_path)
        .threads(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(4096))
        .build()?;
    let r_b = ParallelReader::builder(&fix_b.bam_path)
        .threads(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(4096))
        .build()?;

    let multi = MultiBamReader::new(vec![r_a, r_b])?;
    let reg: Region = "chr1:1-150000".parse().unwrap();

    // Expected pileup per BAM on chr1:1-150000 via stock readers.
    let mut exp_a = vec![0u32; 150_000];
    let mut exp_b = vec![0u32; 150_000];
    for (path, bai_p, dst) in [
        (&fix_a.bam_path, &fix_a.bai_path, &mut exp_a),
        (&fix_b.bam_path, &fix_b.bai_path, &mut exp_b),
    ] {
        let mut r = File::open(path).map(noodles_bam::io::Reader::new)?;
        let h = r.read_header()?;
        let idx = bai::fs::read(bai_p)?;
        for res in r.query(&h, &idx, &reg)?.records() {
            let rec = res?;
            let mut cols = vec![[0u32; 5]; 150_000];
            accumulate_record_pileup(&rec, 1, 150_000, &mut cols)?;
            for (i, c) in cols.into_iter().enumerate() {
                dst[i] += c.iter().sum::<u32>();
            }
        }
    }

    let win_out = multi.par_windows_with(
        Some(std::slice::from_ref(&reg)),
        Vec::new,
        |scratch, task, streams| {
            let es = task.emit_interval.start().unwrap().get();
            let ee = task.emit_interval.end().unwrap().get();
            let len = ee - es + 1;
            scratch.clear();
            scratch.resize(len, [0u32; 2]);

            let mut tmp = vec![[0u32; 5]; len];
            for bam_i in [0, 1] {
                tmp.fill([0u32; 5]);
                streams.for_each_record(bam_i, |rec| {
                    accumulate_record_pileup(&rec, es, ee, &mut tmp)
                })?;
                for (i, c) in tmp.iter().enumerate() {
                    scratch[i][bam_i] = c.iter().sum::<u32>();
                }
            }
            Ok((es, scratch.clone()))
        },
    )?;

    let mut act_a = vec![0u32; 150_000];
    let mut act_b = vec![0u32; 150_000];
    for (es, cols) in win_out {
        for (i, [ca, cb]) in cols.into_iter().enumerate() {
            act_a[es - 1 + i] += ca;
            act_b[es - 1 + i] += cb;
        }
    }
    assert_eq!(act_a, exp_a);
    assert_eq!(act_b, exp_b);

    let mut ordered_indices = Vec::new();
    multi.par_windows_ordered(
        Some(std::slice::from_ref(&reg)),
        2,
        || (),
        |_, task, _| Ok(task.window_index),
        |idx, win_idx| {
            ordered_indices.push((idx, win_idx));
            Ok(())
        },
    )?;
    for (pos, &(idx, widx)) in ordered_indices.iter().enumerate() {
        assert_eq!(pos, idx);
        assert_eq!(idx, widx);
    }

    Ok(())
}

#[test]
fn test_ordered_streaming_and_cancellation() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let expected = read_all_stock(&fix.bam_path)?;
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(2048))
        .build()?;

    let mut seen_order = Vec::new();
    let mut collected = Vec::new();
    par.par_chunks_ordered(
        3,
        Vec::new,
        |buf, stream| {
            buf.clear();
            stream.for_each_record(|rec| {
                buf.push(RecordBuf::try_from_alignment_record(par.header(), &rec)?);
                Ok(())
            })?;
            Ok(std::mem::take(buf))
        },
        |idx, chunk_recs| {
            seen_order.push(idx);
            collected.extend(chunk_recs);
            Ok(())
        },
    )?;

    assert_eq!(seen_order, (0..seen_order.len()).collect::<Vec<_>>());
    assert_eq!(collected, expected);

    // Cancel token propagation test: fail on chunk 1 and verify cancel triggers cleanly.
    let cancel = CancelToken::new();
    let par_cancel = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .cancel_token(cancel.clone())
        .plan_config(PlanConfig::default().with_target_chunk_bytes(2048))
        .build()?;
    let res = par_cancel.par_chunks_ordered(
        2,
        || (),
        |_, _| Ok(()),
        |idx, _| {
            if idx == 1 {
                return Err(io::Error::other("injected abort"));
            }
            Ok(())
        },
    );
    assert!(res.is_err());
    assert!(!cancel.is_cancelled());

    cancel.cancel();
    let mut after_cancel = 0usize;
    par_cancel.par_chunks_ordered(
        2,
        || (),
        |_, _| Ok(()),
        |_, _| {
            after_cancel += 1;
            Ok(())
        },
    )?;
    assert_eq!(after_cancel, 0);

    Ok(())
}

#[test]
fn test_raw_record_and_par_unmapped() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(4096))
        .build()?;

    let par_unmapped: Vec<RecordBuf> = par
        .par_unmapped(|_, s| {
            let mut v = Vec::new();
            s.for_each_raw_record(|raw, rec| {
                let owned = RawRecord::from_raw_bytes(raw)?;
                let bam_rec = owned.to_bam_record()?;
                let buf_from_raw = RecordBuf::try_from_alignment_record(par.header(), &owned)?;
                let buf_from_bam = RecordBuf::try_from_alignment_record(par.header(), &bam_rec)?;
                let buf_from_ref = RecordBuf::try_from_alignment_record(par.header(), &rec)?;
                assert_eq!(buf_from_raw, buf_from_ref);
                assert_eq!(buf_from_bam, buf_from_ref);
                v.push(buf_from_raw);
                Ok(())
            })?;
            Ok(v)
        })?
        .into_iter()
        .flatten()
        .collect();

    let expected_unmapped: Vec<RecordBuf> = read_all_stock(&fix.bam_path)?
        .into_iter()
        .filter(|r| r.reference_sequence_id().is_none())
        .collect();
    assert_eq!(par_unmapped.len(), 500);
    assert_eq!(par_unmapped, expected_unmapped);

    Ok(())
}

#[test]
fn test_edge_cases_and_malformed_bams_no_panic() -> io::Result<()> {
    // 1. 0-contig, 0-read BAM.
    let empty_hdr = sam::Header::default();
    let empty_fix = TempBamFixture::create(&empty_hdr, &[], true)?;
    let empty_par = ParallelReader::from_path(&empty_fix.bam_path)?;
    assert_eq!(
        empty_par
            .par_map_chunks(|_, s| {
                let mut c = 0usize;
                s.for_each_record(|_| {
                    c += 1;
                    Ok(())
                })?;
                Ok(c)
            })?
            .into_iter()
            .sum::<usize>(),
        0
    );

    // 2. Placed unmapped + zero-length seq + missing qual (`*` / 0xFF).
    let header = make_coord_sorted_header();
    let edge_recs = vec![
        RecordBuf::builder()
            .set_name("placed_unmapped_empty_seq")
            .set_flags(Flags::UNMAPPED)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(123).unwrap())
            .build(),
        RecordBuf::builder()
            .set_name("mapped_no_qual")
            .set_flags(Flags::default())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(200).unwrap())
            .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect())
            .set_sequence(Sequence::from(b"ACGTACGTAC".to_vec()))
            .build(),
    ];
    let edge_fix = TempBamFixture::create(&header, &edge_recs, true)?;
    let edge_par = ParallelReader::from_path(&edge_fix.bam_path)?;
    let got: Vec<RecordBuf> = edge_par
        .par_map_chunks(|_, s| {
            let mut v = Vec::new();
            s.for_each_record(|rec| {
                let _ = rec.aux_raw(*b"NM")?;
                let _ = rec.alignment_end_fast().transpose()?;
                v.push(RecordBuf::try_from_alignment_record(
                    edge_par.header(),
                    &rec,
                )?);
                Ok(())
            })?;
            Ok(v)
        })?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(got, edge_recs);

    // 3. Truncated BGZF file must return Err, never panic.
    let mut truncated = fs::read(&edge_fix.bam_path)?;
    truncated.truncate(truncated.len().saturating_sub(15));
    let trunc_path = edge_fix.dir.join("trunc.bam");
    fs::write(&trunc_path, &truncated)?;
    let file = std::sync::Arc::new(File::open(&trunc_path)?);
    let mut bs = BlockStream::new(file, truncated.len() as u64, true)?;
    let res = bs.stream_range(
        bgzf::VirtualPosition::MIN,
        bgzf::VirtualPosition::MAX,
        |_| Ok(()),
    );
    assert!(res.is_err());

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
    let xlen2 = usize::from(u16::from_le_bytes([
        bytes[block0_end + 10],
        bytes[block0_end + 11],
    ]));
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

            let win_results = par.par_windows_with(
                Some(std::slice::from_ref(&region)),
                Vec::new,
                |scratch, task, stream| {
                    let es = task.emit_interval.start().unwrap().get();
                    let ee = task.emit_interval.end().unwrap().get();
                    let len = ee - es + 1;
                    scratch.clear();
                    scratch.resize(len, [0u32; 5]);
                    stream
                        .for_each_record(|rec| accumulate_record_pileup(&rec, es, ee, scratch))?;
                    Ok((es, scratch.clone()))
                },
            )?;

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

#[test]
fn test_cancel_across_straddling_record_no_spurious_eof() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";
    let mut records = Vec::new();

    // Small initial record followed by a large 80 kb read that spans multiple BGZF blocks.
    let small_seq: Vec<u8> = (0..100).map(|j| bases[j & 3]).collect();
    let small_qual = vec![30u8; 100];
    records.push(
        RecordBuf::builder()
            .set_name("small_r0")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
            .set_sequence(Sequence::from(small_seq))
            .set_quality_scores(QualityScores::from(small_qual))
            .build(),
    );

    let huge_len = 80_000usize;
    let huge_seq: Vec<u8> = (0..huge_len).map(|j| bases[j & 3]).collect();
    let huge_qual = vec![32u8; huge_len];
    records.push(
        RecordBuf::builder()
            .set_name("straddling_huge_r1")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(500).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, huge_len)].into_iter().collect())
            .set_sequence(Sequence::from(huge_seq))
            .set_quality_scores(QualityScores::from(huge_qual))
            .build(),
    );

    let fix = TempBamFixture::create(&header, &records, false)?;
    let par = ParallelReader::builder(&fix.bam_path)
        .allow_unindexed(true)
        .build()?;
    let cancel = CancelToken::new();
    let file = std::sync::Arc::new(File::open(&fix.bam_path)?);
    let file_len = file.metadata()?.len();
    let mut bs =
        BlockStream::with_options(file, file_len, IoMode::Pread, true, RecordFilter::all())?;
    bs.set_cancel(Some(cancel.clone()));

    let mut seen = false;
    let completed = bs.stream_raw_while(par.header_end(), bgzf::VirtualPosition::MAX, |_, _| {
        if !seen {
            seen = true;
            cancel.cancel();
        }
        Ok(true)
    })?;
    assert!(seen);
    assert!(!completed);

    Ok(())
}

#[test]
fn test_error_in_par_call_does_not_poison_reader() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let par = ParallelReader::builder(&fix.bam_path).threads(2).build()?;

    let err_res = par.par_map_chunks(|_, _| -> io::Result<usize> {
        Err(io::Error::other("injected closure failure"))
    });
    assert!(err_res.is_err());
    assert!(!par.cancel_token().is_cancelled());

    let counts = par.par_map_chunks(|_, stream| {
        let mut n = 0usize;
        stream.for_each_record(|_| {
            n += 1;
            Ok(())
        })?;
        Ok(n)
    })?;
    assert_eq!(counts.into_iter().sum::<usize>(), records.len());

    Ok(())
}

#[test]
fn test_ordered_external_cancel_and_panic_no_deadlock() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let token = CancelToken::new();
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .cancel_token(token.clone())
        .plan_config(PlanConfig::default().with_target_chunk_bytes(8 * 1024))
        .build()?;

    let token_bg = token.clone();
    let cancel_thread = std::thread::spawn(move || {
        std::thread::sleep(std::time::Duration::from_millis(10));
        token_bg.cancel();
    });

    par.par_chunks_ordered(
        1,
        || (),
        |_, stream| {
            let mut n = 0usize;
            stream.for_each_record(|_| {
                n += 1;
                Ok(())
            })?;
            Ok(n)
        },
        |_, _| {
            std::thread::sleep(std::time::Duration::from_millis(15));
            Ok(())
        },
    )?;
    let _ = cancel_thread.join();

    // Verify a panicking producer inside `par_chunks_ordered` unwinds cleanly without deadlocking.
    let par_panic = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(8 * 1024))
        .build()?;
    let panicked = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
        par_panic.par_chunks_ordered(
            1,
            || (),
            |_, _| -> io::Result<usize> { panic!("intentional panic safety check") },
            |_, _| Ok(()),
        )
    }));
    assert!(panicked.is_err());

    Ok(())
}

#[test]
fn test_max_window_bp_caps_sparse_windows_single_and_multi() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";
    let make_sparse_rec = |name: &str, pos: usize| {
        let seq: Vec<u8> = (0..100).map(|j| bases[j & 3]).collect();
        let qual = vec![30u8; 100];
        RecordBuf::builder()
            .set_name(name)
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(pos).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
            .set_sequence(Sequence::from(seq))
            .set_quality_scores(QualityScores::from(qual))
            .build()
    };

    let recs_a = vec![make_sparse_rec("a1", 200), make_sparse_rec("a2", 180_000)];
    let recs_b = vec![make_sparse_rec("b1", 250), make_sparse_rec("b2", 180_100)];

    let fix_a = TempBamFixture::create(&header, &recs_a, true)?;
    let fix_b = TempBamFixture::create(&header, &recs_b, true)?;

    let cfg = PlanConfig::default()
        .with_target_chunk_bytes(4 * 1024 * 1024)
        .with_max_window_bp(20_000);
    let par_a = ParallelReader::builder(&fix_a.bam_path)
        .plan_config(cfg)
        .build()?;
    let par_b = ParallelReader::builder(&fix_b.bam_path)
        .plan_config(cfg)
        .build()?;

    let single_wins = crate::plan_windows(par_a.header(), par_a.index().unwrap(), None, cfg)?;
    assert!(!single_wins.is_empty());
    for w in &single_wins {
        let span =
            w.emit_interval.end().unwrap().get() - w.emit_interval.start().unwrap().get() + 1;
        assert!(span <= 20_000, "window span {span} exceeded cap");
    }

    let multi = MultiBamReader::new(vec![par_a, par_b])?;
    let multi_wins = multi.plan_windows_in_order(None)?;
    assert!(!multi_wins.is_empty());
    for w in &multi_wins {
        let span =
            w.emit_interval.end().unwrap().get() - w.emit_interval.start().unwrap().get() + 1;
        assert!(span <= 20_000, "multi window span {span} exceeded cap");
    }

    let per_win = multi.par_windows_with(
        None,
        || (),
        |_, task, streams| {
            let es = task.emit_interval.start().unwrap();
            let ee = task.emit_interval.end().unwrap();
            let mut a_hits = 0usize;
            let mut b_hits = 0usize;
            streams.for_each_record(0, |rec| {
                if let Some(p) = rec.alignment_start().transpose()?
                    && p >= es
                    && p <= ee
                {
                    a_hits += 1;
                }
                Ok(())
            })?;
            streams.for_each_record(1, |rec| {
                if let Some(p) = rec.alignment_start().transpose()?
                    && p >= es
                    && p <= ee
                {
                    b_hits += 1;
                }
                Ok(())
            })?;
            Ok((a_hits, b_hits))
        },
    )?;
    let sum_a: usize = per_win.iter().map(|x| x.0).sum();
    let sum_b: usize = per_win.iter().map(|x| x.1).sum();
    assert_eq!(sum_a, recs_a.len());
    assert_eq!(sum_b, recs_b.len());

    Ok(())
}

#[test]
fn test_resolve_closed_region_bounds_and_clamping() -> io::Result<()> {
    let header = make_coord_sorted_header();

    let reversed = Region::new(
        "chr1",
        Position::try_from(500).unwrap()..=Position::try_from(100).unwrap(),
    );
    let err_rev = crate::planner::resolve_closed_region(&header, &reversed).unwrap_err();
    assert_eq!(err_rev.kind(), io::ErrorKind::InvalidInput);

    let unknown = Region::new("chr99", ..);
    let err_unk = crate::planner::resolve_closed_region(&header, &unknown).unwrap_err();
    assert_eq!(err_unk.kind(), io::ErrorKind::InvalidInput);

    let huge = Region::new(
        "chr1",
        Position::MIN..=Position::try_from(999_999_999).unwrap(),
    );
    let (ref_id, start, end) = crate::planner::resolve_closed_region(&header, &huge)?;
    assert_eq!(ref_id, 0);
    assert_eq!(start.get(), 1);
    assert_eq!(end.get(), 200_000);

    let full = Region::new("chr1", ..);
    let (f_id, f_start, f_end) = crate::planner::resolve_closed_region(&header, &full)?;
    assert_eq!(f_id, 0);
    assert_eq!(f_start.get(), 1);
    assert_eq!(f_end.get(), 200_000);

    Ok(())
}

#[test]
fn test_record_filter_edge_cases_short_slice_ref_id_and_matches_fields() {
    assert!(!RecordFilter::all().matches_raw_head(&[0u8; 10]));
    assert!(!RecordFilter::mapped_primary().matches_raw_head(&[0u8; 31]));

    let overflow_ref = RecordFilter::all().only_ref_id(usize::MAX);
    assert_eq!(overflow_ref.ref_id, Some(i32::MIN));
    assert!(!overflow_ref.matches_raw_head(&[0u8; 32]));

    let f = RecordFilter::mapped_primary()
        .min_mapq(20)
        .min_read_len(500)
        .only_ref_id(3)
        .abs_tlen_range(10, 20);
    assert!(f.matches_fields(Flags::empty(), MappingQuality::new(30)));
    assert!(!f.matches_fields(Flags::UNMAPPED, MappingQuality::new(30)));
    assert!(!f.matches_fields(Flags::empty(), MappingQuality::new(10)));
}

#[test]
fn test_alignment_span_fast_avx2_and_scalar_parity() -> io::Result<()> {
    for n_ops in [0usize, 1, 2, 7, 15, 16, 17, 31, 32, 64, 300] {
        let mut raw = Vec::with_capacity(n_ops * 4);
        for i in 0..n_ops {
            let code = (i % 9) as u32;
            let len = ((i * 7) % 50 + 1) as u32;
            let word = (len << 4) | code;
            raw.extend_from_slice(&word.to_le_bytes());
        }
        let fast = crate::ext::alignment_span_fast_bytes(&raw)?;
        let scalar = crate::ext::alignment_span_scalar(&raw)?;
        assert_eq!(fast, scalar, "mismatch at n_ops={n_ops}");
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") {
            let avx = unsafe { crate::ext::alignment_span_avx2(&raw)? };
            assert_eq!(avx, scalar, "avx2 mismatch at n_ops={n_ops}");
        }
    }

    assert!(crate::ext::alignment_span_fast_bytes(&[0u8; 3]).is_err());

    let mut bad_cigar = Vec::with_capacity(16 * 4);
    for i in 0..16u32 {
        let code = if i == 11 { 9 } else { 0 };
        let word = (10u32 << 4) | code;
        bad_cigar.extend_from_slice(&word.to_le_bytes());
    }
    assert_eq!(
        crate::ext::alignment_span_fast_bytes(&bad_cigar)
            .unwrap_err()
            .kind(),
        io::ErrorKind::InvalidData
    );

    Ok(())
}

#[test]
fn test_sliding_comp_window_and_bsize_peek_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";
    let mut seed = 0x9E37_79B9_7F4A_7C15u64;
    let mut next_u64 = || {
        seed = seed.wrapping_mul(6364136223846793005).wrapping_add(1);
        seed
    };

    let mut records = Vec::with_capacity(2200);
    for i in 0..2200usize {
        let len = 250usize;
        let seq: Vec<u8> = (0..len)
            .map(|_| bases[(next_u64() >> 62) as usize])
            .collect();
        let qual: Vec<u8> = (0..len)
            .map(|_| 10 + ((next_u64() >> 56) as u8 % 32))
            .collect();
        let pos = 100 + (i * 80) % 190_000;
        let mut data = Data::default();
        if i % 3 == 0 {
            data.insert(Tag::from(*b"RG"), Value::from("grp_slide"));
        }
        records.push(
            RecordBuf::builder()
                .set_name(format!("slide_{i:04}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(50).unwrap())
                .set_cigar([Op::new(Kind::Match, len)].into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .set_data(data)
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, false)?;
    let comp_len = fs::metadata(&fix.bam_path)?.len();
    assert!(
        comp_len > 2 * crate::block_stream::COMP_READAHEAD_BYTES as u64,
        "fixture too small ({comp_len} bytes) to force multiple sliding comp windows"
    );

    let expected = read_all_stock(&fix.bam_path)?;
    let par = ParallelReader::builder(&fix.bam_path)
        .allow_unindexed(true)
        .threads(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(160 * 1024))
        .build()?;

    let per_chunk: Vec<Vec<RecordBuf>> = par.par_map_chunks(|_, s| {
        let mut v = Vec::new();
        s.for_each_record(|rec| {
            let _ = rec.aux_str(*b"RG")?;
            v.push(RecordBuf::try_from_alignment_record(par.header(), &rec)?);
            Ok(())
        })?;
        Ok(v)
    })?;
    let actual: Vec<RecordBuf> = per_chunk.into_iter().flatten().collect();
    assert_eq!(actual, expected);

    Ok(())
}

#[test]
fn test_interval_stream_leading_and_interior_overlap_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";
    let seq50: Vec<u8> = (0..50).map(|i| bases[i & 3]).collect();
    let qual50 = vec![30u8; 50];

    let records = vec![
        // Starts at 900, ends at 949 -> misses 1000..=1050
        RecordBuf::builder()
            .set_name("before_miss")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(900).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 50)].into_iter().collect())
            .set_sequence(Sequence::from(seq50.clone()))
            .set_quality_scores(QualityScores::from(qual50.clone()))
            .build(),
        // Starts at 970 (< fetch_start 1000), ends at 1019 -> hits via alignment_end check
        RecordBuf::builder()
            .set_name("leading_hit")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(970).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 50)].into_iter().collect())
            .set_sequence(Sequence::from(seq50.clone()))
            .set_quality_scores(QualityScores::from(qual50.clone()))
            .build(),
        // Starts at 1020 (>= fetch_start 1000 && <= fetch_end 1050) -> hits interior fast path
        RecordBuf::builder()
            .set_name("interior_hit")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(1020).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 50)].into_iter().collect())
            .set_sequence(Sequence::from(seq50.clone()))
            .set_quality_scores(QualityScores::from(qual50.clone()))
            .build(),
        // Placed unmapped at 1025 with empty CIGAR (`span = None`, treated as `[1025, 1025]`)
        RecordBuf::builder()
            .set_name("placed_unmapped_hit")
            .set_flags(Flags::UNMAPPED)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(1025).unwrap())
            .build(),
        // Starts at 1060 (> fetch_end 1050) -> stops scan
        RecordBuf::builder()
            .set_name("after_miss")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(1060).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 50)].into_iter().collect())
            .set_sequence(Sequence::from(seq50))
            .set_quality_scores(QualityScores::from(qual50))
            .build(),
    ];

    let fix = TempBamFixture::create(&header, &records, true)?;
    let reg: Region = "chr1:1000-1050".parse().unwrap();
    let par = ParallelReader::builder(&fix.bam_path).threads(2).build()?;

    let mut fetch_names: Vec<String> = par
        .par_fetch_regions(std::slice::from_ref(&reg), |_, s| {
            let mut v = Vec::new();
            s.for_each_record(|_, rec| {
                v.push(rec.name().unwrap().to_string());
                Ok(())
            })?;
            Ok(v)
        })?
        .into_iter()
        .flatten()
        .collect();
    fetch_names.sort();
    assert_eq!(
        fetch_names,
        vec![
            "interior_hit".to_string(),
            "leading_hit".to_string(),
            "placed_unmapped_hit".to_string()
        ]
    );

    let mut win_names: Vec<String> = par
        .par_windows(Some(std::slice::from_ref(&reg)), |_, s| {
            let mut v = Vec::new();
            s.for_each_record(|rec| {
                v.push(rec.name().unwrap().to_string());
                Ok(())
            })?;
            Ok(v)
        })?
        .into_iter()
        .flatten()
        .collect();
    win_names.sort();
    assert_eq!(win_names, fetch_names);

    Ok(())
}

#[test]
fn test_high_level_open_fold_and_query_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(true);
    let fix = TempBamFixture::create(&header, &records, true)?;

    // 1. Default `ParallelReader::open` matches `read_all_stock`.
    let par_open = ParallelReader::open(&fix.bam_path)?;
    let par_open_count = par_open
        .par_fold_records(
            || 0usize,
            |acc, _rec| {
                *acc += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum::<usize>();
    let expected = read_all_stock(&fix.bam_path)?;
    assert_eq!(par_open_count, expected.len());

    let atomic_count = AtomicUsize::new(0);
    par_open.par_for_each_record(|_rec| {
        atomic_count.fetch_add(1, Ordering::Relaxed);
        Ok(())
    })?;
    assert_eq!(atomic_count.load(Ordering::Relaxed), expected.len());

    // 2. Small `target_chunk_bytes` + `RecordFilter` forces multi-chunk and multi-tile hotspot
    // splitting on `par_query` / `par_query_fold` while remaining deduplicated and exact.
    let filter = RecordFilter::mapped_primary().min_mapq(20);
    let par_small = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(filter)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(2048))
        .build()?;

    let region: Region = "chr1:5000-45000".parse().unwrap();
    let mut stock_reader = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
    let stock_header = stock_reader.read_header()?;
    let index = bai::fs::read(&fix.bai_path)?;
    let mut expected_query_names = Vec::new();
    for res in stock_reader
        .query(&stock_header, &index, &region)?
        .records()
    {
        let rec = res?;
        if filter.matches_fields(rec.flags(), rec.mapping_quality()) {
            expected_query_names.push(rec.name().unwrap().to_string());
        }
    }

    let fold_names: Vec<String> = par_small
        .par_query_fold(&region, Vec::new, |acc, rec| {
            acc.push(rec.name().unwrap().to_string());
            Ok(())
        })?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(fold_names, expected_query_names);

    let par_query_hits = AtomicUsize::new(0);
    par_small.par_query(&region, |_rec| {
        par_query_hits.fetch_add(1, Ordering::Relaxed);
        Ok(())
    })?;
    assert_eq!(
        par_query_hits.load(Ordering::Relaxed),
        expected_query_names.len()
    );

    Ok(())
}

#[test]
fn test_par_depth_and_depth_windows_cigar_and_gap_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";
    let mut records = Vec::new();

    // Cluster 1 at 100..220 with complex CIGAR ops (`H`, `M`, `I`, `D`, `N`, `=`, `X`, `S`).
    let mut push_complex = |name: &str, pos: usize, flags: Flags, ops: &[Op], seq_len: usize| {
        let seq: Vec<u8> = (0..seq_len).map(|i| bases[i & 3]).collect();
        let qual = vec![30u8; seq_len];
        records.push(
            RecordBuf::builder()
                .set_name(name)
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(ops.iter().copied().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build(),
        );
    };

    push_complex(
        "cigar_all_ops",
        105,
        Flags::empty(),
        &[
            Op::new(Kind::HardClip, 3),
            Op::new(Kind::Match, 10),
            Op::new(Kind::Insertion, 4),
            Op::new(Kind::Deletion, 5),
            Op::new(Kind::SequenceMatch, 6),
            Op::new(Kind::Skip, 10),
            Op::new(Kind::SequenceMismatch, 4),
            Op::new(Kind::SoftClip, 2),
        ],
        26, // 10 + 4 + 6 + 4 + 2 (H and D/N do not consume query sequence)
    );
    push_complex(
        "span_window",
        118,
        Flags::empty(),
        &[Op::new(Kind::Match, 35)],
        35,
    );
    // Filtered out when `RecordFilter::mapped_primary()` is used.
    push_complex(
        "dup_read",
        120,
        Flags::DUPLICATE,
        &[Op::new(Kind::Match, 20)],
        20,
    );

    // Uncovered gap between ~155..1000, then cluster 2 spanning 1000..1120.
    for i in 0..80usize {
        push_complex(
            &format!("cluster2_{i:02}"),
            1000 + i,
            if i % 5 == 0 {
                Flags::SECONDARY
            } else {
                Flags::empty()
            },
            &[
                Op::new(Kind::Match, 25),
                Op::new(Kind::Deletion, 3),
                Op::new(Kind::Match, 15),
            ],
            40,
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;
    let filter = RecordFilter::mapped_primary();
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(filter)
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(256)
                .with_max_window_bp(20),
        )
        .build()?;

    let region: Region = "chr1:90-1200".parse().unwrap();
    let region_start = 90usize;
    let region_end = 1200usize;
    let total_len = region_end - region_start + 1;

    // Scalar oracle matching `noodles_util::alignment::iter::Depth` / `samtools depth`.
    let mut expected = vec![0u32; total_len];
    for rec in &records {
        let f = rec.flags();
        if f.is_unmapped() || f.is_secondary() || f.is_qc_fail() || f.is_duplicate() {
            continue;
        }
        let Some(mut rp) = rec.alignment_start().map(usize::from) else {
            continue;
        };
        for op in rec.cigar().as_ref() {
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for p in rp..rp + op.len() {
                        if p >= region_start && p <= region_end {
                            expected[p - region_start] += 1;
                        }
                    }
                    rp += op.len();
                }
                Kind::Deletion | Kind::Skip => {
                    rp += op.len();
                }
                _ => {}
            }
        }
    }

    let actual = par.par_depth(&region)?;
    assert_eq!(actual.len(), expected.len());
    assert_eq!(actual, expected);

    // Check `par_depth_windows` matches exact non-empty window slices too.
    let win_slices =
        par.par_depth_windows(Some(std::slice::from_ref(&region)), |task, depths| {
            assert_eq!(depths.len(), task.emit_len());
            Ok((task.emit_range(), depths.to_vec()))
        })?;
    let mut stitched = vec![0u32; total_len];
    for ((w_start, w_end), slice) in win_slices {
        assert_eq!(slice.len(), w_end - w_start + 1);
        let off = w_start - region_start;
        stitched[off..off + slice.len()].copy_from_slice(&slice);
    }
    assert_eq!(stitched, expected);

    // Empty region returns all zeros of exact region length.
    let empty_region: Region = "chr1:50000-50100".parse().unwrap();
    assert_eq!(par.par_depth(&empty_region)?, vec![0u32; 101]);

    Ok(())
}

#[test]
fn test_window_task_range_helpers() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix1 = TempBamFixture::create(&header, &records, true)?;
    let fix2 = TempBamFixture::create(&header, &records, true)?;

    let region: Region = "chr1:1000-20000".parse().unwrap();
    let par1 = ParallelReader::builder(&fix1.bam_path)
        .plan_config(
            PlanConfig::default()
                .with_halo_bp(50)
                .with_max_window_bp(4000),
        )
        .build()?;
    let index = par1.index().unwrap();
    let windows = crate::plan_windows(
        par1.header(),
        index,
        Some(std::slice::from_ref(&region)),
        par1.plan_config(),
    )?;
    assert!(!windows.is_empty());
    for w in &windows {
        let (es, ee) = w.emit_range();
        let (fs, fe) = w.fetch_range();
        assert_eq!(es, w.emit_interval.start().unwrap().get());
        assert_eq!(ee, w.emit_interval.end().unwrap().get());
        assert_eq!(w.emit_len(), ee - es + 1);
        assert_eq!(fs, w.fetch_interval.start().unwrap().get());
        assert_eq!(fe, w.fetch_interval.end().unwrap().get());
        assert!(fs <= es && fe >= ee);
    }

    let r1 = ParallelReader::builder(&fix1.bam_path)
        .plan_config(
            PlanConfig::default()
                .with_halo_bp(25)
                .with_max_window_bp(4000),
        )
        .build()?;
    let r2 = ParallelReader::builder(&fix2.bam_path)
        .plan_config(
            PlanConfig::default()
                .with_halo_bp(25)
                .with_max_window_bp(4000),
        )
        .build()?;
    let multi = MultiBamReader::new(vec![r1, r2])?;
    let mwindows = multi.plan_windows_in_order(Some(std::slice::from_ref(&region)))?;
    assert!(!mwindows.is_empty());
    for mw in &mwindows {
        let (es, ee) = mw.emit_range();
        let (fs, fe) = mw.fetch_range();
        assert_eq!(es, mw.emit_interval.start().unwrap().get());
        assert_eq!(ee, mw.emit_interval.end().unwrap().get());
        assert_eq!(mw.emit_len(), ee - es + 1);
        assert_eq!(fs, mw.fetch_interval.start().unwrap().get());
        assert_eq!(fe, mw.fetch_interval.end().unwrap().get());
        assert!(fs <= es && fe >= ee);
    }

    Ok(())
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct OracleSegment {
    name: String,
    qpos: Option<usize>,
    base: Option<u8>,
    qual: Option<u8>,
    is_del: bool,
    is_refskip: bool,
    is_head: bool,
    is_tail: bool,
    indel: Indel,
    inserted: Vec<u8>,
}

fn build_oracle_columns(
    records: &[RecordBuf],
    start: usize,
    end: usize,
) -> std::collections::BTreeMap<usize, Vec<OracleSegment>> {
    let mut cols: std::collections::BTreeMap<usize, Vec<OracleSegment>> =
        std::collections::BTreeMap::new();

    for rec in records {
        let Some(align_start) = rec.alignment_start().map(usize::from) else {
            continue;
        };
        let seq_bytes = rec.sequence().as_ref();
        let qual_bytes = rec.quality_scores().as_ref();
        let ops: Vec<Op> = rec.cigar().as_ref().to_vec();

        // Compute alignment end matching `alignment_end_fast`.
        let mut rp = align_start;
        let mut qp = 0usize;
        let mut per_pos: Vec<(usize, OracleSegment)> = Vec::new();
        let name = rec.name().map(|n| n.to_string()).unwrap_or_default();

        for (op_idx, &op) in ops.iter().enumerate() {
            let len = op.len();
            if len == 0 {
                continue;
            }
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for k in 0..len {
                        let p = rp + k;
                        let q = qp + k;
                        let base = seq_bytes.get(q).copied();
                        let qual = if !qual_bytes.is_empty() && q < seq_bytes.len() {
                            qual_bytes.get(q).copied().filter(|&b| b != 0xFF)
                        } else {
                            None
                        };
                        let mut indel = Indel::None;
                        let mut inserted = Vec::new();
                        if k + 1 == len {
                            for next_op in &ops[op_idx + 1..] {
                                if next_op.is_empty() || next_op.kind() == Kind::Pad {
                                    continue;
                                }
                                match next_op.kind() {
                                    Kind::Insertion => {
                                        indel = Indel::Insertion(next_op.len());
                                        let iq_start = qp + len;
                                        let iq_end = iq_start + next_op.len();
                                        if iq_end <= seq_bytes.len() {
                                            inserted
                                                .extend_from_slice(&seq_bytes[iq_start..iq_end]);
                                        }
                                    }
                                    Kind::Deletion => indel = Indel::Deletion(next_op.len()),
                                    _ => {}
                                }
                                break;
                            }
                        }
                        per_pos.push((
                            p,
                            OracleSegment {
                                name: name.clone(),
                                qpos: Some(q),
                                base,
                                qual,
                                is_del: false,
                                is_refskip: false,
                                is_head: false,
                                is_tail: false,
                                indel,
                                inserted,
                            },
                        ));
                    }
                    rp += len;
                    qp += len;
                }
                Kind::Deletion | Kind::Skip => {
                    let is_del = op.kind() == Kind::Deletion;
                    for k in 0..len {
                        let p = rp + k;
                        let mut indel = Indel::None;
                        let mut inserted = Vec::new();
                        if is_del && k + 1 == len {
                            for next_op in &ops[op_idx + 1..] {
                                if next_op.is_empty() || next_op.kind() == Kind::Pad {
                                    continue;
                                }
                                match next_op.kind() {
                                    Kind::Insertion => {
                                        indel = Indel::Insertion(next_op.len());
                                        let iq_end = qp + next_op.len();
                                        if iq_end <= seq_bytes.len() {
                                            inserted.extend_from_slice(&seq_bytes[qp..iq_end]);
                                        }
                                    }
                                    Kind::Deletion => indel = Indel::Deletion(next_op.len()),
                                    _ => {}
                                }
                                break;
                            }
                        }
                        per_pos.push((
                            p,
                            OracleSegment {
                                name: name.clone(),
                                qpos: None,
                                base: None,
                                qual: None,
                                is_del,
                                is_refskip: !is_del,
                                is_head: false,
                                is_tail: false,
                                indel,
                                inserted,
                            },
                        ));
                    }
                    rp += len;
                }
                Kind::Insertion | Kind::SoftClip => {
                    qp += len;
                }
                Kind::HardClip | Kind::Pad => {}
            }
        }

        if let Some(first) = per_pos.first_mut() {
            first.1.is_head = true;
        }
        if let Some(last) = per_pos.last_mut() {
            last.1.is_tail = true;
        }

        for (p, seg) in per_pos {
            if p >= start && p <= end {
                cols.entry(p).or_default().push(seg);
            }
        }
    }

    cols
}

#[test]
fn test_par_pileup_cigar_bases_quals_indels_and_flags_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();

    // 1) Complex read with H, S, M, I, D, =, N, X, P, I, M, S
    // Query length = 4(S) + 5(M) + 2(I) + 4(=) + 3(X) + 2(I) + 2(M) + 1(S) = 23 bases
    // Ref span = 5 + 3(D) + 4 + 6(N) + 3 + 2 = 23 ref bases: 100..=122
    let seq_complex = b"TTTTACGTATTCCGGAAAAACCT".to_vec();
    let qual_complex: Vec<u8> = (10..33).collect();
    let r_complex = RecordBuf::builder()
        .set_name("complex")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(100).unwrap())
        .set_mapping_quality(MappingQuality::new(60).unwrap())
        .set_cigar(
            [
                Op::new(Kind::HardClip, 3),
                Op::new(Kind::SoftClip, 4),
                Op::new(Kind::Match, 5),
                Op::new(Kind::Insertion, 2),
                Op::new(Kind::Deletion, 3),
                Op::new(Kind::SequenceMatch, 4),
                Op::new(Kind::Skip, 6),
                Op::new(Kind::SequenceMismatch, 3),
                Op::new(Kind::Pad, 2),
                Op::new(Kind::Insertion, 2),
                Op::new(Kind::Match, 2),
                Op::new(Kind::SoftClip, 1),
            ]
            .into_iter()
            .collect(),
        )
        .set_sequence(Sequence::from(seq_complex))
        .set_quality_scores(QualityScores::from(qual_complex))
        .build();

    // 2) Missing base qualities (`QualityScores::default()` writes BAM 0xFF bytes) + deletion preceded by Match
    let r_missing_qual = RecordBuf::builder()
        .set_name("missing_q")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(102).unwrap())
        .set_mapping_quality(MappingQuality::new(50).unwrap())
        .set_cigar(
            [
                Op::new(Kind::Match, 4),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Match, 4),
            ]
            .into_iter()
            .collect(),
        )
        .set_sequence(Sequence::from(b"GATTACAG".to_vec()))
        .build();

    // 3) Leading read straddling a window boundary
    let r_straddle = RecordBuf::builder()
        .set_name("straddle")
        .set_flags(Flags::empty())
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(117).unwrap())
        .set_mapping_quality(MappingQuality::new(60).unwrap())
        .set_cigar(
            [
                Op::new(Kind::Match, 6),
                Op::new(Kind::Insertion, 3),
                Op::new(Kind::Match, 10),
            ]
            .into_iter()
            .collect(),
        )
        .set_sequence(Sequence::from(b"ACGTACTTTGGGGAAACCC".to_vec()))
        .set_quality_scores(QualityScores::from(vec![35u8; 19]))
        .build();

    let records = vec![r_complex, r_missing_qual, r_straddle];
    let fix = TempBamFixture::create(&header, &records, true)?;

    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(256)
                .with_max_window_bp(15),
        )
        .build()?;

    let region: Region = "chr1:98-140".parse().unwrap();
    let expected = build_oracle_columns(&records, 98, 140);

    let per_win = par.par_pileup_windows(
        Some(std::slice::from_ref(&region)),
        PileupConfig::default(),
        Vec::new,
        |acc, _task, col| {
            let mut segs = Vec::with_capacity(col.depth());
            let mut ins_buf = Vec::new();
            for seg in col.segments() {
                ins_buf.clear();
                let _ = seg.write_inserted_bases(&mut ins_buf);
                segs.push(OracleSegment {
                    name: seg.record().name().unwrap().to_string(),
                    qpos: seg.query_pos(),
                    base: seg.base(),
                    qual: seg.qual(),
                    is_del: seg.is_del(),
                    is_refskip: seg.is_refskip(),
                    is_head: seg.is_head(),
                    is_tail: seg.is_tail(),
                    indel: seg.indel(),
                    inserted: ins_buf.clone(),
                });
            }
            acc.push((col.pos(), segs));
            Ok(())
        },
    )?;

    let actual: std::collections::BTreeMap<usize, Vec<OracleSegment>> =
        per_win.into_iter().flatten().collect();
    assert_eq!(actual, expected);

    // Also verify high-level `par_pileup` visits exact same column count and positions.
    let col_count = AtomicUsize::new(0);
    par.par_pileup(&region, |col| {
        assert!(!col.is_empty());
        assert_eq!(col.segments().len(), col.depth());
        col_count.fetch_add(1, Ordering::Relaxed);
        Ok(())
    })?;
    assert_eq!(col_count.load(Ordering::Relaxed), expected.len());

    Ok(())
}

#[test]
fn test_par_pileup_min_base_quality_and_max_depth_and_skip_empty() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut records = Vec::new();

    // At pos 100..109: 1 high-Q read, 1 low-Q read, 1 read with deletion at pos 102..103, plus 5 more high-Q reads.
    records.push(
        RecordBuf::builder()
            .set_name("hi_q")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect())
            .set_sequence(Sequence::from(b"ACGTACGTAC".to_vec()))
            .set_quality_scores(QualityScores::from(vec![30u8; 10]))
            .build(),
    );
    records.push(
        RecordBuf::builder()
            .set_name("lo_q")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect())
            .set_sequence(Sequence::from(b"TTTTTTTTTT".to_vec()))
            .set_quality_scores(QualityScores::from(vec![10u8; 10]))
            .build(),
    );
    records.push(
        RecordBuf::builder()
            .set_name("with_del")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar(
                [
                    Op::new(Kind::Match, 2),
                    Op::new(Kind::Deletion, 2),
                    Op::new(Kind::Match, 6),
                ]
                .into_iter()
                .collect(),
            )
            .set_sequence(Sequence::from(b"GGGGGGGG".to_vec()))
            .set_quality_scores(QualityScores::from(vec![30u8; 8]))
            .build(),
    );
    for i in 0..5usize {
        records.push(
            RecordBuf::builder()
                .set_name(format!("extra_{i}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(100).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect())
                .set_sequence(Sequence::from(b"CCCCCCCCCC".to_vec()))
                .set_quality_scores(QualityScores::from(vec![35u8; 10]))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .plan_config(PlanConfig::default().with_max_window_bp(20))
        .build()?;

    let region: Region = "chr1:98-115".parse().unwrap();

    // 1) `min_base_quality = 20`: `lo_q` dropped, `with_del`'s deletion at 102..103 preserved.
    let q20 = par.par_pileup_windows(
        Some(std::slice::from_ref(&region)),
        PileupConfig::default().with_min_base_quality(20),
        Vec::new,
        |acc, _, col| {
            let names: Vec<String> = col
                .segments()
                .map(|s| s.record().name().unwrap().to_string())
                .collect();
            acc.push((col.pos(), col.depth(), col.aligned_depth(), names));
            Ok(())
        },
    )?;
    let cols_q20: Vec<_> = q20.into_iter().flatten().collect();
    assert_eq!(cols_q20.len(), 10);
    // At pos 102 (`with_del` has D): depth = 7 (lo_q dropped), aligned_depth = 6.
    let c102 = cols_q20.iter().find(|c| c.0 == 102).unwrap();
    assert_eq!((c102.1, c102.2), (7, 6));
    assert!(!c102.3.iter().any(|n| n == "lo_q"));
    assert!(c102.3.iter().any(|n| n == "with_del"));

    // 2) `max_depth = 3`: depth at every covered column is capped at 3.
    par.par_pileup_with(&region, PileupConfig::default().with_max_depth(3), |col| {
        assert!(col.depth() <= 3);
        assert_eq!(col.depth(), 3);
        Ok(())
    })?;

    // 3) `skip_empty = false`: emits all 18 positions (`98..=115`), including 0-depth gaps!
    let all_cols = par.par_pileup_windows(
        Some(std::slice::from_ref(&region)),
        PileupConfig::default().with_skip_empty(false),
        Vec::new,
        |acc, _, col| {
            acc.push((col.pos(), col.depth()));
            Ok(())
        },
    )?;
    let flat_all: Vec<(usize, usize)> = all_cols.into_iter().flatten().collect();
    let expected_positions: Vec<usize> = (98..=115).collect();
    let actual_positions: Vec<usize> = flat_all.iter().map(|&(p, _)| p).collect();
    assert_eq!(actual_positions, expected_positions);
    assert_eq!(flat_all[0], (98, 0));
    assert_eq!(flat_all[17], (115, 0));

    // Completely empty region with `skip_empty = false` still emits 0-depth columns.
    let empty_region: Region = "chr1:50000-50050".parse().unwrap();
    let empty_cols = par.par_pileup_windows(
        Some(std::slice::from_ref(&empty_region)),
        PileupConfig::default().with_skip_empty(false),
        Vec::new,
        |acc, _, col| {
            acc.push((col.pos(), col.depth()));
            Ok(())
        },
    )?;
    let flat_empty: Vec<(usize, usize)> = empty_cols.into_iter().flatten().collect();
    assert_eq!(flat_empty.len(), 51);
    assert!(flat_empty.iter().all(|&(_, d)| d == 0));

    Ok(())
}

#[test]
fn test_par_pileup_windows_deterministic_order_and_boundary_continuity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(true);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(RecordFilter::mapped_primary())
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(1024)
                .with_max_window_bp(2000),
        )
        .build()?;

    let r1: Region = "chr1:1-150000".parse().unwrap();
    let r2: Region = "chr2:1-150000".parse().unwrap();
    let per_win = par.par_pileup_windows(
        Some(&[r1, r2]),
        PileupConfig::default(),
        Vec::new,
        |acc, _task, col| {
            acc.push((col.reference_sequence_id(), col.pos(), col.depth()));
            Ok(())
        },
    )?;

    let flat: Vec<(usize, usize, usize)> = per_win.into_iter().flatten().collect();
    assert!(!flat.is_empty());
    for pair in flat.windows(2) {
        assert!(
            (pair[0].0, pair[0].1) < (pair[1].0, pair[1].1),
            "non-strictly-ascending column pair: {:?} >= {:?}",
            pair[0],
            pair[1]
        );
    }

    Ok(())
}

#[test]
fn test_par_pileup_matches_par_depth_aligned_depth() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(RecordFilter::mapped_primary())
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(1024)
                .with_max_window_bp(1500),
        )
        .build()?;

    let region: Region = "chr1:1-50000".parse().unwrap();
    let depths = par.par_depth(&region)?;
    let mut from_pileup = vec![0u32; depths.len()];

    let win_cols = par.par_pileup_windows(
        Some(std::slice::from_ref(&region)),
        PileupConfig::default().with_max_depth(usize::MAX),
        Vec::new,
        |acc, _, col| {
            acc.push((col.pos(), col.aligned_depth() as u32));
            Ok(())
        },
    )?;
    for (pos, ad) in win_cols.into_iter().flatten() {
        from_pileup[pos - 1] = ad;
    }

    assert_eq!(from_pileup, depths);

    Ok(())
}

#[test]
fn test_par_pileup_map_filter_map_reduce_and_builder_config() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    // 1. Default `pileup_config`: verify `par_pileup_map`, `par_pileup_filter_map`, `par_pileup_reduce`.
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(RecordFilter::mapped_primary())
        .pileup_config(PileupConfig::default().with_max_depth(usize::MAX))
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(1024)
                .with_max_window_bp(1500),
        )
        .build()?;
    assert_eq!(
        par.pileup_config(),
        PileupConfig::default().with_max_depth(usize::MAX)
    );

    let region: Region = "chr1:1-50000".parse().unwrap();
    let expected_depths = par.par_depth(&region)?;
    let expected_cols: Vec<(usize, u32)> = expected_depths
        .iter()
        .enumerate()
        .filter_map(|(i, &d)| (d > 0).then_some((i + 1, d)))
        .collect();

    let mapped = par.par_pileup_map(&region, |col| Ok((col.pos(), col.aligned_depth() as u32)))?;
    // `par_pileup_map` also emits D/N-only columns where `depth > 0` and `aligned_depth == 0`.
    let mapped_aligned: Vec<(usize, u32)> =
        mapped.iter().copied().filter(|&(_, d)| d > 0).collect();
    assert!(mapped.len() > mapped_aligned.len());
    assert_eq!(mapped_aligned, expected_cols);

    let filtered = par.par_pileup_filter_map(&region, |col| {
        let d = col.aligned_depth() as u32;
        Ok((d >= 1 && (1000..=10_000).contains(&col.pos())).then_some((col.pos(), d)))
    })?;
    let expected_filtered: Vec<(usize, u32)> = expected_cols
        .iter()
        .copied()
        .filter(|&(p, _)| (1000..=10_000).contains(&p))
        .collect();
    assert_eq!(filtered, expected_filtered);

    let total_aligned: u64 = par.par_pileup_reduce(
        &region,
        || 0u64,
        |acc, col| {
            *acc += col.aligned_depth() as u64;
            Ok(())
        },
        |a, b| a + b,
    )?;
    let expected_total: u64 = expected_depths.iter().map(|&d| u64::from(d)).sum();
    assert_eq!(total_aligned, expected_total);

    // Empty region returns `init()` cleanly without panicking.
    let empty_region: Region = "chr1:180000-180100".parse().unwrap();
    let empty_reduced: u64 = par.par_pileup_reduce(
        &empty_region,
        || 42u64,
        |acc, col| {
            *acc += col.aligned_depth() as u64;
            Ok(())
        },
        |a, b| a + b,
    )?;
    assert_eq!(empty_reduced, 42);

    // 2. Custom builder `pileup_config` (`min_base_quality` + `skip_empty: false`) honored by all combinators.
    let cfg = PileupConfig::default()
        .with_min_base_quality(25)
        .with_skip_empty(false);
    let configured = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .filter(RecordFilter::mapped_primary())
        .pileup_config(cfg)
        .build()?;
    assert_eq!(configured.pileup_config(), cfg);

    // Read `i = 1` covers `280..=429` with cyclic Phred qualities `20..=39`.
    let sub_region: Region = "chr1:270-300".parse().unwrap();
    let count_via_for_each = AtomicUsize::new(0);
    configured.par_pileup(&sub_region, |col| {
        for seg in col.segments() {
            if !seg.is_del() && !seg.is_refskip() {
                assert!(seg.qual().unwrap_or(0) >= 25);
            }
        }
        count_via_for_each.fetch_add(1, Ordering::Relaxed);
        Ok(())
    })?;
    assert_eq!(count_via_for_each.load(Ordering::Relaxed), 31);

    let all_positions = configured.par_pileup_map(&sub_region, |col| Ok(col.pos()))?;
    assert_eq!(all_positions, (270..=300).collect::<Vec<_>>());

    let non_empty_positions = configured.par_pileup_filter_map(&sub_region, |col| {
        Ok((!col.is_empty()).then_some(col.pos()))
    })?;
    assert!(!non_empty_positions.is_empty());
    assert!(non_empty_positions.len() < 31);

    let reduced_cols = configured.par_pileup_reduce(
        &sub_region,
        || 0usize,
        |acc, _col| {
            *acc += 1;
            Ok(())
        },
        |a, b| a + b,
    )?;
    assert_eq!(reduced_cols, 31);

    Ok(())
}

#[test]
fn test_pileup_fluent_query_and_record_query_symmetry() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(true);
    let fix = TempBamFixture::create(&header, &records, true)?;

    let filter = RecordFilter::mapped_primary().min_mapq(20);
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(filter)
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(1024)
                .with_max_window_bp(2000),
        )
        .build()?;

    // 1. Symmetric record & query combinators match stock `noodles-bam`.
    let stock_all = read_all_stock(&fix.bam_path)?;
    let expected_all_names: Vec<String> = stock_all
        .iter()
        .filter(|r| filter.matches_fields(r.flags(), r.mapping_quality()))
        .map(|r| r.name().unwrap().to_string())
        .collect();

    let par_all_names =
        par.par_filter_map_records(|rec| Ok(Some(rec.name().unwrap().to_string())))?;
    assert_eq!(par_all_names, expected_all_names);

    let reduced_count = par.par_reduce_records(
        || 0usize,
        |acc, _rec| {
            *acc += 1;
            Ok(())
        },
        |a, b| a + b,
    )?;
    assert_eq!(reduced_count, expected_all_names.len());

    let region: Region = "chr1:5000-45000".parse().unwrap();
    let mut stock_reader = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
    let stock_header = stock_reader.read_header()?;
    let index = bai::fs::read(&fix.bai_path)?;
    let mut expected_query_names = Vec::new();
    for res in stock_reader
        .query(&stock_header, &index, &region)?
        .records()
    {
        let rec = res?;
        if filter.matches_fields(rec.flags(), rec.mapping_quality()) {
            expected_query_names.push(rec.name().unwrap().to_string());
        }
    }

    let par_q_names =
        par.par_query_filter_map(&region, |rec| Ok(Some(rec.name().unwrap().to_string())))?;
    assert_eq!(par_q_names, expected_query_names);

    let par_q_count = par.par_query_reduce(
        &region,
        || 0usize,
        |acc, _rec| {
            *acc += 1;
            Ok(())
        },
        |a, b| a + b,
    )?;
    assert_eq!(par_q_count, expected_query_names.len());

    // 2. Fluent `PileupQuery` matches `par_pileup_*` and supports multi-region queries.
    let sub: Region = "chr1:270-450".parse().unwrap();
    let fluent_vals = par
        .pileup(&sub)
        .min_base_quality(22)
        .max_depth(16)
        .filter_map(|col| Ok(Some((col.pos(), col.aligned_depth()))))?;
    let direct_vals = par
        .pileup_regions(std::slice::from_ref(&sub))
        .config(
            PileupConfig::default()
                .with_min_base_quality(22)
                .with_max_depth(16),
        )
        .map(|col| Ok((col.pos(), col.aligned_depth())))?;
    assert_eq!(fluent_vals, direct_vals);

    let mut fluent_sum = 0usize;
    par.pileup(&sub)
        .min_base_quality(22)
        .max_depth(16)
        .for_each(|_col| Ok(()))?;
    let reduced = par.pileup(&sub).min_base_quality(22).max_depth(16).reduce(
        || 0usize,
        |acc, col| {
            *acc += col.aligned_depth();
            Ok(())
        },
        |a, b| a + b,
    )?;
    for (_, d) in &fluent_vals {
        fluent_sum += *d;
    }
    assert_eq!(reduced, fluent_sum);

    // Multi-region fluent query across chr1 and chr2.
    let r1: Region = "chr1:280-1000".parse().unwrap();
    let r2: Region = "chr2:500-2000".parse().unwrap();
    let multi_wins =
        par.pileup_regions(&[r1, r2])
            .skip_empty(false)
            .windows(Vec::new, |acc, _task, col| {
                acc.push((col.reference_sequence_id(), col.pos()));
                Ok(())
            })?;
    let multi_flat: Vec<(usize, usize)> = multi_wins.into_iter().flatten().collect();
    assert_eq!(multi_flat.first(), Some(&(0, 280)));
    assert_eq!(multi_flat.last(), Some(&(1, 2000)));
    assert_eq!(multi_flat.len(), (1000 - 280 + 1) + (2000 - 500 + 1));

    Ok(())
}

#[test]
fn test_multi_bam_par_pileup_mpileup_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";

    // Build two distinct sorted BAMs (tumor has deletions/insertions, normal has different reads/gaps).
    let mut tumor_recs = Vec::new();
    let mut normal_recs = Vec::new();
    for i in 0..40usize {
        let tpos = 100 + i * 15;
        let tseq: Vec<u8> = (0..32).map(|k| bases[(i + k) & 3]).collect();
        let tqual: Vec<u8> = (0..32).map(|k| 15 + ((i + k) % 25) as u8).collect();
        let tcigar = if i % 3 == 0 {
            [
                Op::new(Kind::Match, 10),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Insertion, 2),
                Op::new(Kind::Match, 20),
            ]
            .into_iter()
            .collect()
        } else {
            [Op::new(Kind::Match, 32)].into_iter().collect()
        };
        tumor_recs.push(
            RecordBuf::builder()
                .set_name(format!("t_{i:02}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(tpos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(tcigar)
                .set_sequence(Sequence::from(tseq))
                .set_quality_scores(QualityScores::from(tqual))
                .build(),
        );

        let npos = if i < 20 {
            110 + i * 20
        } else {
            1500 + (i - 20) * 18
        };
        let nseq: Vec<u8> = (0..28).map(|k| bases[(i * 3 + k) & 3]).collect();
        let nqual: Vec<u8> = (0..28).map(|k| 18 + ((i + k * 2) % 20) as u8).collect();
        normal_recs.push(
            RecordBuf::builder()
                .set_name(format!("n_{i:02}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(npos).unwrap())
                .set_mapping_quality(MappingQuality::new(50).unwrap())
                .set_cigar([Op::new(Kind::Match, 28)].into_iter().collect())
                .set_sequence(Sequence::from(nseq))
                .set_quality_scores(QualityScores::from(nqual))
                .build(),
        );
    }

    let fix_t = TempBamFixture::create(&header, &tumor_recs, true)?;
    let fix_n = TempBamFixture::create(&header, &normal_recs, true)?;
    let cfg_plan = PlanConfig::default()
        .with_target_chunk_bytes(512)
        .with_max_window_bp(250);

    let r_t = ParallelReader::builder(&fix_t.bam_path)
        .threads(4)
        .plan_config(cfg_plan)
        .build()?;
    let r_n = ParallelReader::builder(&fix_n.bam_path)
        .threads(4)
        .plan_config(cfg_plan)
        .build()?;

    let region: Region = "chr1:90-2000".parse().unwrap();

    for skip_empty in [true, false] {
        type SampleColSummary = (usize, usize, Vec<Option<u8>>, Vec<Indel>);
        let pile_cfg = PileupConfig::default()
            .with_min_base_quality(20)
            .with_skip_empty(skip_empty);

        // Reference per-position summaries from single-BAM `par_pileup`.
        let collect_single = |reader: &ParallelReader| -> io::Result<
            std::collections::BTreeMap<usize, SampleColSummary>,
        > {
            let map_vec = reader.pileup(&region).config(pile_cfg).filter_map(|col| {
                if col.is_empty() && skip_empty {
                    return Ok(None);
                }
                let bases: Vec<Option<u8>> = col.segments().map(|s| s.base()).collect();
                let indels: Vec<Indel> = col.segments().map(|s| s.indel()).collect();
                Ok(Some((
                    col.pos(),
                    (col.depth(), col.aligned_depth(), bases, indels),
                )))
            })?;
            Ok(map_vec.into_iter().collect())
        };

        let exp_t = collect_single(&r_t)?;
        let exp_n = collect_single(&r_n)?;

        let r_t2 = ParallelReader::builder(&fix_t.bam_path)
            .threads(4)
            .plan_config(cfg_plan)
            .build()?;
        let r_n2 = ParallelReader::builder(&fix_n.bam_path)
            .threads(4)
            .plan_config(cfg_plan)
            .build()?;
        let multi = MultiBamReader::new(vec![r_t2, r_n2])?;

        let wins = multi.par_pileup_windows(
            Some(std::slice::from_ref(&region)),
            pile_cfg,
            Vec::new,
            |acc, _task, mcol| {
                assert_eq!(mcol.reference_name(), b"chr1");
                assert_eq!(mcol.len(), 2);
                let st = mcol.sample(0);
                let sn = mcol.sample(1);
                assert_eq!(mcol.total_depth(), st.depth() + sn.depth());
                assert_eq!(
                    mcol.total_aligned_depth(),
                    st.aligned_depth() + sn.aligned_depth()
                );
                let tb: Vec<Option<u8>> = st.segments().map(|s| s.base()).collect();
                let ti: Vec<Indel> = st.segments().map(|s| s.indel()).collect();
                let nb: Vec<Option<u8>> = sn.segments().map(|s| s.base()).collect();
                let ni: Vec<Indel> = sn.segments().map(|s| s.indel()).collect();
                acc.push((
                    mcol.pos(),
                    (st.depth(), st.aligned_depth(), tb, ti),
                    (sn.depth(), sn.aligned_depth(), nb, ni),
                ));
                Ok(())
            },
        )?;

        let flat: Vec<_> = wins.into_iter().flatten().collect();
        for pair in flat.windows(2) {
            assert!(pair[0].0 < pair[1].0);
        }

        if !skip_empty {
            assert_eq!(flat.len(), 2000 - 90 + 1);
        }

        let mut actual_t = std::collections::BTreeMap::new();
        let mut actual_n = std::collections::BTreeMap::new();
        for (pos, ts, ns) in flat {
            if ts.0 > 0 || !skip_empty {
                actual_t.insert(pos, ts);
            }
            if ns.0 > 0 || !skip_empty {
                actual_n.insert(pos, ns);
            }
        }
        assert_eq!(actual_t, exp_t);
        assert_eq!(actual_n, exp_n);

        // Smoke-check `MultiBamReader::par_pileup` convenience wrapper.
        let m_count = AtomicUsize::new(0);
        multi.par_pileup(&region, pile_cfg, |_col| {
            m_count.fetch_add(1, Ordering::Relaxed);
            Ok(())
        })?;
        assert!(m_count.load(Ordering::Relaxed) > 0);
    }

    Ok(())
}

#[test]
fn test_unindexed_sync_cap_bounds_cut_count() {
    let default_target = 4 * 1024 * 1024u64;

    // Small BAM (298 MiB) preserves the requested 4 MiB chunk budget.
    let small_span = 298 * 1024 * 1024u64;
    assert_eq!(
        crate::sync::effective_unindexed_target(small_span, default_target),
        default_target
    );

    // Huge BAM (200 GiB) scales chunk size so unindexed cut count stays <= MAX_UNINDEXED_CHUNKS.
    let huge_span = 200 * 1024 * 1024 * 1024u64;
    let eff = crate::sync::effective_unindexed_target(huge_span, default_target);
    assert!(eff > default_target);
    assert!((huge_span.div_ceil(eff) as usize) <= crate::sync::MAX_UNINDEXED_CHUNKS);
}

#[test]
fn test_region_multi_chunk_sliding_window_hint_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";
    let mut records = Vec::new();
    for i in 0..1200usize {
        let pos = 100 + i * 120;
        let seq: Vec<u8> = (0..80).map(|k| bases[(i + k) & 3]).collect();
        let qual = vec![30u8; 80];
        records.push(
            RecordBuf::builder()
                .set_name(format!("mc_{i:04}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 80)].into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;
    let regions: Vec<Region> = (0..40)
        .map(|k| {
            let p = 500 + k * 3200;
            format!("chr1:{p}-{}", p + 120).parse().unwrap()
        })
        .collect();

    let par = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(256 * 1024)
                .with_merge_gap_bytes(64 * 1024),
        )
        .build()?;

    let par_hits: Vec<Vec<(usize, String)>> =
        par.par_fetch_regions(&regions, |_task, stream| {
            let mut out = Vec::new();
            stream.for_each_record(|orig_idx, rec| {
                out.push((orig_idx, rec.name().unwrap().to_string()));
                Ok(())
            })?;
            Ok(out)
        })?;
    let mut par_pairs: Vec<(usize, String)> = par_hits.into_iter().flatten().collect();
    par_pairs.sort();

    let mut stock = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
    let shdr = stock.read_header()?;
    let idx = bai::fs::read(&fix.bai_path)?;
    let mut exp_pairs = Vec::new();
    for (orig_idx, reg) in regions.iter().enumerate() {
        for res in stock.query(&shdr, &idx, reg)?.records() {
            let rec = res?;
            exp_pairs.push((orig_idx, rec.name().unwrap().to_string()));
        }
    }
    exp_pairs.sort();
    assert_eq!(par_pairs, exp_pairs);

    Ok(())
}
