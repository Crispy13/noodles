use std::{
    fs::{self, File},
    io::{self, Cursor},
    num::NonZero,
    path::{Path, PathBuf},
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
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
    ParallelWriter, PileupConfig, PlanConfig, PlanStats, Progress, RawRecord, ReadAt, RecordFilter,
    RecordRefExt, StreamReader, plan_regions_for_sites,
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
    make_synthetic_records_with_long_len(include_long_read, 140_000)
}

/// Like [`make_synthetic_records`], with a configurable length of the long multi-block read.
fn make_synthetic_records_with_long_len(
    include_long_read: bool,
    long_len: usize,
) -> Vec<RecordBuf> {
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
        let mut cols = vec![[0u32; 5]; 150_000];
        for res in r.query(&h, &idx, &reg)?.records() {
            let rec = res?;
            accumulate_record_pileup(&rec, 1, 150_000, &mut cols)?;
        }
        for (i, c) in cols.into_iter().enumerate() {
            dst[i] += c.iter().sum::<u32>();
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
    let (ref_id, start, end) = crate::planner::resolve_closed_region(&header, &huge)?
        .expect("region starts inside the contig");
    assert_eq!(ref_id, 0);
    assert_eq!(start.get(), 1);
    assert_eq!(end.get(), 200_000);

    let full = Region::new("chr1", ..);
    let (f_id, f_start, f_end) = crate::planner::resolve_closed_region(&header, &full)?
        .expect("region starts inside the contig");
    assert_eq!(f_id, 0);
    assert_eq!(f_start.get(), 1);
    assert_eq!(f_end.get(), 200_000);

    // A region that starts beyond the contig selects nothing (as in `noodles-bam` `query` and
    // `htslib` `fetch`); a reversed one stays an error wherever it lies.
    let at_end = Region::new(
        "chr1",
        Position::try_from(200_000).unwrap()..=Position::try_from(300_000).unwrap(),
    );
    assert!(crate::planner::resolve_closed_region(&header, &at_end)?.is_some());
    for (s0, e0) in [(200_001usize, 300_000usize), (999_999, 1_000_000)] {
        let beyond = Region::new(
            "chr1",
            Position::try_from(s0).unwrap()..=Position::try_from(e0).unwrap(),
        );
        assert!(crate::planner::resolve_closed_region(&header, &beyond)?.is_none());
    }
    let reversed_beyond = Region::new(
        "chr1",
        Position::try_from(300_000).unwrap()..=Position::try_from(250_000).unwrap(),
    );
    let err = crate::planner::resolve_closed_region(&header, &reversed_beyond).unwrap_err();
    assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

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

/// Independent re-implementation of htslib's `resolve_cigar2` indel rule (sam.c), for the oracle:
/// the indel attached to the last base of `ops[i]` (an `M`/`=`/`X`/`D`/`N` op), plus the number of
/// inserted query bases that follow it.
fn htslib_indel_after(ops: &[Op], i: usize) -> (Indel, usize) {
    if i + 1 >= ops.len() {
        return (Indel::None, 0);
    }
    let next = ops[i + 1];
    match next.kind() {
        Kind::Deletion if ops[i].kind() != Kind::Deletion => {
            let mut n = next.len();
            for o in &ops[i + 2..] {
                if o.kind() == Kind::Deletion {
                    n += o.len();
                } else {
                    break;
                }
            }
            (Indel::Deletion(n), 0)
        }
        Kind::Insertion => {
            let mut n = next.len();
            for o in &ops[i + 2..] {
                match o.kind() {
                    Kind::Insertion => n += o.len(),
                    Kind::Pad => {}
                    _ => break,
                }
            }
            (Indel::Insertion(n), n)
        }
        Kind::Pad if i + 2 < ops.len() => {
            let mut l3 = 0;
            for o in &ops[i + 2..] {
                match o.kind() {
                    Kind::Insertion => l3 += o.len(),
                    Kind::Deletion
                    | Kind::Match
                    | Kind::Skip
                    | Kind::SequenceMatch
                    | Kind::SequenceMismatch => break,
                    _ => {}
                }
            }
            if l3 > 0 {
                (Indel::Insertion(l3), l3)
            } else {
                (Indel::None, 0)
            }
        }
        _ => (Indel::None, 0),
    }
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
                            let (ind, n_ins) = htslib_indel_after(&ops, op_idx);
                            indel = ind;
                            let iq_start = qp + len;
                            if n_ins > 0 && iq_start + n_ins <= seq_bytes.len() {
                                inserted.extend_from_slice(&seq_bytes[iq_start..iq_start + n_ins]);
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
                        if k + 1 == len {
                            let (ind, n_ins) = htslib_indel_after(&ops, op_idx);
                            indel = ind;
                            if n_ins > 0 && qp + n_ins <= seq_bytes.len() {
                                inserted.extend_from_slice(&seq_bytes[qp..qp + n_ins]);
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

struct TestRng(u64);

impl TestRng {
    fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }

    fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x >> 12;
        x ^= x << 25;
        x ^= x >> 27;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D)
    }

    fn gen_range(&mut self, upper: usize) -> usize {
        if upper <= 1 {
            return 0;
        }
        (self.next_u64() as usize) % upper
    }
}

#[derive(Clone, Debug, Eq, PartialEq)]
struct OracleWindowCol {
    pos: usize,
    segments: Vec<OracleSegment>,
}

/// Column oracle for the htslib-exact window pileup: the kept set is what an htslib `bam_plp`
/// iterator keeps when fed `records` (one contig, start-sorted, already filtered) in order.
fn oracle_pileup_window(
    records: &[RecordBuf],
    win_start: usize,
    win_end: usize,
    config: PileupConfig,
) -> std::collections::BTreeMap<usize, Vec<OracleSegment>> {
    let kept = admission_suite::htslib_kept_flags(records, config.max_depth);
    oracle_pileup_window_impl(records, win_start, win_end, config, Some(&kept))
}

fn oracle_pileup_window_impl(
    records: &[RecordBuf],
    win_start: usize,
    win_end: usize,
    config: PileupConfig,
    kept: Option<&[bool]>,
) -> std::collections::BTreeMap<usize, Vec<OracleSegment>> {
    struct SimRead {
        align_start: usize,
        align_end: usize,
        per_pos: std::collections::BTreeMap<usize, OracleSegment>,
    }

    let mut prepared: Vec<SimRead> = Vec::new();
    for (rec_idx, rec) in records.iter().enumerate() {
        if kept.is_some_and(|k| !k[rec_idx]) {
            continue;
        }
        let Some(align_start) = rec.alignment_start().map(usize::from) else {
            continue;
        };
        if align_start > win_end {
            continue;
        }
        let ops: &[Op] = rec.cigar().as_ref();
        if ops.is_empty() {
            continue;
        }
        let span: usize = ops
            .iter()
            .filter_map(|op| match op.kind() {
                Kind::Match
                | Kind::SequenceMatch
                | Kind::SequenceMismatch
                | Kind::Deletion
                | Kind::Skip => Some(op.len()),
                _ => None,
            })
            .sum();
        if span == 0 {
            continue;
        }
        let align_end = align_start + span - 1;
        if align_end < win_start {
            continue;
        }
        let cols = build_oracle_columns(std::slice::from_ref(rec), win_start, win_end);
        let mut per_pos = std::collections::BTreeMap::new();
        for (p, mut segs) in cols {
            if let Some(s) = segs.pop() {
                per_pos.insert(p, s);
            }
        }
        prepared.push(SimRead {
            align_start,
            align_end,
            per_pos,
        });
    }

    let mut out = std::collections::BTreeMap::new();
    let mut active: Vec<SimRead> = Vec::new();
    let mut next_idx = 0usize;

    for pos in win_start..=win_end {
        active.retain(|r| r.align_end >= pos);
        while next_idx < prepared.len() && prepared[next_idx].align_start <= pos {
            let candidate = &prepared[next_idx];
            let already_expired = candidate.align_end < pos;
            if !already_expired && (kept.is_some() || active.len() < config.max_depth) {
                // Move out via index lookup (`prepared` stays monotonic).
                active.push(SimRead {
                    align_start: candidate.align_start,
                    align_end: candidate.align_end,
                    per_pos: candidate.per_pos.clone(),
                });
            }
            next_idx += 1;
        }

        let mut segs = Vec::new();
        for r in &active {
            if let Some(seg) = r.per_pos.get(&pos) {
                if !seg.is_del
                    && !seg.is_refskip
                    && config.min_base_quality > 0
                    && seg.qual.is_some_and(|q| q < config.min_base_quality)
                {
                    continue;
                }
                segs.push(seg.clone());
            }
        }

        if !segs.is_empty() || !config.skip_empty {
            out.insert(pos, segs);
        }
    }

    out
}

fn collect_col_segments(col: &crate::PileupColumn<'_>) -> Vec<OracleSegment> {
    col.segments()
        .map(|s| {
            let mut ins = Vec::new();
            let _ = s.write_inserted_bases(&mut ins);
            OracleSegment {
                name: s.record().name().unwrap().to_string(),
                qpos: s.query_pos(),
                base: s.base(),
                qual: s.qual(),
                is_del: s.is_del(),
                is_refskip: s.is_refskip(),
                is_head: s.is_head(),
                is_tail: s.is_tail(),
                indel: s.indel(),
                inserted: ins,
            }
        })
        .collect()
}

fn build_random_read(
    rng: &mut TestRng,
    name: &str,
    ref_id: Option<usize>,
    align_start: Option<Position>,
    mate_ref_id: Option<usize>,
    mate_pos: Option<Position>,
    contig_len: usize,
) -> io::Result<RecordBuf> {
    const BASES: [u8; 5] = *b"ACGTN";
    let mut b = RecordBuf::builder().set_name(name);

    let mut flags = Flags::default();
    if ref_id.is_none() || align_start.is_none() {
        flags |= Flags::UNMAPPED;
    } else if rng.gen_range(8) == 0 {
        flags |= Flags::DUPLICATE;
    }
    if rng.gen_range(10) == 0 {
        flags |= Flags::SECONDARY;
    }
    if rng.gen_range(12) == 0 {
        flags |= Flags::QC_FAIL;
    }
    if rng.gen_range(3) == 0 {
        flags |= Flags::REVERSE_COMPLEMENTED;
    }
    if rng.gen_range(4) == 0 {
        flags |= Flags::PROPERLY_SEGMENTED;
    }
    b = b.set_flags(flags);

    if let Some(tid) = ref_id {
        b = b.set_reference_sequence_id(tid);
    }
    if let Some(pos) = align_start {
        b = b.set_alignment_start(pos);
        if !flags.is_unmapped() {
            let max_span = contig_len.saturating_sub(pos.get()) + 1;
            let mut ops = Vec::new();
            let mut rem_span = rng.gen_range(max_span.clamp(1, 48)) + 1;
            rem_span = rem_span.min(max_span);
            let mut qlen = 0usize;

            if rng.gen_range(5) == 0 {
                let h = rng.gen_range(4) + 1;
                ops.push(Op::new(Kind::HardClip, h));
            }
            if rng.gen_range(5) == 0 {
                let s = rng.gen_range(4) + 1;
                ops.push(Op::new(Kind::SoftClip, s));
                qlen += s;
            }
            let lead_m = rem_span.min(rng.gen_range(8) + 1);
            let m_kind =
                [Kind::Match, Kind::SequenceMatch, Kind::SequenceMismatch][rng.gen_range(3)];
            ops.push(Op::new(m_kind, lead_m));
            rem_span -= lead_m;
            qlen += lead_m;

            while rem_span > 0 {
                let choice = rng.gen_range(8);
                match choice {
                    0..=3 => {
                        let l = rem_span.min(rng.gen_range(7) + 1);
                        let k = [Kind::Match, Kind::SequenceMatch, Kind::SequenceMismatch]
                            [rng.gen_range(3)];
                        ops.push(Op::new(k, l));
                        rem_span -= l;
                        qlen += l;
                    }
                    4 => {
                        let ins = rng.gen_range(4) + 1;
                        ops.push(Op::new(Kind::Insertion, ins));
                        qlen += ins;
                    }
                    5 => {
                        let del = rem_span.min(rng.gen_range(4) + 1);
                        ops.push(Op::new(Kind::Deletion, del));
                        rem_span -= del;
                    }
                    6 => {
                        let skip = rem_span.min(rng.gen_range(5) + 1);
                        ops.push(Op::new(Kind::Skip, skip));
                        rem_span -= skip;
                    }
                    _ => {
                        let pad = rng.gen_range(3) + 1;
                        ops.push(Op::new(Kind::Pad, pad));
                    }
                }
            }
            if rng.gen_range(6) == 0 {
                let s = rng.gen_range(3) + 1;
                ops.push(Op::new(Kind::SoftClip, s));
                qlen += s;
            }
            if rng.gen_range(6) == 0 {
                let h = rng.gen_range(3) + 1;
                ops.push(Op::new(Kind::HardClip, h));
            }
            // Guarantee an interior alignment ends with or stays valid for seq len:
            let empty_seq = rng.gen_range(9) == 0;
            let seq = if empty_seq {
                Vec::new()
            } else {
                (0..qlen)
                    .map(|_| BASES[rng.gen_range(BASES.len())])
                    .collect()
            };
            let quals = if empty_seq || rng.gen_range(7) == 0 {
                Vec::new()
            } else {
                (0..qlen).map(|_| rng.gen_range(42) as u8).collect()
            };
            b = b
                .set_cigar(ops.into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(quals));
        }
    }

    if let Some(q) = MappingQuality::new((rng.gen_range(65) as u8).min(60))
        && rng.gen_range(8) != 0
    {
        b = b.set_mapping_quality(q);
    }
    if let (Some(mt), Some(mp)) = (mate_ref_id, mate_pos) {
        b = b
            .set_mate_reference_sequence_id(mt)
            .set_mate_alignment_start(mp)
            .set_template_length((rng.gen_range(500) as i32) - 250);
    }
    if rng.gen_range(2) == 0 {
        let mut data = Data::default();
        data.insert(Tag::EDIT_DISTANCE, Value::Int32(rng.gen_range(6) as i32));
        b = b.set_data(data);
    }

    Ok(b.build())
}

#[test]
fn test_pileup_max_depth_prunes_expired_reads_before_dropping_new_reads() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let seq5 = Sequence::from(b"ACGTA".to_vec());
    let quals5 = QualityScores::from(vec![30; 5]);

    // Exactly 3 reads ending at position 10, immediately followed by 3 reads starting at pos 11.
    // `old1..3` end at 10 and `new1..3` start at 11: whether the old reads still count when
    // `new2`/`new3` are admitted decides how many of the new reads are kept.
    let records = vec![
        RecordBuf::builder()
            .set_name("old1")
            .set_reference_sequence_id(0)
            .set_flags(Flags::default())
            .set_alignment_start(Position::try_from(6).unwrap())
            .set_cigar([Op::new(Kind::Match, 5)].into_iter().collect())
            .set_sequence(seq5.clone())
            .set_quality_scores(quals5.clone())
            .build(),
        RecordBuf::builder()
            .set_name("old2")
            .set_reference_sequence_id(0)
            .set_flags(Flags::default())
            .set_alignment_start(Position::try_from(6).unwrap())
            .set_cigar([Op::new(Kind::Match, 5)].into_iter().collect())
            .set_sequence(seq5.clone())
            .set_quality_scores(quals5.clone())
            .build(),
        RecordBuf::builder()
            .set_name("old3")
            .set_reference_sequence_id(0)
            .set_flags(Flags::default())
            .set_alignment_start(Position::try_from(6).unwrap())
            .set_cigar([Op::new(Kind::Match, 5)].into_iter().collect())
            .set_sequence(seq5.clone())
            .set_quality_scores(quals5.clone())
            .build(),
        RecordBuf::builder()
            .set_name("new1")
            .set_reference_sequence_id(0)
            .set_flags(Flags::default())
            .set_alignment_start(Position::try_from(11).unwrap())
            .set_cigar([Op::new(Kind::Match, 5)].into_iter().collect())
            .set_sequence(seq5.clone())
            .set_quality_scores(quals5.clone())
            .build(),
        RecordBuf::builder()
            .set_name("new2")
            .set_reference_sequence_id(0)
            .set_flags(Flags::default())
            .set_alignment_start(Position::try_from(11).unwrap())
            .set_cigar([Op::new(Kind::Match, 5)].into_iter().collect())
            .set_sequence(seq5.clone())
            .set_quality_scores(quals5.clone())
            .build(),
        RecordBuf::builder()
            .set_name("new3")
            .set_reference_sequence_id(0)
            .set_flags(Flags::default())
            .set_alignment_start(Position::try_from(11).unwrap())
            .set_cigar([Op::new(Kind::Match, 5)].into_iter().collect())
            .set_sequence(seq5)
            .set_quality_scores(quals5)
            .build(),
    ];

    let fix = TempBamFixture::create(&header, &records, true)?;
    let par = ParallelReader::from_path(&fix.bam_path)?;
    let reg: Region = "chr1:1-25".parse().unwrap();

    // Single-BAM pileup follows htslib exactly (`PileupConfig::max_depth` docs): a read at the
    // same start as the previous kept read is dropped iff `max_depth` kept reads still reach that
    // start. `old1..3` end at 10, i.e. their last base is `11 - 1`, so they still count when
    // `new2`/`new3` are admitted at 11 (count 3 >= 3): only `new1` (first read at its start) is
    // kept. The pre-htslib engine pruned expired reads and kept three.
    let single_depths: Vec<(usize, usize)> = par
        .pileup(&reg)
        .max_depth(3)
        .map(|col| Ok((col.pos(), col.depth())))?;
    let expected: Vec<(usize, usize)> = (6..=10)
        .map(|p| (p, 3))
        .chain((11..=15).map(|p| (p, 1)))
        .collect();
    assert_eq!(single_depths, expected);

    // MultiBamReader follows htslib per sample as well: both samples see the single-BAM result.
    let fix2 = TempBamFixture::create(&header, &records, true)?;
    let r1 = ParallelReader::from_path(&fix.bam_path)?;
    let r2 = ParallelReader::from_path(&fix2.bam_path)?;
    let multi = MultiBamReader::new(vec![r1, r2])?;
    let cfg = PileupConfig::default().with_max_depth(3);
    let per_win = multi.par_pileup_windows(
        Some(std::slice::from_ref(&reg)),
        cfg,
        Vec::new,
        |acc, _task, col| {
            acc.push((col.pos(), col.sample(0).depth(), col.sample(1).depth()));
            Ok(())
        },
    )?;
    let multi_depths: Vec<(usize, usize, usize)> = per_win.into_iter().flatten().collect();
    let expected_multi: Vec<(usize, usize, usize)> =
        expected.iter().map(|&(p, d)| (p, d, d)).collect();
    assert_eq!(multi_depths, expected_multi);

    Ok(())
}

#[test]
fn test_oracle_whole_file_and_unindexed_parity() -> io::Result<()> {
    let mut rng = TestRng::new(0xA1B2_C3D4_E5F6_0708);
    let contig_lens = [5_000usize, 3_000usize];
    let header = sam::Header::builder()
        .set_header(
            Map::<SamHeaderRecord>::builder()
                .insert(SORT_ORDER, COORDINATE)
                .build()
                .unwrap(),
        )
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_lens[0]).unwrap()),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(NonZero::new(contig_lens[1]).unwrap()),
        )
        .build();

    for case in 0..8 {
        let mut records = Vec::with_capacity(260);
        for idx in 0..260 {
            let unmapped = rng.gen_range(12) == 0;
            let tid = if unmapped {
                None
            } else {
                Some(rng.gen_range(2))
            };
            let pos =
                tid.and_then(|t| Position::try_from(rng.gen_range(contig_lens[t] - 64) + 1).ok());
            records.push(build_random_read(
                &mut rng,
                &format!("r_{case}_{idx}"),
                tid,
                pos,
                tid,
                pos,
                tid.map(|t| contig_lens[t]).unwrap_or(5_000),
            )?);
        }
        let sorted = case % 2 == 0;
        if sorted {
            records.sort_by_key(|r| {
                (
                    r.reference_sequence_id().unwrap_or(usize::MAX),
                    r.alignment_start().map(usize::from).unwrap_or(usize::MAX),
                )
            });
        }

        let fix = TempBamFixture::create(&header, &records, sorted)?;
        let expected_all: Vec<String> = records
            .iter()
            .map(|r| r.name().unwrap().to_string())
            .collect();

        let filter = if case % 3 == 0 {
            RecordFilter::mapped_primary().min_mapq(10)
        } else if case % 3 == 1 {
            RecordFilter::all().abs_tlen_range(20, 200)
        } else {
            RecordFilter::all()
        };
        let expected_filtered: Vec<String> = records
            .iter()
            .filter(|r| {
                filter.matches_decoded(
                    r.flags(),
                    r.mapping_quality(),
                    r.reference_sequence_id(),
                    r.sequence().as_ref().len(),
                    r.template_length(),
                )
            })
            .map(|r| r.name().unwrap().to_string())
            .collect();

        let target_bytes = [128u64, 512, 1024, 2048][case % 4];
        let verify_crc = case % 2 == 0;
        let io_mode = if cfg!(unix) && case % 4 == 3 {
            IoMode::Mmap
        } else {
            IoMode::Pread
        };

        let par = ParallelReader::builder(&fix.bam_path)
            .threads(4)
            .io_mode(io_mode)
            .verify_crc(verify_crc)
            .allow_unindexed(true)
            .ignore_index(!sorted || case % 3 == 2)
            .filter(filter)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(target_bytes))
            .build()?;

        let got_names =
            par.par_filter_map_records(|rec| Ok(Some(rec.name().unwrap().to_string())))?;
        assert_eq!(got_names, expected_filtered, "case {case} filter parity");

        // Ordered streaming with all-filter + mid-block unindexed split test on `header_end..eof`.
        let par_all = ParallelReader::builder(&fix.bam_path)
            .threads(4)
            .verify_crc(verify_crc)
            .allow_unindexed(true)
            .ignore_index(!sorted)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(128))
            .build()?;
        let mut ordered = Vec::new();
        par_all.par_chunks_ordered(
            2,
            Vec::new,
            |buf, stream| {
                buf.clear();
                stream.for_each_record(|rec| {
                    buf.push(rec.name().unwrap().to_string());
                    Ok(())
                })?;
                Ok(buf.clone())
            },
            |_idx, batch| {
                ordered.extend(batch);
                Ok(())
            },
        )?;
        assert_eq!(ordered, expected_all, "case {case} ordered parity");
    }

    Ok(())
}

#[test]
fn test_oracle_region_query_and_coalesced_bed_parity() -> io::Result<()> {
    let mut rng = TestRng::new(0x1357_2468_9ABC_DEF0);
    let contig_lens = [4_000usize, 3_000usize];
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_lens[0]).unwrap()),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(NonZero::new(contig_lens[1]).unwrap()),
        )
        .build();

    let mut records = Vec::new();
    for idx in 0..320 {
        let tid = rng.gen_range(2);
        let pos = Position::try_from(rng.gen_range(contig_lens[tid] - 60) + 1).unwrap();
        records.push(build_random_read(
            &mut rng,
            &format!("bed_{idx}"),
            Some(tid),
            Some(pos),
            None,
            None,
            contig_lens[tid],
        )?);
    }
    records.sort_by_key(|r| {
        (
            r.reference_sequence_id().unwrap_or(usize::MAX),
            r.alignment_start().map(usize::from).unwrap_or(usize::MAX),
        )
    });

    let fix = TempBamFixture::create(&header, &records, true)?;
    let mut regions = Vec::new();
    for i in 0..24 {
        let chrom = if i % 3 == 2 { "chr2" } else { "chr1" };
        let max_len = if i % 3 == 2 {
            contig_lens[1]
        } else {
            contig_lens[0]
        };
        let a = rng.gen_range(max_len - 120) + 1;
        let b = (a + rng.gen_range(300) + 1).min(max_len);
        regions.push(format!("{chrom}:{a}-{b}").parse::<Region>().unwrap());
    }

    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(256)
                .with_merge_gap_bytes(128),
        )
        .build()?;
    let mut actual: Vec<(usize, String)> = par
        .par_fetch_regions(&regions, |_task, stream| {
            let mut v = Vec::new();
            stream.for_each_record(|orig_idx, rec| {
                v.push((orig_idx, rec.name().unwrap().to_string()));
                Ok(())
            })?;
            Ok(v)
        })?
        .into_iter()
        .flatten()
        .collect();
    actual.sort();

    let mut stock = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
    let shdr = stock.read_header()?;
    let idx = bai::fs::read(&fix.bai_path)?;
    let mut expected = Vec::new();
    for (orig_idx, reg) in regions.iter().enumerate() {
        for res in stock.query(&shdr, &idx, reg)?.records() {
            let rec = res?;
            expected.push((orig_idx, rec.name().unwrap().to_string()));
        }
    }
    expected.sort();
    assert_eq!(actual, expected);

    Ok(())
}

#[test]
fn test_oracle_par_depth_and_windows_parity() -> io::Result<()> {
    let mut rng = TestRng::new(0xCAFE_BABE_1234_5678);
    let contig_len = 6_000usize;
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        )
        .build();

    let mut records = Vec::new();
    for idx in 0..240 {
        let pos = Position::try_from(rng.gen_range(contig_len - 100) + 1).unwrap();
        records.push(build_random_read(
            &mut rng,
            &format!("d_{idx}"),
            Some(0),
            Some(pos),
            None,
            None,
            contig_len,
        )?);
    }
    records.sort_by_key(|r| r.alignment_start().map(usize::from).unwrap_or(usize::MAX));

    let fix = TempBamFixture::create(&header, &records, true)?;
    let region: Region = "chr1:100-5900".parse().unwrap();
    let filter = RecordFilter::mapped_primary();

    for max_win in [None, Some(41usize), Some(300usize)] {
        let mut pcfg = PlanConfig::default()
            .with_target_chunk_bytes(256)
            .with_halo_bp(64);
        if let Some(m) = max_win {
            pcfg = pcfg.with_max_window_bp(m);
        }
        let par = ParallelReader::builder(&fix.bam_path)
            .threads(4)
            .filter(filter)
            .plan_config(pcfg)
            .build()?;

        let actual = par.par_depth(&region)?;
        let expected: Vec<u32> = (100usize..=5900)
            .map(|p| {
                let mut d = 0u32;
                for r in &records {
                    if !filter.matches_decoded(
                        r.flags(),
                        r.mapping_quality(),
                        r.reference_sequence_id(),
                        r.sequence().as_ref().len(),
                        r.template_length(),
                    ) {
                        continue;
                    }
                    let Some(s) = r.alignment_start().map(usize::from) else {
                        continue;
                    };
                    let mut rp = s;
                    for op in r.cigar().as_ref() {
                        match op.kind() {
                            Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                                if p >= rp && p < rp + op.len() {
                                    d += 1;
                                }
                                rp += op.len();
                            }
                            Kind::Deletion | Kind::Skip => rp += op.len(),
                            _ => {}
                        }
                    }
                }
                d
            })
            .collect();
        assert_eq!(
            actual, expected,
            "par_depth mismatch for max_win={max_win:?}"
        );
    }

    Ok(())
}

#[test]
fn test_oracle_single_bam_pileup_parity() -> io::Result<()> {
    let mut rng = TestRng::new(0xDEAD_BEEF_9988_7766);
    let contig_len = 800usize;
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        )
        .build();

    for trial in 0..30 {
        let mut records = Vec::new();
        for idx in 0..90 {
            let pos = Position::try_from(rng.gen_range(contig_len - 70) + 1).unwrap();
            records.push(build_random_read(
                &mut rng,
                &format!("p_{trial}_{idx}"),
                Some(0),
                Some(pos),
                None,
                None,
                contig_len,
            )?);
        }
        records.sort_by_key(|r| r.alignment_start().map(usize::from).unwrap_or(usize::MAX));

        let fix = TempBamFixture::create(&header, &records, true)?;
        let max_depth = [1usize, 2, 3, 5, 10_000][trial % 5];
        let min_bq = [0u8, 15, 30][trial % 3];
        let skip_empty = trial % 2 == 0;
        let max_window_bp = if trial % 4 == 0 { Some(17) } else { None };
        let filter = if trial % 3 == 0 {
            RecordFilter::mapped_primary()
        } else {
            RecordFilter::all()
        };

        let mut pcfg = PlanConfig::default()
            .with_target_chunk_bytes(128)
            .with_halo_bp(64);
        if let Some(m) = max_window_bp {
            pcfg = pcfg.with_max_window_bp(m);
        }
        let cfg = PileupConfig::default()
            .with_max_depth(max_depth)
            .with_min_base_quality(min_bq)
            .with_skip_empty(skip_empty);

        let par = ParallelReader::builder(&fix.bam_path)
            .threads(4)
            .filter(filter)
            .plan_config(pcfg)
            .pileup_config(cfg)
            .build()?;

        let region: Region = "chr1:1-800".parse().unwrap();
        let filtered_records: Vec<RecordBuf> = records
            .iter()
            .filter(|r| {
                filter.matches_decoded(
                    r.flags(),
                    r.mapping_quality(),
                    r.reference_sequence_id(),
                    r.sequence().as_ref().len(),
                    r.template_length(),
                )
            })
            .cloned()
            .collect();

        // Check per-window oracle parity across arbitrary window cuts and small max_depth.
        let win_cols = par.par_pileup_windows(
            Some(std::slice::from_ref(&region)),
            cfg,
            || (usize::MAX, 0usize, Vec::<OracleWindowCol>::new()),
            |(ws, we, cols), task, col| {
                let (s, e) = task.emit_range();
                *ws = s;
                *we = e;
                cols.push(OracleWindowCol {
                    pos: col.pos(),
                    segments: collect_col_segments(&col),
                });
                Ok(())
            },
        )?;

        for (ws, we, got_cols) in &win_cols {
            if *ws == usize::MAX {
                assert!(got_cols.is_empty());
                continue;
            }
            let exp_map = oracle_pileup_window(&filtered_records, *ws, *we, cfg);
            let exp_cols: Vec<OracleWindowCol> = exp_map
                .into_iter()
                .map(|(pos, segments)| OracleWindowCol { pos, segments })
                .collect();
            assert_eq!(
                got_cols, &exp_cols,
                "trial {trial} window {ws}..={we} mismatch"
            );
        }
    }

    Ok(())
}

#[test]
fn test_oracle_multi_bam_mpileup_parity() -> io::Result<()> {
    let mut rng = TestRng::new(0x0102_0304_0506_0708);
    let contig_len = 500usize;
    let header_all = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        )
        .build();
    let header_chr1_only = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        )
        .build();

    for trial in 0..8 {
        let mut recs0 = Vec::new();
        let mut recs1 = Vec::new();
        let mut recs2 = Vec::new();
        for idx in 0..60 {
            let p0 = Position::try_from(rng.gen_range(contig_len - 50) + 1).unwrap();
            let p1 = Position::try_from(rng.gen_range(contig_len - 50) + 1).unwrap();
            let p2 = Position::try_from(rng.gen_range(contig_len - 50) + 1).unwrap();
            recs0.push(build_random_read(
                &mut rng,
                &format!("s0_{idx}"),
                Some(0),
                Some(p0),
                None,
                None,
                contig_len,
            )?);
            recs1.push(build_random_read(
                &mut rng,
                &format!("s1_{idx}"),
                Some(0),
                Some(p1),
                None,
                None,
                contig_len,
            )?);
            recs2.push(build_random_read(
                &mut rng,
                &format!("s2_{idx}"),
                Some(0),
                Some(p2),
                None,
                None,
                contig_len,
            )?);
        }
        for r in [&mut recs0, &mut recs1, &mut recs2] {
            r.sort_by_key(|rec| rec.alignment_start().map(usize::from).unwrap_or(usize::MAX));
        }

        let fix0 = TempBamFixture::create(&header_all, &recs0, true)?;
        let fix1 = TempBamFixture::create(&header_chr1_only, &recs1, true)?;
        let fix2 = TempBamFixture::create(&header_all, &recs2, true)?;

        let pcfg = PlanConfig::default()
            .with_target_chunk_bytes(128)
            .with_halo_bp(64)
            .with_max_window_bp(23);
        let cfg = PileupConfig::default()
            .with_max_depth([1, 2, 3, 100][trial % 4])
            .with_min_base_quality([0, 18][trial % 2])
            .with_skip_empty(trial % 2 == 0);

        let r0 = ParallelReader::builder(&fix0.bam_path)
            .threads(3)
            .plan_config(pcfg)
            .build()?;
        let r1 = ParallelReader::builder(&fix1.bam_path)
            .threads(3)
            .plan_config(pcfg)
            .build()?;
        let r2 = ParallelReader::builder(&fix2.bam_path)
            .threads(3)
            .plan_config(pcfg)
            .build()?;
        let multi = MultiBamReader::new(vec![r0, r1, r2])?;

        let region: Region = "chr1:1-500".parse().unwrap();
        let got_wins = multi.par_pileup_windows(
            Some(std::slice::from_ref(&region)),
            cfg,
            || {
                (
                    usize::MAX,
                    0usize,
                    Vec::<(usize, [Vec<OracleSegment>; 3])>::new(),
                )
            },
            |(ws, we, cols), task, col| {
                let (s, e) = task.emit_range();
                *ws = s;
                *we = e;
                let s0 = collect_col_segments(&col.sample(0));
                let s1 = collect_col_segments(&col.sample(1));
                let s2 = collect_col_segments(&col.sample(2));
                assert_eq!(col.total_depth(), s0.len() + s1.len() + s2.len());
                cols.push((col.pos(), [s0, s1, s2]));
                Ok(())
            },
        )?;

        for (ws, we, cols) in got_wins {
            if ws == usize::MAX {
                assert!(cols.is_empty());
                continue;
            }
            let m0 = oracle_pileup_window(&recs0, ws, we, cfg);
            let m1 = oracle_pileup_window(&recs1, ws, we, cfg);
            let m2 = oracle_pileup_window(&recs2, ws, we, cfg);
            let mut expected = Vec::new();
            for p in ws..=we {
                let s0 = m0.get(&p).cloned().unwrap_or_default();
                let s1 = m1.get(&p).cloned().unwrap_or_default();
                let s2 = m2.get(&p).cloned().unwrap_or_default();
                if !s0.is_empty() || !s1.is_empty() || !s2.is_empty() || !cfg.skip_empty {
                    expected.push((p, [s0, s1, s2]));
                }
            }
            assert_eq!(
                cols, expected,
                "multi trial {trial} window {ws}..={we} mismatch"
            );
        }
    }

    Ok(())
}

#[test]
fn test_filter_corrupt_ref_id_rejected_and_early_cancel() -> io::Result<()> {
    // 34-byte raw BAM record with corrupt ref_id = -5 (bytes 0..4), unmapped pos = -1, l_read_name = 2.
    let mut bad_raw = [0u8; 34];
    bad_raw[0..4].copy_from_slice(&(-5i32).to_le_bytes());
    bad_raw[4..8].copy_from_slice(&(-1i32).to_le_bytes());
    bad_raw[8] = 2;
    bad_raw[9] = 0xFF;
    bad_raw[20..24].copy_from_slice(&(-1i32).to_le_bytes());
    bad_raw[24..28].copy_from_slice(&(-1i32).to_le_bytes());
    bad_raw[32] = b'*';
    bad_raw[33] = 0;

    let rec = noodles_bam::RecordRef::new(&bad_raw).unwrap();
    assert!(!RecordFilter::unplaced_unmapped().matches_record_ref(&rec));
    // Without a `ref_id` constraint the (invalid) tid is not inspected, exactly like the raw path.
    assert!(RecordFilter::all().matches_record_ref(&rec));
    assert!(RecordFilter::all().matches_raw_head(&bad_raw));
    assert!(!RecordFilter::all().only_ref_id(0).matches_record_ref(&rec));

    // Pre-cancelled reader short-circuits without doing window work.
    let header = make_coord_sorted_header();
    let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
    let cancel = CancelToken::new();
    cancel.cancel();
    let par = ParallelReader::builder(&fix.bam_path)
        .cancel_token(cancel)
        .build()?;
    let reg: Region = "chr1:1-500".parse().unwrap();
    // One zero per base of the region (`par_depth` docs: windows not computed are zero).
    let depth = par.par_depth(&reg)?;
    assert_eq!(depth.len(), 500);
    assert!(depth.iter().all(|&d| d == 0));
    assert!(
        par.par_windows(Some(std::slice::from_ref(&reg)), |_, _| Ok(()))
            .is_ok()
    );

    Ok(())
}

#[test]
fn test_oracle_par_pileup_sites_parity() -> io::Result<()> {
    let mut rng = TestRng::new(0xCAFE_BABE_1234_5678);
    let contig_len = 800usize;
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        )
        .build();

    for trial in 0..20 {
        let mut records = Vec::new();
        for idx in 0..90 {
            let pos = Position::try_from(rng.gen_range(contig_len - 70) + 1).unwrap();
            records.push(build_random_read(
                &mut rng,
                &format!("sp_{trial}_{idx}"),
                Some(0),
                Some(pos),
                None,
                None,
                contig_len,
            )?);
        }
        records.sort_by_key(|r| r.alignment_start().map(usize::from).unwrap_or(usize::MAX));

        let fix = TempBamFixture::create(&header, &records, true)?;
        let min_bq = [0u8, 15, 30][trial % 3];
        let skip_empty = trial % 2 == 0;
        let filter = if trial % 3 == 0 {
            RecordFilter::mapped_primary()
        } else {
            RecordFilter::all()
        };

        // Generate clustered 1-bp sites + overlapping/duplicate short intervals.
        let mut site_regions = Vec::new();
        let mut site_specs: Vec<pileup_admission_windows::Spec> = Vec::new();
        let mut target_mask = vec![false; contig_len + 1];
        for _ in 0..25 {
            let a = rng.gen_range(contig_len - 20) + 1;
            for off in [0usize, 2, 7] {
                let p = (a + off).min(contig_len);
                let pos = Position::try_from(p).unwrap();
                site_regions.push(Region::new("chr1", pos..=pos));
                site_specs.push(pileup_admission_windows::Spec::new(0, p, p));
                target_mask[p] = true;
            }
            if trial % 4 == 0 {
                let b = (a + 5).min(contig_len);
                let p1 = Position::try_from(a).unwrap();
                let p2 = Position::try_from(b).unwrap();
                site_regions.push(Region::new("chr1", p1..=p2));
                site_specs.push(pileup_admission_windows::Spec::new(0, a, b));
                for flag in &mut target_mask[a..=b] {
                    *flag = true;
                }
            }
        }

        let pcfg = PlanConfig::default()
            .with_target_chunk_bytes([64, 128, 256][trial % 3])
            .with_merge_gap_bytes([0, 64, 1024][trial % 3]);
        let cfg = PileupConfig::default()
            .with_max_depth(10_000)
            .with_min_base_quality(min_bq)
            .with_skip_empty(skip_empty);

        let par = ParallelReader::builder(&fix.bam_path)
            .threads(4)
            .filter(filter)
            .plan_config(pcfg)
            .build()?;

        let filtered_records: Vec<RecordBuf> = records
            .iter()
            .filter(|r| {
                filter.matches_decoded(
                    r.flags(),
                    r.mapping_quality(),
                    r.reference_sequence_id(),
                    r.sequence().as_ref().len(),
                    r.template_length(),
                )
            })
            .cloned()
            .collect();

        // Default-ish depth and tight `max_depth` caps: one htslib `fetch` + `bam_plp` per merged
        // site (overlapping or identical sites are one fetch, touching ones are separate), over
        // the reads the fetch returns, restricted to the site's positions.
        let fetches = depth_per_region::merge_fetches(&site_specs);
        for cfg in [
            cfg,
            cfg.with_max_depth([1, 2, 3][trial % 3]),
            cfg.with_max_depth(0),
        ] {
            let parts = par.par_pileup_sites(&site_regions, cfg, Vec::new, |acc, col| {
                assert!(
                    target_mask[col.pos()],
                    "par_pileup_sites emitted non-target pos {}",
                    col.pos()
                );
                acc.push(OracleWindowCol {
                    pos: col.pos(),
                    segments: collect_col_segments(&col),
                });
                Ok(())
            })?;
            let got: Vec<OracleWindowCol> = parts.into_iter().flatten().collect();
            for w in got.windows(2) {
                assert!(
                    w[0].pos < w[1].pos,
                    "duplicate or unsorted site {}",
                    w[0].pos
                );
            }

            let mut expected: Vec<OracleWindowCol> = Vec::new();
            for f in &fetches {
                let fetched = depth_per_region::fetched_records(&filtered_records, f);
                let exp_all = oracle_pileup_window(&fetched, f.start, f.end, cfg);
                for p in f.start..=f.end {
                    let segs = exp_all.get(&p).cloned().unwrap_or_default();
                    if !segs.is_empty() || !skip_empty {
                        expected.push(OracleWindowCol {
                            pos: p,
                            segments: segs,
                        });
                    }
                }
            }
            assert_eq!(
                got, expected,
                "par_pileup_sites trial {trial} max_depth {} mismatch",
                cfg.max_depth
            );
        }
    }

    Ok(())
}

#[test]
fn test_block_stream_32k_seek_handles_large_bgzf_blocks() -> io::Result<()> {
    let mut rng = TestRng::new(0x5544_3322_1100_9988);
    let contig_len = 100_000usize;
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        )
        .build();

    // High-entropy sequence + quality ensures BGZF blocks exceed 32 KiB compressed (~45 KiB).
    let read_len = 500usize;
    let mut records = Vec::new();
    for i in 0..160usize {
        let mut seq = Vec::with_capacity(read_len);
        let mut qual = Vec::with_capacity(read_len);
        for _ in 0..read_len {
            seq.push(b"ACGT"[rng.gen_range(4)]);
            qual.push((rng.gen_range(40) + 2) as u8);
        }
        records.push(
            RecordBuf::builder()
                .set_name(format!("r_{i}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(i * 100 + 1).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, read_len)].into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;
    let par = ParallelReader::builder(&fix.bam_path).threads(2).build()?;
    let idx = par.index().unwrap();
    let chunks = noodles_csi::BinningIndex::query(
        idx,
        0,
        (Position::try_from(5000).unwrap()..=Position::try_from(5000).unwrap()).into(),
    )?;
    assert!(!chunks.is_empty());

    let mut stream = par.make_worker_stream(None)?;
    let mut seen = 0usize;
    for c in &chunks {
        // Force initial read-ahead <= 32 KiB even when the BGZF member exceeds 32 KiB compressed.
        let tiny_hint = c.start().compressed().saturating_add(1024);
        stream.stream_raw_while_with_hint(c.start(), c.end(), tiny_hint, |_, _| {
            seen += 1;
            Ok(true)
        })?;
    }
    assert!(seen > 0);
    Ok(())
}

#[test]
fn test_pooled_streams_reuse_and_plan_regions_adds_no_bytes() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, true)?;

    // Cluster multiple 1-bp sites inside the same 16 kb bin with tiny `target_chunk_bytes = 64`:
    // `adds_no_bytes` must coalesce sites sharing the same compressed span instead of splitting 1-per-site.
    let sites: Vec<Region> = [100usize, 103, 115, 200, 250, 300]
        .into_iter()
        .map(|p| {
            let pos = Position::try_from(p).unwrap();
            Region::new("chr1", pos..=pos)
        })
        .collect();
    let tasks = crate::plan_regions(
        &header,
        crate::discover_associated_index(&fix.bam_path)?
            .as_ref()
            .unwrap(),
        &sites,
        PlanConfig::default().with_target_chunk_bytes(64),
    )?;
    assert_eq!(tasks.len(), 1);
    assert_eq!(tasks[0].targets.len(), sites.len());

    // Simulate an error in one pooled call, then verify subsequent calls on the same ParallelReader
    // recover cleanly with identical results.
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(RecordFilter::mapped_primary())
        .plan_config(PlanConfig::default().with_target_chunk_bytes(128))
        .build()?;
    let reg: Region = "chr1:1-50000".parse().unwrap();
    let expected = par.par_depth(&reg)?;

    let err = par.par_fetch_regions(&sites, |_, _| -> io::Result<()> {
        Err(io::Error::other("simulated worker failure"))
    });
    assert!(err.is_err());

    let after_err = par.par_depth(&reg)?;
    assert_eq!(after_err, expected);

    let site_depths: Vec<(usize, usize)> = par
        .par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |acc, col| {
            acc.push((col.pos(), col.aligned_depth()));
            Ok(())
        })?
        .into_iter()
        .flatten()
        .collect();
    for (p, ad) in site_depths {
        assert_eq!(ad as u32, expected[p - 1]);
    }
    Ok(())
}

#[test]
fn test_query_index_fast_parity_bai_and_csi_with_placed_unmapped() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";
    let seq100: Vec<u8> = (0..100).map(|i| bases[i & 3]).collect();
    let qual100 = vec![30u8; 100];
    let seq_long: Vec<u8> = (0..40_000).map(|i| bases[i & 3]).collect();
    let qual_long = vec![32u8; 40_000];

    let mut records = Vec::new();
    // Long read spanning across the 16 kb and 32 kb boundaries populates higher parent bins.
    records.push(
        RecordBuf::builder()
            .set_name("parent_bin_spanner")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(15_000).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 40_000)].into_iter().collect())
            .set_sequence(Sequence::from(seq_long))
            .set_quality_scores(QualityScores::from(qual_long))
            .build(),
    );
    for (idx, pos) in [16_400usize, 33_000, 80_000, 140_000]
        .into_iter()
        .enumerate()
    {
        records.push(
            RecordBuf::builder()
                .set_name(format!("mapped_{idx}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
                .set_sequence(Sequence::from(seq100.clone()))
                .set_quality_scores(QualityScores::from(qual100.clone()))
                .build(),
        );
        if idx == 1 || idx == 2 {
            records.push(
                RecordBuf::builder()
                    .set_name(format!("placed_unmapped_{idx}"))
                    .set_flags(Flags::UNMAPPED)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(pos + 25).unwrap())
                    .build(),
            );
        }
    }
    records.sort_by_key(|r| r.alignment_start().map(usize::from).unwrap_or(usize::MAX));

    let fix_bai = TempBamFixture::create(&header, &records, true)?;
    let (fix_csi, _csi_path) = TempBamFixture::create_with_csi(&header, &records)?;

    let queries: Vec<Region> = vec![
        "chr1:16450-16450".parse().unwrap(),
        "chr1:33025-33025".parse().unwrap(),
        "chr1:80000-80120".parse().unwrap(),
        "chr1:50000-50500".parse().unwrap(),
        "chr1:1-200000".parse().unwrap(),
        "chr2:100-200".parse().unwrap(),
    ];

    for (label, path) in [("bai", &fix_bai.bam_path), ("csi", &fix_csi.bam_path)] {
        let par = ParallelReader::builder(path).threads(2).build()?;
        let index = par.index().unwrap();

        for exclude_unmapped in [false, true] {
            for q in &queries {
                let (ref_id, start, end) = crate::planner::resolve_closed_region(&header, q)?
                    .expect("region starts inside the contig");
                let slow_chunks =
                    noodles_csi::BinningIndex::query(index, ref_id, (start..=end).into())?;
                let fast_chunks =
                    crate::planner::query_index_fast(index, ref_id, start, end, exclude_unmapped)?;

                let collect_names = |chunks: &[Chunk]| -> io::Result<Vec<String>> {
                    let mut stream = par.make_worker_stream(None)?;
                    if exclude_unmapped {
                        stream.set_filter(RecordFilter::mapped_primary());
                    }
                    let mut out = Vec::new();
                    for &c in chunks {
                        stream.stream_raw_while(c.start(), c.end(), |_, rec| {
                            if exclude_unmapped && rec.flags().is_unmapped() {
                                return Ok(true);
                            }
                            if let Some(Ok(tid)) = rec.reference_sequence_id()
                                && tid == ref_id
                                && let Some(Ok(s)) = rec.alignment_start()
                            {
                                let e = rec.alignment_end_fast().transpose()?.unwrap_or(s);
                                if s <= end && e >= start {
                                    out.push(rec.name().unwrap().to_string());
                                }
                            }
                            Ok(true)
                        })?;
                    }
                    out.sort();
                    out.dedup();
                    Ok(out)
                };

                let slow_names = collect_names(&slow_chunks)?;
                let fast_names = collect_names(&fast_chunks)?;
                assert_eq!(
                    fast_names, slow_names,
                    "{label} exclude_unmapped={exclude_unmapped} query={q} parity mismatch"
                );
            }
        }

        // Verify `max_off` trims trailing chunks past `chr1:16450-16450` (later bins exist at 80000/140000).
        let (ref_id, s, e) = crate::planner::resolve_closed_region(&header, &queries[0])?
            .expect("region starts inside the contig");
        let slow_early = noodles_csi::BinningIndex::query(index, ref_id, (s..=e).into())?;
        let fast_early = crate::planner::query_index_fast(index, ref_id, s, e, true)?;
        let slow_end = slow_early
            .iter()
            .map(|c| c.end())
            .max()
            .unwrap_or(bgzf::VirtualPosition::MIN);
        let fast_end = fast_early
            .iter()
            .map(|c| c.end())
            .max()
            .unwrap_or(bgzf::VirtualPosition::MIN);
        assert!(
            fast_end <= slow_end,
            "{label}: fast_end {fast_end:?} > slow_end {slow_end:?}"
        );
    }

    Ok(())
}

#[test]
fn test_block_stream_4slot_lru_cache_and_next_raw_record_into() -> io::Result<()> {
    let mut rng = TestRng::new(0x1122_3344_5566_7788);
    let contig_len = 250_000usize;
    let header = sam::Header::builder()
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(contig_len).unwrap()),
        )
        .build();

    let read_len = 500usize;
    let mut records = Vec::new();
    for i in 0..800usize {
        let mut seq = Vec::with_capacity(read_len);
        let mut qual = Vec::with_capacity(read_len);
        for _ in 0..read_len {
            seq.push(b"ACGT"[rng.gen_range(4)]);
            qual.push((rng.gen_range(40) + 2) as u8);
        }
        records.push(
            RecordBuf::builder()
                .set_name(format!("lru_{i:04}"))
                .set_flags(if i % 5 == 0 {
                    Flags::DUPLICATE
                } else {
                    Flags::empty()
                })
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(i * 250 + 1).unwrap())
                .set_mapping_quality(MappingQuality::new(if i % 7 == 0 { 5 } else { 60 }).unwrap())
                .set_cigar([Op::new(Kind::Match, read_len)].into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;
    let progress = Progress::new();
    let filter = RecordFilter::mapped_primary().min_mapq(20);
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .filter(filter)
        .progress(progress.clone())
        .build()?;

    let mut vpos_per_block: Vec<(u64, bgzf::VirtualPosition)> = Vec::new();
    let eof_c = fs::metadata(&fix.bam_path)?.len();
    let eof_vpos = bgzf::VirtualPosition::new(eof_c, 0).unwrap();

    let mut block_starts: Vec<(u64, bgzf::VirtualPosition)> = Vec::new();
    let idx = par.index().unwrap();
    for c in crate::plan_whole_file(
        par.header_end(),
        eof_c,
        idx,
        PlanConfig::default().with_target_chunk_bytes(1),
    ) {
        let co = c.start.compressed();
        if !block_starts.iter().any(|&(seen, _)| seen == co) {
            block_starts.push((co, c.start));
        }
    }
    assert!(
        block_starts.len() >= 5,
        "expected >=5 BGZF blocks in fixture, got {}",
        block_starts.len()
    );
    vpos_per_block.extend_from_slice(&block_starts[..5]);

    let mut stream = par.make_worker_stream(None)?;

    let read_block_records =
        |s: &mut BlockStream, vp: bgzf::VirtualPosition| -> io::Result<Vec<Vec<u8>>> {
            let mut out = Vec::new();
            s.stream_raw_while_with_hint(vp, eof_vpos, vp.compressed() + 1024, |raw, _| {
                out.push(raw.to_vec());
                Ok(false)
            })?;
            Ok(out)
        };

    // Prime 4 cache slots `[b0, b1, b2, b3]` -> 4 block reads.
    let before = progress.snapshot();
    let ref0 = read_block_records(&mut stream, vpos_per_block[0].1)?;
    let ref1 = read_block_records(&mut stream, vpos_per_block[1].1)?;
    let _ref2 = read_block_records(&mut stream, vpos_per_block[2].1)?;
    let _ref3 = read_block_records(&mut stream, vpos_per_block[3].1)?;
    let after_four = progress.snapshot();
    assert_eq!(after_four.blocks_inflated - before.blocks_inflated, 4);
    assert!(after_four.uncomp_bytes_inflated > before.uncomp_bytes_inflated);

    // Revisit `b0` and `b1` — both reside in the 4-slot LRU cache -> 0 new block reads, +2 cache hits!
    assert_eq!(read_block_records(&mut stream, vpos_per_block[0].1)?, ref0);
    assert_eq!(read_block_records(&mut stream, vpos_per_block[1].1)?, ref1);
    let after_revisit = progress.snapshot();
    assert_eq!(after_revisit.blocks_inflated, after_four.blocks_inflated);
    assert_eq!(
        after_revisit.uncomp_bytes_inflated,
        after_four.uncomp_bytes_inflated
    );
    assert_eq!(after_revisit.cache_hits - after_four.cache_hits, 2);

    // Reading `b4` evicts `b2` (oldest), incrementing `blocks_inflated` by 1.
    let _ref4 = read_block_records(&mut stream, vpos_per_block[4].1)?;
    assert_eq!(
        progress.snapshot().blocks_inflated,
        after_four.blocks_inflated + 1
    );

    // Compare `next_raw_record_into` across the full file against `stream_raw_while_with_hint`.
    let mut expected_raws = Vec::new();
    stream.stream_raw_while_with_hint(par.header_end(), eof_vpos, eof_c, |raw, _| {
        expected_raws.push(raw.to_vec());
        Ok(true)
    })?;

    let mut pull_raws = Vec::new();
    let mut started = false;
    let mut dst = RawRecord::default();
    while stream.next_raw_record_into(par.header_end(), eof_vpos, eof_c, &mut started, &mut dst)? {
        pull_raws.push(dst.as_bytes().to_vec());
    }
    assert_eq!(pull_raws, expected_raws);
    assert!(!expected_raws.is_empty());

    Ok(())
}

#[test]
fn test_multi_bam_streaming_pileup_parity_and_depth_cap() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";
    let mut rng = TestRng::new(0xCAFE_BABE_1234_5678);

    let mut make_sample = |seed_bias: usize, n: usize| -> Vec<RecordBuf> {
        let mut recs = Vec::with_capacity(n);
        for i in 0..n {
            // Create two separated clusters (1_000..1_200 and 40_000..40_250) with indels & skips.
            // Consecutive reads share a start, so a small `max_depth` drops every second one.
            let j = if i < n / 2 { i } else { i - n / 2 };
            let pair = j - j % 2;
            let pos = if i < n / 2 {
                1_000 + (pair * 3) % 150
            } else {
                40_000 + (pair * 4) % 200
            };
            let seq: Vec<u8> = (0..35)
                .map(|j| bases[(j + seed_bias + rng.gen_range(4)) & 3])
                .collect();
            let qual: Vec<u8> = (0..35).map(|j| 10 + ((j * 5 + i) % 30) as u8).collect();
            let cigar = if i % 4 == 0 {
                vec![
                    Op::new(Kind::Match, 15),
                    Op::new(Kind::Deletion, 2),
                    Op::new(Kind::Match, 20),
                ]
            } else if i % 4 == 1 {
                vec![
                    Op::new(Kind::Match, 10),
                    Op::new(Kind::Insertion, 3),
                    Op::new(Kind::Match, 22),
                ]
            } else if i % 4 == 2 {
                vec![
                    Op::new(Kind::Match, 10),
                    Op::new(Kind::Skip, 10),
                    Op::new(Kind::Match, 25),
                ]
            } else {
                vec![Op::new(Kind::Match, 35)]
            };
            recs.push(
                RecordBuf::builder()
                    .set_name(format!("m_{seed_bias}_{i:04}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(pos).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar(cigar.into_iter().collect())
                    .set_sequence(Sequence::from(seq))
                    .set_quality_scores(QualityScores::from(qual))
                    .build(),
            );
        }
        recs.sort_by_key(|r| r.alignment_start().map(usize::from).unwrap());
        recs
    };

    let recs_a = make_sample(0, 80);
    let recs_b = make_sample(1, 70);
    let fix_a = TempBamFixture::create(&header, &recs_a, true)?;
    let fix_b = TempBamFixture::create(&header, &recs_b, true)?;

    let pcfg = PlanConfig::default()
        .with_target_chunk_bytes(512)
        .with_max_window_bp(120);
    let ra = ParallelReader::builder(&fix_a.bam_path)
        .threads(4)
        .plan_config(pcfg)
        .build()?;
    let rb = ParallelReader::builder(&fix_b.bam_path)
        .threads(4)
        .plan_config(pcfg)
        .build()?;
    let multi = MultiBamReader::new(vec![ra, rb])?;

    let region: Region = "chr1:990-40300".parse().unwrap();
    for &(skip_empty, min_bq) in &[(true, 0u8), (true, 20u8)] {
        let cfg = PileupConfig::default()
            .with_max_depth(8_000)
            .with_min_base_quality(min_bq)
            .with_skip_empty(skip_empty);
        let parts = multi.par_pileup_windows(
            Some(std::slice::from_ref(&region)),
            cfg,
            Vec::new,
            |acc, _task, col| {
                acc.push((
                    col.pos(),
                    collect_col_segments(&col.sample(0)),
                    collect_col_segments(&col.sample(1)),
                ));
                Ok(())
            },
        )?;
        let got: Vec<(usize, Vec<OracleSegment>, Vec<OracleSegment>)> =
            parts.into_iter().flatten().collect();

        let exp_a = oracle_pileup_window(&recs_a, 990, 40_300, cfg);
        let exp_b = oracle_pileup_window(&recs_b, 990, 40_300, cfg);
        let mut all_pos: Vec<usize> = exp_a.keys().chain(exp_b.keys()).copied().collect();
        all_pos.sort_unstable();
        all_pos.dedup();
        let expected: Vec<(usize, Vec<OracleSegment>, Vec<OracleSegment>)> = all_pos
            .into_iter()
            .filter_map(|p| {
                let sa = exp_a.get(&p).cloned().unwrap_or_default();
                let sb = exp_b.get(&p).cloned().unwrap_or_default();
                if !sa.is_empty() || !sb.is_empty() || !skip_empty {
                    Some((p, sa, sb))
                } else {
                    None
                }
            })
            .collect();
        assert_eq!(got, expected, "multi streaming parity min_bq={min_bq}");
    }

    // Also verify `skip_empty = false` over a bounded sub-region + `max_depth = 2` cap.
    let sub_reg: Region = "chr1:995-1060".parse().unwrap();
    let cfg_full = PileupConfig::default()
        .with_max_depth(8_000)
        .with_skip_empty(false);
    let got_full: Vec<usize> = multi
        .par_pileup_windows(
            Some(std::slice::from_ref(&sub_reg)),
            cfg_full,
            Vec::new,
            |acc, _, col| {
                acc.push(col.pos());
                Ok(())
            },
        )?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(got_full, (995usize..=1060).collect::<Vec<_>>());

    // `max_depth` follows htslib per sample: a column can exceed it (the first read at each start
    // is always kept), so compare with the htslib oracle of each sample on its own.
    for max_depth in [0usize, 1, 2] {
        let cfg_cap = PileupConfig::default().with_max_depth(max_depth);
        let got: Vec<(usize, Vec<OracleSegment>, Vec<OracleSegment>)> = multi
            .par_pileup_windows(
                Some(std::slice::from_ref(&region)),
                cfg_cap,
                Vec::new,
                |acc, _task, col| {
                    acc.push((
                        col.pos(),
                        collect_col_segments(&col.sample(0)),
                        collect_col_segments(&col.sample(1)),
                    ));
                    Ok(())
                },
            )?
            .into_iter()
            .flatten()
            .collect();
        let exp_a = oracle_pileup_window(&recs_a, 990, 40_300, cfg_cap);
        let exp_b = oracle_pileup_window(&recs_b, 990, 40_300, cfg_cap);
        let mut all_pos: Vec<usize> = exp_a.keys().chain(exp_b.keys()).copied().collect();
        all_pos.sort_unstable();
        all_pos.dedup();
        let expected: Vec<(usize, Vec<OracleSegment>, Vec<OracleSegment>)> = all_pos
            .into_iter()
            .map(|p| {
                (
                    p,
                    exp_a.get(&p).cloned().unwrap_or_default(),
                    exp_b.get(&p).cloned().unwrap_or_default(),
                )
            })
            .collect();
        assert_eq!(
            got, expected,
            "multi max_depth={max_depth} vs htslib oracle"
        );
        // The cap really bites in this fixture (otherwise the comparison proves little).
        if max_depth <= 1 {
            let full = oracle_pileup_window(&recs_a, 990, 40_300, PileupConfig::default());
            assert!(
                exp_a.values().map(Vec::len).sum::<usize>()
                    < full.values().map(Vec::len).sum::<usize>()
            );
        }
    }

    Ok(())
}

#[test]
fn test_custom_thread_pool_and_unmapped_pooling() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut records = make_synthetic_records(true);
    // Append extra unplaced unmapped records at tail.
    for i in 0..25usize {
        records.push(
            RecordBuf::builder()
                .set_name(format!("tail_unmapped_{i:02}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(Sequence::from(b"ACGT".to_vec()))
                .set_quality_scores(QualityScores::from(vec![30; 4]))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;

    // Build reader with custom `threads(2)` and `RecordFilter::mapped_primary()`.
    let par = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .filter(RecordFilter::mapped_primary())
        .plan_config(PlanConfig::default().with_target_chunk_bytes(1024))
        .build()?;

    let reg: Region = "chr1:1-50000".parse().unwrap();
    let expected_depth = par.par_depth(&reg)?;

    let pool_sizes = par.par_windows_with(
        Some(std::slice::from_ref(&reg)),
        || (),
        |_, _, _| Ok(rayon::current_num_threads()),
    )?;
    assert!(!pool_sizes.is_empty());
    assert!(pool_sizes.iter().all(|&n| n == 2));

    let pileup_cols: usize = par
        .par_pileup_windows(
            Some(std::slice::from_ref(&reg)),
            PileupConfig::default(),
            || 0usize,
            |cnt, _, col| {
                if col.aligned_depth() > 0 {
                    *cnt += 1;
                }
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    let expected_non_empty = expected_depth.iter().filter(|&&d| d > 0).count();
    assert_eq!(pileup_cols, expected_non_empty);

    // With `mapped_primary()` active, `par_unmapped_with` filters out UNMAPPED reads (0 returned)
    // while preserving the reader's default filter for subsequent `par_fetch_regions` calls.
    let unmapped_filtered: usize = par
        .par_unmapped_with(
            || 0usize,
            |cnt, _, cs| {
                cs.for_each_record(|_| {
                    *cnt += 1;
                    Ok(())
                })?;
                Ok(*cnt)
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(unmapped_filtered, 0);

    // Confirm `par_fetch_regions` still honors `mapped_primary()` after pooled `par_unmapped_with`.
    let fetched_mapped: usize = par
        .par_fetch_regions(std::slice::from_ref(&reg), |_, rs| {
            let mut n = 0usize;
            rs.for_each_record(|_, rec| {
                assert!(!rec.flags().is_unmapped());
                n += 1;
                Ok(())
            })?;
            Ok(n)
        })?
        .into_iter()
        .sum();
    assert!(fetched_mapped > 0);

    // With `RecordFilter::all()`, `par_unmapped_with` via pooled streams sees every trailing unplaced read.
    let expected_unmapped = records
        .iter()
        .filter(|r| r.reference_sequence_id().is_none())
        .count();
    let par_all = ParallelReader::builder(&fix.bam_path).threads(2).build()?;
    let unmapped_all: usize = par_all
        .par_unmapped_with(
            || 0usize,
            |cnt, _, cs| {
                cs.for_each_record(|rec| {
                    assert!(rec.reference_sequence_id().is_none());
                    *cnt += 1;
                    Ok(())
                })?;
                Ok(*cnt)
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(unmapped_all, expected_unmapped);

    Ok(())
}

#[test]
fn test_shared_thread_pool_multi_bam_concurrent_and_nested_stealing() -> io::Result<()> {
    use rayon::prelude::*;

    let header = make_coord_sorted_header();
    let bases = *b"ACGT";

    let mut fixtures = Vec::new();
    let mut all_recs = Vec::new();
    for sample_idx in 0..4usize {
        let mut recs = Vec::new();
        for i in 0..80usize {
            let pos = 1_000 + (i * 5) + sample_idx;
            let seq: Vec<u8> = (0..40).map(|j| bases[(j + sample_idx + i) & 3]).collect();
            let qual = vec![30u8; 40];
            recs.push(
                RecordBuf::builder()
                    .set_name(format!("sp_{sample_idx}_{i:03}"))
                    .set_flags(Flags::PROPERLY_SEGMENTED | Flags::SEGMENTED)
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(pos).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar([Op::new(Kind::Match, 40)].into_iter().collect())
                    .set_sequence(Sequence::from(seq))
                    .set_quality_scores(QualityScores::from(qual))
                    .build(),
            );
        }
        all_recs.push(recs);
        fixtures.push(TempBamFixture::create(
            &header,
            &all_recs[sample_idx],
            true,
        )?);
    }

    let sites: Vec<Region> = (0..40)
        .map(|i| {
            let p = 1_010 + i * 7;
            format!("chr1:{p}-{p}").parse().unwrap()
        })
        .collect();
    let site_coords: Vec<usize> = (0..40).map(|i| 1_010 + i * 7).collect();
    let filter = RecordFilter::all()
        .exclude_flags(Flags::UNMAPPED | Flags::SECONDARY | Flags::SUPPLEMENTARY)
        .proper_pair();
    let pcfg = PileupConfig::default().with_max_depth(8_000);

    let shared_pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap(),
    );

    // Both explicit `.thread_pool(Arc::clone(&shared_pool))` and omitted-`.threads()` inherit the shared 2T pool.
    let explicit_readers: Vec<ParallelReader> = fixtures
        .iter()
        .map(|f| {
            ParallelReader::builder(&f.bam_path)
                .filter(filter)
                .thread_pool(Arc::clone(&shared_pool))
                .build()
        })
        .collect::<io::Result<Vec<_>>>()?;

    let inherited_readers: Vec<ParallelReader> = fixtures
        .iter()
        .map(|f| ParallelReader::builder(&f.bam_path).filter(filter).build())
        .collect::<io::Result<Vec<_>>>()?;

    type CohortSites = Vec<Vec<(usize, Vec<OracleSegment>)>>;
    let observed_threads = AtomicUsize::new(0);
    let collect_cohort = |readers: &[ParallelReader]| -> io::Result<CohortSites> {
        shared_pool.install(|| {
            readers
                .par_iter()
                .map(|r| {
                    observed_threads.fetch_max(rayon::current_num_threads(), Ordering::Relaxed);
                    let parts = r.par_pileup_sites(&sites, pcfg, Vec::new, |local, col| {
                        observed_threads.fetch_max(rayon::current_num_threads(), Ordering::Relaxed);
                        local.push((col.pos(), collect_col_segments(&col)));
                        Ok(())
                    })?;
                    Ok(parts.into_iter().flatten().collect())
                })
                .collect()
        })
    };

    let explicit_out = collect_cohort(&explicit_readers)?;
    let inherited_out = collect_cohort(&inherited_readers)?;
    assert_eq!(observed_threads.load(Ordering::Relaxed), 2);
    assert_eq!(explicit_out, inherited_out);

    for (sample_idx, got) in explicit_out.iter().enumerate() {
        let oracle = oracle_pileup_window(&all_recs[sample_idx], 1_000, 1_500, pcfg);
        let expected: Vec<(usize, Vec<OracleSegment>)> = site_coords
            .iter()
            .filter_map(|p| oracle.get(p).cloned().map(|s| (*p, s)))
            .collect();
        assert_eq!(got, &expected, "cohort sample {sample_idx} parity");
    }

    Ok(())
}

#[test]
fn test_plan_stats_site_density_scheduling_and_max_targets_cap() -> io::Result<()> {
    let mut rng = TestRng::new(0x5566_7788_99AA_BBCC);
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";

    // Build two genomic loci across multiple BGZF blocks:
    // - Dense locus around chr1:1,000..4,000 (small bytes, many target sites)
    // - Heavy locus around chr1:40,000..75,000 (more compressed bytes, few targets)
    let mut records = Vec::new();
    for i in 0..900usize {
        let pos = if i < 150 {
            1_000 + (i * 15)
        } else {
            40_000 + ((i - 150) * 45)
        };
        let seq: Vec<u8> = (0..180).map(|_| bases[rng.gen_range(4)]).collect();
        let qual: Vec<u8> = (0..180).map(|_| (rng.gen_range(35) + 5) as u8).collect();
        records.push(
            RecordBuf::builder()
                .set_name(format!("ps_{i:04}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 180)].into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;

    // Empty PlanStats checks.
    assert_eq!(PlanStats::from_region_tasks(&[]), PlanStats::default());
    assert_eq!(PlanStats::from_window_tasks(&[]), PlanStats::default());

    let mut dense_sites: Vec<Region> = (0..300usize)
        .map(|i| {
            let p = 1_005 + i * 8;
            format!("chr1:{p}-{p}").parse().unwrap()
        })
        .collect();
    dense_sites.push("chr1:40050-40050".parse().unwrap());
    dense_sites.push("chr1:70050-70050".parse().unwrap());

    let cfg_capped = PlanConfig::default().with_max_targets_per_task(40);
    let par_4t = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .plan_config(cfg_capped)
        .build()?;

    let direct_tasks = plan_regions_for_sites(
        par_4t.header(),
        par_4t.index().unwrap(),
        &dense_sites,
        cfg_capped,
    )?;
    let direct_stats = PlanStats::from_region_tasks(&direct_tasks);
    assert_eq!(direct_stats.task_count, direct_tasks.len());
    assert_eq!(direct_stats.target_count, dense_sites.len());
    assert!(direct_stats.max_targets_per_task <= 40);
    assert!(direct_stats.min_task_comp_bytes <= direct_stats.median_task_comp_bytes);
    assert!(direct_stats.median_task_comp_bytes <= direct_stats.max_task_comp_bytes);

    let reader_sites = par_4t.plan_sites(&dense_sites)?;
    let reader_regions = par_4t.plan_regions(&dense_sites)?;
    let reader_windows = par_4t.plan_windows(Some(&dense_sites))?;
    assert!(!reader_sites.is_empty());
    assert!(!reader_regions.is_empty());
    assert!(!reader_windows.is_empty());
    let win_stats = PlanStats::from_window_tasks(&reader_windows);
    assert_eq!(win_stats.task_count, reader_windows.len());
    assert_eq!(win_stats.max_targets_per_task, 1);

    // Site-density scheduling weight gives dense clusters higher priority than single-target
    // tasks of identical byte cost.
    let dense_task = reader_sites.iter().max_by_key(|t| t.targets.len()).unwrap();
    let single_task = reader_sites.iter().min_by_key(|t| t.targets.len()).unwrap();
    assert!(
        crate::planner::region_task_sched_weight(dense_task) - dense_task.estimated_comp_bytes
            > crate::planner::region_task_sched_weight(single_task)
                - single_task.estimated_comp_bytes
    );

    Ok(())
}

#[test]
fn test_lpt_single_stride_heavy_tasks_and_progress_telemetry() -> io::Result<()> {
    let mut rng = TestRng::new(0x0102_0304_0506_0708);
    let header = make_coord_sorted_header();
    let bases = *b"ACGT";

    // Generate enough records across chr1:1,000..150,000 with mixed flags (some duplicate/filtered)
    // and > 600 discrete single-target tasks so `len > 512 && len > n_workers * 32` is exercised.
    let mut records = Vec::new();
    for i in 0..1_200usize {
        let pos = 1_000 + i * 120;
        let seq: Vec<u8> = (0..120).map(|_| bases[rng.gen_range(4)]).collect();
        let qual = vec![30u8; 120];
        let flags = if i % 4 == 0 {
            Flags::DUPLICATE
        } else {
            Flags::empty()
        };
        records.push(
            RecordBuf::builder()
                .set_name(format!("lpt_{i:04}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 120)].into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;
    let progress = Progress::new();
    let cfg = PlanConfig::default()
        .with_target_chunk_bytes(1)
        .with_merge_gap_bytes(0)
        .with_max_targets_per_task(1);
    let filter = RecordFilter::mapped_primary();

    let par = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(filter)
        .plan_config(cfg)
        .progress(progress.clone())
        .build()?;

    let sites: Vec<Region> = (0..600usize)
        .map(|i| {
            let p = 1_050 + i * 240;
            format!("chr1:{p}-{p}").parse().unwrap()
        })
        .collect();
    let tasks = par.plan_sites(&sites)?;
    assert!(
        tasks.len() > 512,
        "expected >512 tasks to cover long tail stride path, got {}",
        tasks.len()
    );

    let pcfg = PileupConfig::default().with_max_depth(8_000);
    let site_cols: Vec<(usize, usize)> = par
        .par_pileup_sites(&sites, pcfg, Vec::new, |local, col| {
            local.push((col.pos(), col.aligned_depth()));
            Ok(())
        })?
        .into_iter()
        .flatten()
        .collect();

    let snap = progress.snapshot();
    assert!(snap.comp_bytes_done > 0);
    assert!(snap.uncomp_bytes_inflated > 0);
    assert!(snap.blocks_inflated > 0);
    assert!(snap.cache_hits > 0);
    assert!(snap.records_passed > 0);
    assert!(snap.records_filtered > 0);

    // Check exact pileup parity against unfiltered-vs-filtered oracle.
    let kept_recs: Vec<RecordBuf> = records
        .iter()
        .filter(|r| !r.flags().is_duplicate())
        .cloned()
        .collect();
    let oracle = oracle_pileup_window(&kept_recs, 1_000, 150_000, pcfg);
    let expected: Vec<(usize, usize)> = (0..600usize)
        .filter_map(|i| {
            let p = 1_050 + i * 240;
            oracle.get(&p).map(|segs| {
                let aligned = segs.iter().filter(|s| !s.is_del && !s.is_refskip).count();
                (p, aligned)
            })
        })
        .collect();
    assert_eq!(site_cols, expected);

    Ok(())
}

#[test]
fn test_empty_zero_byte_and_header_only_bams_pread_and_mmap() -> io::Result<()> {
    let dir = std::env::temp_dir().join(format!("noodles_bam_par_empty_{}", std::process::id()));
    fs::create_dir_all(&dir)?;

    // 1. Zero-byte file: must return Err cleanly (never panic) for both Pread and Mmap.
    let zero_path = dir.join("zero.bam");
    fs::write(&zero_path, [])?;
    for mode in [IoMode::Pread, IoMode::Mmap] {
        assert!(
            ParallelReader::builder(&zero_path)
                .allow_unindexed(true)
                .io_mode(mode)
                .build()
                .is_err(),
            "zero-byte BAM must fail cleanly in mode {mode:?}"
        );
    }

    // 2. Zero-contig header-only BAM (0 records): Pread + Mmap unindexed scans succeed with 0 items.
    let zero_contig_hdr = sam::Header::builder().build();
    let fix_zero_contig = TempBamFixture::create(&zero_contig_hdr, &[], false)?;
    for mode in [IoMode::Pread, IoMode::Mmap] {
        let r = ParallelReader::builder(&fix_zero_contig.bam_path)
            .allow_unindexed(true)
            .io_mode(mode)
            .threads(2)
            .build()?;
        let cnt: usize = r
            .par_fold_records(
                || 0usize,
                |c, _| {
                    *c += 1;
                    Ok(())
                },
            )?
            .into_iter()
            .sum();
        assert_eq!(cnt, 0);
    }

    // 3. Multi-contig header-only indexed BAM (0 records): test every query/pileup/multi API.
    let header = make_coord_sorted_header();
    let fix_empty = TempBamFixture::create(&header, &[], true)?;
    let reg: Region = "chr1:1-1000".parse().unwrap();
    let site: Region = "chr1:50-50".parse().unwrap();

    for mode in [IoMode::Pread, IoMode::Mmap] {
        let r = ParallelReader::builder(&fix_empty.bam_path)
            .io_mode(mode)
            .threads(2)
            .build()?;
        let n_fold: usize = r
            .par_fold_records(
                || 0usize,
                |c, _| {
                    *c += 1;
                    Ok(())
                },
            )?
            .into_iter()
            .sum();
        assert_eq!(n_fold, 0);

        let mut ordered = 0usize;
        r.par_chunks_ordered(
            4,
            || (),
            |_, s| {
                let mut c = 0usize;
                s.for_each_record(|_| {
                    c += 1;
                    Ok(())
                })?;
                Ok(c)
            },
            |_, c| {
                ordered += c;
                Ok(())
            },
        )?;
        assert_eq!(ordered, 0);

        let q_hits = AtomicUsize::new(0);
        r.par_query(&reg, |_| {
            q_hits.fetch_add(1, Ordering::Relaxed);
            Ok(())
        })?;
        assert_eq!(q_hits.load(Ordering::Relaxed), 0);
        assert_eq!(r.par_depth(&reg)?, vec![0u32; 1000]);
        assert!(
            r.par_pileup_sites(
                std::slice::from_ref(&site),
                PileupConfig::default(),
                Vec::new,
                |v, c| {
                    v.push(c.pos());
                    Ok(())
                }
            )?
            .into_iter()
            .flatten()
            .next()
            .is_none()
        );
        assert!(
            r.par_fetch_regions(std::slice::from_ref(&reg), |_, rs| {
                let mut v = Vec::new();
                rs.for_each_record(|_, _| {
                    v.push(1usize);
                    Ok(())
                })?;
                Ok(v)
            })?
            .into_iter()
            .flatten()
            .next()
            .is_none()
        );
        assert_eq!(
            r.par_unmapped(|_, cs| {
                let mut n = 0usize;
                cs.for_each_record(|_| {
                    n += 1;
                    Ok(())
                })?;
                Ok(n)
            })?
            .into_iter()
            .sum::<usize>(),
            0
        );

        let r2 = ParallelReader::builder(&fix_empty.bam_path)
            .io_mode(mode)
            .threads(2)
            .build()?;
        let multi = MultiBamReader::new(vec![r, r2])?;
        assert!(
            multi
                .par_pileup_windows(
                    Some(std::slice::from_ref(&reg)),
                    PileupConfig::default(),
                    Vec::new,
                    |v, _, col| {
                        v.push(col.pos());
                        Ok(())
                    },
                )?
                .is_empty()
        );
    }

    let _ = fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn test_spec_corner_cigars_missing_seq_missing_qual_and_multi_indels() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let seq10 = b"ACGTACGTAC";
    let qual10 = vec![32u8; 10];

    let records = vec![
        // Missing sequence (`*`, l_seq == 0) with valid 10M CIGAR.
        RecordBuf::builder()
            .set_name("missing_seq_10m")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(50).unwrap())
            .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect())
            .build(),
        // Sequence present, missing quality (`*` / 0xFF).
        RecordBuf::builder()
            .set_name("missing_qual_10m")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(50).unwrap())
            .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect())
            .set_sequence(Sequence::from(seq10.to_vec()))
            .build(),
        // Clip/insert/pad-only CIGAR (consumes 0 reference bases).
        RecordBuf::builder()
            .set_name("clip_ins_pad_only")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(102).unwrap())
            .set_mapping_quality(MappingQuality::new(50).unwrap())
            .set_cigar(
                [
                    Op::new(Kind::HardClip, 2),
                    Op::new(Kind::SoftClip, 3),
                    Op::new(Kind::Insertion, 4),
                    Op::new(Kind::Pad, 2),
                ]
                .into_iter()
                .collect(),
            )
            .set_sequence(Sequence::from(b"ACGTACG".to_vec()))
            .set_quality_scores(QualityScores::from(vec![30u8; 7]))
            .build(),
        // Complex multi-indel / skip / = / X read (`5M2I3D4N4=2X4D`).
        RecordBuf::builder()
            .set_name("complex_indels")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(103).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar(
                [
                    Op::new(Kind::Match, 5),
                    Op::new(Kind::Insertion, 2),
                    Op::new(Kind::Deletion, 3),
                    Op::new(Kind::Skip, 4),
                    Op::new(Kind::SequenceMatch, 4),
                    Op::new(Kind::SequenceMismatch, 2),
                    Op::new(Kind::Deletion, 4),
                ]
                .into_iter()
                .collect(),
            )
            .set_sequence(Sequence::from(b"ACGTATTGGCCAA".to_vec()))
            .set_quality_scores(QualityScores::from(vec![35u8; 13]))
            .build(),
    ];

    let fix = TempBamFixture::create(&header, &records, true)?;
    let reg: Region = "chr1:95-140".parse().unwrap();
    let pcfg = PileupConfig::default().with_max_depth(100);
    let oracle = oracle_pileup_window(&records, 95, 140, pcfg);

    for mode in [IoMode::Pread, IoMode::Mmap] {
        let r = ParallelReader::builder(&fix.bam_path)
            .io_mode(mode)
            .threads(2)
            .build()?;

        let got_cols: Vec<(usize, Vec<OracleSegment>)> = r
            .pileup(&reg)
            .config(pcfg)
            .windows(Vec::new, |acc, _, col| {
                acc.push((col.pos(), collect_col_segments(&col)));
                Ok(())
            })?
            .into_iter()
            .flatten()
            .collect();
        let expected: Vec<(usize, Vec<OracleSegment>)> =
            oracle.iter().map(|(&p, s)| (p, s.clone())).collect();
        assert_eq!(
            got_cols, expected,
            "spec corner pileup parity mode={mode:?}"
        );

        let sites: Vec<Region> = [100usize, 102, 107, 109, 114, 121]
            .into_iter()
            .map(|p| format!("chr1:{p}-{p}").parse().unwrap())
            .collect();
        let got_sites: Vec<(usize, Vec<OracleSegment>)> = r
            .par_pileup_sites(&sites, pcfg, Vec::new, |acc, col| {
                acc.push((col.pos(), collect_col_segments(&col)));
                Ok(())
            })?
            .into_iter()
            .flatten()
            .collect();
        let exp_sites: Vec<(usize, Vec<OracleSegment>)> = [100usize, 102, 107, 109, 114, 121]
            .into_iter()
            .filter_map(|p| oracle.get(&p).cloned().map(|s| (p, s)))
            .collect();
        assert_eq!(
            got_sites, exp_sites,
            "spec corner par_pileup_sites mode={mode:?}"
        );

        let depths = r.par_depth(&reg)?;
        for (i, &d) in depths.iter().enumerate() {
            let pos = 95 + i;
            let exp_d = oracle
                .get(&pos)
                .map(|segs| segs.iter().filter(|s| !s.is_del && !s.is_refskip).count())
                .unwrap_or(0);
            assert_eq!(d as usize, exp_d, "par_depth at pos {pos}");
        }

        // Verify empty-span clip/insert/pad read still aligns to `[102, 102]` in `par_fetch_regions`.
        let names: Vec<String> = r
            .par_fetch_regions(&["chr1:102-102".parse().unwrap()], |_, rs| {
                let mut v = Vec::new();
                rs.for_each_record(|_, rec| {
                    let _ = rec.alignment_end_fast().transpose()?;
                    v.push(rec.name().unwrap().to_string());
                    Ok(())
                })?;
                Ok(v)
            })?
            .into_iter()
            .flatten()
            .collect();
        assert!(names.contains(&"clip_ins_pad_only".to_string()));
        assert_eq!(names.len(), 3);
    }

    // Confirm `qual10` unused warning avoided.
    let _ = qual10;
    Ok(())
}

/// htslib (`resolve_cigar2`) attaches an indel to the last base of an `M`/`=`/`X`/`D`/`N` op from
/// the op that follows it: adjacent `D` ops merge, `I` ops separated only by `P` are summed, `N`
/// followed by `D`/`I` reports it, and `M P D` reports nothing. Verified against htslib 1.25
/// (`bam_plp_auto`) by the external real-htslib cross-check.
#[test]
fn test_pileup_indel_follows_htslib_resolve_cigar2() -> io::Result<()> {
    let header = make_coord_sorted_header();
    type Case = (&'static str, usize, Vec<Op>, Vec<(usize, Indel)>);
    let cases: Vec<Case> = vec![
        (
            "dd",
            100,
            vec![
                Op::new(Kind::Match, 5),
                Op::new(Kind::Deletion, 1),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Match, 5),
            ],
            vec![(104, Indel::Deletion(3))],
        ),
        (
            "ipi",
            200,
            vec![
                Op::new(Kind::Match, 4),
                Op::new(Kind::Insertion, 1),
                Op::new(Kind::Pad, 2),
                Op::new(Kind::Insertion, 2),
                Op::new(Kind::Match, 4),
            ],
            vec![(203, Indel::Insertion(3))],
        ),
        (
            "nd",
            300,
            vec![
                Op::new(Kind::Match, 3),
                Op::new(Kind::Skip, 4),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Match, 3),
            ],
            vec![(306, Indel::Deletion(2))],
        ),
        (
            "ni",
            400,
            vec![
                Op::new(Kind::Match, 3),
                Op::new(Kind::Skip, 2),
                Op::new(Kind::Insertion, 2),
                Op::new(Kind::Match, 3),
            ],
            vec![(404, Indel::Insertion(2))],
        ),
        (
            "di",
            500,
            vec![
                Op::new(Kind::Match, 3),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Insertion, 1),
                Op::new(Kind::Match, 3),
            ],
            vec![(502, Indel::Deletion(2)), (504, Indel::Insertion(1))],
        ),
        (
            "mpd",
            600,
            vec![
                Op::new(Kind::Match, 3),
                Op::new(Kind::Pad, 1),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Match, 2),
            ],
            vec![],
        ),
        (
            "mpi",
            700,
            vec![
                Op::new(Kind::Match, 3),
                Op::new(Kind::Pad, 1),
                Op::new(Kind::Insertion, 2),
                Op::new(Kind::Match, 2),
            ],
            vec![(702, Indel::Insertion(2))],
        ),
    ];

    let records: Vec<RecordBuf> = cases
        .iter()
        .map(|(name, pos, ops, _)| {
            let qlen: usize = ops
                .iter()
                .filter(|o| {
                    matches!(
                        o.kind(),
                        Kind::Match
                            | Kind::Insertion
                            | Kind::SoftClip
                            | Kind::SequenceMatch
                            | Kind::SequenceMismatch
                    )
                })
                .map(|o| o.len())
                .sum();
            RecordBuf::builder()
                .set_name(*name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(*pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(ops.iter().copied().collect())
                .set_sequence(Sequence::from(vec![b'A'; qlen]))
                .set_quality_scores(QualityScores::from(vec![30u8; qlen]))
                .build()
        })
        .collect();
    let fix = TempBamFixture::create(&header, &records, true)?;
    let reg: Region = "chr1:90-800".parse().unwrap();
    let r = ParallelReader::builder(&fix.bam_path).threads(2).build()?;

    let mut got: Vec<(String, usize, Indel)> = r
        .pileup(&reg)
        .config(PileupConfig::default())
        .windows(Vec::new, |acc, _, col| {
            for seg in col.segments() {
                if seg.indel() != Indel::None {
                    acc.push((
                        String::from_utf8_lossy(seg.raw_name_bytes()).into_owned(),
                        col.pos(),
                        seg.indel(),
                    ));
                }
            }
            Ok(())
        })?
        .into_iter()
        .flatten()
        .collect();
    got.sort_by(|a, b| (&a.0, a.1).cmp(&(&b.0, b.1)));
    let mut expected: Vec<(String, usize, Indel)> = cases
        .iter()
        .flat_map(|(name, _, _, ind)| ind.iter().map(|&(p, i)| (name.to_string(), p, i)))
        .collect();
    expected.sort_by(|a, b| (&a.0, a.1).cmp(&(&b.0, b.1)));
    assert_eq!(got, expected);

    // Site mode reports the same indels.
    let sites: Vec<Region> = expected
        .iter()
        .map(|(_, p, _)| format!("chr1:{p}-{p}").parse().unwrap())
        .collect();
    let mut got_sites: Vec<(String, usize, Indel)> = r
        .par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |acc, col| {
            for seg in col.segments() {
                if seg.indel() != Indel::None {
                    acc.push((
                        String::from_utf8_lossy(seg.raw_name_bytes()).into_owned(),
                        col.pos(),
                        seg.indel(),
                    ));
                }
            }
            Ok(())
        })?
        .into_iter()
        .flatten()
        .collect();
    got_sites.sort_by(|a, b| (&a.0, a.1).cmp(&(&b.0, b.1)));
    assert_eq!(got_sites, expected);
    Ok(())
}

#[test]
fn test_record_filter_pushdown_column_existence_semantics() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let seq = b"ACGTACGTAC";
    let qual = vec![30u8; 10];
    let records = vec![
        // Pos 100..109 covered ONLY by SECONDARY / non-proper-pair read.
        RecordBuf::builder()
            .set_name("sec_only")
            .set_flags(Flags::SECONDARY)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect())
            .set_sequence(Sequence::from(seq.to_vec()))
            .set_quality_scores(QualityScores::from(qual.clone()))
            .build(),
        // Pos 200..209 covered by a proper primary pair.
        RecordBuf::builder()
            .set_name("proper_primary")
            .set_flags(Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(200).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 10)].into_iter().collect())
            .set_sequence(Sequence::from(seq.to_vec()))
            .set_quality_scores(QualityScores::from(qual))
            .build(),
    ];

    let fix = TempBamFixture::create(&header, &records, true)?;
    let sites: Vec<Region> = vec![
        "chr1:105-105".parse().unwrap(),
        "chr1:205-205".parse().unwrap(),
    ];
    let pushdown = RecordFilter::all()
        .exclude_flags(Flags::UNMAPPED | Flags::SECONDARY | Flags::SUPPLEMENTARY)
        .proper_pair();

    let r_push = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .filter(pushdown)
        .build()?;
    let cols_skip: Vec<(usize, usize)> = r_push
        .par_pileup_sites(
            &sites,
            PileupConfig::default().with_skip_empty(true),
            Vec::new,
            |v, c| {
                v.push((c.pos(), c.depth()));
                Ok(())
            },
        )?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(cols_skip, vec![(205, 1)]);

    let cols_keep_empty: Vec<(usize, usize)> = r_push
        .par_pileup_sites(
            &sites,
            PileupConfig::default().with_skip_empty(false),
            Vec::new,
            |v, c| {
                v.push((c.pos(), c.depth()));
                Ok(())
            },
        )?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(cols_keep_empty, vec![(105, 0), (205, 1)]);

    let r_unmapped_only = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .filter(RecordFilter::all().exclude_flags(Flags::UNMAPPED))
        .build()?;
    let cols_unpushed: Vec<(usize, usize)> = r_unmapped_only
        .par_pileup_sites(
            &sites,
            PileupConfig::default().with_skip_empty(true),
            Vec::new,
            |v, c| {
                let kept = c
                    .segments()
                    .filter(|s| {
                        let f = s.record().flags();
                        !f.is_secondary() && f.is_properly_segmented()
                    })
                    .count();
                v.push((c.pos(), kept));
                Ok(())
            },
        )?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(cols_unpushed, vec![(105, 0), (205, 1)]);

    Ok(())
}

#[test]
fn test_multi_bam_mismatched_contig_orders_missing_contigs_and_3_samples() -> io::Result<()> {
    let make_hdr = |names: &[&str]| -> sam::Header {
        let mut hdr_map = Map::<SamHeaderRecord>::default();
        hdr_map
            .other_fields_mut()
            .insert(SORT_ORDER, COORDINATE.into());
        let mut b = sam::Header::builder().set_header(hdr_map);
        for &n in names {
            b = b.add_reference_sequence(
                n,
                Map::<ReferenceSequence>::new(const { NonZero::new(100_000).unwrap() }),
            );
        }
        b.build()
    };

    // Sample 0: [chr1, chr2, chr3]; Sample 1: [chr2, chr1] (missing chr3, swapped order);
    // Sample 2: [chr3, chr1] (missing chr2).
    let h0 = make_hdr(&["chr1", "chr2", "chr3"]);
    let h1 = make_hdr(&["chr2", "chr1"]);
    let h2 = make_hdr(&["chr3", "chr1"]);

    let make_rec = |name: &str, tid: usize, pos: usize| -> RecordBuf {
        RecordBuf::builder()
            .set_name(name)
            .set_flags(Flags::empty())
            .set_reference_sequence_id(tid)
            .set_alignment_start(Position::try_from(pos).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, 20)].into_iter().collect())
            .set_sequence(Sequence::from(vec![b'A'; 20]))
            .set_quality_scores(QualityScores::from(vec![30u8; 20]))
            .build()
    };

    let recs0 = vec![
        make_rec("s0_c1_a", 0, 100),
        make_rec("s0_c2_a", 1, 200),
        make_rec("s0_c3_a", 2, 300),
    ];
    let recs1 = vec![
        make_rec("s1_c2_a", 0, 200), // tid 0 = chr2 in h1!
        make_rec("s1_c2_b", 0, 205),
        make_rec("s1_c1_a", 1, 100), // tid 1 = chr1 in h1!
    ];
    let recs2 = vec![
        make_rec("s2_c3_a", 0, 300), // tid 0 = chr3 in h2!
        make_rec("s2_c1_a", 1, 100), // tid 1 = chr1 in h2!
    ];

    let f0 = TempBamFixture::create(&h0, &recs0, true)?;
    let f1 = TempBamFixture::create(&h1, &recs1, true)?;
    let f2 = TempBamFixture::create(&h2, &recs2, true)?;

    let pcfg = PlanConfig::default().with_target_chunk_bytes(256);
    let r0 = ParallelReader::builder(&f0.bam_path)
        .threads(2)
        .plan_config(pcfg)
        .build()?;
    let r1 = ParallelReader::builder(&f1.bam_path)
        .threads(2)
        .plan_config(pcfg)
        .build()?;
    let r2 = ParallelReader::builder(&f2.bam_path)
        .threads(2)
        .plan_config(pcfg)
        .build()?;
    let multi = MultiBamReader::new(vec![r0, r1, r2])?;

    let cols: Vec<(String, usize, usize, usize, usize)> = multi
        .par_pileup_windows(None, PileupConfig::default(), Vec::new, |acc, _, col| {
            acc.push((
                col.reference_name().to_string(),
                col.pos(),
                col.sample(0).depth(),
                col.sample(1).depth(),
                col.sample(2).depth(),
            ));
            Ok(())
        })?
        .into_iter()
        .flatten()
        .collect();

    assert!(cols.contains(&("chr1".to_string(), 100, 1, 1, 1)));
    assert!(cols.contains(&("chr2".to_string(), 205, 1, 2, 0)));
    assert!(cols.contains(&("chr3".to_string(), 300, 1, 0, 1)));

    // Verify `par_windows_with` across explicit regions respects per-BAM contig mapping.
    let regs: Vec<Region> = vec![
        "chr2:190-240".parse().unwrap(),
        "chr3:290-330".parse().unwrap(),
    ];
    let counts: Vec<(String, [usize; 3])> = multi.par_windows_with(
        Some(&regs),
        || (),
        |_, task, mws| {
            let mut c = [0usize; 3];
            for (bi, slot) in c.iter_mut().enumerate() {
                mws.for_each_record(bi, |_| {
                    *slot += 1;
                    Ok(())
                })?;
            }
            Ok((task.reference_name.to_string(), c))
        },
    )?;
    assert_eq!(
        counts,
        vec![
            ("chr2".to_string(), [1, 2, 0]),
            ("chr3".to_string(), [1, 0, 1])
        ]
    );

    Ok(())
}

#[test]
fn test_deterministic_byte_mutation_and_truncation_fuzz() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let records = make_synthetic_records(false);
    let fix = TempBamFixture::create(&header, &records, false)?;
    let raw_file = fs::read(&fix.bam_path)?;

    let mut rng = TestRng::new(0xF00D_CAFE_BEEF_1234);

    // 1. Byte-level parser fuzzing (headers, BGZF blocks, BAM bounds, CIGAR span, aux tags).
    for prefix_len in (0..raw_file.len().min(256)).step_by(3) {
        let _ = crate::block_stream::parse_bgzf_header(&raw_file[..prefix_len], 0);
        let mut dst = [0u8; crate::block_stream::MAX_BGZF_BLOCK_SIZE];
        let mut decomp = libdeflater::Decompressor::new();
        let _ = crate::block_stream::inflate_bgzf_slice(
            &raw_file[..prefix_len],
            0,
            &mut decomp,
            &mut dst,
            true,
        );
    }

    let mut buf = vec![0u8; 512];
    for iter in 0..500usize {
        let len = rng.gen_range(512);
        for b in &mut buf[..len] {
            *b = rng.next_u64() as u8;
        }
        let slice = &buf[..len];
        let _ = crate::block_stream::parse_bgzf_header(slice, iter as u64);
        let _ = crate::block_stream::validate_bam_record_bounds(slice);
        let _ = crate::aux::find_aux_raw(slice, *b"NM");
        let _ = crate::aux::find_aux_raw(slice, *b"XA");
        let _ = crate::ext::alignment_span_fast_bytes(slice);
        let scalar = crate::ext::alignment_span_scalar(slice);
        #[cfg(target_arch = "x86_64")]
        if std::is_x86_feature_detected!("avx2") && (len & 3) == 0 && len >= 64 {
            // SAFETY: runtime AVX2 check above.
            let avx = unsafe { crate::ext::alignment_span_avx2(slice) };
            assert_eq!(avx.is_ok(), scalar.is_ok(), "avx2/scalar error parity");
            if let (Ok(a), Ok(s)) = (avx, scalar) {
                assert_eq!(a, s, "avx2/scalar value parity at len={len}");
            }
        }
    }

    // 2. End-to-end truncated/mutated BAM files under both Pread and Mmap (0 panics).
    let dir = std::env::temp_dir().join(format!("noodles_bam_par_fuzz_{}", std::process::id()));
    fs::create_dir_all(&dir)?;
    for cut in [
        1usize,
        18,
        28,
        64,
        256,
        raw_file.len() / 2,
        raw_file.len() - 1,
    ] {
        let p = dir.join(format!("trunc_{cut}.bam"));
        fs::write(&p, &raw_file[..cut.min(raw_file.len())])?;
        for mode in [IoMode::Pread, IoMode::Mmap] {
            if let Ok(r) = ParallelReader::builder(&p)
                .allow_unindexed(true)
                .io_mode(mode)
                .threads(2)
                .build()
            {
                let _ = r.par_for_each_record(|_| Ok(()));
            }
        }
    }

    for trial in 0..16usize {
        let mut mutated = raw_file.clone();
        for _ in 0..8 {
            let idx = rng.gen_range(mutated.len());
            mutated[idx] ^= (rng.next_u64() as u8) | 1;
        }
        let p = dir.join(format!("mut_{trial}.bam"));
        fs::write(&p, &mutated)?;
        for mode in [IoMode::Pread, IoMode::Mmap] {
            if let Ok(r) = ParallelReader::builder(&p)
                .allow_unindexed(true)
                .io_mode(mode)
                .threads(2)
                .build()
            {
                let _ = r.par_for_each_record(|_| Ok(()));
            }
        }
    }

    let _ = fs::remove_dir_all(&dir);
    Ok(())
}

#[test]
fn test_aux_all_types_truncation_errors_and_raw_record_methods() -> io::Result<()> {
    use crate::aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str};

    // Pack every BAM aux subtype in one synthetic aux buffer and query each directly.
    let mut aux = Vec::new();
    aux.extend_from_slice(b"XAAZ"); // Char 'Z'
    aux.extend_from_slice(&[b'X', b'1', b'c', (-42i8) as u8]);
    aux.extend_from_slice(&[b'X', b'2', b'C', 200u8]);
    aux.extend_from_slice(b"X3s");
    aux.extend_from_slice(&(-1234i16).to_le_bytes());
    aux.extend_from_slice(b"X4S");
    aux.extend_from_slice(&50_000u16.to_le_bytes());
    aux.extend_from_slice(b"X5i");
    aux.extend_from_slice(&(-999_999i32).to_le_bytes());
    aux.extend_from_slice(b"X6I");
    aux.extend_from_slice(&3_000_000_000u32.to_le_bytes());
    aux.extend_from_slice(b"XFf");
    aux.extend_from_slice(&1.5f32.to_le_bytes());
    aux.extend_from_slice(b"XZZhi\0");
    aux.extend_from_slice(b"XHH0A1B\0");
    for &(tag, sub, elem_sz) in &[
        (*b"B1", b'c', 1usize),
        (*b"B2", b'C', 1usize),
        (*b"B3", b's', 2usize),
        (*b"B4", b'S', 2usize),
        (*b"B5", b'i', 4usize),
        (*b"B6", b'I', 4usize),
        (*b"B7", b'f', 4usize),
    ] {
        aux.extend_from_slice(&tag);
        aux.push(b'B');
        aux.push(sub);
        aux.extend_from_slice(&2u32.to_le_bytes());
        aux.resize(aux.len() + elem_sz * 2, 1);
    }

    assert_eq!(find_aux_raw(&aux, *b"XA")?, Some(AuxValueRef::Char(b'Z')));
    assert_eq!(find_aux_int(&aux, *b"X1")?, Some(-42));
    assert_eq!(find_aux_int(&aux, *b"X2")?, Some(200));
    assert_eq!(find_aux_int(&aux, *b"X3")?, Some(-1234));
    assert_eq!(find_aux_int(&aux, *b"X4")?, Some(50_000));
    assert_eq!(find_aux_int(&aux, *b"X5")?, Some(-999_999));
    assert_eq!(find_aux_int(&aux, *b"X6")?, Some(3_000_000_000));
    assert_eq!(find_aux_float(&aux, *b"XF")?, Some(1.5));
    assert_eq!(find_aux_str(&aux, *b"XZ")?, Some(b"hi".as_slice()));
    assert_eq!(
        find_aux_raw(&aux, *b"XH")?,
        Some(AuxValueRef::Hex(b"0A1B".as_slice()))
    );
    assert_eq!(find_aux_str(&aux, *b"XH")?, Some(b"0A1B".as_slice()));
    for (tag, sub) in [
        (*b"B1", b'c'),
        (*b"B2", b'C'),
        (*b"B3", b's'),
        (*b"B4", b'S'),
        (*b"B5", b'i'),
        (*b"B6", b'I'),
        (*b"B7", b'f'),
    ] {
        match find_aux_raw(&aux, tag)? {
            Some(AuxValueRef::Array { subtype, count, .. }) => {
                assert_eq!(subtype, sub);
                assert_eq!(count, 2);
            }
            other => panic!("unexpected array variant {other:?}"),
        }
    }

    // Truncated / malformed aux payloads for every tag type must return Err.
    assert!(find_aux_raw(b"XY", *b"XY").is_err());
    for bad in [
        b"XAA"[..].to_vec(),
        b"X1c".to_vec(),
        b"X2C".to_vec(),
        b"X3s\x01".to_vec(),
        b"X4S\x01".to_vec(),
        b"X5i\x01\x02".to_vec(),
        b"X6I\x01\x02".to_vec(),
        b"XFf\x01\x02".to_vec(),
        b"XZZabc".to_vec(),
        b"XHHabc".to_vec(),
        b"B0B".to_vec(),
        b"B0Bc\x02\x00\x00\x00\x01".to_vec(),
        b"B0BQ\x01\x00\x00\x00\x01".to_vec(),
        vec![b'B', b'0', b'B', b'i', 0xFF, 0xFF, 0xFF, 0x7F], // huge array len overflows payload
        b"X9?".to_vec(),
    ] {
        assert!(
            find_aux_raw(&bad, *b"NN").is_err(),
            "expected err for {bad:?}"
        );
    }

    // Exercise RawRecord default fallback, copy_from_slice (valid & invalid), and into_vec.
    let empty_rr = RawRecord::default();
    let _ = empty_rr.as_record_ref();
    let mut rr = RawRecord::default();
    assert!(rr.copy_from_slice(&[0u8; 10]).is_err());
    let mut valid_raw = vec![0u8; 32];
    valid_raw[0..4].copy_from_slice(&(-1i32).to_le_bytes());
    valid_raw[4..8].copy_from_slice(&(-1i32).to_le_bytes());
    rr.copy_from_slice(&valid_raw)?;
    assert_eq!(rr.as_bytes(), valid_raw.as_slice());
    let owned_vec = rr.into_vec();
    assert_eq!(owned_vec, valid_raw);

    Ok(())
}

#[test]
fn test_par_pileup_sites_skip_empty_false_uncovered_bins_and_contigs() -> io::Result<()> {
    let mut hdr_map = Map::<SamHeaderRecord>::default();
    hdr_map
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());
    let header = sam::Header::builder()
        .set_header(hdr_map)
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(300_000).unwrap() }),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(const { NonZero::new(200_000).unwrap() }),
        )
        .add_reference_sequence(
            "chrEmpty",
            Map::<ReferenceSequence>::new(const { NonZero::new(100_000).unwrap() }),
        )
        .build();

    let mut records = Vec::new();
    for (tid, base_pos) in [(0usize, 500usize), (1usize, 40_000usize)] {
        for i in 0..8usize {
            records.push(
                RecordBuf::builder()
                    .set_name(format!("r_{tid}_{i}"))
                    .set_flags(Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED)
                    .set_reference_sequence_id(tid)
                    .set_alignment_start(Position::try_from(base_pos + i * 5).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar([Op::new(Kind::Match, 50)].into_iter().collect())
                    .set_sequence(Sequence::from(vec![b'A'; 50]))
                    .set_quality_scores(QualityScores::from(vec![30u8; 50]))
                    .build(),
            );
        }
    }

    let bai_fix = TempBamFixture::create(&header, &records, true)?;
    let (csi_fix, _csi_path) = TempBamFixture::create_with_csi(&header, &records)?;

    let sites: Vec<Region> = vec![
        "chr1:520-520".parse().unwrap(),
        "chr1:200000-200001".parse().unwrap(),
        "chr2:100-100".parse().unwrap(),
        "chr2:40020-40020".parse().unwrap(),
        "chrEmpty:10-10".parse().unwrap(),
        "chrEmpty:50000-50000".parse().unwrap(),
    ];
    let cfg = PileupConfig::default().with_skip_empty(false);

    for path in [&bai_fix.bam_path, &csi_fix.bam_path] {
        for mode in [IoMode::Pread, IoMode::Mmap] {
            for &threads in &[1usize, 4] {
                let r = ParallelReader::builder(path)
                    .threads(threads)
                    .io_mode(mode)
                    .filter(RecordFilter::mapped_primary())
                    .plan_config(
                        PlanConfig::default()
                            .with_target_chunk_bytes(1024)
                            .with_max_targets_per_task(2),
                    )
                    .build()?;

                let site_cols: Vec<(usize, usize, usize)> = r
                    .par_pileup_sites(&sites, cfg, Vec::new, |v, col| {
                        v.push((col.reference_sequence_id(), col.pos(), col.aligned_depth()));
                        Ok(())
                    })?
                    .into_iter()
                    .flatten()
                    .collect();

                let win_cols: Vec<(usize, usize, usize)> = r
                    .pileup_regions(&sites)
                    .config(cfg)
                    .map(|col| Ok((col.reference_sequence_id(), col.pos(), col.aligned_depth())))?;

                assert_eq!(site_cols, win_cols);
                assert_eq!(
                    site_cols,
                    vec![
                        (0, 520, 5),
                        (0, 200_000, 0),
                        (0, 200_001, 0),
                        (1, 100, 0),
                        (1, 40_020, 5),
                        (2, 10, 0),
                        (2, 50_000, 0),
                    ]
                );
            }
        }
    }

    Ok(())
}

#[test]
fn test_compute_max_off_128kb_and_1mb_boundaries() -> io::Result<()> {
    let mut hdr_map = Map::<SamHeaderRecord>::default();
    hdr_map
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());
    let header = sam::Header::builder()
        .set_header(hdr_map)
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(2_500_000).unwrap() }),
        )
        .build();

    let mut records = Vec::new();
    // Pre-128kb reads including a long read spanning across 131_072, plus trailing 100-bp leaf reads.
    let mut seq = Vec::new();
    let mut qual = Vec::new();
    for k in 0..3_000usize {
        seq.push(b"ACGT"[k & 3]);
        qual.push(30u8);
    }
    let long_seq = vec![b'G'; 1_200];
    let long_qual = vec![32u8; 1_200];

    let mut add_read = |name: String, pos: usize, len: usize| {
        let s = if len == 1_200 {
            long_seq.clone()
        } else {
            seq[..len].to_vec()
        };
        let q = if len == 1_200 {
            long_qual.clone()
        } else {
            qual[..len].to_vec()
        };
        records.push(
            RecordBuf::builder()
                .set_name(name)
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, len)].into_iter().collect())
                .set_sequence(Sequence::from(s))
                .set_quality_scores(QualityScores::from(q))
                .build(),
        );
    };

    // Place dense reads up to 131_072 and trailing reads right after in the 128kb leaf bin (none >128kb span).
    for i in 0..350usize {
        add_read(format!("p128_{i:04}"), 120_000 + i * 31, 100);
    }
    add_read("span_128kb".to_string(), 130_600, 1_200);
    for i in 0..700usize {
        add_read(format!("after128_{i:04}"), 131_073 + i * 40, 100);
    }

    // Place reads across exact 1 Mb boundary (1_048_576) and dense trailing tail after 1_048_577.
    for i in 0..350usize {
        add_read(format!("p1m_{i:04}"), 1_040_000 + i * 24, 100);
    }
    add_read("span_1mb".to_string(), 1_048_100, 1_200);
    for i in 0..700usize {
        add_read(format!("after1m_{i:04}"), 1_048_577 + i * 40, 100);
    }

    records.sort_by_key(|r| r.alignment_start());

    let bai_fix = TempBamFixture::create(&header, &records, true)?;
    let (csi_fix, _csi_path) = TempBamFixture::create_with_csi(&header, &records)?;

    for path in [&bai_fix.bam_path, &csi_fix.bam_path] {
        let r = ParallelReader::builder(path).threads(4).build()?;
        let idx = r.index().unwrap();

        for reg_str in ["chr1:130000-131072", "chr1:1048000-1048576"] {
            let reg: Region = reg_str.parse().unwrap();
            let (tid, start, end) = crate::planner::resolve_closed_region(r.header(), &reg)?
                .expect("region starts inside the contig");
            let chunks = crate::planner::query_index_fast(idx, tid, start, end, true)?;
            assert!(!chunks.is_empty());

            // Must clamp strictly before trailing far blocks (i.e. < max file vpos) AND return 0 missing reads.
            let file_len = fs::metadata(path)?.len();
            let last_end_c = chunks.iter().map(|c| c.end().compressed()).max().unwrap();
            assert!(
                last_end_c < file_len,
                "{reg_str}: expected clamped max_off < file_len ({last_end_c} vs {file_len})"
            );

            let mut got_names: Vec<String> = r
                .par_fetch_regions(std::slice::from_ref(&reg), |_, rs| {
                    let mut v = Vec::new();
                    rs.for_each_record(|_, rec| {
                        v.push(String::from_utf8_lossy(rec.name().unwrap().as_ref()).into_owned());
                        Ok(())
                    })?;
                    Ok(v)
                })?
                .into_iter()
                .flatten()
                .collect();
            got_names.sort();

            let s_bp = start.get();
            let e_bp = end.get();
            let mut expected_names: Vec<String> = records
                .iter()
                .filter_map(|rec| {
                    let rs = rec.alignment_start()?.get();
                    let span = rec.cigar().alignment_span();
                    let re = rs + span - 1;
                    (re >= s_bp && rs <= e_bp)
                        .then(|| String::from_utf8_lossy(rec.name().unwrap().as_ref()).into_owned())
                })
                .collect();
            expected_names.sort();
            assert_eq!(got_names, expected_names, "mismatch on {reg_str}");
        }
    }

    Ok(())
}

#[test]
fn test_record_slab_multi_compaction_high_depth_stress() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut records = Vec::with_capacity(1_800);
    // ~1,800 staggered reads x ~350 bytes => ~630 KiB churn over >256 KiB SLAB_COMPACT_THRESHOLD.
    for i in 0..1_800usize {
        let start = 1_000 + (i / 4) * 3;
        let len = 180usize;
        let mut seq = Vec::with_capacity(len);
        let mut qual = Vec::with_capacity(len);
        for j in 0..len {
            seq.push(b"ACGT"[(i + j) & 3]);
            qual.push(15 + ((i + j) % 25) as u8);
        }
        let cigar = if i % 5 == 0 {
            vec![
                Op::new(Kind::Match, 80),
                Op::new(Kind::Insertion, 4),
                Op::new(Kind::Match, 96),
            ]
        } else if i % 7 == 0 {
            vec![
                Op::new(Kind::Match, 60),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Match, 120),
            ]
        } else {
            vec![Op::new(Kind::Match, len)]
        };

        records.push(
            RecordBuf::builder()
                .set_name(format!("slab_long_read_name_{i:05}_{:032}", i * 7))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(cigar.into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;
    let region: Region = "chr1:900-2600".parse().unwrap();
    let cfg = PileupConfig::default()
        .with_max_depth(10_000)
        .with_min_base_quality(20);

    let r1 = ParallelReader::builder(&fix.bam_path).threads(1).build()?;
    let r4 = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(16 * 1024))
        .build()?;

    let collect_cols = |reader: &ParallelReader| -> io::Result<Vec<(usize, usize, u64)>> {
        reader.pileup(&region).config(cfg).map(|col| {
            let mut hash = 0u64;
            for seg in col.segments() {
                let raw_copy = seg.to_raw_record();
                assert_eq!(seg.raw_bytes(), raw_copy.as_bytes());
                let q = u64::from(seg.qual().unwrap_or(0));
                let b = u64::from(seg.base().unwrap_or(0));
                let name_len = seg.record().name().map(|n| n.len()).unwrap_or(0) as u64;
                hash = hash
                    .wrapping_mul(131)
                    .wrapping_add((b << 16) ^ (q << 8) ^ name_len);
            }
            Ok((col.pos(), col.aligned_depth(), hash))
        })
    };

    let cols_1t = collect_cols(&r1)?;
    let cols_4t = collect_cols(&r4)?;
    assert_eq!(cols_1t, cols_4t);
    assert!(!cols_1t.is_empty());

    // Cross-check aligned depth sum against par_depth at exact positions when min_bq=0.
    let depths = r4.par_depth(&region)?;
    let cols_bq0 = r4
        .pileup(&region)
        .config(cfg.with_min_base_quality(0))
        .map(|col| Ok((col.pos(), col.aligned_depth())))?;
    for (pos, d) in cols_bq0 {
        assert_eq!(d, depths[pos - 900] as usize, "depth mismatch at pos={pos}");
    }

    Ok(())
}

#[test]
fn test_region_record_stream_nested_overlapping_targets() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut records = Vec::new();
    for i in 0..400usize {
        let start = 1_000 + i * 35;
        // Mix long 1_200 bp reads followed by short 60 bp reads to test non-monotonic end pruning!
        let len = if i % 9 == 0 { 1_200usize } else { 60usize };
        records.push(
            RecordBuf::builder()
                .set_name(format!("nest_{i:04}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, len)].into_iter().collect())
                .set_sequence(Sequence::from(vec![b'A'; len]))
                .set_quality_scores(QualityScores::from(vec![30u8; len]))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &records, true)?;
    let reader = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(16 * 1024 * 1024)
                .with_merge_gap_bytes(16 * 1024 * 1024),
        )
        .build()?;

    let mut targets: Vec<Region> = vec!["chr1:1000-15000".parse().unwrap()];
    for k in 0..250usize {
        let p = 1_050 + k * 55;
        targets.push(format!("chr1:{p}-{p}").parse().unwrap());
    }

    // Confirm single coalesced non-monotonic task.
    let planned = reader.plan_regions(&targets)?;
    assert_eq!(planned.len(), 1);
    assert!(!planned[0].targets.windows(2).all(|w| w[0].end <= w[1].end));

    let mut got_hits: Vec<(usize, String)> = reader
        .par_fetch_regions(&targets, |_, rs| {
            let mut local = Vec::new();
            rs.for_each_record(|orig_idx, rec| {
                local.push((
                    orig_idx,
                    String::from_utf8_lossy(rec.name().unwrap().as_ref()).into_owned(),
                ));
                Ok(())
            })?;
            Ok(local)
        })?
        .into_iter()
        .flatten()
        .collect();
    got_hits.sort();

    // Brute-force intersection oracle over targets.
    let mut expected_hits: Vec<(usize, String)> = Vec::new();
    for (orig_idx, reg) in targets.iter().enumerate() {
        let (_, ts, te) = crate::planner::resolve_closed_region(reader.header(), reg)?
            .expect("region starts inside the contig");
        let (ts_bp, te_bp) = (ts.get(), te.get());
        for rec in &records {
            let rs = rec.alignment_start().unwrap().get();
            let span = rec.cigar().alignment_span();
            let re = rs + span - 1;
            if re >= ts_bp && rs <= te_bp {
                expected_hits.push((
                    orig_idx,
                    String::from_utf8_lossy(rec.name().unwrap().as_ref()).into_owned(),
                ));
            }
        }
    }
    expected_hits.sort();
    assert_eq!(got_hits, expected_hits);

    Ok(())
}

#[test]
fn test_multi_bam_progress_batching_and_ordered_stream_pool_reuse() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut recs = Vec::new();
    // Write enough reads across chr1 to span multiple BGZF blocks cleanly.
    for i in 0..1_200usize {
        let flags = if i % 4 == 0 {
            Flags::DUPLICATE
        } else {
            Flags::empty()
        };
        recs.push(
            RecordBuf::builder()
                .set_name(format!("prog_read_{i:04}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(1_000 + i * 90).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 120)].into_iter().collect())
                .set_sequence(Sequence::from(vec![b'C'; 120]))
                .set_quality_scores(QualityScores::from(vec![30u8; 120]))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &recs, true)?;
    let progress = Progress::new();
    let filter = RecordFilter::mapped_primary();

    let r1 = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .filter(filter)
        .progress(progress.clone())
        .plan_config(PlanConfig::default().with_target_chunk_bytes(8 * 1024))
        .build()?;
    let r2 = ParallelReader::builder(&fix.bam_path)
        .threads(2)
        .filter(filter)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(8 * 1024))
        .build()?;

    let reg: Region = "chr1:1-150000".parse().unwrap();
    let multi = MultiBamReader::new(vec![r1, r2])?;
    multi.par_pileup(&reg, PileupConfig::default(), |_| Ok(()))?;
    let snap = progress.snapshot();
    assert!(snap.blocks_inflated > 0);
    assert!(snap.records_passed >= 900);
    assert!(snap.records_filtered >= 300);

    // Exercise pooled ordered streams on both `ParallelReader::par_windows_ordered` and `MultiBamReader::par_windows_ordered`.
    progress.reset();
    let mut win_sum = 0usize;
    multi.readers()[0].par_windows_ordered(
        Some(std::slice::from_ref(&reg)),
        2,
        || (),
        |_, task, ws| {
            let (es, ee) = task.emit_range();
            let mut c = 0usize;
            ws.for_each_record(|rec| {
                if let Some(Ok(pos)) = rec.alignment_start()
                    && (es..=ee).contains(&pos.get())
                {
                    c += 1;
                }
                Ok(())
            })?;
            Ok(c)
        },
        |_, c| {
            win_sum += c;
            Ok(())
        },
    )?;
    assert_eq!(win_sum, 900);
    assert!(progress.snapshot().records_passed >= 900);

    let mut multi_ord_sum = 0usize;
    multi.par_windows_ordered(
        Some(std::slice::from_ref(&reg)),
        2,
        || (),
        |_, task, streams| {
            let (es, ee) = task.emit_range();
            let mut c = 0usize;
            streams.for_each_record(0, |rec| {
                if let Some(Ok(pos)) = rec.alignment_start()
                    && (es..=ee).contains(&pos.get())
                {
                    c += 1;
                }
                Ok(())
            })?;
            Ok(c)
        },
        |_, c| {
            multi_ord_sum += c;
            Ok(())
        },
    )?;
    assert_eq!(multi_ord_sum, win_sum);

    Ok(())
}

fn build_synthetic_bgzf_block(flg: u8, deflate_payload: &[u8], crc: u32, isize: u32) -> Vec<u8> {
    let total = 18 + deflate_payload.len() + 8;
    let bsize = u16::try_from(total - 1).unwrap();
    let mut blk = Vec::with_capacity(total);
    blk.extend_from_slice(&[0x1f, 0x8b, 0x08, flg]);
    blk.extend_from_slice(&[0u8; 6]); // MTIME, XFL, OS
    blk.extend_from_slice(&6u16.to_le_bytes()); // XLEN = 6
    blk.extend_from_slice(b"BC");
    blk.extend_from_slice(&2u16.to_le_bytes()); // SLEN = 2
    blk.extend_from_slice(&bsize.to_le_bytes());
    blk.extend_from_slice(deflate_payload);
    blk.extend_from_slice(&crc.to_le_bytes());
    blk.extend_from_slice(&isize.to_le_bytes());
    blk
}

#[test]
fn test_bgzf_strict_flg_and_isize0_payload_validation() {
    use crate::block_stream::{inflate_bgzf_slice, parse_bgzf_header, peek_bgzf_block_total};

    // Valid canonical BGZF EOF block: FLG == 0x04, payload = [0x03, 0x00], crc = 0, isize = 0.
    let eof_blk = build_synthetic_bgzf_block(0x04, &[0x03, 0x00], 0, 0);
    assert_eq!(peek_bgzf_block_total(&eof_blk), Some(eof_blk.len()));
    let mut decomp = libdeflater::Decompressor::new();
    let mut dst = vec![0u8; 64 * 1024];
    assert_eq!(
        inflate_bgzf_slice(&eof_blk, 0, &mut decomp, &mut dst, true).unwrap(),
        (eof_blk.len(), 0)
    );

    // Valid stored non-canonical empty deflate block ([0x01, 0x00, 0x00, 0xff, 0xff]).
    let empty_stored = build_synthetic_bgzf_block(0x04, &[0x01, 0x00, 0x00, 0xff, 0xff], 0, 0);
    assert_eq!(
        inflate_bgzf_slice(&empty_stored, 0, &mut decomp, &mut dst, true).unwrap(),
        (empty_stored.len(), 0)
    );

    // Non-0x04 FLG values (FNAME=0x08, FCOMMENT=0x10, FHCRC=0x02, FEXTRA|FNAME=0x0C, 0x00).
    for bad_flg in [0x00u8, 0x02, 0x08, 0x10, 0x0c, 0x24] {
        let bad = build_synthetic_bgzf_block(bad_flg, &[0x03, 0x00], 0, 0);
        assert!(
            parse_bgzf_header(&bad, 0).is_err(),
            "parse_bgzf_header must reject FLG=0x{bad_flg:02x}"
        );
        assert!(
            peek_bgzf_block_total(&bad).is_none(),
            "peek_bgzf_block_total must reject FLG=0x{bad_flg:02x}"
        );
    }

    // Corrupt isize=0 block with crc=0 and garbage non-empty DEFLATE payload must be rejected.
    let bad_empty = build_synthetic_bgzf_block(0x04, &[0xff, 0xff, 0xde, 0xad, 0xbe, 0xef], 0, 0);
    assert!(inflate_bgzf_slice(&bad_empty, 0, &mut decomp, &mut dst, true).is_err());

    // Empty isize=0 payload that decompresses to >0 bytes must fail ISIZE mismatch or InsufficientSpace.
    let raw_hello = [0x01u8, 0x01, 0x00, 0xfe, 0xff, b'X'];
    let mismatch_empty = build_synthetic_bgzf_block(0x04, &raw_hello, 0, 0);
    assert!(inflate_bgzf_slice(&mismatch_empty, 0, &mut decomp, &mut dst, true).is_err());
}

#[test]
fn test_block_stream_active_slot_cache_hits_mmap_and_straddle_paths() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut recs = Vec::new();
    // Create records with 200bp sequences so multiple records share single BGZF blocks,
    // plus enough records to straddle BGZF block boundaries (>65 KiB uncompressed).
    for i in 0..400usize {
        recs.push(
            RecordBuf::builder()
                .set_name(format!("bs_{i:04}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(100 + i * 100).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 220)].into_iter().collect())
                .set_sequence(Sequence::from(vec![b'A'; 220]))
                .set_quality_scores(QualityScores::from(vec![30u8; 220]))
                .build(),
        );
    }
    let fix = TempBamFixture::create(&header, &recs, true)?;
    let r = ParallelReader::builder(&fix.bam_path).threads(1).build()?;
    let h_end = r.header_end();
    let file_len = fs::metadata(&fix.bam_path)?.len();
    let file = Arc::new(File::open(&fix.bam_path)?);

    // 1. Active-slot bypass cache_hits tracking in both stream_raw_bytes and next_raw_record_into.
    for mode in [IoMode::Pread, IoMode::Mmap] {
        let prog = Progress::new();
        let src = crate::block_stream::BlockSource::open(Arc::clone(&file), file_len, mode)?;
        let mut bs = BlockStream::from_source(
            src,
            true,
            RecordFilter::all(),
            None,
            None,
            Some(prog.clone()),
        )?;
        let eof_v = bgzf::VirtualPosition::new(file_len.min((1u64 << 48) - 1), 0).unwrap();

        let mut c1 = 0usize;
        bs.stream_raw_while(h_end, eof_v, |_, _| {
            c1 += 1;
            Ok(c1 < 2)
        })?;
        assert_eq!(c1, 2);
        // Subsequent calls starting in the SAME active BGZF block must trigger active-slot cache hits.
        let mut started = false;
        let mut raw_rec = crate::RawRecord::default();
        let got = bs.next_raw_record_into(h_end, eof_v, file_len, &mut started, &mut raw_rec)?;
        assert!(got);
        bs.stream_raw_while(h_end, eof_v, |_, _| Ok(false))?;
        let snap = prog.snapshot();
        assert!(
            snap.cache_hits >= 1,
            "expected active-slot cache_hits >= 1 in mode={mode:?}, got {}",
            snap.cache_hits
        );

        // Cancel propagation in both Mmap & Pread.
        let cancel = CancelToken::new();
        cancel.cancel();
        let csrc = crate::block_stream::BlockSource::open(Arc::clone(&file), file_len, mode)?;
        let mut cbs =
            BlockStream::from_source(csrc, true, RecordFilter::all(), Some(cancel), None, None)?;
        assert!(!cbs.stream_range_while(h_end, eof_v, |_| Ok(true))?);
        let mut c_started = false;
        assert!(!cbs.next_raw_record_into(h_end, eof_v, file_len, &mut c_started, &mut raw_rec)?);
    }

    // 2. Truncated BAM straddle error handling cleanly returns Err instead of panicking.
    let trunc_path = fix.dir.join("trunc_straddle.bam");
    let raw_bam = fs::read(&fix.bam_path)?;
    // Strip the final 28-byte EOF block and chop mid-way so a block_size or record straddle hits EOF.
    let cut = raw_bam.len().saturating_sub(40);
    fs::write(&trunc_path, &raw_bam[..cut])?;
    let trunc_file = Arc::new(File::open(&trunc_path)?);
    let mut tbs = BlockStream::with_options(
        trunc_file,
        cut as u64,
        IoMode::Mmap,
        true,
        RecordFilter::all(),
    )?;
    let eof_trunc = bgzf::VirtualPosition::new(cut as u64, 0).unwrap();
    let _ = tbs.stream_range(h_end, eof_trunc, |_| Ok(()));

    Ok(())
}

#[test]
fn test_ordered_bounded_worker_cap_lazy_init_cancel_and_errors() -> io::Result<()> {
    use crate::ordered::run_ordered_bounded;

    // 1. max_in_flight = 1 caps concurrently running producers to <= 1 even with 4 threads
    //    (`init` runs lazily once per producer job, never more than once per task).
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(4)
        .build()
        .unwrap();
    let init_calls = AtomicUsize::new(0);
    let running = AtomicUsize::new(0);
    let max_running = AtomicUsize::new(0);
    let cancel = CancelToken::new();
    let tasks: Vec<usize> = (0..12).collect();
    let mut emitted = Vec::new();
    run_ordered_bounded(
        Some(&pool),
        &tasks,
        1,
        &cancel,
        || false,
        || {
            init_calls.fetch_add(1, Ordering::Relaxed);
            Ok(())
        },
        |_, &t| {
            let now = running.fetch_add(1, Ordering::SeqCst) + 1;
            max_running.fetch_max(now, Ordering::SeqCst);
            std::thread::yield_now();
            running.fetch_sub(1, Ordering::SeqCst);
            Ok(t * 2)
        },
        |idx, val| {
            assert_eq!(val, idx * 2);
            emitted.push(val);
            Ok(())
        },
    )?;
    assert!((1..=12).contains(&init_calls.load(Ordering::Relaxed)));
    assert_eq!(max_running.load(Ordering::SeqCst), 1);
    assert_eq!(emitted, (0..12).map(|x| x * 2).collect::<Vec<_>>());

    // 2. init() returning Err aborts cleanly and propagates Err.
    let cancel_init = CancelToken::new();
    let err_init = run_ordered_bounded(
        Some(&pool),
        &tasks,
        2,
        &cancel_init,
        || false,
        || -> io::Result<()> { Err(io::Error::other("init boom")) },
        |_, &t| Ok(t),
        |_, _| Ok(()),
    )
    .unwrap_err();
    assert!(err_init.to_string().contains("init boom"));
    assert!(cancel_init.is_cancelled());

    // 3. Consumer returning Err cancels workers waiting on cvar and returns Err.
    let cancel_cons = CancelToken::new();
    let err_cons = run_ordered_bounded(
        Some(&pool),
        &tasks,
        2,
        &cancel_cons,
        || false,
        || Ok(()),
        |_, &t| {
            std::thread::sleep(std::time::Duration::from_millis(2));
            Ok(t)
        },
        |idx, _| {
            if idx == 2 {
                Err(io::Error::other("consumer stop"))
            } else {
                Ok(())
            }
        },
    )
    .unwrap_err();
    assert!(err_cons.to_string().contains("consumer stop"));
    assert!(cancel_cons.is_cancelled());

    // 4. External user cancel stops cleanly without running leftover init/tasks.
    let user_cancel = Arc::new(std::sync::atomic::AtomicBool::new(true));
    let cancel_ext = CancelToken::new();
    let init_ext = AtomicUsize::new(0);
    run_ordered_bounded(
        Some(&pool),
        &tasks,
        2,
        &cancel_ext,
        || user_cancel.load(Ordering::Relaxed),
        || {
            init_ext.fetch_add(1, Ordering::Relaxed);
            Ok(())
        },
        |_, &t| Ok(t),
        |_, _| Ok(()),
    )?;
    assert_eq!(init_ext.load(Ordering::Relaxed), 0);

    Ok(())
}

#[test]
fn test_unindexed_sync_dynamic_long_reads_over_four_bgzf_blocks() -> io::Result<()> {
    let header = sam::Header::builder()
        .set_header(
            sam::header::record::value::Map::<
                sam::header::record::value::map::header::Header,
            >::builder()
            .insert(
                sam::header::record::value::map::header::tag::SORT_ORDER,
                sam::header::record::value::map::header::sort_order::COORDINATE,
            )
            .build()
            .unwrap(),
        )
        .add_reference_sequence(
            "chr1",
            sam::header::record::value::Map::<
                sam::header::record::value::map::ReferenceSequence,
            >::new(NonZero::new(20_000_000).unwrap()),
        )
        .build();

    // Synthesize 28 long PacBio/ONT-like reads (~95 KiB uncompressed each with pseudo-random
    // bases so BGZF compressed size exceeds 512 KiB across 15+ BGZF blocks, meaning 4 records
    // span ~380 KiB > old LOOKAHEAD_BLOCKS * 64 KiB = 256 KiB).
    let bases = *b"ACGT";
    let read_len = 80_000usize;
    let mut seq_bytes = Vec::with_capacity(read_len);
    let mut rng = 0x9e37_79b9_7f4a_7c15u64;
    for _ in 0..read_len {
        rng ^= rng >> 12;
        rng ^= rng << 25;
        rng ^= rng >> 27;
        seq_bytes.push(bases[((rng.wrapping_mul(0x2545_f491_4f6c_dd1d)) >> 60) as usize & 3]);
    }
    let qual_bytes: Vec<u8> = (0..read_len).map(|i| 20 + (i % 15) as u8).collect();

    let mut recs = Vec::new();
    for i in 0..28usize {
        recs.push(
            RecordBuf::builder()
                .set_name(format!("ont_long_read_{i:04}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(1_000 + i * 90_000).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, read_len)].into_iter().collect())
                .set_sequence(Sequence::from(seq_bytes.clone()))
                .set_quality_scores(QualityScores::from(qual_bytes.clone()))
                .build(),
        );
    }

    let fix = TempBamFixture::create(&header, &recs, true)?;
    let par = ParallelReader::builder(&fix.bam_path)
        .allow_unindexed(true)
        .threads(4)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(128 * 1024))
        .build()?;

    let chunks = par.plan_whole_file_chunks(&CancelToken::new())?;
    assert!(
        chunks.len() > 1,
        "expected dynamic >4-block sync to find multiple split points, got {} chunks",
        chunks.len()
    );

    let mut got_names: Vec<String> = par.par_filter_map_records(|rec| {
        Ok(Some(
            String::from_utf8_lossy(rec.name().unwrap().as_ref()).into_owned(),
        ))
    })?;
    got_names.sort();
    let expected: Vec<String> = (0..28).map(|i| format!("ont_long_read_{i:04}")).collect();
    assert_eq!(got_names, expected);

    Ok(())
}

#[test]
fn test_par_depth_diff_array_exact_parity_oracle() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut recs = Vec::new();
    // Mix 1-op (M, =, X) and complex multi-op (S, I, D, N, M, H, P), overlapping boundaries,
    // high depth, and filtered records.
    for i in 0..180usize {
        let start = 950 + (i % 45) * 7;
        let (ops, qlen) = match i % 4 {
            0 => (vec![Op::new(Kind::Match, 80)], 80usize), // 1-op M
            1 => (vec![Op::new(Kind::SequenceMatch, 60)], 60usize), // 1-op =
            2 => (vec![Op::new(Kind::SequenceMismatch, 45)], 45usize), // 1-op X
            _ => (
                vec![
                    Op::new(Kind::HardClip, 4),
                    Op::new(Kind::SoftClip, 5),
                    Op::new(Kind::Match, 15),
                    Op::new(Kind::Insertion, 3),
                    Op::new(Kind::Deletion, 4),
                    Op::new(Kind::SequenceMatch, 12),
                    Op::new(Kind::Skip, 10),
                    Op::new(Kind::SequenceMismatch, 18),
                    Op::new(Kind::Pad, 2),
                    Op::new(Kind::SoftClip, 3),
                ],
                5 + 15 + 3 + 12 + 18 + 3,
            ),
        };
        let flags = if i % 11 == 0 {
            Flags::SECONDARY
        } else {
            Flags::empty()
        };
        recs.push(
            RecordBuf::builder()
                .set_name(format!("dep_{i:04}"))
                .set_flags(flags)
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(start).unwrap())
                .set_mapping_quality(MappingQuality::new(40).unwrap())
                .set_cigar(ops.into_iter().collect())
                .set_sequence(Sequence::from(vec![b'G'; qlen]))
                .set_quality_scores(QualityScores::from(vec![35u8; qlen]))
                .build(),
        );
    }
    recs.sort_by_key(|r| r.alignment_start().unwrap().get());

    let fix = TempBamFixture::create(&header, &recs, true)?;
    let filter = RecordFilter::mapped_primary();
    let region: Region = "chr1:960-1320".parse().unwrap();
    let empty_region: Region = "chr1:50000-50050".parse().unwrap();

    // Independent naive per-base reference oracle (matching noodles_util Depth / samtools depth).
    let (start_bp, end_bp) = (960usize, 1320usize);
    let mut expected = vec![0u32; end_bp - start_bp + 1];
    for rec in &recs {
        if rec.flags().contains(Flags::SECONDARY) {
            continue;
        }
        let mut ref_pos = rec.alignment_start().unwrap().get();
        for op in rec.cigar().as_ref() {
            match op.kind() {
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                    for p in ref_pos..ref_pos + op.len() {
                        if (start_bp..=end_bp).contains(&p) {
                            expected[p - start_bp] += 1;
                        }
                    }
                    ref_pos += op.len();
                }
                Kind::Deletion | Kind::Skip => ref_pos += op.len(),
                _ => {}
            }
        }
    }

    for threads in [1usize, 2, 4] {
        let r = ParallelReader::builder(&fix.bam_path)
            .threads(threads)
            .filter(filter)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(256))
            .build()?;
        assert_eq!(
            r.par_depth(&region)?,
            expected,
            "par_depth threads={threads}"
        );

        let win_concat: Vec<u32> = r
            .par_depth_windows(Some(std::slice::from_ref(&region)), |_, sl| Ok(sl.to_vec()))?
            .into_iter()
            .flatten()
            .collect();
        assert_eq!(win_concat, expected, "par_depth_windows threads={threads}");

        assert_eq!(r.par_depth(&empty_region)?, vec![0u32; 51]);
    }

    Ok(())
}

#[test]
fn test_multi_bam_par_pileup_sites_parity_and_edge_cases() -> io::Result<()> {
    let header_all = make_coord_sorted_header();
    // Contig header lacking chr2 in BAM 2 to test missing-contig sample handling across cohorts.
    let header_chr1_only = sam::Header::builder()
        .set_header(
            sam::header::record::value::Map::<
                sam::header::record::value::map::header::Header,
            >::builder()
            .insert(
                sam::header::record::value::map::header::tag::SORT_ORDER,
                sam::header::record::value::map::header::sort_order::COORDINATE,
            )
            .build()
            .unwrap(),
        )
        .add_reference_sequence(
            "chr1",
            sam::header::record::value::Map::<
                sam::header::record::value::map::ReferenceSequence,
            >::new(NonZero::new(200_000).unwrap()),
        )
        .build();

    let mut recs0 = Vec::new();
    let mut recs1 = Vec::new();
    let mut recs2 = Vec::new();
    for i in 0..80usize {
        let s = 1_000 + i * 25;
        let ops = [
            Op::new(Kind::Match, 20),
            Op::new(Kind::Deletion, 2),
            Op::new(Kind::Match, 25),
        ];
        let make_rec = |prefix: &str, ref_id: usize, pos: usize| {
            RecordBuf::builder()
                .set_name(format!("{prefix}_{i:03}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(ref_id)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(50).unwrap())
                .set_cigar(ops.into_iter().collect())
                .set_sequence(Sequence::from(vec![b'T'; 45]))
                .set_quality_scores(QualityScores::from(vec![30u8; 45]))
                .build()
        };
        recs0.push(make_rec("b0", 0, s));
        if i % 2 == 0 {
            recs1.push(make_rec("b1", 0, s));
        }
        if i % 3 == 0 {
            recs2.push(make_rec("b2", 0, s));
        }
    }
    // Add chr2 reads to BAM 0 & BAM 1 only.
    for i in 0..10usize {
        let r = RecordBuf::builder()
            .set_name(format!("c2_{i:02}"))
            .set_flags(Flags::empty())
            .set_reference_sequence_id(1)
            .set_alignment_start(Position::try_from(500 + i * 10).unwrap())
            .set_mapping_quality(MappingQuality::new(50).unwrap())
            .set_cigar([Op::new(Kind::Match, 30)].into_iter().collect())
            .set_sequence(Sequence::from(vec![b'A'; 30]))
            .set_quality_scores(QualityScores::from(vec![32u8; 30]))
            .build();
        recs0.push(r.clone());
        if i % 2 == 1 {
            recs1.push(r);
        }
    }

    let fix0_bai = TempBamFixture::create(&header_all, &recs0, true)?;
    let (fix1_csi, _) = TempBamFixture::create_with_csi(&header_all, &recs1)?;
    let fix2_bai = TempBamFixture::create(&header_chr1_only, &recs2, true)?;

    // Deliberately include unsorted, overlapping, adjacent, chr2, and empty sites.
    let sites: Vec<Region> = vec![
        "chr1:1200-1202".parse().unwrap(),
        "chr1:1201-1203".parse().unwrap(),
        "chr1:1020-1020".parse().unwrap(),
        "chr1:1450-1450".parse().unwrap(),
        "chr1:50000-50000".parse().unwrap(),
        "chr2:515-515".parse().unwrap(),
        "chr2:525-525".parse().unwrap(),
    ];

    let target_positions: std::collections::BTreeSet<(String, usize)> = [
        ("chr1", 1020),
        ("chr1", 1200),
        ("chr1", 1201),
        ("chr1", 1202),
        ("chr1", 1203),
        ("chr1", 1450),
        ("chr1", 50000),
        ("chr2", 515),
        ("chr2", 525),
    ]
    .into_iter()
    .map(|(c, p)| (c.to_string(), p))
    .collect();

    for skip_empty in [true, false] {
        let pcfg = PileupConfig::default()
            .with_min_base_quality(15)
            .with_skip_empty(skip_empty);
        let r0 = ParallelReader::builder(&fix0_bai.bam_path)
            .threads(2)
            .io_mode(IoMode::Pread)
            .filter(RecordFilter::mapped_primary())
            .build()?;
        let r1 = ParallelReader::builder(&fix1_csi.bam_path)
            .threads(2)
            .io_mode(IoMode::Mmap)
            .filter(RecordFilter::mapped_primary())
            .build()?;
        let r2 = ParallelReader::builder(&fix2_bai.bam_path)
            .threads(2)
            .io_mode(IoMode::Pread)
            .filter(RecordFilter::mapped_primary())
            .build()?;

        let expected_0: Vec<(usize, usize)> = r0
            .par_pileup_sites(&sites, pcfg, Vec::new, |v, col| {
                v.push((col.pos(), col.aligned_depth()));
                Ok(())
            })?
            .into_iter()
            .flatten()
            .collect();
        let expected_win: Vec<(String, usize, [usize; 3])> = {
            let multi_tmp = MultiBamReader::new(vec![
                ParallelReader::builder(&fix0_bai.bam_path)
                    .filter(RecordFilter::mapped_primary())
                    .build()?,
                ParallelReader::builder(&fix1_csi.bam_path)
                    .filter(RecordFilter::mapped_primary())
                    .build()?,
                ParallelReader::builder(&fix2_bai.bam_path)
                    .filter(RecordFilter::mapped_primary())
                    .build()?,
            ])?;
            let wide: Vec<Region> = vec![
                "chr1:1000-2000".parse().unwrap(),
                "chr1:50000-50000".parse().unwrap(),
                "chr2:500-600".parse().unwrap(),
            ];
            multi_tmp
                .par_pileup_windows(Some(&wide), pcfg, Vec::new, |v, _, col| {
                    let key = (col.reference_name().to_string(), col.pos());
                    if target_positions.contains(&key) {
                        v.push((
                            key.0,
                            key.1,
                            [
                                col.sample(0).aligned_depth(),
                                col.sample(1).aligned_depth(),
                                col.sample(2).aligned_depth(),
                            ],
                        ));
                    }
                    Ok(())
                })?
                .into_iter()
                .flatten()
                .collect()
        };

        let multi = MultiBamReader::new(vec![r0, r1, r2])?;
        let got: Vec<(String, usize, [usize; 3])> = multi
            .par_pileup_sites(&sites, pcfg, Vec::new, |v, col| {
                v.push((
                    col.reference_name().to_string(),
                    col.pos(),
                    [
                        col.sample(0).aligned_depth(),
                        col.sample(1).aligned_depth(),
                        col.sample(2).aligned_depth(),
                    ],
                ));
                Ok(())
            })?
            .into_iter()
            .flatten()
            .collect();

        assert_eq!(
            got, expected_win,
            "MultiBamReader::par_pileup_sites vs windows mismatch skip_empty={skip_empty}"
        );
        if !skip_empty {
            assert_eq!(got.len(), target_positions.len());
            assert_eq!(
                got.iter().map(|(_, p, d)| (*p, d[0])).collect::<Vec<_>>(),
                expected_0
            );
            // Site on chr2 in missing-contig BAM 2 must cleanly return 0 depth.
            assert_eq!(got.last().unwrap().2[2], 0);
        }
    }

    Ok(())
}

#[test]
fn test_decode_sequence_pair_lut_and_segment_raw_accessors() -> io::Result<()> {
    let header = make_coord_sorted_header();
    // Cover empty sequence, odd/even lengths, and all 16 BAM 4-bit IUPAC nibble codes.
    let iupac_all: Vec<u8> = b"=ACMGRSVTWYHKDBN".to_vec();
    let odd_seq: Vec<u8> = b"ACGTN=ACMGRSVTWYH".to_vec(); // 17 bases (odd)
    let even_seq: Vec<u8> = [iupac_all.clone(), iupac_all.clone()].concat(); // 32 bases (even)

    let recs = vec![
        RecordBuf::builder()
            .set_name("empty_seq")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(42).unwrap())
            .set_cigar([Op::new(Kind::Match, 5)].into_iter().collect())
            .build(),
        RecordBuf::builder()
            .set_name("odd_read_17")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(55).unwrap())
            .set_cigar([Op::new(Kind::Match, odd_seq.len())].into_iter().collect())
            .set_sequence(Sequence::from(odd_seq.clone()))
            .set_quality_scores(QualityScores::from(vec![31u8; odd_seq.len()]))
            .build(),
        RecordBuf::builder()
            .set_name("iupac_32")
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(100).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar([Op::new(Kind::Match, even_seq.len())].into_iter().collect())
            .set_sequence(Sequence::from(even_seq.clone()))
            .set_quality_scores(QualityScores::from(
                (0..even_seq.len())
                    .map(|k| 10 + k as u8)
                    .collect::<Vec<_>>(),
            ))
            .build(),
    ];

    let fix = TempBamFixture::create(&header, &recs, true)?;
    let reader = ParallelReader::builder(&fix.bam_path).threads(1).build()?;

    let reg: Region = "chr1:100-100".parse().unwrap();
    let mut seen: Vec<(String, String)> = reader
        .pileup(&reg)
        .map(|col| {
            let mut seq_buf = vec![b'X'; 99];
            let mut seq_str = String::from("dirty_initial_capacity");
            let mut local = Vec::new();
            for seg in col.segments() {
                let rec = seg.record();
                let upstream_seq: Vec<u8> = rec.sequence().iter().collect();
                let mut rec_buf = Vec::new();
                let mut rec_str = String::new();
                rec.decode_sequence_into(&mut rec_buf);
                rec.decode_sequence_string_into(&mut rec_str);
                assert_eq!(rec_buf, upstream_seq);
                assert_eq!(rec_str.as_bytes(), upstream_seq.as_slice());

                seg.decode_sequence_into(&mut seq_buf);
                seg.decode_sequence_string_into(&mut seq_str);
                assert_eq!(seq_buf, upstream_seq);
                assert_eq!(seq_str.as_bytes(), upstream_seq.as_slice());

                let rec_name: &[u8] = rec.name().map_or(&[][..], |n| n.as_ref());
                assert_eq!(seg.raw_name_bytes(), rec_name);
                assert_eq!(seg.quality_scores_bytes(), rec.quality_scores().as_ref());
                local.push((
                    std::str::from_utf8(seg.raw_name_bytes())
                        .unwrap()
                        .to_string(),
                    seq_str.clone(),
                ));
            }
            Ok(local)
        })?
        .into_iter()
        .flatten()
        .collect();
    seen.sort();
    assert_eq!(
        seen,
        vec![
            ("empty_seq".to_string(), String::new()),
            ("iupac_32".to_string(), String::from_utf8(even_seq).unwrap()),
            (
                "odd_read_17".to_string(),
                String::from_utf8(odd_seq).unwrap()
            ),
        ]
    );

    Ok(())
}

#[test]
fn test_par_pileup_sites_fold_and_windows_fold_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let recs = make_synthetic_records(false);
    let sites: Vec<Region> = (0..18usize)
        .map(|k| {
            format!("chr1:{}-{}", 500 + k * 4_500, 505 + k * 4_500)
                .parse()
                .unwrap()
        })
        .chain(std::iter::once("chr2:200-220".parse().unwrap()))
        .collect();

    for use_bai in [true, false] {
        let fix = if use_bai {
            TempBamFixture::create(&header, &recs, true)?
        } else {
            TempBamFixture::create_with_csi(&header, &recs)?.0
        };
        for mode in [IoMode::Pread, IoMode::Mmap] {
            for skip_empty in [true, false] {
                let pcfg = PileupConfig::default()
                    .with_min_base_quality(12)
                    .with_skip_empty(skip_empty);
                let r = ParallelReader::builder(&fix.bam_path)
                    .threads(4)
                    .io_mode(mode)
                    .filter(RecordFilter::mapped_primary())
                    .plan_config(PlanConfig::default().with_target_chunk_bytes(1024))
                    .build()?;

                let mut exp_sites: Vec<(usize, usize)> = r
                    .par_pileup_sites(&sites, pcfg, Vec::new, |v, col| {
                        v.push((col.pos(), col.aligned_depth()));
                        Ok(())
                    })?
                    .into_iter()
                    .flatten()
                    .collect();
                let mut got_sites: Vec<(usize, usize)> = r
                    .par_pileup_sites_fold(&sites, pcfg, Vec::new, |v, col| {
                        v.push((col.pos(), col.aligned_depth()));
                        Ok(())
                    })?
                    .into_iter()
                    .flatten()
                    .collect();
                exp_sites.sort_unstable();
                got_sites.sort_unstable();
                assert_eq!(got_sites, exp_sites);

                let reg: Region = "chr1:1-100000".parse().unwrap();
                let mut exp_win: Vec<(usize, usize)> = r
                    .par_pileup_windows(
                        Some(std::slice::from_ref(&reg)),
                        pcfg,
                        Vec::new,
                        |v, _, col| {
                            v.push((col.pos(), col.aligned_depth()));
                            Ok(())
                        },
                    )?
                    .into_iter()
                    .flatten()
                    .collect();
                let mut got_win: Vec<(usize, usize)> = r
                    .par_pileup_windows_fold(
                        Some(std::slice::from_ref(&reg)),
                        pcfg,
                        Vec::new,
                        |v, _, col| {
                            v.push((col.pos(), col.aligned_depth()));
                            Ok(())
                        },
                    )?
                    .into_iter()
                    .flatten()
                    .collect();
                exp_win.sort_unstable();
                got_win.sort_unstable();
                assert_eq!(got_win, exp_win);
            }
        }
    }

    Ok(())
}

#[test]
fn test_tls_stream_buffers_cache_hits_and_cross_bam_isolation() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let recs_a: Vec<RecordBuf> = (0..60usize)
        .map(|i| {
            RecordBuf::builder()
                .set_name(format!("bamA_{i:03}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(1_000 + i * 20).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 20)].into_iter().collect())
                .set_sequence(Sequence::from(vec![b'A'; 20]))
                .set_quality_scores(QualityScores::from(vec![30u8; 20]))
                .build()
        })
        .collect();
    let recs_b: Vec<RecordBuf> = (0..60usize)
        .map(|i| {
            RecordBuf::builder()
                .set_name(format!("bamB_{i:03}"))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(1_000 + i * 20).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 20)].into_iter().collect())
                .set_sequence(Sequence::from(vec![b'T'; 20]))
                .set_quality_scores(QualityScores::from(vec![30u8; 20]))
                .build()
        })
        .collect();

    let fix_a = TempBamFixture::create(&header, &recs_a, true)?;
    let fix_b = TempBamFixture::create(&header, &recs_b, true)?;

    let pool_a = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap(),
    );
    pool_a.install(crate::block_stream::clear_local_stream_buffers);
    let prog_a = Progress::new();
    let ra = ParallelReader::builder(&fix_a.bam_path)
        .thread_pool(Arc::clone(&pool_a))
        .progress(prog_a.clone())
        .build()?;
    let rb = ParallelReader::builder(&fix_b.bam_path)
        .threads(1)
        .io_mode(IoMode::Mmap)
        .build()?;

    let reg: Region = "chr1:1000-2500".parse().unwrap();
    // 1. Checkout BAM A (Pread), read & drop -> buffers return to the worker thread's TLS.
    let n_a1 = ra.par_query_fold(
        &reg,
        || 0usize,
        |c, rec| {
            let name: &[u8] = rec.name().unwrap().as_ref();
            assert!(name.starts_with(b"bamA_"));
            *c += 1;
            Ok(())
        },
    )?;
    assert_eq!(n_a1.into_iter().sum::<usize>(), 60);
    assert!(pool_a.install(crate::block_stream::local_stream_buffer_count) >= 1);

    // 2. Alternate to BAM B (Mmap) on another single-thread pool -> tests TLS Mmap/Pread isolation
    //    AND reuse within rb across multiple calls.
    let n_b = rb.par_query_fold(
        &reg,
        || 0usize,
        |c, rec| {
            let name: &[u8] = rec.name().unwrap().as_ref();
            assert!(name.starts_with(b"bamB_"));
            *c += 1;
            Ok(())
        },
    )?;
    assert_eq!(n_b.into_iter().sum::<usize>(), 60);

    // 3. Shared thread pool alternating A -> B -> A on the exact same worker thread!
    let shared_pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(1)
            .build()
            .unwrap(),
    );
    let ra_s = ParallelReader::builder(&fix_a.bam_path)
        .thread_pool(Arc::clone(&shared_pool))
        .build()?;
    let rb_s = ParallelReader::builder(&fix_b.bam_path)
        .thread_pool(Arc::clone(&shared_pool))
        .io_mode(IoMode::Mmap)
        .build()?;
    shared_pool.install(crate::block_stream::clear_local_stream_buffers);

    assert_eq!(
        ra_s.par_query_fold(
            &reg,
            || 0usize,
            |c, r| {
                let name: &[u8] = r.name().unwrap().as_ref();
                assert!(name.starts_with(b"bamA_"));
                *c += 1;
                Ok(())
            }
        )?
        .into_iter()
        .sum::<usize>(),
        60
    );
    assert_eq!(
        rb_s.par_query_fold(
            &reg,
            || 0usize,
            |c, r| {
                let name: &[u8] = r.name().unwrap().as_ref();
                assert!(name.starts_with(b"bamB_"));
                *c += 1;
                Ok(())
            }
        )?
        .into_iter()
        .sum::<usize>(),
        60
    );
    drop(rb_s);
    assert_eq!(
        ra_s.par_query_fold(
            &reg,
            || 0usize,
            |c, r| {
                let name: &[u8] = r.name().unwrap().as_ref();
                assert!(name.starts_with(b"bamA_"));
                *c += 1;
                Ok(())
            }
        )?
        .into_iter()
        .sum::<usize>(),
        60
    );
    assert!(shared_pool.install(crate::block_stream::local_stream_buffer_count) >= 1);
    assert!(prog_a.snapshot().blocks_inflated > 0);
    shared_pool.install(crate::block_stream::clear_local_stream_buffers);
    pool_a.install(crate::block_stream::clear_local_stream_buffers);

    Ok(())
}

#[test]
fn test_multi_bam_six_sample_parallel_site_planner_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut fixtures = Vec::new();
    let mut readers = Vec::new();
    for s in 0..6usize {
        let mut recs = Vec::new();
        for tid in 0..2usize {
            for i in 0..30usize {
                recs.push(
                    RecordBuf::builder()
                        .set_name(format!("s{s}_c{tid}_{i:02}"))
                        .set_flags(Flags::empty())
                        .set_reference_sequence_id(tid)
                        .set_alignment_start(Position::try_from(1_000 + i * 30).unwrap())
                        .set_mapping_quality(MappingQuality::new(50).unwrap())
                        .set_cigar([Op::new(Kind::Match, 25)].into_iter().collect())
                        .set_sequence(Sequence::from(vec![b'C'; 25]))
                        .set_quality_scores(QualityScores::from(vec![30u8; 25]))
                        .build(),
                );
            }
        }
        recs.sort_by_key(|r| {
            (
                r.reference_sequence_id().unwrap(),
                r.alignment_start().unwrap().get(),
            )
        });
        let fix = TempBamFixture::create(&header, &recs, true)?;
        let r = ParallelReader::builder(&fix.bam_path).threads(2).build()?;
        fixtures.push(fix);
        readers.push(r);
    }

    let sites: Vec<Region> = vec![
        "chr1:1010-1010".parse().unwrap(),
        "chr1:1310-1310".parse().unwrap(),
        "chr2:1010-1010".parse().unwrap(),
        "chr2:1310-1310".parse().unwrap(),
    ];
    let multi = MultiBamReader::new(readers)?;
    let got: Vec<(String, usize, usize)> = multi
        .par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |v, col| {
            let sum_d: usize = (0..6).map(|b| col.sample(b).aligned_depth()).sum();
            v.push((col.reference_name().to_string(), col.pos(), sum_d));
            Ok(())
        })?
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(got.len(), 4);
    assert!(got.iter().all(|(_, _, d)| *d == 6));

    Ok(())
}

#[test]
fn test_decode_bam_sequence_avx2_vs_scalar_exhaustive() {
    let mut all_bytes = Vec::with_capacity(514);
    for repeat in 0..2usize {
        for b in 0..=255u8 {
            all_bytes.push(b.wrapping_add((repeat as u8) * 17));
        }
    }

    let mut dst_scalar = Vec::new();
    let mut dst_fast = Vec::new();
    let mut dst_str = String::new();
    let mut dst_avx2 = Vec::new();

    for &offset in &[0usize, 1usize] {
        let src = &all_bytes[offset..];
        for len in [
            0usize, 1, 2, 3, 15, 16, 17, 31, 32, 33, 63, 64, 65, 95, 96, 127, 128, 129, 255, 256,
            257, 511,
        ] {
            if src.len() < len.div_ceil(2) {
                continue;
            }
            crate::ext::decode_bam_sequence_scalar(src, len, &mut dst_scalar);
            crate::ext::decode_bam_sequence_into(src, len, &mut dst_fast);
            crate::ext::decode_bam_sequence_string_into(src, len, &mut dst_str);

            assert_eq!(dst_fast, dst_scalar, "offset={offset} len={len}");
            assert_eq!(dst_str.as_bytes(), dst_scalar.as_slice());

            #[cfg(target_arch = "x86_64")]
            if std::is_x86_feature_detected!("avx2") {
                // SAFETY: guarded by runtime AVX2 detection.
                unsafe { crate::ext::decode_bam_sequence_avx2(src, len, &mut dst_avx2) };
                assert_eq!(
                    dst_avx2, dst_scalar,
                    "avx2 mismatch offset={offset} len={len}"
                );
            }
        }
    }

    // Grow -> shrink -> regrow reuse + truncated slice safety.
    let mut reuse = Vec::new();
    crate::ext::decode_bam_sequence_into(&all_bytes, 300, &mut reuse);
    assert_eq!(reuse.len(), 300);
    let cap_after_300 = reuse.capacity();
    crate::ext::decode_bam_sequence_into(&all_bytes, 33, &mut reuse);
    assert_eq!(reuse.len(), 33);
    assert_eq!(reuse.capacity(), cap_after_300);
    crate::ext::decode_bam_sequence_into(&all_bytes[..4], 10, &mut reuse);
    assert!(reuse.is_empty());
}

#[test]
fn test_pileup_segment_direct_accessors_and_raw_record_ext() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let tag_nm = Tag::from(*b"NM");
    let tag_rg = Tag::from(*b"RG");
    let tag_xs = Tag::from(*b"XS");
    let tag_xf = Tag::from(*b"XF");

    let r0 = RecordBuf::builder()
        .set_name("read_full_tags")
        .set_flags(Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED)
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(1_000).unwrap())
        .set_mapping_quality(MappingQuality::new(42).unwrap())
        .set_cigar(
            [
                Op::new(Kind::Match, 10),
                Op::new(Kind::Insertion, 2),
                Op::new(Kind::Match, 10),
            ]
            .into_iter()
            .collect(),
        )
        .set_mate_reference_sequence_id(1)
        .set_mate_alignment_start(Position::try_from(500).unwrap())
        .set_template_length(-250)
        .set_sequence(Sequence::from(vec![b'G'; 22]))
        .set_quality_scores(QualityScores::from(vec![35u8; 22]))
        .set_data(
            [
                (tag_nm, Value::from(3u8)),
                (tag_rg, Value::from("grpA")),
                (tag_xf, Value::from(1.25f32)),
            ]
            .into_iter()
            .collect::<Data>(),
        )
        .build();

    let r1 = RecordBuf::builder()
        .set_name("read_missing_mapq_unmapped_mate")
        .set_flags(Flags::REVERSE_COMPLEMENTED | Flags::MATE_UNMAPPED)
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(1_002).unwrap())
        .set_cigar([Op::new(Kind::Match, 20)].into_iter().collect())
        .set_sequence(Sequence::from(vec![b'T'; 20]))
        .set_quality_scores(QualityScores::from(vec![28u8; 20]))
        .set_data([(tag_xs, Value::from(b'A'))].into_iter().collect::<Data>())
        .build();

    let fix = TempBamFixture::create(&header, &[r0, r1], true)?;
    let reader = ParallelReader::builder(&fix.bam_path).threads(1).build()?;
    let sites: Vec<Region> = vec!["chr1:1005-1005".parse().unwrap()];

    let mut checked = 0usize;
    let parts =
        reader.par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |out, col| {
            let mut seq_a = Vec::new();
            let mut seq_b = String::new();
            let mut raw_seq_a = Vec::new();
            let mut raw_seq_b = String::new();

            for seg in col.segments() {
                let rec = seg.record();
                assert_eq!(seg.flags(), rec.flags());
                assert_eq!(seg.mapping_quality(), rec.mapping_quality());
                assert_eq!(
                    seg.reference_sequence_id(),
                    rec.reference_sequence_id().transpose()?
                );
                assert_eq!(seg.alignment_start(), rec.alignment_start().transpose()?);
                assert_eq!(
                    seg.mate_reference_sequence_id(),
                    rec.mate_reference_sequence_id().transpose()?
                );
                assert_eq!(
                    seg.mate_alignment_start(),
                    rec.mate_alignment_start().transpose()?
                );
                assert_eq!(seg.template_length(), rec.template_length());
                assert_eq!(seg.cigar_bytes(), rec.cigar().as_bytes());
                assert_eq!(seg.aux_bytes(), rec.data().as_bytes());
                assert_eq!(seg.aux_raw(*b"NM")?, rec.aux_raw(*b"NM")?);
                assert_eq!(seg.aux_int(*b"NM")?, rec.aux_int(*b"NM")?);
                assert_eq!(seg.aux_str(*b"RG")?, rec.aux_str(*b"RG")?);
                assert_eq!(seg.aux_float(*b"XF")?, rec.aux_float(*b"XF")?);
                assert_eq!(seg.aux_raw(*b"XS")?, rec.aux_raw(*b"XS")?);

                let owned = seg.to_raw_record();
                assert_eq!(owned.alignment_span_fast()?, rec.alignment_span_fast()?);
                assert_eq!(
                    owned.alignment_end_fast().transpose()?,
                    rec.alignment_end_fast().transpose()?
                );
                assert_eq!(
                    owned.matches_filter(RecordFilter::mapped_primary()),
                    rec.matches_filter(RecordFilter::mapped_primary())
                );
                assert_eq!(owned.aux_raw(*b"XS")?, rec.aux_raw(*b"XS")?);
                assert_eq!(owned.aux_int(*b"NM")?, rec.aux_int(*b"NM")?);
                assert_eq!(owned.aux_str(*b"RG")?, rec.aux_str(*b"RG")?);
                assert_eq!(owned.aux_float(*b"XF")?, rec.aux_float(*b"XF")?);

                seg.decode_sequence_into(&mut seq_a);
                seg.decode_sequence_string_into(&mut seq_b);
                owned.decode_sequence_into(&mut raw_seq_a);
                owned.decode_sequence_string_into(&mut raw_seq_b);
                assert_eq!(seq_a, raw_seq_a);
                assert_eq!(seq_b, raw_seq_b);
                assert_eq!(seq_a, seq_b.as_bytes());

                out.push(seg.raw_name_bytes().to_vec());
            }
            Ok(())
        })?;
    for v in parts {
        checked += v.len();
    }
    assert_eq!(checked, 2);
    Ok(())
}

#[test]
fn test_scan_raw_bytes_resumable_and_multi_bam_direct_push_parity() -> io::Result<()> {
    use std::ops::ControlFlow;

    let header = make_coord_sorted_header();
    let mut recs_a = Vec::new();
    let mut recs_b = Vec::new();
    for i in 0..1_800usize {
        let pos = 1_000 + (i / 6) * 80;
        let q = 10 + ((i % 4) as u8) * 10;
        recs_a.push(
            RecordBuf::builder()
                .set_name(format!(
                    "ma_{i:04}_pad_for_straddle_coverage_across_bgzf_blocks"
                ))
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar([Op::new(Kind::Match, 50)].into_iter().collect())
                .set_sequence(Sequence::from(vec![b'A'; 50]))
                .set_quality_scores(QualityScores::from(vec![q; 50]))
                .build(),
        );
        if i % 3 != 0 {
            recs_b.push(
                RecordBuf::builder()
                    .set_name(format!(
                        "mb_{i:04}_pad_for_straddle_coverage_across_bgzf_blocks"
                    ))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(pos + 10).unwrap())
                    .set_mapping_quality(MappingQuality::new(50).unwrap())
                    .set_cigar([Op::new(Kind::Match, 45)].into_iter().collect())
                    .set_sequence(Sequence::from(vec![b'C'; 45]))
                    .set_quality_scores(QualityScores::from(vec![q; 45]))
                    .build(),
            );
        }
    }

    let fix_a = TempBamFixture::create(&header, &recs_a, true)?;
    let fix_b = TempBamFixture::create(&header, &recs_b, true)?;

    // 1. Verify `scan_raw_bytes_resumable` matches `stream_raw_bytes_while_with_hint` including pauses
    //    every 17 records (crossing BGZF blocks and straddling records) + early cancel.
    for mode in [IoMode::Pread, IoMode::Mmap] {
        let ra = ParallelReader::builder(&fix_a.bam_path)
            .io_mode(mode)
            .build()?;
        let eof_c = fs::metadata(&fix_a.bam_path)?.len();
        let eof_v = bgzf::VirtualPosition::new(eof_c, 0).unwrap();

        let mut expected_hashes = Vec::new();
        let mut s_full = ra.checkout_stream(None)?;
        s_full.stream_raw_bytes_while_with_hint(ra.header_end(), eof_v, eof_c, |raw| {
            expected_hashes.push(raw.to_vec());
            Ok(true)
        })?;
        assert_eq!(expected_hashes.len(), recs_a.len());

        let mut resumed_hashes = Vec::new();
        let mut s_res = ra.checkout_stream(None)?;
        let mut started = false;
        let mut budget = 17usize;
        while s_res.scan_raw_bytes_resumable(
            ra.header_end(),
            eof_v,
            eof_c,
            &mut started,
            |raw| {
                resumed_hashes.push(raw.to_vec());
                budget -= 1;
                if budget == 0 {
                    Ok(ControlFlow::Break(()))
                } else {
                    Ok(ControlFlow::Continue(()))
                }
            },
        )? {
            budget = 17;
        }
        assert_eq!(resumed_hashes, expected_hashes);

        // Cancelled token terminates cleanly.
        let tok = CancelToken::new();
        let rc = ParallelReader::builder(&fix_a.bam_path)
            .io_mode(mode)
            .cancel_token(tok.clone())
            .build()?;
        let mut sc = rc.checkout_stream(None)?;
        tok.cancel();
        let mut started_c = false;
        assert!(!sc.scan_raw_bytes_resumable(
            rc.header_end(),
            eof_v,
            eof_c,
            &mut started_c,
            |_| Ok(ControlFlow::Continue(())),
        )?);
    }

    // 2. Verify MultiBamReader direct-push parity across Pread/Mmap, min_base_quality, max_depth,
    //    and skip_empty(false) against single-BAM `par_pileup_*` oracles.
    let reg: Region = "chr1:900-26000".parse().unwrap();
    let sites: Vec<Region> = vec![
        "chr1:950-950".parse().unwrap(),
        "chr1:1020-1030".parse().unwrap(),
        "chr1:18500-18505".parse().unwrap(),
        "chr1:25990-25995".parse().unwrap(),
    ];
    for pcfg in [
        PileupConfig::default()
            .with_max_depth(4)
            .with_min_base_quality(20),
        PileupConfig::default()
            .with_max_depth(4)
            .with_min_base_quality(20)
            .with_skip_empty(false),
    ] {
        let a1 = ParallelReader::builder(&fix_a.bam_path)
            .threads(2)
            .io_mode(IoMode::Pread)
            .build()?;
        let b1 = ParallelReader::builder(&fix_b.bam_path)
            .threads(2)
            .io_mode(IoMode::Mmap)
            .build()?;

        type BaseQualCols = Vec<(usize, Vec<(u8, Option<u8>)>)>;
        let single_a_win: BaseQualCols = a1
            .par_pileup_windows(
                Some(std::slice::from_ref(&reg)),
                pcfg,
                Vec::new,
                |v, _, col| {
                    v.push((
                        col.pos(),
                        col.segments()
                            .map(|s| (s.base().unwrap_or(0), s.qual()))
                            .collect(),
                    ));
                    Ok(())
                },
            )?
            .into_iter()
            .flatten()
            .collect();
        let single_b_win: BaseQualCols = b1
            .par_pileup_windows(
                Some(std::slice::from_ref(&reg)),
                pcfg,
                Vec::new,
                |v, _, col| {
                    v.push((
                        col.pos(),
                        col.segments()
                            .map(|s| (s.base().unwrap_or(0), s.qual()))
                            .collect(),
                    ));
                    Ok(())
                },
            )?
            .into_iter()
            .flatten()
            .collect();

        let multi = MultiBamReader::new(vec![a1, b1])?;
        let mut ma_win = Vec::new();
        let mut mb_win = Vec::new();
        for chunk in multi.par_pileup_windows(
            Some(std::slice::from_ref(&reg)),
            pcfg,
            Vec::new,
            |v, _, col| {
                let sa: Vec<(u8, Option<u8>)> = col
                    .sample(0)
                    .segments()
                    .map(|s| (s.base().unwrap_or(0), s.qual()))
                    .collect();
                let sb: Vec<(u8, Option<u8>)> = col
                    .sample(1)
                    .segments()
                    .map(|s| (s.base().unwrap_or(0), s.qual()))
                    .collect();
                v.push((col.pos(), sa, sb));
                Ok(())
            },
        )? {
            for (pos, sa, sb) in chunk {
                if !sa.is_empty() || !pcfg.skip_empty {
                    ma_win.push((pos, sa));
                }
                if !sb.is_empty() || !pcfg.skip_empty {
                    mb_win.push((pos, sb));
                }
            }
        }
        assert_eq!(ma_win, single_a_win);
        assert_eq!(mb_win, single_b_win);

        // Site-jumping multi-BAM parity against single-BAM `par_pileup_sites`.
        let r_only_a = ParallelReader::builder(&fix_a.bam_path)
            .threads(2)
            .build()?;
        let expected_a_sites: Vec<(usize, usize)> = r_only_a
            .par_pileup_sites(&sites, pcfg, Vec::new, |v, col| {
                v.push((col.pos(), col.aligned_depth()));
                Ok(())
            })?
            .into_iter()
            .flatten()
            .collect();
        let multi_a_sites: Vec<(usize, usize)> = multi
            .par_pileup_sites(&sites, pcfg, Vec::new, |v, col| {
                let sa = col.sample(0).aligned_depth();
                if sa > 0 || !pcfg.skip_empty {
                    v.push((col.pos(), sa));
                }
                Ok(())
            })?
            .into_iter()
            .flatten()
            .collect();
        assert_eq!(multi_a_sites, expected_a_sites);
    }

    Ok(())
}

#[test]
fn test_fold_apis_and_multi_site_single_contig_planner_parity() -> io::Result<()> {
    let header = make_coord_sorted_header();
    let mut fixtures = Vec::new();
    let mut readers = Vec::new();
    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(4)
            .build()
            .unwrap(),
    );

    // Build 3 BAMs populated only on chr1 across 1..=200_000 (spanning >10 16kb bins + long span
    // reads triggering parent-bin `effective_compressed_end` logic).
    for s in 0..3usize {
        let mut recs = Vec::new();
        for i in 0..250usize {
            let start = 1_000 + i * 700;
            let cigar = if i % 25 == 0 {
                [
                    Op::new(Kind::Match, 100),
                    Op::new(Kind::Skip, 20_000),
                    Op::new(Kind::Match, 50),
                ]
                .into_iter()
                .collect()
            } else {
                [Op::new(Kind::Match, 60)].into_iter().collect()
            };
            let seq_len = if i % 25 == 0 { 150 } else { 60 };
            recs.push(
                RecordBuf::builder()
                    .set_name(format!("sc_{s}_{i:03}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(start).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar(cigar)
                    .set_sequence(Sequence::from(vec![b'A'; seq_len]))
                    .set_quality_scores(QualityScores::from(vec![30u8; seq_len]))
                    .build(),
            );
        }
        let fix = TempBamFixture::create(&header, &recs, true)?;
        let r = ParallelReader::builder(&fix.bam_path)
            .thread_pool(Arc::clone(&pool))
            .plan_config(PlanConfig::default().with_target_chunk_bytes(16 * 1024))
            .build()?;
        fixtures.push(fix);
        readers.push(r);
    }

    let regions: Vec<Region> = (0..64)
        .map(|k| {
            let p = 1_020 + k * 2_800;
            format!("chr1:{p}-{p}").parse().unwrap()
        })
        .collect();

    // 1. `ParallelReader::par_fetch_regions_fold` parity vs `par_fetch_regions`.
    let expected_fetch_count: usize = readers[0]
        .par_fetch_regions(&regions, |_, rs| {
            let mut c = 0usize;
            rs.for_each_record(|_, _| {
                c += 1;
                Ok(())
            })?;
            Ok(c)
        })?
        .into_iter()
        .sum();
    let fold_fetch_workers = readers[0].par_fetch_regions_fold(
        &regions,
        || 0usize,
        |c, _, rs| {
            rs.for_each_record(|_, _| {
                *c += 1;
                Ok(())
            })
        },
    )?;
    assert!(!fold_fetch_workers.is_empty() && fold_fetch_workers.len() <= 4);
    assert_eq!(
        fold_fetch_workers.into_iter().sum::<usize>(),
        expected_fetch_count
    );
    assert!(
        readers[0]
            .par_fetch_regions_fold(&[], || 0usize, |_, _, _| Ok(()))?
            .is_empty()
    );

    // 2. Single-contig `MultiBamReader::par_pileup_windows_fold` & `par_pileup_sites_fold` parity.
    let multi = MultiBamReader::new(readers)?;
    let win_reg: Region = "chr1:1-200000".parse().unwrap();
    let mut exp_win_cols = Vec::new();
    for v in multi.par_pileup_windows(
        Some(std::slice::from_ref(&win_reg)),
        PileupConfig::default(),
        Vec::new,
        |v, _, col| {
            v.push((col.pos(), col.total_aligned_depth()));
            Ok(())
        },
    )? {
        exp_win_cols.extend(v);
    }
    let mut got_win_fold = Vec::new();
    let win_workers = multi.par_pileup_windows_fold(
        Some(std::slice::from_ref(&win_reg)),
        PileupConfig::default(),
        Vec::new,
        |v, _, col| {
            v.push((col.pos(), col.total_aligned_depth()));
            Ok(())
        },
    )?;
    assert!(!win_workers.is_empty() && win_workers.len() <= 4);
    for v in win_workers {
        got_win_fold.extend(v);
    }
    got_win_fold.sort_unstable();
    assert_eq!(got_win_fold, exp_win_cols);

    let mut exp_site_cols = Vec::new();
    for v in multi.par_pileup_sites(&regions, PileupConfig::default(), Vec::new, |v, col| {
        v.push((col.pos(), col.total_aligned_depth()));
        Ok(())
    })? {
        exp_site_cols.extend(v);
    }
    let mut got_site_fold = Vec::new();
    let site_workers =
        multi.par_pileup_sites_fold(&regions, PileupConfig::default(), Vec::new, |v, col| {
            v.push((col.pos(), col.total_aligned_depth()));
            Ok(())
        })?;
    assert!(!site_workers.is_empty() && site_workers.len() <= 4);
    for v in site_workers {
        got_site_fold.extend(v);
    }
    got_site_fold.sort_unstable();
    assert_eq!(got_site_fold, exp_site_cols);

    Ok(())
}

// ---------- Cycle 5: Core BAM I/O tests ----------

#[test]
fn test_decode_quality_ascii_avx2_vs_scalar_and_record_ext() -> io::Result<()> {
    use crate::ext::{decode_bam_quality_ascii_into, decode_bam_quality_ascii_scalar};

    let mut avx = Vec::new();
    let mut scalar = Vec::new();
    for len in [0usize, 1, 7, 15, 16, 31, 32, 33, 63, 64, 97, 151, 260] {
        let mut raw_qual = Vec::with_capacity(len);
        for i in 0..len {
            let val = match i % 5 {
                0 => 0u8,
                1 => (i % 42) as u8,
                2 => 93,
                3 => 120,
                _ => 255,
            };
            raw_qual.push(val);
        }

        decode_bam_quality_ascii_into(&raw_qual, &mut avx);
        decode_bam_quality_ascii_scalar(&raw_qual, &mut scalar);
        assert_eq!(avx, scalar, "mismatch at len={len}");
        assert!(avx.iter().all(|&b| (33..=126).contains(&b)));
    }

    // Build a full record with CIGAR + sequence + missing/present quality scores and verify
    // RecordRefExt on noodles_bam::Record, RecordRef, and RawRecord.
    let header = make_coord_sorted_header();
    let rec_buf = RecordBuf::builder()
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(1200).unwrap())
        .set_flags(Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED)
        .set_mapping_quality(MappingQuality::try_from(42).unwrap())
        .set_cigar(
            [
                Op::new(Kind::SoftClip, 4),
                Op::new(Kind::Match, 50),
                Op::new(Kind::Insertion, 3),
                Op::new(Kind::Deletion, 7),
                Op::new(Kind::Match, 10),
            ]
            .into_iter()
            .collect(),
        )
        .set_sequence(Sequence::from(vec![b'A'; 67]))
        .set_quality_scores((0u8..67u8).map(|q| q.min(60)).collect())
        .set_data(
            [(Tag::EDIT_DISTANCE, Value::UInt8(2))]
                .into_iter()
                .collect(),
        )
        .build();

    let raw_rec = RawRecord::from_alignment_record(&header, &rec_buf)?;
    let mut bam_rec = Record::default();
    raw_rec.read_into_bam_record(&mut bam_rec)?;
    // Reuse buffer a second time on a different record.
    let rec_buf2 = RecordBuf::default();
    let raw_rec2 = RawRecord::from_alignment_record(&header, &rec_buf2)?;
    raw_rec2.read_into_bam_record(&mut bam_rec)?;
    assert!(bam_rec.flags().is_unmapped());
    raw_rec.read_into_bam_record(&mut bam_rec)?;

    let rref = raw_rec.as_record_ref();
    assert_eq!(bam_rec.alignment_span_fast()?, Some(67));
    assert_eq!(rref.alignment_span_fast()?, Some(67));
    assert_eq!(raw_rec.alignment_span_fast()?, Some(67));

    // Query span = 4S + 50M + 3I + 10M = 67 (Deletion excluded)
    assert_eq!(bam_rec.query_alignment_span_fast()?, Some(67));
    assert_eq!(rref.query_alignment_span_fast()?, Some(67));
    assert_eq!(raw_rec.query_alignment_span_fast()?, Some(67));

    assert_eq!(
        bam_rec.alignment_end_fast().transpose()?,
        Some(Position::try_from(1266).unwrap())
    );
    assert_eq!(bam_rec.aux_int(*b"NM")?, raw_rec.aux_int(*b"NM")?);

    let filter = RecordFilter::mapped_primary().min_mapq(30);
    assert!(bam_rec.matches_filter(filter));
    assert!(raw_rec.matches_filter(filter));
    assert!(rref.matches_filter(filter));
    assert!(!bam_rec.matches_filter(RecordFilter::mapped_primary().min_mapq(50)));

    let (mut q_bam, mut q_raw, mut q_ref) = (Vec::new(), Vec::new(), Vec::new());
    bam_rec.decode_quality_ascii_into(&mut q_bam);
    raw_rec.decode_quality_ascii_into(&mut q_raw);
    rref.decode_quality_ascii_into(&mut q_ref);
    assert_eq!(q_bam, q_raw);
    assert_eq!(q_bam, q_ref);

    let (mut qs_bam, mut qs_raw) = (String::new(), String::new());
    bam_rec.decode_quality_ascii_string_into(&mut qs_bam);
    raw_rec.decode_quality_ascii_string_into(&mut qs_raw);
    assert_eq!(qs_bam.as_bytes(), q_bam.as_slice());
    assert_eq!(qs_raw.as_bytes(), q_raw.as_slice());

    // Missing quality sentinel (empty Vec / all-0xFF raw).
    let no_qual_buf = RecordBuf::builder()
        .set_sequence(Sequence::from(b"ACGT".as_slice()))
        .build();
    let no_qual_raw = RawRecord::from_alignment_record(&header, &no_qual_buf)?;
    let no_qual_bam = no_qual_raw.to_bam_record()?;
    no_qual_raw.decode_quality_ascii_into(&mut q_raw);
    no_qual_bam.decode_quality_ascii_into(&mut q_bam);
    assert!(q_raw.is_empty());
    assert!(q_bam.is_empty());

    Ok(())
}

#[test]
fn test_parallel_writer_roundtrip_edge_cases_and_compress_fallback() -> io::Result<()> {
    use crate::writer::{MAX_BGZF_UNCOMPRESSED_SIZE, compress_bgzf_block, parse_compression_level};

    // Invalid compression level rejected cleanly.
    assert!(
        ParallelWriter::builder()
            .compression_level(13)
            .build(Vec::new())
            .is_err()
    );

    // 1. Empty BAM (header + 0 records) produces valid BGZF + 28-byte EOF marker.
    let header = make_coord_sorted_header();
    let mut pw_empty = ParallelWriter::new(Vec::new());
    pw_empty.write_header(&header)?;
    let empty_bytes = pw_empty.finish()?;
    assert!(empty_bytes.ends_with(b"\x1b\x00\x03\x00\x00\x00\x00\x00\x00\x00\x00\x00"));
    let mut check_reader = noodles_bam::io::Reader::new(Cursor::new(&empty_bytes));
    let _hdr = check_reader.read_header()?;
    let mut dummy = Record::default();
    assert_eq!(check_reader.read_record(&mut dummy)?, 0);

    // 2. Round-trip across compression levels 0, 1, 6, 12 mixing write_record + write_raw_record + Drop.
    let records = make_synthetic_records(true);
    let mut raw_records = Vec::with_capacity(records.len());
    for rec in &records {
        raw_records.push(RawRecord::from_alignment_record(&header, rec)?);
    }

    for lvl in [0u32, 1, 6, 12] {
        let mut pw = ParallelWriter::builder()
            .compression_level(lvl)
            .threads(2)
            .batch_blocks(2)
            .build(Vec::new())?;
        pw.write_header(&header)?;
        for (i, (rec_buf, raw)) in records.iter().zip(raw_records.iter()).enumerate() {
            if i % 2 == 0 {
                pw.write_raw_record(raw.as_bytes())?;
            } else {
                let bam_r = raw.to_bam_record()?;
                if i % 4 == 1 {
                    pw.write_record(&header, &bam_r)?;
                } else {
                    pw.write_alignment_record(&header, rec_buf)?;
                }
            }
        }
        let written_len = pw.bytes_written();
        let bam_bytes = pw.finish()?;
        assert!(written_len <= bam_bytes.len() as u64 && bam_bytes.len() > 28);

        let mut stock = noodles_bam::io::Reader::new(Cursor::new(&bam_bytes));
        let _ = stock.read_header()?;
        let mut decoded = Vec::new();
        let mut r = Record::default();
        while stock.read_record(&mut r)? != 0 {
            decoded.push(RawRecord::from_alignment_record(&header, &r)?.into_vec());
        }
        assert_eq!(decoded.len(), raw_records.len(), "level={lvl}");
        for (got, exp) in decoded.iter().zip(raw_records.iter()) {
            assert_eq!(got.as_slice(), exp.as_bytes());
        }
    }

    // 3. Oversized single BAM record (> 65,280 bytes uncompressed, spanning >1 BGZF block).
    let long_len = 72_000usize;
    let big_rec = RecordBuf::builder()
        .set_reference_sequence_id(0)
        .set_alignment_start(Position::try_from(1000).unwrap())
        .set_flags(Flags::empty())
        .set_cigar([Op::new(Kind::Match, long_len)].into_iter().collect())
        .set_sequence(Sequence::from(vec![b'G'; long_len]))
        .set_quality_scores(vec![30u8; long_len].into())
        .build();
    let big_raw = RawRecord::from_alignment_record(&header, &big_rec)?;
    assert!(big_raw.as_bytes().len() > MAX_BGZF_UNCOMPRESSED_SIZE);

    let mut pw_big = ParallelWriter::new(Vec::new());
    pw_big.write_header(&header)?;
    pw_big.write_raw_record(big_raw.as_bytes())?;
    let big_bytes = pw_big.finish()?;

    let mut sr_big = StreamReader::new(Cursor::new(&big_bytes))?;
    let pulled_big: Vec<RawRecord> = sr_big.raw_records().collect::<io::Result<Vec<_>>>()?;
    assert_eq!(pulled_big.len(), 1);
    assert_eq!(pulled_big[0].as_bytes(), big_raw.as_bytes());

    // 4. Deterministic pseudo-random incompressible 65,280-byte payload forces level-0 stored fallback cleanly.
    let mut rng = 0x9E37_79B9_7F4A_7C15u64;
    let mut incomp = vec![0u8; MAX_BGZF_UNCOMPRESSED_SIZE];
    let (chunks8, _) = incomp.as_chunks_mut::<8>();
    for chunk in chunks8 {
        rng = rng
            .wrapping_mul(6364136223846793005)
            .wrapping_add(1442695040888963407);
        chunk.copy_from_slice(&rng.to_le_bytes());
    }
    let mut comp = libdeflater::Compressor::new(parse_compression_level(12)?);
    let mut blk = Vec::new();
    let n = compress_bgzf_block(&mut comp, &incomp, &mut blk)?;
    blk.truncate(n);
    assert!(blk.len() <= crate::block_stream::MAX_BGZF_BLOCK_SIZE);

    let mut out = vec![0u8; crate::block_stream::MAX_BGZF_BLOCK_SIZE];
    let mut dec = libdeflater::Decompressor::new();
    let (_bt, isize) = crate::block_stream::inflate_bgzf_slice(&blk, 0, &mut dec, &mut out, true)?;
    assert_eq!(isize, incomp.len());
    assert_eq!(&out[..isize], incomp.as_slice());

    // 5. Drop finalizes buffered records cleanly.
    let shared_sink = Arc::new(std::sync::Mutex::new(Vec::<u8>::new()));
    struct SharedVecWriter(Arc<std::sync::Mutex<Vec<u8>>>);
    impl io::Write for SharedVecWriter {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.0.lock().unwrap().extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }
    {
        let mut pw_drop = ParallelWriter::new(SharedVecWriter(Arc::clone(&shared_sink)));
        pw_drop.write_header(&header)?;
        pw_drop.write_raw_record(raw_records[0].as_bytes())?;
    }
    let dropped_bytes = shared_sink.lock().unwrap().clone();
    let dropped_cnt = StreamReader::new(Cursor::new(dropped_bytes))?
        .records()
        .count();
    assert_eq!(dropped_cnt, 1);

    Ok(())
}

#[test]
fn test_read_at_stream_reader_ordered_regions_pipelines_and_pull_iters() -> io::Result<()> {
    struct FragmentedReadAt {
        data: Arc<[u8]>,
        max_read: usize,
        calls: AtomicUsize,
    }
    impl ReadAt for FragmentedReadAt {
        fn len(&self) -> u64 {
            self.data.as_ref().len() as u64
        }
        fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
            self.calls.fetch_add(1, Ordering::Relaxed);
            let data: &[u8] = &self.data;
            let off = offset as usize;
            if off >= data.len() || buf.is_empty() {
                return Ok(0);
            }
            let take = (data.len() - off).min(buf.len()).min(self.max_read);
            buf[..take].copy_from_slice(&data[off..off + take]);
            Ok(take)
        }
    }

    struct TinyChunkRead<'a> {
        slice: &'a [u8],
        pos: usize,
        step: usize,
    }
    impl io::Read for TinyChunkRead<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            if self.pos >= self.slice.len() || buf.is_empty() {
                return Ok(0);
            }
            self.step = (self.step + 3) % 17 + 1; // 1..=17 byte short reads
            let take = (self.slice.len() - self.pos).min(buf.len()).min(self.step);
            buf[..take].copy_from_slice(&self.slice[self.pos..self.pos + take]);
            self.pos += take;
            Ok(take)
        }
    }

    let header = make_coord_sorted_header();
    let records = make_synthetic_records(true);
    let fix = TempBamFixture::create(&header, &records, true)?;
    let raw_bam: Arc<[u8]> = Arc::from(fs::read(&fix.bam_path)?);
    let idx = Arc::new(noodles_bam::Index::Bai(noodles_bam::bai::fs::read(
        &fix.bai_path,
    )?));

    // Sequential reference baseline using noodles-bam.
    let mut seq_all = Vec::new();
    let mut seq_filtered = Vec::new();
    let filter = RecordFilter::mapped_primary().min_mapq(10);
    {
        let mut r = noodles_bam::io::Reader::new(Cursor::new(raw_bam.as_ref()));
        let _ = r.read_header()?;
        let mut rec = Record::default();
        while r.read_record(&mut rec)? != 0 {
            let key = (
                rec.name().map(|n| n.to_vec()),
                rec.flags(),
                rec.alignment_start().transpose()?.map(|p| p.get()),
                rec.reference_sequence_id().transpose()?,
            );
            seq_all.push(key.clone());
            if rec.matches_filter(filter) {
                seq_filtered.push(key);
            }
        }
    }

    // 1. ReadAt custom source (fragmented <= 137-byte reads) across unindexed, indexed, ordered, depth, and BlockStream::from_read_at.
    let frag = Arc::new(FragmentedReadAt {
        data: Arc::clone(&raw_bam),
        max_read: 137,
        calls: AtomicUsize::new(0),
    });
    let frag_dyn: Arc<dyn ReadAt> = Arc::clone(&frag) as Arc<dyn ReadAt>;
    let reader_unidx = ParallelReader::from_source_unindexed(Arc::clone(&frag_dyn))?;
    let mut direct_bs =
        BlockStream::from_read_at(Arc::clone(&frag_dyn), true, RecordFilter::all())?;
    let mut direct_bs_cnt = 0usize;
    direct_bs.stream_range(
        reader_unidx.header_end(),
        noodles_bgzf::VirtualPosition::MAX,
        |_| {
            direct_bs_cnt += 1;
            Ok(())
        },
    )?;
    assert_eq!(direct_bs_cnt, seq_all.len());
    assert!(frag.calls.load(Ordering::Relaxed) > 0);

    let reader_src = crate::ParallelReaderBuilder::from_source(frag_dyn)
        .index(Arc::clone(&idx))
        .filter(filter)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(8 * 1024))
        .build()?;
    let reg: Region = "chr1:1-150000".parse().unwrap();
    let file_reader = ParallelReader::builder(&fix.bam_path)
        .filter(filter)
        .plan_config(PlanConfig::default().with_target_chunk_bytes(8 * 1024))
        .build()?;
    assert_eq!(reader_src.par_depth(&reg)?, file_reader.par_depth(&reg)?);

    // 2. par_filter_to_writer + par_query_to_writer parity (including overlapping regions deduplication).
    let mut pw_filt = ParallelWriter::builder()
        .compression_level(1)
        .batch_blocks(2)
        .build(Vec::new())?;
    pw_filt.write_header(reader_src.header())?;
    let kept_cnt = reader_src.par_filter_to_writer(&mut pw_filt, |_| Ok(true))?;
    let filt_bytes = pw_filt.finish()?;
    assert_eq!(kept_cnt as usize, seq_filtered.len());

    // Verify exact order + record parity via Pull Iterator on filtered BAM.
    let filt_unidx =
        ParallelReader::from_source_unindexed(Arc::new(filt_bytes.clone()) as Arc<dyn ReadAt>)?;
    let mut got_filtered = Vec::new();
    for res in filt_unidx.records() {
        let rec = res?;
        got_filtered.push((
            rec.name().map(|n| n.to_vec()),
            rec.flags(),
            rec.alignment_start().transpose()?.map(|p| p.get()),
            rec.reference_sequence_id().transpose()?,
        ));
    }
    assert_eq!(got_filtered, seq_filtered);

    // Also test early drop of ParallelRawRecords and read_raw_record reuse.
    let mut raw_iter = filt_unidx.raw_records()?;
    let mut reusable_raw = RawRecord::default();
    assert!(raw_iter.read_raw_record(&mut reusable_raw)? != 0);
    drop(raw_iter);

    // Overlapping and multi-contig regions in par_query_to_writer must emit each overlapping record once in genomic order.
    let overlap_regions: Vec<Region> = vec![
        "chr1:5000-20000".parse().unwrap(),
        "chr1:5050-20100".parse().unwrap(),
        "chr1:12000-35000".parse().unwrap(),
        "chr2:1-80000".parse().unwrap(),
    ];
    let mut expected_overlap = Vec::new();
    {
        let intervals: Vec<(usize, usize, usize)> = vec![(0, 5000, 35000), (1, 1, 80000)];
        let mut r = noodles_bam::io::Reader::new(Cursor::new(raw_bam.as_ref()));
        let _ = r.read_header()?;
        let mut rec = Record::default();
        while r.read_record(&mut rec)? != 0 {
            if !rec.matches_filter(filter) {
                continue;
            }
            let Some(Ok(tid)) = rec.reference_sequence_id() else {
                continue;
            };
            let Some(Ok(start)) = rec.alignment_start() else {
                continue;
            };
            let end = rec.alignment_end_fast().transpose()?.unwrap_or(start);
            let s = start.get();
            let e = end.get();
            if intervals
                .iter()
                .any(|&(rtid, rs, re)| rtid == tid && e >= rs && s <= re)
            {
                expected_overlap.push((tid, s, rec.flags(), rec.name().map(|n| n.to_vec())));
            }
        }
    }

    let mut pw_sub = ParallelWriter::new(Vec::new());
    pw_sub.write_header(file_reader.header())?;
    let sub_written =
        file_reader.par_query_to_writer(&overlap_regions, &mut pw_sub, |_| Ok(true))?;
    let sub_bytes = pw_sub.finish()?;
    assert_eq!(sub_written as usize, expected_overlap.len());

    // Check StreamReader over TinyChunkRead (1..=17B short reads) and concatenated BGZF EOF streams.
    {
        let mut sr_sub = StreamReader::builder()
            .batch_blocks(2)
            .build(TinyChunkRead {
                slice: &sub_bytes,
                pos: 0,
                step: 1,
            })?;
        let mut got_sub = Vec::new();
        let mut rec = Record::default();
        while sr_sub.read_record(&mut rec)? != 0 {
            let tid = rec.reference_sequence_id().transpose()?.unwrap();
            let s = rec.alignment_start().transpose()?.unwrap().get();
            got_sub.push((tid, s, rec.flags(), rec.name().map(|n| n.to_vec())));
        }
        assert_eq!(got_sub, expected_overlap);
    }

    // Concatenated BGZF EOF blocks inside StreamReader (append another BGZF payload stream after first EOF marker).
    {
        let mut concat_bytes = sub_bytes.clone();
        let raw_extra = RawRecord::from_alignment_record(
            &header,
            &RecordBuf::builder()
                .set_flags(Flags::UNMAPPED)
                .set_name(b"concat_tail")
                .build(),
        )?;
        let mut pw2 = ParallelWriter::new(Vec::new());
        pw2.write_raw_record(raw_extra.as_bytes())?;
        concat_bytes.extend_from_slice(&pw2.finish()?);

        let mut sr_concat = StreamReader::builder()
            .batch_blocks(2)
            .build(TinyChunkRead {
                slice: &concat_bytes,
                pos: 0,
                step: 2,
            })?;
        let all_concat: Vec<RawRecord> = sr_concat.raw_records().collect::<io::Result<Vec<_>>>()?;
        assert_eq!(all_concat.len(), expected_overlap.len() + 1);
        assert_eq!(
            all_concat
                .last()
                .unwrap()
                .as_record_ref()
                .name()
                .map(|n| n.as_ref()),
            Some(b"concat_tail".as_slice())
        );
    }

    // 3. Multi-block SAM header in StreamReader.
    {
        let mut big_hdr_builder = sam::Header::builder();
        for c in 0..350usize {
            big_hdr_builder = big_hdr_builder.add_comment(format!(
                "multi_block_comment_line_{c:04}_padding_padding_padding"
            ));
        }
        big_hdr_builder = big_hdr_builder.add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(200_000).unwrap() }),
        );
        let big_hdr = big_hdr_builder.build();
        let mut pw_hdr = ParallelWriter::new(Vec::new());
        pw_hdr.write_header(&big_hdr)?;
        let r0 = RawRecord::from_alignment_record(&big_hdr, &RecordBuf::default())?;
        pw_hdr.write_raw_record(r0.as_bytes())?;
        let hdr_bam = pw_hdr.finish()?;
        let mut sr_hdr = StreamReader::new(TinyChunkRead {
            slice: &hdr_bam,
            pos: 0,
            step: 3,
        })?;
        assert_eq!(sr_hdr.header().comments().len(), 350);
        assert_eq!(sr_hdr.records().count(), 1);
    }

    // 4. Corrupt CRC32 detection, truncated BGZF/record errors, and CancelToken in StreamReader.
    {
        let mut corrupt = filt_bytes.clone();
        let crc_idx = corrupt.len() - 28 - 6;
        corrupt[crc_idx] ^= 0xFF;
        let mut sr_bad = StreamReader::builder()
            .verify_crc(true)
            .build(Cursor::new(&corrupt))?;
        assert!(sr_bad.for_each_record(|_| Ok(())).is_err());

        let trunc = &filt_bytes[..filt_bytes.len() - 33];
        let mut sr_trunc = StreamReader::new(Cursor::new(trunc))?;
        assert!(sr_trunc.for_each_record(|_| Ok(())).is_err());

        let tok = CancelToken::new();
        let mut sr_cancel = StreamReader::builder()
            .cancel_token(tok.clone())
            .batch_blocks(1)
            .build(Cursor::new(&raw_bam))?;
        let mut seen = 0usize;
        let cancelled = sr_cancel.for_each_record(|_| {
            seen += 1;
            if seen == 5 {
                tok.cancel();
            }
            Ok(())
        });
        assert_eq!(
            cancelled.expect_err("cancelled").kind(),
            io::ErrorKind::Interrupted
        );
        assert!(seen < seq_all.len());
    }

    // 5. Ordered region streaming (max_in_flight = 1, 2, 16).
    for max_in_flight in [1usize, 2, 16] {
        let mut seen_order = Vec::new();
        let mut count_ord = 0usize;
        file_reader.par_fetch_regions_ordered(
            &overlap_regions,
            max_in_flight,
            || (),
            |_, _, rs| {
                let mut n = 0usize;
                rs.for_each_record(|_, _| {
                    n += 1;
                    Ok(())
                })?;
                Ok(n)
            },
            |task_idx, n| {
                seen_order.push(task_idx);
                count_ord += n;
                Ok(())
            },
        )?;
        assert!(seen_order.windows(2).all(|w| w[0] < w[1]));
        assert!(count_ord >= expected_overlap.len());
    }

    Ok(())
}

// ---------------------------------------------------------------------------------------------
// StreamReader read-ahead pipeline tests
// ---------------------------------------------------------------------------------------------

mod stream_pipeline {
    use super::*;
    use crate::{
        RecordRefExt, StreamReaderBuilder,
        writer::{BGZF_EOF, compress_bgzf_block, parse_compression_level},
    };
    use std::{
        io::Read,
        process::{Command, Stdio},
        time::Duration,
    };

    /// Fixture: uncompressed BAM bytes plus the byte offsets of each record.
    struct Fixture {
        uncompressed: Vec<u8>,
        /// `(start, end)` of every record including its 4-byte `block_size`.
        records: Vec<(usize, usize)>,
    }

    impl Fixture {
        fn new() -> io::Result<Self> {
            let header = make_coord_sorted_header();
            let mut records = make_synthetic_records(true);
            // Records larger than one 64 KiB BGZF block (huge aux payloads).
            for (i, n) in [70_000usize, 200_000].into_iter().enumerate() {
                let mut data = Data::default();
                data.insert(Tag::from(*b"XL"), Value::from("Q".repeat(n)));
                records.insert(
                    300 + i * 400,
                    RecordBuf::builder()
                        .set_name(format!("big_aux_{i}"))
                        .set_flags(Flags::default())
                        .set_reference_sequence_id(0)
                        .set_alignment_start(Position::try_from(10).unwrap())
                        .set_mapping_quality(MappingQuality::try_from(60).unwrap())
                        .set_cigar([Op::new(Kind::Match, 20)].into_iter().collect())
                        .set_sequence(Sequence::from(vec![b'A'; 20]))
                        .set_quality_scores(QualityScores::from(vec![30u8; 20]))
                        .set_data(data)
                        .build(),
                );
            }

            let inflate = |bytes: Vec<u8>| -> io::Result<Vec<u8>> {
                let mut out = Vec::new();
                bgzf::io::Reader::new(Cursor::new(bytes)).read_to_end(&mut out)?;
                Ok(out)
            };

            let mut hw = Writer::new(Vec::new());
            hw.write_header(&header)?;
            let header_len = inflate(hw.into_inner().finish()?)?.len();

            let mut w = Writer::new(Vec::new());
            w.write_header(&header)?;
            for rec in &records {
                w.write_alignment_record(&header, rec)?;
            }
            let uncompressed = inflate(w.into_inner().finish()?)?;

            let mut spans = Vec::new();
            let mut off = header_len;
            while off < uncompressed.len() {
                let bs = u32::from_le_bytes(uncompressed[off..off + 4].try_into().unwrap());
                let end = off + 4 + bs as usize;
                spans.push((off, end));
                off = end;
            }
            assert_eq!(off, uncompressed.len());
            assert_eq!(spans.len(), records.len());
            assert!(spans.iter().any(|&(s, e)| e - s > 65_536));
            Ok(Self {
                uncompressed,
                records: spans,
            })
        }

        fn raw(&self, i: usize) -> &[u8] {
            let (s, e) = self.records[i];
            &self.uncompressed[s + 4..e]
        }

        /// Expected raw records (without the size prefix) passing `filter`, in order.
        fn expected(&self, filter: RecordFilter) -> Vec<Vec<u8>> {
            (0..self.records.len())
                .map(|i| self.raw(i))
                .filter(|raw| {
                    filter.is_noop()
                        || noodles_bam::RecordRef::new(raw)
                            .unwrap()
                            .matches_filter(filter)
                })
                .map(<[u8]>::to_vec)
                .collect()
        }
    }

    /// Re-chunks `data` into BGZF blocks of at most `chunk` uncompressed bytes (plus an EOF block).
    fn bgzf_from(data: &[u8], chunk: usize) -> Vec<u8> {
        let mut comp = libdeflater::Compressor::new(parse_compression_level(3).unwrap());
        let mut out = Vec::new();
        let mut blk = Vec::new();
        for c in data.chunks(chunk) {
            let n = compress_bgzf_block(&mut comp, c, &mut blk).unwrap();
            out.extend_from_slice(&blk[..n]);
        }
        out.extend_from_slice(&BGZF_EOF);
        out
    }

    /// `(start, end)` of every BGZF frame in `bytes`.
    fn frame_spans(bytes: &[u8]) -> Vec<(usize, usize)> {
        let mut v = Vec::new();
        let mut off = 0;
        while off < bytes.len() {
            let bsize = u16::from_le_bytes([bytes[off + 16], bytes[off + 17]]) as usize + 1;
            v.push((off, off + bsize));
            off += bsize;
        }
        v
    }

    struct TinyReads<'a> {
        slice: &'a [u8],
        pos: usize,
        step: usize,
    }
    impl io::Read for TinyReads<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            if self.pos >= self.slice.len() || buf.is_empty() {
                return Ok(0);
            }
            self.step = (self.step + 5) % 17 + 1; // 1..=17 byte short reads
            let take = (self.slice.len() - self.pos).min(buf.len()).min(self.step);
            buf[..take].copy_from_slice(&self.slice[self.pos..self.pos + take]);
            self.pos += take;
            Ok(take)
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

    fn collect_cb<R: io::Read>(sr: &mut StreamReader<R>) -> io::Result<Vec<Vec<u8>>> {
        let mut v = Vec::new();
        sr.for_each_raw_record(|raw, rec| {
            assert_eq!(
                rec.flags().bits(),
                noodles_bam::RecordRef::new(raw).unwrap().flags().bits()
            );
            v.push(raw.to_vec());
            Ok(())
        })?;
        Ok(v)
    }

    /// Collects records until the first error; returns the records and the error if any.
    fn collect_until_err<R: io::Read>(
        sr: &mut StreamReader<R>,
    ) -> (Vec<Vec<u8>>, Option<io::Error>) {
        let mut v = Vec::new();
        for r in sr.raw_records() {
            match r {
                Ok(r) => v.push(r.as_bytes().to_vec()),
                Err(e) => return (v, Some(e)),
            }
        }
        (v, None)
    }

    fn filters() -> [RecordFilter; 2] {
        [
            RecordFilter::all(),
            RecordFilter::mapped_primary().min_mapq(10),
        ]
    }

    #[test]
    fn test_stream_reader_parity_vs_stock_batch_and_read_ahead_matrix() -> io::Result<()> {
        let fx = Fixture::new()?;
        let p = pool(3);
        // Stock noodles reader as the ground truth for the unfiltered/filtered sequences.
        let stock_bytes = bgzf_from(&fx.uncompressed, 65_280);
        let header = make_coord_sorted_header();
        let mut stock = noodles_bam::io::Reader::new(Cursor::new(&stock_bytes));
        let _ = stock.read_header()?;
        let mut rec = Record::default();
        let mut stock_all = Vec::new();
        let mut stock_filtered = Vec::new();
        while stock.read_record(&mut rec)? != 0 {
            let raw = RawRecord::from_alignment_record(&header, &rec)?.into_vec();
            if rec.matches_filter(filters()[1]) {
                stock_filtered.push(raw.clone());
            }
            stock_all.push(raw);
        }
        assert_eq!(stock_all, fx.expected(RecordFilter::all()));
        assert_eq!(stock_filtered, fx.expected(filters()[1]));

        for chunk in [65_280usize, 4_000] {
            let bytes = bgzf_from(&fx.uncompressed, chunk);
            let n_blocks = frame_spans(&bytes).len() as u64;
            for batch_blocks in [1usize, 2, 7] {
                for read_ahead in [1usize, 4] {
                    for (fi, filter) in filters().into_iter().enumerate() {
                        let expected = if fi == 0 { &stock_all } else { &stock_filtered };
                        let progress = Progress::new();
                        let mk = || {
                            StreamReader::builder()
                                .thread_pool(Arc::clone(&p))
                                .batch_blocks(batch_blocks)
                                .read_ahead_batches(read_ahead)
                                .filter(filter)
                                .progress(Arc::clone(&progress))
                                .build(Cursor::new(&bytes))
                        };
                        let got = collect_cb(&mut mk()?)?;
                        let ctx = format!("chunk={chunk} bb={batch_blocks} ra={read_ahead} f={fi}");
                        assert_eq!(got.len(), expected.len(), "{ctx}");
                        assert!(got == *expected, "{ctx}");

                        // Progress totals are independent of batching.
                        let snap = progress.snapshot();
                        assert_eq!(snap.comp_bytes_done, bytes.len() as u64, "{ctx}");
                        assert_eq!(
                            snap.uncomp_bytes_inflated,
                            fx.uncompressed.len() as u64,
                            "{ctx}"
                        );
                        assert_eq!(snap.blocks_inflated, n_blocks, "{ctx}");
                        assert_eq!(snap.records_passed, expected.len() as u64, "{ctx}");
                        assert_eq!(
                            snap.records_filtered,
                            (stock_all.len() - expected.len()) as u64,
                            "{ctx}"
                        );

                        // Pull APIs return identical records.
                        let mut sr = mk()?;
                        let pulled: Vec<Vec<u8>> = sr
                            .raw_records()
                            .map(|r| r.map(RawRecord::into_vec))
                            .collect::<io::Result<_>>()?;
                        assert!(pulled == *expected, "{ctx}");
                        let mut sr = mk()?;
                        let mut raw = RawRecord::default();
                        let mut n = 0;
                        while sr.read_raw_record(&mut raw)? != 0 {
                            assert_eq!(raw.as_bytes(), expected[n].as_slice(), "{ctx}");
                            n += 1;
                        }
                        assert_eq!(n, expected.len(), "{ctx}");
                        assert_eq!(mk()?.records().count(), expected.len(), "{ctx}");
                    }
                }
            }
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_records_spanning_batches_and_larger_than_batch() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        // 97-byte blocks: nearly every record (and the >64 KiB ones in thousands of blocks) spans
        // many block and batch boundaries. 65,280-byte blocks with batch_blocks = 1 make a single
        // record (> 64 KiB) larger than a whole batch.
        for (chunk, batch_blocks, read_ahead) in [
            (97usize, 1usize, 3usize),
            (97, 5, 2),
            (65_280, 1, 4),
            (1_001, 2, 1),
        ] {
            let bytes = bgzf_from(&fx.uncompressed, chunk);
            let mut sr = StreamReader::builder()
                .threads(2)
                .batch_blocks(batch_blocks)
                .read_ahead_batches(read_ahead)
                .build(Cursor::new(&bytes))?;
            let got = collect_cb(&mut sr)?;
            assert!(
                got == expected,
                "chunk={chunk} bb={batch_blocks} ra={read_ahead}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_one_to_seventeen_byte_reads() -> io::Result<()> {
        let fx = Fixture::new()?;
        let bytes = bgzf_from(&fx.uncompressed, 30_000);
        for filter in filters() {
            let mut sr = StreamReader::builder()
                .threads(2)
                .batch_blocks(3)
                .read_ahead_batches(3)
                .filter(filter)
                .build(TinyReads {
                    slice: &bytes,
                    pos: 0,
                    step: 0,
                })?;
            assert!(collect_cb(&mut sr)? == fx.expected(filter));
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_late_errors_arrive_in_stream_order() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let bytes = bgzf_from(&fx.uncompressed, 8_000);
        let frames = frame_spans(&bytes);
        let late = frames.len() - 6;
        assert!(late > 20);

        let mut corrupt_crc = bytes.clone();
        corrupt_crc[frames[late].1 - 8] ^= 0xFF;
        let mut corrupt_magic = bytes.clone();
        corrupt_magic[frames[late].0] ^= 0xFF;
        let mut oversize_isize = bytes.clone();
        oversize_isize[frames[late].1 - 4..frames[late].1]
            .copy_from_slice(&70_000u32.to_le_bytes());
        let mut wrong_isize = bytes.clone();
        wrong_isize[frames[late].1 - 4..frames[late].1].copy_from_slice(&7_999u32.to_le_bytes());

        for (name, bad) in [
            ("crc", corrupt_crc),
            ("magic", corrupt_magic),
            ("isize>64k", oversize_isize),
            ("isize mismatch", wrong_isize),
        ] {
            for (batch_blocks, read_ahead) in [(1usize, 1usize), (2, 4), (7, 3)] {
                let mut sr = StreamReader::builder()
                    .threads(3)
                    .batch_blocks(batch_blocks)
                    .read_ahead_batches(read_ahead)
                    .build(Cursor::new(&bad))?;
                let (got, err) = collect_until_err(&mut sr);
                let ctx = format!("{name} bb={batch_blocks} ra={read_ahead}");
                let err = err.unwrap_or_else(|| panic!("{ctx}: expected an error"));
                assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{ctx}: {err}");
                // Everything delivered is a strict prefix of the true stream, and every record
                // that lies entirely before the failing batch was delivered before the error.
                assert!(got.len() < expected.len(), "{ctx}");
                assert!(got[..] == expected[..got.len()], "{ctx}");
                // The (tiny) BAM header consumes block 0; batches then start at block 1.
                let bad_batch_start = (1 + (late - 1) / batch_blocks * batch_blocks) * 8_000;
                let guaranteed = fx
                    .records
                    .iter()
                    .take_while(|&&(_, e)| e + 4 <= bad_batch_start)
                    .count();
                assert!(
                    got.len() + 1 >= guaranteed,
                    "{ctx}: {} < {guaranteed}",
                    got.len()
                );
                assert!(!got.is_empty(), "{ctx}");
                // After an error the reader stops cleanly (no panic, no further records).
                assert!(sr.raw_records().next().is_none(), "{ctx}");
                assert!(sr.for_each_record(|_| Ok(())).is_ok(), "{ctx}");
            }
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_truncated_final_record_is_unexpected_eof() -> io::Result<()> {
        let fx = Fixture::new()?;
        let n = fx.records.len();
        let last_len = fx.records[n - 1].1 - fx.records[n - 1].0;
        // Cut 1 byte, 10 bytes, down to 2 leftover size-prefix bytes, and down to the bare prefix.
        for cut in [1usize, 10, last_len - 2, last_len - 4] {
            for (batch_blocks, read_ahead, chunk) in [(1usize, 2usize, 65_280usize), (3, 4, 5_000)]
            {
                let data = &fx.uncompressed[..fx.uncompressed.len() - cut];
                let bytes = bgzf_from(data, chunk);
                let mut sr = StreamReader::builder()
                    .threads(2)
                    .batch_blocks(batch_blocks)
                    .read_ahead_batches(read_ahead)
                    .build(Cursor::new(&bytes))?;
                let (got, err) = collect_until_err(&mut sr);
                let err = err.expect("truncated record must error");
                assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "cut={cut}");
                assert!(err.to_string().contains("truncated BAM record"), "{err}");
                assert_eq!(got.len(), n - 1, "cut={cut}");
            }
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_concatenated_and_mid_stream_eof_blocks() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let split = fx.uncompressed.len() / 2;
        let mut bytes = Vec::new();
        // Empty blocks before, between and after data, plus a stream concatenated mid-record.
        for part in [&fx.uncompressed[..split], &fx.uncompressed[split..]] {
            let mut comp = libdeflater::Compressor::new(parse_compression_level(3).unwrap());
            let mut blk = Vec::new();
            for (i, c) in part.chunks(6_000).enumerate() {
                if i % 4 == 0 {
                    bytes.extend_from_slice(&BGZF_EOF);
                }
                let n = compress_bgzf_block(&mut comp, c, &mut blk).unwrap();
                bytes.extend_from_slice(&blk[..n]);
            }
            bytes.extend_from_slice(&BGZF_EOF);
            bytes.extend_from_slice(&BGZF_EOF);
        }
        bytes.extend_from_slice(&BGZF_EOF);
        for (batch_blocks, read_ahead) in [(1usize, 1usize), (2, 4), (7, 2), (64, 3)] {
            let mut sr = StreamReader::builder()
                .threads(2)
                .batch_blocks(batch_blocks)
                .read_ahead_batches(read_ahead)
                .build(Cursor::new(&bytes))?;
            assert!(
                collect_cb(&mut sr)? == expected,
                "bb={batch_blocks} ra={read_ahead}"
            );
        }
        // Header-only stream with nothing but EOF blocks afterwards yields no records.
        let hdr_only = bgzf_from(&fx.uncompressed[..fx.records[0].0], 65_280);
        let mut sr = StreamReader::new(Cursor::new(&hdr_only))?;
        assert_eq!(sr.records().count(), 0);
        Ok(())
    }

    #[test]
    fn test_stream_reader_cancellation_mid_stream() -> io::Result<()> {
        let fx = Fixture::new()?;
        let bytes = bgzf_from(&fx.uncompressed, 8_000);
        for (batch_blocks, read_ahead) in [(1usize, 4usize), (3, 2)] {
            let tok = CancelToken::new();
            let mut sr = StreamReader::builder()
                .threads(2)
                .cancel_token(tok.clone())
                .batch_blocks(batch_blocks)
                .read_ahead_batches(read_ahead)
                .build(Cursor::new(&bytes))?;
            let mut seen = 0usize;
            let cancelled = sr.for_each_record(|_| {
                seen += 1;
                if seen == 5 {
                    tok.cancel();
                }
                Ok(())
            });
            // A cancelled reader is an error, not an end of the stream.
            assert_eq!(
                cancelled.expect_err("cancelled").kind(),
                io::ErrorKind::Interrupted
            );
            assert_eq!(seen, 5);
            // Stays cancelled for the pull API; resetting the token resumes in order.
            assert_eq!(
                sr.raw_records()
                    .next()
                    .expect("an error item")
                    .expect_err("cancelled")
                    .kind(),
                io::ErrorKind::Interrupted
            );
            tok.reset();
            let rest = collect_cb(&mut sr)?;
            assert_eq!(rest.len(), fx.records.len() - 5);
            assert!(rest[..] == fx.expected(RecordFilter::all())[5..]);
        }

        // Cancelled before the first pull: nothing is delivered and nothing panics.
        let tok = CancelToken::new();
        let mut sr = StreamReader::builder()
            .cancel_token(tok.clone())
            .build(Cursor::new(&bytes))?;
        tok.cancel();
        let items: Vec<io::Result<Record>> = sr.records().collect();
        assert_eq!(items.len(), 1);
        assert_eq!(
            items[0].as_ref().expect_err("cancelled").kind(),
            io::ErrorKind::Interrupted
        );
        Ok(())
    }

    #[test]
    fn test_stream_reader_drop_mid_stream_with_jobs_in_flight() -> io::Result<()> {
        let fx = Fixture::new()?;
        let bytes = bgzf_from(&fx.uncompressed, 4_000);
        let p = pool(2);
        for _ in 0..20 {
            let mut sr = StreamReader::builder()
                .thread_pool(Arc::clone(&p))
                .batch_blocks(2)
                .read_ahead_batches(8)
                .build(Cursor::new(bytes.clone()))?;
            let mut rec = Record::default();
            for _ in 0..3 {
                assert!(sr.read_record(&mut rec)? != 0);
            }
            drop(sr); // 8 batches are in flight; must neither block nor panic.
        }
        // Dropped before the first pull, and into_inner with jobs in flight.
        let sr = StreamReader::builder()
            .thread_pool(Arc::clone(&p))
            .build(Cursor::new(bytes.clone()))?;
        drop(sr);
        let mut sr = StreamReader::builder()
            .thread_pool(Arc::clone(&p))
            .batch_blocks(1)
            .build(Cursor::new(bytes))?;
        assert!(sr.records().next().is_some());
        let _inner: Cursor<Vec<u8>> = sr.into_inner();
        // The pool is still healthy afterwards.
        assert_eq!(p.install(|| 21 * 2), 42);
        // A private pool dropped together with the reader while jobs are queued.
        let sr = StreamReader::builder()
            .threads(1)
            .batch_blocks(1)
            .read_ahead_batches(8)
            .build(Cursor::new(bgzf_from(&fx.uncompressed, 4_000)))?;
        drop(sr);
        Ok(())
    }

    #[test]
    fn test_stream_reader_real_pipe_source() -> io::Result<()> {
        let fx = Fixture::new()?;
        let bytes = bgzf_from(&fx.uncompressed, 20_000);
        let dir = std::env::temp_dir().join(format!(
            "noodles_bam_par_pipe_{}_{}",
            std::process::id(),
            TEST_COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&dir)?;
        let path = dir.join("pipe.bam");
        fs::write(&path, &bytes)?;

        let filter = RecordFilter::mapped_primary().min_mapq(10);
        for (batch_blocks, read_ahead) in [(1usize, 1usize), (4, 3)] {
            let mut child = Command::new("cat")
                .arg(&path)
                .stdout(Stdio::piped())
                .spawn()?;
            let stdout = child.stdout.take().expect("piped stdout");
            let mut sr = StreamReader::builder()
                .threads(2)
                .batch_blocks(batch_blocks)
                .read_ahead_batches(read_ahead)
                .filter(filter)
                .build(stdout)?;
            let got = collect_cb(&mut sr)?;
            assert!(got == fx.expected(filter));
            assert!(child.wait()?.success());
        }
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    #[test]
    fn test_stream_reader_inside_pool_install_on_single_thread_pool() {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let res = (|| -> io::Result<()> {
                let fx = Fixture::new()?;
                let expected = fx.expected(RecordFilter::all());
                let bytes = bgzf_from(&fx.uncompressed, 6_000);
                let p = pool(1);
                // Consumer running on the only worker of the pool that inflates its batches.
                let got = p.install(|| -> io::Result<Vec<Vec<u8>>> {
                    let mut sr = StreamReader::builder()
                        .thread_pool(Arc::clone(&p))
                        .batch_blocks(2)
                        .read_ahead_batches(3)
                        .build(Cursor::new(&bytes))?;
                    collect_cb(&mut sr)
                })?;
                assert!(got == expected);
                // Pull API and a late CRC error inside install as well.
                let (n, err) = p.install(|| {
                    let mut bad = bytes.clone();
                    let frames = frame_spans(&bad);
                    bad[frames[frames.len() - 5].1 - 8] ^= 0xFF;
                    let mut sr = StreamReader::builder()
                        .thread_pool(Arc::clone(&p))
                        .batch_blocks(1)
                        .build(Cursor::new(&bad))?;
                    let (got, err) = collect_until_err(&mut sr);
                    Ok::<_, io::Error>((got.len(), err))
                })?;
                assert!(n > 0 && err.is_some());
                Ok(())
            })();
            let _ = tx.send(res);
        });
        rx.recv_timeout(Duration::from_secs(120))
            .expect("deadlock: StreamReader inside pool.install did not finish")
            .unwrap();
    }

    // -----------------------------------------------------------------------------------------
    // Error paths, malformed framing and builder/Debug coverage
    // -----------------------------------------------------------------------------------------

    /// Fails with `kind` once `fail_at` bytes were served (or serves EOF if the data ends first).
    struct FailingRead<'a> {
        data: &'a [u8],
        pos: usize,
        fail_at: usize,
        max_chunk: usize,
        kind: io::ErrorKind,
    }
    impl io::Read for FailingRead<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            if self.pos >= self.fail_at {
                return Err(io::Error::new(self.kind, "injected read failure"));
            }
            let end = self.data.len().min(self.fail_at);
            if self.pos >= end || buf.is_empty() {
                return Ok(0);
            }
            let take = (end - self.pos).min(buf.len()).min(self.max_chunk);
            buf[..take].copy_from_slice(&self.data[self.pos..self.pos + take]);
            self.pos += take;
            Ok(take)
        }
    }

    /// Returns `Interrupted` before every real read.
    struct InterruptingRead<'a> {
        data: &'a [u8],
        pos: usize,
        flip: bool,
        interrupts: usize,
    }
    impl io::Read for InterruptingRead<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            self.flip = !self.flip;
            if self.flip {
                self.interrupts += 1;
                return Err(io::Error::from(io::ErrorKind::Interrupted));
            }
            let take = (self.data.len() - self.pos).min(buf.len()).min(11);
            buf[..take].copy_from_slice(&self.data[self.pos..self.pos + take]);
            self.pos += take;
            Ok(take)
        }
    }

    /// Records of `fx` that end at or before uncompressed offset `limit`.
    fn records_before(fx: &Fixture, limit: usize) -> usize {
        fx.records.iter().filter(|&&(_, e)| e <= limit).count()
    }

    /// Rebuilds a standard BGZF `frame` with extra subfields placed before and after `BC`.
    fn reframe_with_extra(frame: &[u8], before: &[u8], after: &[u8]) -> Vec<u8> {
        let payload = &frame[18..frame.len() - 8];
        let trailer = &frame[frame.len() - 8..];
        let xlen = before.len() + 6 + after.len();
        let total = 12 + xlen + payload.len() + 8;
        let bsize = u16::try_from(total - 1).unwrap();
        let mut v = Vec::with_capacity(total);
        v.extend_from_slice(&frame[..10]);
        v.extend_from_slice(&u16::try_from(xlen).unwrap().to_le_bytes());
        v.extend_from_slice(before);
        v.extend_from_slice(b"BC\x02\x00");
        v.extend_from_slice(&bsize.to_le_bytes());
        v.extend_from_slice(after);
        v.extend_from_slice(payload);
        v.extend_from_slice(trailer);
        v
    }

    /// An 18-byte BGZF header with the given `XLEN` and 6 extra bytes `extra6`.
    fn header18(xlen: u16, extra6: [u8; 6]) -> Vec<u8> {
        let mut v = vec![0x1f, 0x8b, 0x08, 0x04, 0, 0, 0, 0, 0, 0xff];
        v.extend_from_slice(&xlen.to_le_bytes());
        v.extend_from_slice(&extra6);
        v
    }

    fn splice_frame(bytes: &[u8], frames: &[(usize, usize)], k: usize, repl: &[u8]) -> Vec<u8> {
        let mut v = bytes[..frames[k].0].to_vec();
        v.extend_from_slice(repl);
        v.extend_from_slice(&bytes[frames[k].1..]);
        v
    }

    #[test]
    fn test_stream_reader_read_error_mid_stream_propagates_in_order() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let bytes = bgzf_from(&fx.uncompressed, 8_000);
        let frames = frame_spans(&bytes);
        let n = frames.len();
        let total = fx.uncompressed.len();

        // k = failing frame index (n = failure exactly where EOF was expected).
        for k in [5usize, n / 2, n - 3, n - 1, n] {
            for d in [0usize, 7, 17, 18, 40] {
                let in_range = frames.get(k).is_some_and(|f| f.0 + d < f.1);
                if !in_range && !(k == n && d == 0) {
                    continue;
                }
                let fail_at = frames.get(k).map_or(bytes.len(), |f| f.0) + d;
                for (batch_blocks, read_ahead, max_chunk) in
                    [(1usize, 1usize, usize::MAX), (3, 3, 1_000), (64, 2, 13)]
                {
                    let ctx = format!("k={k} d={d} bb={batch_blocks} ra={read_ahead}");
                    let mut sr = StreamReader::builder()
                        .threads(2)
                        .batch_blocks(batch_blocks)
                        .read_ahead_batches(read_ahead)
                        .build(FailingRead {
                            data: &bytes,
                            pos: 0,
                            fail_at,
                            max_chunk,
                            kind: io::ErrorKind::ConnectionReset,
                        })?;
                    let (got, err) = collect_until_err(&mut sr);
                    let err = err.unwrap_or_else(|| panic!("{ctx}: expected the read error"));
                    assert_eq!(err.kind(), io::ErrorKind::ConnectionReset, "{ctx}: {err}");
                    assert_eq!(err.to_string(), "injected read failure", "{ctx}");
                    // Everything inflated from the frames before the failure arrives first, in
                    // order, and nothing after the error.
                    let want = records_before(&fx, (k * 8_000).min(total));
                    assert_eq!(got.len(), want, "{ctx}");
                    assert!(got[..] == expected[..want], "{ctx}");
                    assert!(sr.raw_records().next().is_none(), "{ctx}");
                }
            }
        }

        // Failures while the header is being read surface from `build`.
        for fail_at in [0usize, 5, 17, 18, 25, 60] {
            let err = StreamReader::new(FailingRead {
                data: &bytes,
                pos: 0,
                fail_at,
                max_chunk: 9,
                kind: io::ErrorKind::TimedOut,
            })
            .map(|_| ())
            .unwrap_err();
            assert_eq!(
                err.kind(),
                io::ErrorKind::TimedOut,
                "fail_at={fail_at}: {err}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_interrupted_reads_are_retried() -> io::Result<()> {
        let fx = Fixture::new()?;
        let bytes = bgzf_from(&fx.uncompressed, 20_000);
        let mut sr =
            StreamReader::builder()
                .threads(2)
                .batch_blocks(2)
                .build(InterruptingRead {
                    data: &bytes,
                    pos: 0,
                    flip: false,
                    interrupts: 0,
                })?;
        assert!(collect_cb(&mut sr)? == fx.expected(RecordFilter::all()));
        assert!(sr.into_inner().interrupts > 100);
        Ok(())
    }

    #[test]
    fn test_stream_reader_truncated_or_malformed_header_errors() -> io::Result<()> {
        let fx = Fixture::new()?;
        let header_len = fx.records[0].0;
        let good = bgzf_from(&fx.uncompressed, 8_000);
        let frames = frame_spans(&good);

        let build_err = |bytes: &[u8]| -> io::Error {
            StreamReader::new(Cursor::new(bytes.to_vec()))
                .map(|_| ())
                .expect_err("build must fail")
        };

        // Empty input and BGZF headers cut short.
        assert_eq!(build_err(&[]).kind(), io::ErrorKind::UnexpectedEof);
        for cut in [1usize, 5, 17] {
            let err = build_err(&good[..cut]);
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "cut={cut}");
            assert!(err.to_string().contains("truncated BGZF header"), "{err}");
        }
        // Cut inside the extra field (non-standard XLEN) and inside the compressed body.
        let wide = reframe_with_extra(&good[..frames[0].1], b"XX\x04\x00abcd", b"");
        for cut in [19usize, 22, wide.len() - 1] {
            let err = build_err(&wide[..cut]);
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "cut={cut}");
        }
        for cut in [19usize, 40, frames[0].1 - 9, frames[0].1 - 1] {
            assert_eq!(
                build_err(&good[..cut]).kind(),
                io::ErrorKind::UnexpectedEof,
                "cut={cut}"
            );
        }

        // A valid BGZF stream whose BAM header is cut short or wrong.
        let bam_prefix = |n: usize| bgzf_from(&fx.uncompressed[..n], 65_280);
        for n in [0usize, 3, 4, 7, 8] {
            let err = build_err(&bam_prefix(n));
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "n={n}: {err}");
        }
        // Cut inside the SAM text / reference dictionary.
        for n in [20usize, header_len - 1] {
            let err = build_err(&bam_prefix(n));
            assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "n={n}: {err}");
        }
        let mut bad_magic = fx.uncompressed[..header_len].to_vec();
        bad_magic[..4].copy_from_slice(b"SAM\x01");
        assert_eq!(
            build_err(&bgzf_from(&bad_magic, 65_280)).kind(),
            io::ErrorKind::InvalidData
        );
        let mut no_text_ref = fx.uncompressed[..header_len].to_vec();
        no_text_ref[4..8].copy_from_slice(&u32::MAX.to_le_bytes());
        assert!(StreamReader::new(Cursor::new(bgzf_from(&no_text_ref, 65_280))).is_err());

        // Malformed first BGZF frames are reported by `build`.
        let rest = &good[frames[0].1..];
        let with_first = |frame: Vec<u8>| -> io::Error {
            let mut v = frame;
            v.extend_from_slice(rest);
            build_err(&v)
        };
        let err = with_first(
            b"\x1f\x8b\x08\x08"
                .iter()
                .copied()
                .chain([0u8; 20])
                .collect(),
        );
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(err.to_string().contains("invalid BGZF header"), "{err}");
        let err = with_first(header18(6, *b"XX\x02\x00\x1b\x00"));
        assert!(err.to_string().contains("missing BC subfield"), "{err}");
        let err = with_first(header18(0xFFFF, [0; 6]));
        assert!(err.to_string().contains("invalid BGZF XLEN"), "{err}");
        let err = with_first(header18(6, *b"BC\x02\x00\x0a\x00"));
        assert!(err.to_string().contains("invalid BGZF BSIZE"), "{err}");
        Ok(())
    }

    #[test]
    fn test_stream_reader_malformed_bgzf_frames_mid_stream() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let bytes = bgzf_from(&fx.uncompressed, 8_000);
        let frames = frame_spans(&bytes);
        let k = frames.len() - 8;
        let want = records_before(&fx, k * 8_000);
        assert!(want > 0 && want < expected.len());

        // (name, replacement for frame k, expected message part, expected kind)
        let cases: Vec<(&str, Vec<u8>, &str, io::ErrorKind)> = vec![
            (
                "missing BC (XLEN=6, wrong ID)",
                header18(6, *b"XX\x02\x00\x1b\x00"),
                "missing BC subfield",
                io::ErrorKind::InvalidData,
            ),
            (
                "BC with SLEN != 2",
                header18(6, *b"BC\x03\x00\x1b\x00"),
                "missing BC subfield",
                io::ErrorKind::InvalidData,
            ),
            (
                "no extra field (XLEN=0)",
                header18(0, [0x41; 6]),
                "missing BC subfield",
                io::ErrorKind::InvalidData,
            ),
            (
                "XLEN too large",
                header18(0xFFFF, [0; 6]),
                "invalid BGZF XLEN",
                io::ErrorKind::InvalidData,
            ),
            (
                "XLEN just over the limit",
                header18(65_517, [0; 6]),
                "invalid BGZF XLEN",
                io::ErrorKind::InvalidData,
            ),
            (
                "BSIZE smaller than the header",
                header18(6, *b"BC\x02\x00\x0a\x00"),
                "invalid BGZF BSIZE",
                io::ErrorKind::InvalidData,
            ),
            (
                "bad gzip magic",
                {
                    let mut f = bytes[frames[k].0..frames[k].1].to_vec();
                    f[1] = 0x8c;
                    f
                },
                "invalid BGZF header",
                io::ErrorKind::InvalidData,
            ),
            (
                "ISIZE above 64 KiB",
                {
                    let mut f = bytes[frames[k].0..frames[k].1].to_vec();
                    let l = f.len();
                    f[l - 4..].copy_from_slice(&65_537u32.to_le_bytes());
                    f
                },
                "exceeds 64 KiB",
                io::ErrorKind::InvalidData,
            ),
        ];
        for (name, repl, msg, kind) in cases {
            let bad = splice_frame(&bytes, &frames, k, &repl);
            for (batch_blocks, read_ahead) in [(1usize, 1usize), (4, 3), (64, 2)] {
                let ctx = format!("{name} bb={batch_blocks} ra={read_ahead}");
                let mut sr = StreamReader::builder()
                    .threads(2)
                    .batch_blocks(batch_blocks)
                    .read_ahead_batches(read_ahead)
                    .build(Cursor::new(&bad))?;
                let (got, err) = collect_until_err(&mut sr);
                let err = err.unwrap_or_else(|| panic!("{ctx}: expected an error"));
                assert_eq!(err.kind(), kind, "{ctx}: {err}");
                assert!(err.to_string().contains(msg), "{ctx}: {err}");
                // Frame-level errors are detected at read time, so every record from the frames
                // before it is delivered first.
                if !name.starts_with("ISIZE") {
                    assert_eq!(got.len(), want, "{ctx}");
                }
                assert!(got[..] == expected[..got.len()], "{ctx}");
            }
        }

        // Truncated tails: partial header, partial extra, partial body.
        let wide = reframe_with_extra(&bytes[frames[k].0..frames[k].1], b"XX\x04\x00abcd", b"");
        let tails: Vec<(&str, Vec<u8>)> = vec![
            (
                "cut in header",
                bytes[frames[k].0..frames[k].0 + 10].to_vec(),
            ),
            ("cut at 17", bytes[frames[k].0..frames[k].0 + 17].to_vec()),
            ("cut in body", bytes[frames[k].0..frames[k].1 - 5].to_vec()),
            ("cut in wide extra", wide[..20].to_vec()),
            ("cut in wide body", wide[..wide.len() - 3].to_vec()),
        ];
        for (name, tail) in tails {
            let mut data = bytes[..frames[k].0].to_vec();
            data.extend_from_slice(&tail);
            for (batch_blocks, read_ahead) in [(1usize, 1usize), (5, 3)] {
                let ctx = format!("{name} bb={batch_blocks} ra={read_ahead}");
                let mut sr = StreamReader::builder()
                    .threads(2)
                    .batch_blocks(batch_blocks)
                    .read_ahead_batches(read_ahead)
                    .build(Cursor::new(&data))?;
                let (got, err) = collect_until_err(&mut sr);
                let err = err.unwrap_or_else(|| panic!("{ctx}: expected an error"));
                assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "{ctx}: {err}");
                assert_eq!(got.len(), want, "{ctx}");
                assert!(got[..] == expected[..want], "{ctx}");
            }
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_non_standard_extra_field_layouts() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let bytes = bgzf_from(&fx.uncompressed, 8_000);
        let frames = frame_spans(&bytes);

        // (before BC, after BC): XLEN != 6 with BC in first, middle and last position, with
        // empty, odd-sized and larger unknown subfields.
        let layouts: [(&[u8], &[u8]); 6] = [
            (b"XX\x02\x00ab", b""),
            (b"", b"ZZ\x03\x00xyz"),
            (b"AA\x00\x00", b"BB\x01\x00c"),
            (b"XX\x04\x00abcd", b"Yy\x00\x00"),
            (b"QQ\x00\x00", b""), // zero-length subfield
            (b"\x00\x00\x08\x00abcdefgh", b"\x01\x02\x00\x00"),
        ];
        for (idx, (before, after)) in layouts.into_iter().enumerate() {
            // Every frame (including the one carrying the BAM header) re-framed.
            let mut all = Vec::new();
            let mut all_ends = Vec::new();
            for &(s, e) in &frames {
                all.extend_from_slice(&reframe_with_extra(&bytes[s..e], before, after));
                all_ends.push(all.len());
            }
            // Only one mid-stream frame re-framed, the rest standard.
            let mid = splice_frame(
                &bytes,
                &frames,
                frames.len() / 2,
                &reframe_with_extra(
                    &bytes[frames[frames.len() / 2].0..frames[frames.len() / 2].1],
                    before,
                    after,
                ),
            );
            for (name, data) in [("all", &all), ("mid", &mid)] {
                for (batch_blocks, read_ahead) in [(1usize, 1usize), (3, 3), (64, 2)] {
                    let ctx = format!("layout={idx} {name} bb={batch_blocks} ra={read_ahead}");
                    let mut sr = StreamReader::builder()
                        .threads(2)
                        .batch_blocks(batch_blocks)
                        .read_ahead_batches(read_ahead)
                        .build(TinyReads {
                            slice: data,
                            pos: 0,
                            step: 0,
                        })?;
                    assert!(collect_cb(&mut sr)? == expected, "{ctx}");
                }
            }
            // CRC is still verified for re-framed blocks.
            let late = frames.len() - 6;
            let mut bad = all.clone();
            bad[all_ends[late] - 8] ^= 0xFF;
            let mut sr = StreamReader::builder()
                .threads(2)
                .build(Cursor::new(&bad))?;
            let (_, err) = collect_until_err(&mut sr);
            assert!(
                err.is_some_and(|e| e.to_string().contains("CRC32")),
                "layout={idx}"
            );
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_corrupt_record_framing_errors() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let header_len = fx.records[0].0;
        let header = &fx.uncompressed[..header_len];
        let run = |data: &[u8],
                   chunk: usize,
                   bb: usize|
         -> io::Result<(Vec<Vec<u8>>, Option<io::Error>)> {
            let bytes = bgzf_from(data, chunk);
            let mut sr = StreamReader::builder()
                .threads(2)
                .batch_blocks(bb)
                .read_ahead_batches(2)
                .build(Cursor::new(bytes))?;
            Ok(collect_until_err(&mut sr))
        };

        // Garbage right behind the header, in the same block (seeds the header pseudo-batch).
        let mut bad_bounds = Vec::new();
        bad_bounds.extend_from_slice(&32u32.to_le_bytes());
        bad_bounds.extend_from_slice(&[0u8; 32]);
        bad_bounds[4 + 8] = 200; // l_read_name far beyond the record
        let tails: Vec<(&str, Vec<u8>, io::ErrorKind, &str)> = vec![
            (
                "bs=10 complete",
                [10u32.to_le_bytes().to_vec(), vec![0u8; 10]].concat(),
                io::ErrorKind::InvalidData,
                "smaller than 32-byte header",
            ),
            (
                "bs=u32::MAX",
                [u32::MAX.to_le_bytes().to_vec(), vec![0u8; 40]].concat(),
                io::ErrorKind::InvalidData,
                "invalid BAM record block_size",
            ),
            ("bad bounds", bad_bounds, io::ErrorKind::InvalidData, ""),
            (
                "bs=1000 but only 10 bytes follow",
                [1000u32.to_le_bytes().to_vec(), vec![0u8; 10]].concat(),
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record",
            ),
            (
                "2 stray bytes",
                vec![1, 2],
                io::ErrorKind::UnexpectedEof,
                "truncated BAM record",
            ),
        ];
        for (name, tail, kind, msg) in tails {
            let data = [header, tail.as_slice()].concat();
            let (got, err) = run(&data, 65_280, 2)?;
            let err = err.unwrap_or_else(|| panic!("{name}: expected an error"));
            assert_eq!(err.kind(), kind, "{name}: {err}");
            assert!(err.to_string().contains(msg), "{name}: {err}");
            assert!(got.is_empty(), "{name}");
        }

        // Records whose size prefix / body straddles the header-block boundary, so completing the
        // carried-over partial record fails.
        let straddle: Vec<(&str, Vec<u8>, Vec<u8>, &str)> = vec![
            (
                "prefix ff ff | ff ff",
                vec![0xff, 0xff],
                [vec![0xff, 0xff], vec![0; 40]].concat(),
                "invalid BAM record block_size",
            ),
            (
                "bs=20 split after 2 bytes",
                vec![20, 0],
                [vec![0, 0], vec![0; 20]].concat(),
                "smaller than 32-byte header",
            ),
            (
                "bs=20 split after 10 bytes",
                [20u32.to_le_bytes().to_vec(), vec![0; 6]].concat(),
                vec![0; 14],
                "smaller than 32-byte header",
            ),
        ];
        for (name, first, second, msg) in straddle {
            let mut comp = libdeflater::Compressor::new(parse_compression_level(3).unwrap());
            let mut blk = Vec::new();
            let mut bytes = Vec::new();
            for part in [[header, first.as_slice()].concat(), second] {
                let n = compress_bgzf_block(&mut comp, &part, &mut blk).unwrap();
                bytes.extend_from_slice(&blk[..n]);
            }
            bytes.extend_from_slice(&BGZF_EOF);
            for bb in [1usize, 2] {
                let mut sr = StreamReader::builder()
                    .threads(2)
                    .batch_blocks(bb)
                    .build(Cursor::new(&bytes))?;
                let (got, err) = collect_until_err(&mut sr);
                let err = err.unwrap_or_else(|| panic!("{name}: expected an error"));
                assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{name}: {err}");
                assert!(err.to_string().contains(msg), "{name}: {err}");
                assert!(got.is_empty());
            }
        }

        // Corrupt a late record in an otherwise valid stream, with several block layouts so the
        // damaged prefix both sits inside a batch and straddles batch boundaries.
        let idx = fx.records.len() - 10;
        let rec_start = fx.records[idx].0;
        let patches: Vec<(&str, usize, Vec<u8>, io::ErrorKind)> = vec![
            (
                "bs=u32::MAX",
                rec_start,
                u32::MAX.to_le_bytes().to_vec(),
                io::ErrorKind::InvalidData,
            ),
            (
                "bs=3",
                rec_start,
                3u32.to_le_bytes().to_vec(),
                io::ErrorKind::InvalidData,
            ),
            (
                "bs=31",
                rec_start,
                31u32.to_le_bytes().to_vec(),
                io::ErrorKind::InvalidData,
            ),
            (
                "l_read_name=255",
                rec_start + 4 + 8,
                vec![255],
                io::ErrorKind::InvalidData,
            ),
            (
                "l_seq huge",
                rec_start + 4 + 16,
                0x7fff_fff0u32.to_le_bytes().to_vec(),
                io::ErrorKind::InvalidData,
            ),
            (
                "bs=100MB never completes",
                rec_start,
                100_000_000u32.to_le_bytes().to_vec(),
                io::ErrorKind::UnexpectedEof,
            ),
        ];
        for (name, at, patch, kind) in patches {
            let mut data = fx.uncompressed.clone();
            data[at..at + patch.len()].copy_from_slice(&patch);
            for (chunk, bb) in [
                (65_280usize, 1usize),
                (8_000, 2),
                (8_000, 7),
                (97, 5),
                (rec_start % 8_000 + 3, 1),
            ] {
                let ctx = format!("{name} chunk={chunk} bb={bb}");
                let (got, err) = run(&data, chunk, bb)?;
                let err = err.unwrap_or_else(|| panic!("{ctx}: expected an error"));
                assert_eq!(err.kind(), kind, "{ctx}: {err}");
                // Every record before the damaged one is delivered, then the error once.
                assert_eq!(got.len(), idx, "{ctx}");
                assert!(got[..] == expected[..idx], "{ctx}");
            }
        }
        Ok(())
    }

    /// A CRC error inside a batch must not drop the valid records of the frames before it: they
    /// are delivered, then the error once, then the stream is over.
    #[test]
    fn test_stream_reader_crc_error_delivers_valid_prefix_of_its_batch() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let chunk = 8_000usize;
        let bytes = bgzf_from(&fx.uncompressed, chunk);
        let frames = frame_spans(&bytes);
        assert!(frames.len() > 40);

        for (k, bb) in [(23usize, 7usize), (25, 4), (26, 3), (30, 8), (21, 2)] {
            let mut bad = bytes.clone();
            bad[frames[k].1 - 8] ^= 0x55;
            // Frame `k` holds uncompressed bytes `k * chunk..`; every record ending before is whole.
            let want = fx.records.iter().filter(|&&(_, e)| e <= k * chunk).count();
            assert!(want > 0 && want < expected.len());
            let mut sr = StreamReader::builder()
                .threads(2)
                .batch_blocks(bb)
                .build(Cursor::new(&bad))?;
            let (got, err) = collect_until_err(&mut sr);
            let err = err.expect("CRC mismatch must be reported");
            assert!(err.to_string().contains("CRC32"), "k={k} bb={bb}: {err}");
            assert_eq!(got.len(), want, "k={k} bb={bb}");
            assert!(got[..] == expected[..want], "k={k} bb={bb}");
            let mut dst = RawRecord::default();
            assert!(
                sr.read_raw_record(&mut dst)? == 0,
                "k={k} bb={bb}: not over"
            );
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_crc_verification_toggle() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let bytes = bgzf_from(&fx.uncompressed, 8_000);
        let frames = frame_spans(&bytes);

        // Corrupt only the stored CRC32 (data stays valid): header block and a late block.
        for k in [0usize, frames.len() - 6] {
            let mut bad = bytes.clone();
            bad[frames[k].1 - 8] ^= 0x55;

            let mut strict = match StreamReader::new(Cursor::new(&bad)) {
                Ok(sr) => sr,
                Err(e) => {
                    assert_eq!(k, 0);
                    assert_eq!(e.kind(), io::ErrorKind::InvalidData);
                    assert!(e.to_string().contains("CRC32"), "{e}");
                    let sr = StreamReader::builder()
                        .verify_crc(false)
                        .build(Cursor::new(&bad))?;
                    assert!(format!("{sr:?}").contains("verify_crc: false"));
                    let mut sr = sr;
                    assert!(collect_cb(&mut sr)? == expected);
                    continue;
                }
            };
            let (_, err) = collect_until_err(&mut strict);
            let err = err.expect("CRC mismatch must be reported by default");
            assert_eq!(err.kind(), io::ErrorKind::InvalidData);
            assert!(err.to_string().contains("CRC32"), "{err}");

            let mut lax = StreamReader::builder()
                .verify_crc(false)
                .threads(2)
                .batch_blocks(3)
                .build(Cursor::new(&bad))?;
            assert!(collect_cb(&mut lax)? == expected, "k={k}");
        }
        Ok(())
    }

    #[test]
    fn test_stream_reader_pools_builder_options_and_debug() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let bytes = bgzf_from(&fx.uncompressed, 10_000);
        let shared = pool(2);

        // Global pool (no `threads`/`thread_pool`), private pools and a shared pool.
        let builders: Vec<(&str, StreamReaderBuilder)> = vec![
            ("default", StreamReaderBuilder::default()),
            ("threads(1)", StreamReader::builder().threads(1)),
            ("threads(0) clamps", StreamReader::builder().threads(0)),
            (
                "threads(4)",
                StreamReader::builder().threads(4).batch_blocks(2),
            ),
            (
                "thread_pool",
                StreamReader::builder().thread_pool(Arc::clone(&shared)),
            ),
            (
                "threads then pool",
                StreamReader::builder()
                    .threads(8)
                    .thread_pool(Arc::clone(&shared)),
            ),
            (
                "pool then threads",
                StreamReader::builder()
                    .thread_pool(Arc::clone(&shared))
                    .threads(1),
            ),
            (
                "batch_blocks(0) read_ahead(0)",
                StreamReader::builder()
                    .batch_blocks(0)
                    .read_ahead_batches(0),
            ),
        ];
        for (name, b) in builders {
            let mut sr = b.build(Cursor::new(&bytes))?;
            assert_eq!(sr.header(), &make_coord_sorted_header(), "{name}");
            assert!(collect_cb(&mut sr)? == expected, "{name}");
        }
        let mut sr = StreamReader::new(Cursor::new(&bytes))?;
        assert!(collect_cb(&mut sr)? == expected);

        // Debug output reflects the clamped configuration and the stream position.
        let mut sr = StreamReader::builder()
            .batch_blocks(0)
            .read_ahead_batches(0)
            .filter(RecordFilter::mapped_primary())
            .build(Cursor::new(&bytes))?;
        let dbg = format!("{sr:?}");
        for part in [
            "StreamReader",
            "verify_crc: true",
            "batch_blocks: 1",
            "read_ahead: 1",
            "eof_reached: false",
            "filter:",
        ] {
            assert!(dbg.contains(part), "{part} missing from {dbg}");
        }
        let _ = collect_cb(&mut sr)?;
        let dbg = format!("{sr:?}");
        assert!(dbg.contains("eof_reached: true"), "{dbg}");
        assert!(
            dbg.contains(&format!("stream_coffset: {}", bytes.len())),
            "{dbg}"
        );
        let bdbg = format!(
            "{:?}",
            StreamReader::builder().threads(2).read_ahead_batches(5)
        );
        assert!(bdbg.contains("StreamReaderBuilder"), "{bdbg}");
        assert!(bdbg.contains("read_ahead: Some(5)"), "{bdbg}");
        assert!(bdbg.contains("threads: Some(2)"), "{bdbg}");
        Ok(())
    }

    #[test]
    fn test_stream_reader_pull_iterators_report_errors_then_stop() -> io::Result<()> {
        let fx = Fixture::new()?;
        let expected = fx.expected(RecordFilter::all());
        let bytes = bgzf_from(&fx.uncompressed, 8_000);
        let frames = frame_spans(&bytes);
        let late = frames.len() - 6;
        let mut bad = bytes.clone();
        bad[frames[late].1 - 8] ^= 0xFF;
        let mk = |data: &[u8]| {
            StreamReader::builder()
                .threads(2)
                .batch_blocks(2)
                .read_ahead_batches(2)
                .build(Cursor::new(data.to_vec()))
        };

        // records(): owned bam::Record items, one Err, then None forever.
        let mut sr = mk(&bad)?;
        let mut it = sr.records();
        let mut ok = 0usize;
        let err = loop {
            match it
                .next()
                .expect("error must precede the end of the iterator")
            {
                Ok(_) => ok += 1,
                Err(e) => break e,
            }
        };
        assert!(ok > 0 && ok < expected.len());
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert!(it.next().is_none() && it.next().is_none());

        // raw_records(): same behavior, items are an exact prefix.
        let mut sr = mk(&bad)?;
        let mut got = Vec::new();
        let mut it = sr.raw_records();
        let err = loop {
            match it.next().expect("error before end") {
                Ok(r) => got.push(r.into_vec()),
                Err(e) => break e,
            }
        };
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(got.len(), ok);
        assert!(got[..] == expected[..got.len()]);
        assert!(it.next().is_none());

        // The `next_*_into` pull APIs and the callback APIs agree and stay finished.
        let mut sr = mk(&bad)?;
        let (mut raw, mut rec) = (RawRecord::default(), Record::default());
        let mut n = 0usize;
        let err = loop {
            match sr.read_raw_record(&mut raw) {
                Ok(0) => panic!("error expected before the end"),
                Ok(_) => n += 1,
                Err(e) => break e,
            }
        };
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(n, ok);
        assert!(sr.read_record(&mut rec)? == 0);
        assert!(sr.for_each_raw_record(|_, _| Ok(())).is_ok());

        let mut sr = mk(&bad)?;
        let mut seen = 0usize;
        let err = sr
            .for_each_record(|_| {
                seen += 1;
                Ok(())
            })
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidData);
        assert_eq!(seen, ok);
        assert!(sr.read_record(&mut rec).is_ok_and(|n| n == 0));

        // A callback error stops the iteration and is returned unchanged.
        let mut sr = mk(&bytes)?;
        let mut seen = 0usize;
        let err = sr
            .for_each_raw_record(|_, _| {
                seen += 1;
                if seen == 3 {
                    return Err(io::Error::new(io::ErrorKind::Interrupted, "stop here"));
                }
                Ok(())
            })
            .unwrap_err();
        assert_eq!(
            (err.kind(), err.to_string().as_str()),
            (io::ErrorKind::Interrupted, "stop here")
        );
        assert_eq!(seen, 3);

        // A stream error that hits while a record is still being stitched across batches.
        let mut sr = StreamReader::builder()
            .threads(2)
            .batch_blocks(1)
            .build(Cursor::new(&bad))?;
        assert!(sr.records().any(|r| r.is_err()));
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// ParallelWriter / BGZF block encoder review tests (independent validation of the output)
// ---------------------------------------------------------------------------------------------

mod parallel_writer_suite {
    use super::*;
    use crate::{
        ParallelWriterBuilder,
        block_stream::MAX_BGZF_BLOCK_SIZE,
        writer::{
            BGZF_EOF, MAX_BGZF_UNCOMPRESSED_SIZE, compress_bgzf_block, compress_bgzf_slices,
            parse_compression_level,
        },
    };
    use std::{io::Read, sync::Mutex};

    /// Bitwise-table CRC32 (IEEE), independent from `libdeflate` / `crc32fast`.
    fn crc32_ref(data: &[u8]) -> u32 {
        let mut table = [0u32; 256];
        for (i, slot) in table.iter_mut().enumerate() {
            let mut c = i as u32;
            for _ in 0..8 {
                c = if c & 1 != 0 {
                    0xEDB8_8320 ^ (c >> 1)
                } else {
                    c >> 1
                };
            }
            *slot = c;
        }
        !data
            .iter()
            .fold(!0u32, |c, &b| table[usize::from((c as u8) ^ b)] ^ (c >> 8))
    }

    /// Parses every BGZF block by hand (BSIZE, CRC32, ISIZE, framing) and returns the concatenated
    /// uncompressed payload plus `(total_len, isize)` of each block.
    fn parse_bgzf_strict(bytes: &[u8]) -> (Vec<u8>, Vec<(usize, usize)>) {
        let mut data = Vec::new();
        let mut blocks = Vec::new();
        let mut dec = libdeflater::Decompressor::new();
        let mut off = 0usize;
        while off < bytes.len() {
            let b = &bytes[off..];
            assert!(b.len() >= 28, "truncated BGZF block at {off}");
            assert_eq!(&b[..4], &[0x1f, 0x8b, 0x08, 0x04], "magic/CM/FLG at {off}");
            assert_eq!(&b[4..8], &[0, 0, 0, 0], "MTIME at {off}");
            assert_eq!(u16::from_le_bytes([b[10], b[11]]), 6, "XLEN at {off}");
            assert_eq!(&b[12..16], b"BC\x02\x00", "BC subfield at {off}");
            let total = usize::from(u16::from_le_bytes([b[16], b[17]])) + 1;
            assert!(
                total <= MAX_BGZF_BLOCK_SIZE,
                "block {total} > 65,536 at {off}"
            );
            assert!(
                total >= 28 && total <= b.len(),
                "bad BSIZE {total} at {off}"
            );
            let crc = u32::from_le_bytes(b[total - 8..total - 4].try_into().unwrap());
            let isize = u32::from_le_bytes(b[total - 4..total].try_into().unwrap()) as usize;
            assert!(
                isize <= MAX_BGZF_UNCOMPRESSED_SIZE,
                "ISIZE {isize} at {off}"
            );
            if isize == 0 {
                assert_eq!(crc, 0, "empty block CRC at {off}");
                assert_eq!(&b[18..total - 8], &[0x03, 0x00], "empty block payload");
            } else {
                let mut out = vec![0u8; isize];
                let n = dec
                    .deflate_decompress(&b[18..total - 8], &mut out)
                    .unwrap_or_else(|e| panic!("inflate failed at {off}: {e:?}"));
                assert_eq!(n, isize, "inflated size at {off}");
                assert_eq!(crc, crc32_ref(&out), "CRC32 at {off}");
                data.extend_from_slice(&out);
            }
            blocks.push((total, isize));
            off += total;
        }
        (data, blocks)
    }

    /// Strict block check plus the EOF-marker contract; returns the uncompressed payload.
    fn assert_bgzf_well_formed(bytes: &[u8]) -> Vec<u8> {
        assert!(bytes.ends_with(&BGZF_EOF), "missing 28-byte EOF block");
        let (data, blocks) = parse_bgzf_strict(bytes);
        let (eof, rest) = blocks.split_last().unwrap();
        assert_eq!(*eof, (28, 0));
        assert!(
            rest.iter().all(|&(_, isize)| isize > 0),
            "stray empty block"
        );
        data
    }

    /// Splits an uncompressed BAM into `(header_len, raw records without block_size)`.
    fn split_bam(unc: &[u8]) -> (usize, Vec<Vec<u8>>) {
        let u32_at = |o: usize| u32::from_le_bytes(unc[o..o + 4].try_into().unwrap()) as usize;
        assert_eq!(&unc[..4], b"BAM\x01");
        let mut off = 8 + u32_at(4);
        let n_ref = u32_at(off);
        off += 4;
        for _ in 0..n_ref {
            off += 4 + u32_at(off) + 4;
        }
        let header_len = off;
        let mut records = Vec::new();
        while off < unc.len() {
            let bs = u32_at(off);
            records.push(unc[off + 4..off + 4 + bs].to_vec());
            off += 4 + bs;
        }
        assert_eq!(off, unc.len());
        (header_len, records)
    }

    fn raw_of(header: &sam::Header, recs: &[RecordBuf]) -> io::Result<Vec<Vec<u8>>> {
        recs.iter()
            .map(|r| RawRecord::from_alignment_record(header, r).map(RawRecord::into_vec))
            .collect()
    }

    /// Validates `bytes` with the hand-written parser, stock `noodles_bam::io::Reader`,
    /// `ParallelReader::from_source_unindexed` and `StreamReader`; all must yield `expected`.
    fn assert_all_readers_agree(
        bytes: &[u8],
        header: &sam::Header,
        expected: &[Vec<u8>],
        ctx: &str,
    ) -> io::Result<()> {
        let (_, got) = split_bam(&assert_bgzf_well_formed(bytes));
        assert!(got == expected, "{ctx}: hand parser records differ");

        let mut stock = noodles_bam::io::Reader::new(Cursor::new(bytes));
        let hdr = stock.read_header()?;
        assert_eq!(&hdr, header, "{ctx}");
        let mut rec = Record::default();
        let mut n = 0usize;
        while stock.read_record(&mut rec)? != 0 {
            let raw = RawRecord::from_alignment_record(&hdr, &rec)?;
            assert!(
                raw.as_bytes() == expected[n].as_slice(),
                "{ctx}: stock rec {n}"
            );
            n += 1;
        }
        assert_eq!(n, expected.len(), "{ctx}");

        let pr =
            ParallelReader::from_source_unindexed(Arc::new(bytes.to_vec()) as Arc<dyn ReadAt>)?;
        assert_eq!(pr.header(), header, "{ctx}");
        let par: Vec<Vec<u8>> = pr
            .raw_records()?
            .map(|r| r.map(RawRecord::into_vec))
            .collect::<io::Result<_>>()?;
        assert!(par == expected, "{ctx}: ParallelReader");

        let mut sr = StreamReader::builder()
            .threads(2)
            .build(Cursor::new(bytes))?;
        assert_eq!(sr.header(), header, "{ctx}");
        let streamed: Vec<Vec<u8>> = sr
            .raw_records()
            .map(|r| r.map(RawRecord::into_vec))
            .collect::<io::Result<_>>()?;
        assert!(streamed == expected, "{ctx}: StreamReader");
        Ok(())
    }

    fn random_bytes(rng: &mut TestRng, n: usize) -> Vec<u8> {
        let mut v = Vec::with_capacity(n + 8);
        while v.len() < n {
            v.extend_from_slice(&rng.next_u64().to_le_bytes());
        }
        v.truncate(n);
        v
    }

    /// A mapped record whose aux `B:C` array, sequence and qualities are all random bytes.
    fn random_record(rng: &mut TestRng, i: usize, blob_len: usize) -> RecordBuf {
        let seq: Vec<u8> = (0..100).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
        let qual: Vec<u8> = (0..100).map(|_| rng.gen_range(60) as u8).collect();
        let mut data = Data::default();
        data.insert(Tag::from(*b"XB"), Value::from(random_bytes(rng, blob_len)));
        RecordBuf::builder()
            .set_name(format!("rnd_{i:05}"))
            .set_flags(Flags::default())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(1 + i).unwrap())
            .set_mapping_quality(MappingQuality::try_from(40).unwrap())
            .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
            .set_sequence(Sequence::from(seq))
            .set_quality_scores(QualityScores::from(qual))
            .set_data(data)
            .build()
    }

    /// A record whose raw (no `block_size`) length is exactly `target` bytes.
    fn record_with_raw_len(header: &sam::Header, target: usize) -> io::Result<RawRecord> {
        let build = |n: usize| {
            let mut data = Data::default();
            data.insert(Tag::from(*b"XZ"), Value::from("Z".repeat(n)));
            RecordBuf::builder()
                .set_name("sized")
                .set_flags(Flags::UNMAPPED)
                .set_data(data)
                .build()
        };
        let base = RawRecord::from_alignment_record(header, &build(0))?;
        let raw = RawRecord::from_alignment_record(header, &build(target - base.as_bytes().len()))?;
        assert_eq!(raw.as_bytes().len(), target);
        Ok(raw)
    }

    /// A sink writing to shared storage so the bytes survive the writer (and its `Drop`).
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

    /// Accepts `budget` bytes (with partial writes), then fails permanently.
    struct FailAfter {
        data: Vec<u8>,
        budget: usize,
    }
    impl io::Write for FailAfter {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            if self.budget == 0 {
                return Err(io::Error::new(io::ErrorKind::BrokenPipe, "sink full"));
            }
            let n = buf.len().min(self.budget);
            self.data.extend_from_slice(&buf[..n]);
            self.budget -= n;
            Ok(n)
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// Fails exactly one `write` call (the `fail_on`-th, 1-based) without storing anything, then
    /// behaves normally again.
    struct FailOnce {
        sink: SharedSink,
        calls: usize,
        fail_on: usize,
    }
    impl io::Write for FailOnce {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.calls += 1;
            if self.calls == self.fail_on {
                return Err(io::Error::other("transient sink failure"));
            }
            self.sink.write(buf)
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    /// Returns `Interrupted` before every successful call and never writes more than 7 bytes.
    struct InterruptedShortWriter {
        data: Vec<u8>,
        interrupt_next: bool,
        interrupts: usize,
    }
    impl io::Write for InterruptedShortWriter {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.interrupt_next = !self.interrupt_next;
            if self.interrupt_next {
                self.interrupts += 1;
                return Err(io::Error::from(io::ErrorKind::Interrupted));
            }
            let n = buf.len().min(7);
            self.data.extend_from_slice(&buf[..n]);
            Ok(n)
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    struct ZeroWriter;
    impl io::Write for ZeroWriter {
        fn write(&mut self, _: &[u8]) -> io::Result<usize> {
            Ok(0)
        }
        fn flush(&mut self) -> io::Result<()> {
            Ok(())
        }
    }

    struct FailFlush(Vec<u8>);
    impl io::Write for FailFlush {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.0.extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            Err(io::Error::other("flush refused"))
        }
    }

    /// Zero-filled `Vec<u8>` of length `n` backed by lazily mapped pages (`None` if unavailable).
    fn zeroed_vec(n: usize) -> Option<Vec<u8>> {
        let layout = std::alloc::Layout::array::<u8>(n).ok()?;
        // SAFETY: `layout` has a non-zero size; `alloc_zeroed` returns zero-initialised memory,
        // which is a valid `[u8]`, and the `Vec` takes ownership with the exact same layout.
        unsafe {
            let ptr = std::alloc::alloc_zeroed(layout);
            if ptr.is_null() {
                return None;
            }
            Some(Vec::from_raw_parts(ptr, n, n))
        }
    }

    fn write_all_records(
        pw: &mut ParallelWriter<impl io::Write>,
        header: &sam::Header,
        raws: &[Vec<u8>],
    ) -> io::Result<()> {
        pw.write_header(header)?;
        for raw in raws {
            pw.write_raw_record(raw)?;
        }
        Ok(())
    }

    fn incompressible_dataset(header: &sam::Header) -> io::Result<(Vec<RecordBuf>, Vec<Vec<u8>>)> {
        let mut rng = TestRng::new(0xC0FF_EE11);
        let mut recs: Vec<RecordBuf> = (0..200)
            .map(|i| random_record(&mut rng, i, 4_000))
            .collect();
        // Records larger than one BGZF block, also random.
        recs.insert(60, random_record(&mut rng, 9_001, 70_000));
        recs.insert(120, random_record(&mut rng, 9_002, 150_000));
        let raws = raw_of(header, &recs)?;
        Ok((recs, raws))
    }

    #[test]
    fn test_parallel_writer_incompressible_blocks_all_levels() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let (_recs, raws) = incompressible_dataset(&header)?;
        let uncompressed_total: usize = raws.iter().map(|r| r.len() + 4).sum();
        assert!(uncompressed_total > 900_000);

        for lvl in [0u32, 1, 4, 6, 9, 12] {
            for (threads, batch) in [(1usize, 1usize), (3, 4)] {
                let mut pw = ParallelWriter::builder()
                    .compression_level(lvl)
                    .threads(threads)
                    .batch_blocks(batch)
                    .build(Vec::new())?;
                write_all_records(&mut pw, &header, &raws)?;
                let bytes = pw.finish()?;
                let ctx = format!("lvl={lvl} threads={threads} batch={batch}");

                let (_, blocks) = parse_bgzf_strict(&bytes);
                let full = blocks
                    .iter()
                    .filter(|&&(_, isize)| isize == MAX_BGZF_UNCOMPRESSED_SIZE)
                    .count();
                assert!(full >= 12, "{ctx}: only {full} full blocks");
                // Random payloads cannot shrink: every full block is stored/near-stored, and the
                // worst case still fits the 64 KiB BGZF limit.
                for &(total, isize) in &blocks {
                    assert!(total <= MAX_BGZF_BLOCK_SIZE, "{ctx}");
                    if isize == MAX_BGZF_UNCOMPRESSED_SIZE {
                        assert!(
                            total * 100 > isize * 95,
                            "{ctx}: random block shrank to {total}"
                        );
                    }
                }
                assert!(
                    bytes.len() * 100 > uncompressed_total * 90,
                    "{ctx}: data is not incompressible"
                );
                assert_all_readers_agree(&bytes, &header, &raws, &ctx)?;
            }
        }
        Ok(())
    }

    #[test]
    fn test_parallel_writer_compressible_levels_roundtrip_all_readers() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let recs = make_synthetic_records(true);
        let raws = raw_of(&header, &recs)?;

        let mut sizes = Vec::new();
        let mut reference: Option<Vec<u8>> = None;
        for lvl in [0u32, 1, 6, 12] {
            let mut pw = ParallelWriter::builder()
                .compression_level(lvl)
                .threads(2)
                .build(Vec::new())?;
            assert_eq!(pw.compression_level(), lvl);
            write_all_records(&mut pw, &header, &raws)?;
            let bytes = pw.finish()?;
            assert_all_readers_agree(&bytes, &header, &raws, &format!("lvl={lvl}"))?;
            if lvl == 6 {
                reference = Some(bytes.clone());
            }
            sizes.push(bytes.len());
        }
        // Level 0 stores, higher levels compress this repetitive data.
        assert!(sizes[0] > sizes[2] && sizes[0] > sizes[1] && sizes[0] > sizes[3]);

        // Output is deterministic: the default builder reproduces level 6 exactly.
        let mut pw = ParallelWriter::new(Vec::new());
        write_all_records(&mut pw, &header, &raws)?;
        assert!(pw.finish()? == reference.unwrap());
        Ok(())
    }

    #[test]
    fn test_parallel_writer_compression_level_validation() {
        for lvl in 0..=12u32 {
            assert!(parse_compression_level(lvl).is_ok(), "level {lvl}");
            let pw = ParallelWriterBuilder::new()
                .compression_level(lvl)
                .build(Vec::new())
                .unwrap();
            assert_eq!(pw.compression_level(), lvl);
        }
        for lvl in [13u32, 100, u32::MAX] {
            let err = parse_compression_level(lvl).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "level {lvl}");
            assert!(err.to_string().contains("compression level"), "{err}");
            let err = ParallelWriterBuilder::new()
                .compression_level(lvl)
                .build(Vec::new())
                .map(|_| ())
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "level {lvl}");
            let err = ParallelWriter::builder()
                .compression_level(lvl)
                .threads(2)
                .build_from_path(std::env::temp_dir().join("never_created.bam"))
                .map(|_| ())
                .unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "level {lvl}");
        }
    }

    #[test]
    fn test_compress_bgzf_block_edge_cases_and_buffer_reuse() -> io::Result<()> {
        let mut comp = libdeflater::Compressor::new(parse_compression_level(6)?);
        let mut dst = Vec::new();

        // Empty input is the canonical EOF block, even into a dirty buffer.
        dst.extend_from_slice(&[0xAA; 100]);
        let n = compress_bgzf_block(&mut comp, &[], &mut dst)?;
        assert_eq!(&dst[..n], BGZF_EOF.as_slice());

        // One byte beyond the cap is rejected; the cap itself is accepted.
        let too_big = vec![7u8; MAX_BGZF_UNCOMPRESSED_SIZE + 1];
        let err = compress_bgzf_block(&mut comp, &too_big, &mut dst).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

        let mut rng = TestRng::new(42);
        let inputs: Vec<Vec<u8>> = vec![
            vec![1],
            vec![0; 1000],
            random_bytes(&mut rng, MAX_BGZF_UNCOMPRESSED_SIZE),
            random_bytes(&mut rng, 17),
            vec![9; MAX_BGZF_UNCOMPRESSED_SIZE],
        ];
        // The same scratch buffer is reused (shrinking and growing) across all inputs and must
        // give the same frame as a fresh buffer.
        for lvl in [0u32, 1, 12] {
            let mut comp = libdeflater::Compressor::new(parse_compression_level(lvl)?);
            for src in &inputs {
                let n = compress_bgzf_block(&mut comp, src, &mut dst)?;
                let mut fresh = Vec::new();
                let n_fresh = compress_bgzf_block(&mut comp, src, &mut fresh)?;
                assert!(dst[..n] == fresh[..n_fresh], "lvl={lvl} len={}", src.len());
                let (data, blocks) = parse_bgzf_strict(&dst[..n]);
                assert!(data == *src);
                assert_eq!(blocks.len(), 1);
                assert!(blocks[0].0 <= MAX_BGZF_BLOCK_SIZE);
            }
        }

        // Slicing helper: exact multiples, remainders and empty input.
        let big = random_bytes(&mut rng, 3 * MAX_BGZF_UNCOMPRESSED_SIZE + 17);
        let (mut scratch, mut out) = (Vec::new(), Vec::new());
        compress_bgzf_slices(&mut comp, &big, &mut scratch, &mut out)?;
        let (data, blocks) = parse_bgzf_strict(&out);
        assert!(data == big);
        let sizes: Vec<usize> = blocks.iter().map(|b| b.1).collect();
        assert_eq!(sizes, [65_280, 65_280, 65_280, 17]);
        out.clear();
        compress_bgzf_slices(&mut comp, &[], &mut scratch, &mut out)?;
        assert!(out.is_empty());
        Ok(())
    }

    #[test]
    fn test_parallel_writer_lifecycle_after_finish_get_ref_debug_and_drop() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let raws = raw_of(&header, &make_synthetic_records(false)[..50])?;

        let mut pw = ParallelWriter::builder()
            .compression_level(3)
            .batch_blocks(2)
            .build(Vec::new())?;
        let dbg = format!("{pw:?}");
        assert!(dbg.contains("ParallelWriter"), "{dbg}");
        assert!(dbg.contains("compression_level: 3"), "{dbg}");
        assert!(dbg.contains("batch_blocks: 2"), "{dbg}");
        assert!(dbg.contains("finished: false"), "{dbg}");
        assert!(format!("{:?}", ParallelWriterBuilder::new().batch_blocks(0)).contains("Some(1)"));

        write_all_records(&mut pw, &header, &raws)?;
        // write_header flushed the header to a block boundary: the sink already holds blocks.
        assert!(!pw.get_ref().is_empty());
        assert_eq!(pw.bytes_written(), pw.get_ref().len() as u64);
        pw.flush()?;
        assert_eq!(pw.bytes_written(), pw.get_ref().len() as u64);

        pw.try_finish()?;
        let len_after_finish = pw.get_ref().len();
        assert_eq!(pw.bytes_written(), len_after_finish as u64);
        assert!(format!("{pw:?}").contains("finished: true"));
        // try_finish is idempotent: no second EOF block.
        pw.try_finish()?;
        assert_eq!(pw.get_ref().len(), len_after_finish);

        // Every write-side API refuses to run after finishing.
        let rec = Record::default();
        let invalid = |r: io::Result<()>, what: &str| {
            let err = r.expect_err(what);
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{what}: {err}");
            assert!(err.to_string().contains("finished"), "{what}: {err}");
        };
        invalid(pw.write_header(&header), "write_header");
        invalid(pw.write_raw_record(&raws[0]), "write_raw_record");
        invalid(pw.write_record(&header, &rec), "write_record");
        invalid(
            pw.write_alignment_record(&header, &rec),
            "write_alignment_record",
        );
        invalid(
            pw.write_compressed_bytes(&BGZF_EOF),
            "write_compressed_bytes",
        );
        invalid(pw.flush(), "flush");
        assert_eq!(pw.get_ref().len(), len_after_finish);

        let bytes = pw.finish()?;
        assert_eq!(bytes.len(), len_after_finish);
        assert_all_readers_agree(&bytes, &header, &raws, "after finish")?;
        assert_eq!(bytes.windows(28).filter(|w| *w == BGZF_EOF).count(), 1);

        // Drop without finish writes the EOF block once; Drop after try_finish adds nothing.
        let sink = SharedSink::default();
        {
            let mut pw = ParallelWriter::new(sink.clone());
            write_all_records(&mut pw, &header, &raws)?;
        }
        assert_all_readers_agree(&sink.bytes(), &header, &raws, "drop")?;
        let sink2 = SharedSink::default();
        {
            let mut pw = ParallelWriter::new(sink2.clone());
            write_all_records(&mut pw, &header, &raws)?;
            pw.try_finish()?;
        }
        assert!(sink2.bytes() == sink.bytes());

        // A writer that never received anything still ends with a valid (EOF-only) stream.
        let sink3 = SharedSink::default();
        drop(ParallelWriter::new(sink3.clone()));
        assert_eq!(sink3.bytes(), BGZF_EOF);
        Ok(())
    }

    #[test]
    fn test_parallel_writer_sink_errors_propagate_without_panic() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let (_recs, raws) = incompressible_dataset(&header)?;

        for budget in [0usize, 1, 17, 100, 30_000, 70_000, 400_000, 800_000] {
            for (threads, batch) in [(1usize, 1usize), (2, 3)] {
                let mut pw = ParallelWriter::builder()
                    .compression_level(1)
                    .threads(threads)
                    .batch_blocks(batch)
                    .build(FailAfter {
                        data: Vec::new(),
                        budget,
                    })?;
                let res = write_all_records(&mut pw, &header, &raws).and_then(|()| pw.try_finish());
                let ctx = format!("budget={budget} threads={threads} batch={batch}");
                let err = res.expect_err(&ctx);
                assert_eq!(err.kind(), io::ErrorKind::BrokenPipe, "{ctx}: {err}");
                assert_eq!(err.to_string(), "sink full", "{ctx}");
                assert!(pw.get_ref().data.len() <= budget, "{ctx}");
                assert!(
                    pw.bytes_written() <= pw.get_ref().data.len() as u64,
                    "{ctx}"
                );
                // The writer stays failed instead of pretending to have finished.
                assert!(pw.try_finish().is_err(), "{ctx}");
                assert!(pw.finish().is_err(), "{ctx}");
            }
        }

        // `Ok(0)` from the sink is a WriteZero error, not a hang.
        let mut pw = ParallelWriter::new(ZeroWriter);
        let err = pw.write_header(&header).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::WriteZero);
        drop(pw);

        // flush() failures surface from write_header, flush and try_finish.
        let mut pw = ParallelWriter::new(FailFlush(Vec::new()));
        let err = pw.write_header(&header).unwrap_err();
        assert_eq!(err.to_string(), "flush refused");
        assert!(pw.try_finish().is_err());
        drop(pw);
        Ok(())
    }

    #[test]
    fn test_parallel_writer_transient_sink_failure_does_not_duplicate_blocks() -> io::Result<()> {
        // Regression: a failed batch write used to stay `pending`, so `Drop` (or a retry) rewrote
        // the blocks already delivered to the sink and appended an EOF block, producing a valid-
        // looking BAM with duplicated records after an error had been reported.
        let header = make_coord_sorted_header();
        let (_recs, raws) = incompressible_dataset(&header)?;
        let sink = SharedSink::default();
        // Call 1 = header block; calls 2.. = blocks of the first 4-block batch. Fail the 3rd call.
        let failing = FailOnce {
            sink: sink.clone(),
            calls: 0,
            fail_on: 3,
        };
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .batch_blocks(4)
            .build(failing)?;
        // The batch is written in the background: the error may surface on a later call or flush.
        let err = write_all_records(&mut pw, &header, &raws)
            .and_then(|()| pw.flush())
            .unwrap_err();
        assert_eq!(err.to_string(), "transient sink failure");
        let at_error = sink.bytes();
        assert!(!at_error.is_empty());

        // Further use of the poisoned writer errors out and never touches the sink again.
        assert!(pw.write_raw_record(&raws[0]).is_err());
        assert!(pw.flush().is_err());
        assert!(pw.try_finish().is_err());
        drop(pw);
        assert!(
            sink.bytes() == at_error,
            "bytes were written after the reported error"
        );
        Ok(())
    }

    /// Fails every `flush` after the first `flushes_left` ones; writes always succeed.
    struct FlushBudget {
        data: Vec<u8>,
        flushes_left: usize,
    }
    impl io::Write for FlushBudget {
        fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
            self.data.extend_from_slice(buf);
            Ok(buf.len())
        }
        fn flush(&mut self) -> io::Result<()> {
            if self.flushes_left == 0 {
                return Err(io::Error::other("late flush refused"));
            }
            self.flushes_left -= 1;
            Ok(())
        }
    }

    #[test]
    fn test_parallel_writer_write_compressed_bytes_ordering_and_failures() -> io::Result<()> {
        assert!(format!("{:?}", ParallelWriterBuilder::default()).contains("compression_level: 6"));
        let header = make_coord_sorted_header();
        let mut rng = TestRng::new(5);
        let recs: Vec<RecordBuf> = (0..120)
            .map(|i| random_record(&mut rng, i, 3_000))
            .collect();
        let raws = raw_of(&header, &recs)?;
        let (head, tail) = raws.split_at(100);

        // Pre-compressed blocks holding `tail` (with block_size prefixes), as another writer would
        // produce them.
        let mut framed = Vec::new();
        for raw in tail {
            framed.extend_from_slice(&u32::try_from(raw.len()).unwrap().to_le_bytes());
            framed.extend_from_slice(raw);
        }
        let mut comp = libdeflater::Compressor::new(parse_compression_level(4)?);
        let (mut scratch, mut precompressed) = (Vec::new(), Vec::new());
        compress_bgzf_slices(&mut comp, &framed, &mut scratch, &mut precompressed)?;

        // Staged records (full blocks still `pending` plus a partial `staging` block) are flushed
        // first, so the order is preserved.
        for batch in [2usize, 1_000] {
            let mut pw = ParallelWriter::builder()
                .threads(2)
                .batch_blocks(batch)
                .build(Vec::new())?;
            write_all_records(&mut pw, &header, head)?;
            pw.write_compressed_bytes(&[])?; // only flushes
            pw.write_compressed_bytes(&precompressed)?;
            pw.write_compressed_bytes(&[])?;
            let bytes = pw.finish()?;
            assert_all_readers_agree(&bytes, &header, &raws, &format!("batch={batch}"))?;
        }

        // A failing sink inside write_compressed_bytes poisons the writer.
        let mut pw = ParallelWriter::new(FailAfter {
            data: Vec::new(),
            budget: 5_000,
        });
        pw.write_header(&header)?;
        pw.write_raw_record(&raws[0])?;
        let err = pw.write_compressed_bytes(&vec![0u8; 10_000]).unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
        assert!(pw.write_raw_record(&raws[1]).is_err());
        assert!(pw.write_compressed_bytes(&[1]).is_err());
        assert!(pw.finish().is_err());

        // The sink fails exactly while the EOF marker is written (partial write), or while it is
        // flushed afterwards.
        let mut pw = ParallelWriter::new(Vec::new());
        write_all_records(&mut pw, &header, head)?;
        let complete_len = pw.finish()?.len();
        let mut pw = ParallelWriter::new(FailAfter {
            data: Vec::new(),
            budget: complete_len - 28 + 10,
        });
        write_all_records(&mut pw, &header, head)?;
        let err = pw.try_finish().unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::BrokenPipe);
        assert_eq!(pw.get_ref().data.len(), complete_len - 28 + 10);
        assert!(pw.try_finish().is_err());

        let mut pw = ParallelWriter::new(FlushBudget {
            data: Vec::new(),
            flushes_left: 2,
        });
        write_all_records(&mut pw, &header, head)?;
        let err = pw.try_finish().unwrap_err();
        assert_eq!(err.to_string(), "late flush refused");
        assert!(pw.try_finish().is_err());
        assert!(pw.write_raw_record(&raws[0]).is_err());
        Ok(())
    }

    #[test]
    fn test_parallel_writer_interrupted_and_short_writes_are_retried() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let raws = raw_of(&header, &make_synthetic_records(false)[..120])?;
        let mut pw =
            ParallelWriter::builder()
                .threads(2)
                .batch_blocks(2)
                .build(InterruptedShortWriter {
                    data: Vec::new(),
                    interrupt_next: false,
                    interrupts: 0,
                })?;
        write_all_records(&mut pw, &header, &raws)?;
        let sink = pw.finish()?;
        assert!(sink.interrupts > 50, "writer was not actually interrupted");
        assert_all_readers_agree(&sink.data, &header, &raws, "interrupted")
    }

    #[test]
    fn test_parallel_writer_thread_configs_and_batch_sizes_are_byte_identical() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let recs = make_synthetic_records(true);
        let raws = raw_of(&header, &recs)?;
        let shared = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(3)
                .build()
                .map_err(io::Error::other)?,
        );

        let write_with = |b: ParallelWriterBuilder| -> io::Result<Vec<u8>> {
            let mut pw = b.compression_level(5).build(Vec::new())?;
            write_all_records(&mut pw, &header, &raws)?;
            pw.finish()
        };
        let baseline = write_with(ParallelWriterBuilder::new())?;
        assert_all_readers_agree(&baseline, &header, &raws, "default")?;

        let variants: Vec<(&str, ParallelWriterBuilder)> = vec![
            ("threads(1)", ParallelWriterBuilder::new().threads(1)),
            ("threads(0) clamps", ParallelWriterBuilder::new().threads(0)),
            ("threads(5)", ParallelWriterBuilder::new().threads(5)),
            (
                "thread_pool",
                ParallelWriterBuilder::new().thread_pool(Arc::clone(&shared)),
            ),
            (
                "threads then pool",
                ParallelWriterBuilder::new()
                    .threads(2)
                    .thread_pool(Arc::clone(&shared)),
            ),
            (
                "pool then threads",
                ParallelWriterBuilder::new()
                    .thread_pool(Arc::clone(&shared))
                    .threads(2),
            ),
            (
                "batch_blocks(1)",
                ParallelWriterBuilder::new().batch_blocks(1),
            ),
            (
                "batch_blocks(0) clamps",
                ParallelWriterBuilder::new().batch_blocks(0),
            ),
            (
                "batch_blocks(100000)",
                ParallelWriterBuilder::new().batch_blocks(100_000),
            ),
            (
                "pool + batch 2",
                ParallelWriterBuilder::new()
                    .thread_pool(Arc::clone(&shared))
                    .batch_blocks(2),
            ),
        ];
        for (name, b) in variants {
            assert!(write_with(b)? == baseline, "{name}");
        }

        // Driving the writer from inside the pool it compresses on must not deadlock.
        let from_pool = shared.install(|| {
            write_with(
                ParallelWriterBuilder::new()
                    .thread_pool(Arc::clone(&shared))
                    .batch_blocks(1),
            )
        })?;
        assert!(from_pool == baseline);

        // Reusing one pool for several concurrently running writers.
        let outputs: Vec<io::Result<Vec<u8>>> = std::thread::scope(|s| {
            let handles: Vec<_> = (0..3)
                .map(|_| {
                    s.spawn(|| {
                        write_with(
                            ParallelWriterBuilder::new()
                                .thread_pool(Arc::clone(&shared))
                                .batch_blocks(2),
                        )
                    })
                })
                .collect();
            handles.into_iter().map(|h| h.join().unwrap()).collect()
        });
        for out in outputs {
            assert!(out? == baseline);
        }
        Ok(())
    }

    #[test]
    fn test_parallel_writer_empty_bam_and_multi_block_header() -> io::Result<()> {
        // Header only.
        let header = make_coord_sorted_header();
        let mut pw = ParallelWriter::new(Vec::new());
        pw.write_header(&header)?;
        let bytes = pw.finish()?;
        assert_all_readers_agree(&bytes, &header, &[], "header only")?;
        let (_, blocks) = parse_bgzf_strict(&bytes);
        assert_eq!(blocks.len(), 2);

        // No header and no records at all: just the EOF marker (a valid empty BGZF file).
        assert_eq!(ParallelWriter::new(Vec::new()).finish()?, BGZF_EOF);

        // A header spanning several BGZF blocks: many @SQ and long @CO lines.
        let mut builder = sam::Header::builder();
        for i in 0..3_000usize {
            builder = builder.add_reference_sequence(
                format!(
                    "contig_{i:05}_with_a_rather_long_name_{}",
                    "x".repeat(i % 40)
                ),
                Map::<ReferenceSequence>::new(NonZero::new(1_000 + i).unwrap()),
            );
        }
        let mut rng = TestRng::new(7);
        for _ in 0..300 {
            let line: String = (0..400)
                .map(|_| char::from(b'a' + rng.gen_range(26) as u8))
                .collect();
            builder = builder.add_comment(line);
        }
        let big_header = builder.build();
        let recs: Vec<RecordBuf> = (0..40)
            .map(|i| {
                RecordBuf::builder()
                    .set_name(format!("r{i}"))
                    .set_flags(Flags::default())
                    .set_reference_sequence_id(2_999 - i)
                    .set_alignment_start(Position::try_from(10 + i).unwrap())
                    .set_cigar([Op::new(Kind::Match, 4)].into_iter().collect())
                    .set_sequence(Sequence::from(b"ACGT".as_slice()))
                    .set_quality_scores(QualityScores::from(vec![30u8; 4]))
                    .build()
            })
            .collect();
        let raws = raw_of(&big_header, &recs)?;
        for lvl in [0u32, 6, 12] {
            for batch in [1usize, 64] {
                let sink = SharedSink::default();
                let mut pw = ParallelWriter::builder()
                    .compression_level(lvl)
                    .threads(2)
                    .batch_blocks(batch)
                    .build(sink.clone())?;
                pw.write_header(&big_header)?;
                let after_header = sink.bytes();
                let (hdr_data, hdr_blocks) = parse_bgzf_strict(&after_header);
                assert!(hdr_blocks.len() >= 3, "header must span several blocks");
                assert!(
                    hdr_blocks[..hdr_blocks.len() - 1]
                        .iter()
                        .all(|b| b.1 == MAX_BGZF_UNCOMPRESSED_SIZE)
                );
                assert!(hdr_blocks.last().unwrap().1 < MAX_BGZF_UNCOMPRESSED_SIZE);
                for raw in &raws {
                    pw.write_raw_record(raw)?;
                }
                pw.try_finish()?;
                let bytes = sink.bytes();
                // The records start in a fresh block right after the header blocks.
                assert!(bytes.starts_with(&after_header));
                let (hlen, _) = split_bam(&assert_bgzf_well_formed(&bytes));
                assert_eq!(hlen, hdr_data.len());
                assert_all_readers_agree(&bytes, &big_header, &raws, &format!("lvl={lvl}"))?;
            }
        }
        Ok(())
    }

    #[test]
    fn test_parallel_writer_short_raw_records_and_blocks_straddling_records() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let mut pw = ParallelWriter::new(Vec::new());
        pw.write_header(&header)?;
        for len in [0usize, 1, 4, 31] {
            let err = pw.write_raw_record(&vec![0u8; len]).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "len={len}");
            assert!(err.to_string().contains("shorter than 32"), "{err}");
        }
        // A record whose length does not fit the u32 `block_size` is rejected up front. The 4 GiB
        // buffer is lazily zero-mapped (never touched); skipped if the allocator refuses it.
        if let Some(huge) = zeroed_vec(u32::MAX as usize + 1) {
            let err = pw.write_raw_record(&huge).unwrap_err();
            assert_eq!(err.kind(), io::ErrorKind::InvalidInput);
            assert!(err.to_string().contains("u32::MAX"), "{err}");
        }
        // Rejected records stage nothing; the stream stays valid afterwards.
        let good = record_with_raw_len(&header, 100)?;
        pw.write_raw_record(good.as_bytes())?;
        let bytes = pw.finish()?;
        assert_all_readers_agree(
            &bytes,
            &header,
            &[good.as_bytes().to_vec()],
            "after rejects",
        )?;

        // Records whose framed size (4 + len) lands right below, on and above a block boundary,
        // plus records far larger than a block, each starting at a fresh block (after the header).
        for framed in [
            65_279usize,
            65_280,
            65_281,
            65_280 * 2,
            65_280 * 2 + 1,
            200_003,
        ] {
            let raw = record_with_raw_len(&header, framed - 4)?;
            for follow_up in [false, true] {
                let mut raws = vec![raw.as_bytes().to_vec()];
                let tail = record_with_raw_len(&header, 77)?;
                if follow_up {
                    raws.push(tail.as_bytes().to_vec());
                }
                let mut pw = ParallelWriter::builder()
                    .threads(2)
                    .batch_blocks(2)
                    .build(Vec::new())?;
                write_all_records(&mut pw, &header, &raws)?;
                let bytes = pw.finish()?;
                let ctx = format!("framed={framed} follow_up={follow_up}");
                assert_all_readers_agree(&bytes, &header, &raws, &ctx)?;

                // Block layout: header block, then full 65,280-byte blocks and one remainder.
                let (_, blocks) = parse_bgzf_strict(&bytes);
                let total_framed: usize = raws.iter().map(|r| r.len() + 4).sum();
                let rec_blocks: Vec<usize> =
                    blocks[1..blocks.len() - 1].iter().map(|b| b.1).collect();
                assert_eq!(rec_blocks.iter().sum::<usize>(), total_framed, "{ctx}");
                assert!(
                    rec_blocks[..rec_blocks.len() - 1]
                        .iter()
                        .all(|&n| n == MAX_BGZF_UNCOMPRESSED_SIZE),
                    "{ctx}: {rec_blocks:?}"
                );
            }
        }
        Ok(())
    }

    #[test]
    fn test_parallel_writer_from_path_and_sam_write_trait_match_stock_writer() -> io::Result<()> {
        fn write_via_trait<W: sam::alignment::io::Write>(
            w: &mut W,
            header: &sam::Header,
            recs: &[RecordBuf],
        ) -> io::Result<()> {
            w.write_alignment_header(header)?;
            for (i, rec) in recs.iter().enumerate() {
                if i % 2 == 0 {
                    w.write_alignment_record(header, rec)?;
                } else {
                    let raw = RawRecord::from_alignment_record(header, rec)?;
                    w.write_alignment_record(header, &raw.to_bam_record()?)?;
                }
            }
            w.finish(header)
        }

        let header = make_coord_sorted_header();
        let recs = make_synthetic_records(true);
        let raws = raw_of(&header, &recs)?;

        // Stock noodles writer as the reference.
        let mut stock = Writer::new(Vec::new());
        write_via_trait(&mut stock, &header, &recs)?;
        let stock_bytes = stock.into_inner().finish()?;
        // The stock writer uses different block sizes, so inflate it with the stock reader.
        let mut stock_unc = Vec::new();
        noodles_bgzf::io::Reader::new(Cursor::new(&stock_bytes)).read_to_end(&mut stock_unc)?;
        let (_, stock_raws) = split_bam(&stock_unc);
        assert!(stock_raws == raws);

        let mut pw = ParallelWriter::builder().threads(2).build(Vec::new())?;
        write_via_trait(&mut pw, &header, &recs)?;
        // The trait `finish` already wrote the EOF marker; the inherent one must not add another.
        let bytes = pw.finish()?;
        assert_all_readers_agree(&bytes, &header, &raws, "trait impl")?;
        assert_eq!(bytes.windows(28).filter(|w| *w == BGZF_EOF).count(), 1);

        // Exact record-level parity with the stock writer's output.
        let (_, par_raws) = split_bam(&assert_bgzf_well_formed(&bytes));
        assert!(stock_raws == par_raws);

        // Writing through the trait after finishing is an error.
        let mut pw = ParallelWriter::new(Vec::new());
        write_via_trait(&mut pw, &header, &recs[..3])?;
        let err = sam::alignment::io::Write::write_alignment_record(&mut pw, &header, &recs[0])
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

        // from_path / build_from_path
        let dir = std::env::temp_dir().join(format!(
            "noodles_bam_par_writer_{}_{}",
            std::process::id(),
            TEST_COUNTER.fetch_add(1, Ordering::Relaxed)
        ));
        fs::create_dir_all(&dir)?;
        let path_a = dir.join("a.bam");
        let mut pw = ParallelWriter::from_path(&path_a)?;
        assert_eq!(pw.compression_level(), 6);
        write_all_records(&mut pw, &header, &raws)?;
        let file_sink = pw.finish()?;
        drop(file_sink);
        assert_all_readers_agree(&fs::read(&path_a)?, &header, &raws, "from_path")?;
        let stock_file = File::open(&path_a).map(noodles_bam::io::Reader::new)?;
        drop(stock_file);

        let path_b = dir.join("b.bam");
        let mut pw = ParallelWriterBuilder::new()
            .compression_level(1)
            .threads(2)
            .build_from_path(&path_b)?;
        write_via_trait(&mut pw, &header, &recs)?;
        drop(pw); // Drop after the trait's finish must keep the file valid.
        assert_all_readers_agree(&fs::read(&path_b)?, &header, &raws, "build_from_path")?;
        // The file is a regular BAM for the path-based parallel reader too.
        let pr = ParallelReader::from_path_unindexed(&path_b)?;
        assert_eq!(pr.raw_records()?.count(), raws.len());

        // Dropping a file-backed writer without finish still produces a complete file.
        let path_c = dir.join("c.bam");
        {
            let mut pw = ParallelWriter::from_path(&path_c)?;
            write_all_records(&mut pw, &header, &raws)?;
        }
        assert_all_readers_agree(&fs::read(&path_c)?, &header, &raws, "drop to file")?;

        // Unwritable destination.
        let err = ParallelWriter::from_path(dir.join("missing_dir").join("x.bam"))
            .map(|_| ())
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::NotFound);
        let _ = fs::remove_dir_all(&dir);
        Ok(())
    }

    /// Dataset with many incompressible aux blobs so packed output hits the stored-block path.
    fn indexed_fixture_with_blobs() -> io::Result<(sam::Header, Vec<RecordBuf>, TempBamFixture)> {
        let header = make_coord_sorted_header();
        let mut recs = make_synthetic_records(false);
        let mut rng = TestRng::new(99);
        for (i, rec) in recs.iter_mut().enumerate().filter(|(i, _)| i % 6 == 0) {
            let n = 1_500 + (i % 5) * 300;
            rec.data_mut()
                .insert(Tag::from(*b"XB"), Value::from(random_bytes(&mut rng, n)));
        }
        let fix = TempBamFixture::create(&header, &recs, true)?;
        Ok((header, recs, fix))
    }

    #[test]
    fn test_par_filter_and_query_to_writer_exact_parity_with_stock_loops() -> io::Result<()> {
        let (header, _recs, fix) = indexed_fixture_with_blobs()?;
        let reader_filter = RecordFilter::mapped_primary().min_mapq(10);
        let predicate_stock = |rec: &Record| rec.template_length() % 3 != 0;

        // Stock reference loop.
        let mut stock = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
        let stock_header = stock.read_header()?;
        assert_eq!(stock_header, header);
        let mut all = Vec::new();
        let mut expect_filtered = Vec::new();
        let mut expect_region = Vec::new();
        let intervals = [
            (0usize, 2_000usize, 60_000usize),
            (1, 1, 20_000),
            (1, 50_000, 60_000),
        ];
        let mut rec = Record::default();
        while stock.read_record(&mut rec)? != 0 {
            let raw = RawRecord::from_alignment_record(&stock_header, &rec)?.into_vec();
            all.push(raw.clone());
            if !rec.matches_filter(reader_filter) || !predicate_stock(&rec) {
                continue;
            }
            expect_filtered.push(raw.clone());
            let (Some(Ok(tid)), Some(Ok(start))) =
                (rec.reference_sequence_id(), rec.alignment_start())
            else {
                continue;
            };
            let end = rec.alignment_end_fast().transpose()?.unwrap_or(start);
            if intervals
                .iter()
                .any(|&(t, rs, re)| t == tid && end.get() >= rs && start.get() <= re)
            {
                expect_region.push(raw);
            }
        }
        assert!(expect_filtered.len() > 100 && expect_filtered.len() < all.len());
        assert!(expect_region.len() > 20 && expect_region.len() < expect_filtered.len());

        let regions: Vec<Region> = vec![
            "chr1:2000-30000".parse().unwrap(),
            "chr1:29000-60000".parse().unwrap(), // overlaps the previous region
            "chr2:1-20000".parse().unwrap(),
            "chr2:50000-60000".parse().unwrap(),
            "chr1:5000-10000".parse().unwrap(), // fully contained duplicate
        ];
        let first_extra = record_with_raw_len(&header, 120)?;
        let last_extra = record_with_raw_len(&header, 90)?;

        for lvl in [0u32, 1, 6, 12] {
            let reader = ParallelReader::builder(&fix.bam_path)
                .threads(3)
                .filter(reader_filter)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(16 * 1024))
                .build()?;
            let new_writer = || {
                ParallelWriter::builder()
                    .compression_level(lvl)
                    .threads(2)
                    .batch_blocks(2)
                    .build(SharedSink::default())
            };

            // Filter: header, a raw record written before and one after the parallel section.
            let mut pw = new_writer()?;
            pw.write_header(reader.header())?;
            pw.write_raw_record(first_extra.as_bytes())?;
            let kept =
                reader.par_filter_to_writer(&mut pw, |r| Ok(r.template_length() % 3 != 0))?;
            pw.write_raw_record(last_extra.as_bytes())?;
            let sink = pw.get_ref().clone();
            pw.finish()?;
            let mut expected = vec![first_extra.as_bytes().to_vec()];
            expected.extend(expect_filtered.iter().cloned());
            expected.push(last_extra.as_bytes().to_vec());
            assert_eq!(kept as usize, expect_filtered.len(), "lvl={lvl}");
            assert_all_readers_agree(
                &sink.bytes(),
                &header,
                &expected,
                &format!("filter lvl={lvl}"),
            )?;

            // Query.
            let mut pw = new_writer()?;
            pw.write_header(reader.header())?;
            let written = reader
                .par_query_to_writer(&regions, &mut pw, |r| Ok(r.template_length() % 3 != 0))?;
            let sink = pw.get_ref().clone();
            pw.finish()?;
            assert_eq!(written as usize, expect_region.len(), "lvl={lvl}");
            assert_all_readers_agree(
                &sink.bytes(),
                &header,
                &expect_region,
                &format!("query lvl={lvl}"),
            )?;

            // Empty region list and a predicate rejecting everything write nothing.
            let mut pw = new_writer()?;
            pw.write_header(reader.header())?;
            assert_eq!(reader.par_query_to_writer(&[], &mut pw, |_| Ok(true))?, 0);
            assert_eq!(
                reader.par_query_to_writer(&regions, &mut pw, |_| Ok(false))?,
                0
            );
            assert_eq!(reader.par_filter_to_writer(&mut pw, |_| Ok(false))?, 0);
            let sink = pw.get_ref().clone();
            pw.finish()?;
            assert_all_readers_agree(&sink.bytes(), &header, &[], &format!("none lvl={lvl}"))?;
        }

        // Error handling: predicate errors, finished writer, missing index, unknown contig.
        let reader = ParallelReader::builder(&fix.bam_path).threads(2).build()?;
        let mut pw = ParallelWriter::new(Vec::new());
        pw.write_header(reader.header())?;
        let err = reader
            .par_filter_to_writer(&mut pw, |_| Err(io::Error::other("predicate says no")))
            .unwrap_err();
        assert_eq!(err.to_string(), "predicate says no");
        // A failed call poisons the writer (no EOF marker is ever appended to the truncated
        // output), so use a fresh one for the next call.
        assert!(pw.write_raw_record(&[0u8; 40]).is_err());
        let mut pw = ParallelWriter::new(Vec::new());
        pw.write_header(reader.header())?;
        let err = reader
            .par_query_to_writer(&regions, &mut pw, |_| {
                Err(io::Error::other("query says no"))
            })
            .unwrap_err();
        assert_eq!(err.to_string(), "query says no");
        let mut pw = ParallelWriter::new(Vec::new());
        pw.write_header(reader.header())?;
        let bad: Vec<Region> = vec!["chrNope:1-10".parse().unwrap()];
        assert!(
            reader
                .par_query_to_writer(&bad, &mut pw, |_| Ok(true))
                .is_err()
        );

        let mut done = ParallelWriter::new(Vec::new());
        done.try_finish()?;
        let err = reader
            .par_filter_to_writer(&mut done, |_| Ok(true))
            .unwrap_err();
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput);

        // (`from_path_unindexed` would still auto-discover the .bai next to the file.)
        let unindexed = ParallelReader::from_source_unindexed(
            Arc::new(fs::read(&fix.bam_path)?) as Arc<dyn ReadAt>
        )?;
        let mut pw = ParallelWriter::new(Vec::new());
        assert!(
            unindexed
                .par_query_to_writer(&regions, &mut pw, |_| Ok(true))
                .is_err()
        );
        // Unindexed whole-file filtering still works and equals the stock loop.
        pw.write_header(unindexed.header())?;
        let kept = unindexed.par_filter_to_writer(&mut pw, |_| Ok(true))?;
        assert_eq!(kept as usize, all.len());
        let bytes = pw.finish()?;
        assert_all_readers_agree(&bytes, &header, &all, "unindexed passthrough")?;
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// Cycle 6 correctness regressions (pull-iterator ordering/cancel, writer truncation, ordered
// executor deadlock, filter parity, mmap/ReadAt hardening, CSI placed-unmapped queries)
// ---------------------------------------------------------------------------------------------

mod cycle6_correctness {
    use super::*;
    use crate::ParallelReaderBuilder;
    use crate::writer::BGZF_EOF;
    use rayon::prelude::*;
    use std::{sync::Mutex, time::Duration};

    // ----- helpers -----------------------------------------------------------------------

    /// Runs `f` on a helper thread and panics if it does not finish in time (hang detection).
    /// The limit defaults to 120 s and can be lowered with `CYCLE6_WATCHDOG_SECS`.
    fn watchdog<R: Send + 'static>(label: &str, f: impl FnOnce() -> R + Send + 'static) -> R {
        let secs = std::env::var("CYCLE6_WATCHDOG_SECS")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(120u64);
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)));
        });
        match rx.recv_timeout(Duration::from_secs(secs)) {
            Ok(Ok(v)) => v,
            Ok(Err(p)) => std::panic::resume_unwind(p),
            Err(_) => panic!("{label}: no completion within {secs}s (deadlock)"),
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

    /// `(start, end)` byte spans of every BGZF block in `bytes`.
    fn bgzf_block_spans(bytes: &[u8]) -> Vec<(usize, usize)> {
        let mut spans = Vec::new();
        let mut pos = 0usize;
        while pos + 18 <= bytes.len() {
            let xlen = usize::from(u16::from_le_bytes([bytes[pos + 10], bytes[pos + 11]]));
            let mut e = pos + 12;
            let mut total = None;
            while e + 4 <= pos + 12 + xlen {
                let slen = usize::from(u16::from_le_bytes([bytes[e + 2], bytes[e + 3]]));
                if &bytes[e..e + 2] == b"BC" && slen == 2 {
                    total = Some(usize::from(u16::from_le_bytes([bytes[e + 4], bytes[e + 5]])) + 1);
                }
                e += 4 + slen;
            }
            let total = total.expect("BGZF BC subfield");
            spans.push((pos, pos + total));
            pos += total;
        }
        spans
    }

    /// Flips a CRC32 byte of the BGZF block `span`.
    fn corrupt_crc(bytes: &mut [u8], span: (usize, usize)) {
        bytes[span.1 - 8] ^= 0xFF;
    }

    /// Raw record payloads that the stock single-threaded reader yields before it stops,
    /// plus whether it stopped on an error.
    fn stock_prefix(bytes: &[u8]) -> (Vec<Vec<u8>>, bool) {
        let mut reader = noodles_bam::io::Reader::new(Cursor::new(bytes));
        let header = reader.read_header().expect("header");
        let mut out = Vec::new();
        let mut rec = Record::default();
        loop {
            match reader.read_record(&mut rec) {
                Ok(0) => return (out, false),
                Ok(_) => out.push(
                    RawRecord::from_alignment_record(&header, &rec)
                        .unwrap()
                        .into_vec(),
                ),
                Err(_) => return (out, true),
            }
        }
    }

    type Puller<'a> = Box<dyn FnMut() -> Option<io::Result<Vec<u8>>> + 'a>;

    const FLAVOURS: [&str; 4] = [
        "raw_records",
        "records",
        "raw read_raw_record",
        "bam read_record",
    ];

    /// One of the four pull APIs, normalized to "next item as raw payload bytes".
    fn make_puller<'a>(
        reader: &'a ParallelReader,
        header: &'a sam::Header,
        flavour: usize,
    ) -> io::Result<Puller<'a>> {
        Ok(match flavour {
            0 => {
                let mut it = reader.raw_records()?;
                Box::new(move || it.next().map(|r| r.map(RawRecord::into_vec)))
            }
            1 => {
                let mut it = reader.records();
                Box::new(move || {
                    it.next().map(|r| {
                        r.and_then(|rec| RawRecord::from_alignment_record(header, &rec))
                            .map(RawRecord::into_vec)
                    })
                })
            }
            2 => {
                let mut it = reader.raw_records()?;
                let mut dst = RawRecord::default();
                Box::new(move || match it.read_raw_record(&mut dst) {
                    Ok(0) => None,
                    Ok(_) => Some(Ok(dst.as_bytes().to_vec())),
                    Err(e) => Some(Err(e)),
                })
            }
            _ => {
                let mut it = reader.records();
                let mut dst = Record::default();
                Box::new(move || match it.read_record(&mut dst) {
                    Ok(0) => None,
                    Ok(_) => Some(
                        RawRecord::from_alignment_record(header, &dst).map(RawRecord::into_vec),
                    ),
                    Err(e) => Some(Err(e)),
                })
            }
        })
    }

    /// One chunk per BGZF block (the fixtures are only ~20 KB compressed).
    fn small_chunks() -> PlanConfig {
        PlanConfig::default().with_target_chunk_bytes(1)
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

    // ----- A1: pull iterators deliver the exact prefix, then one error, then None --------

    #[test]
    fn cycle6_pull_iterators_error_is_ordered_and_loses_nothing() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let records = make_synthetic_records(false);
        let fix = TempBamFixture::create(&header, &records, true)?;
        let pristine = fs::read(&fix.bam_path)?;
        let spans = bgzf_block_spans(&pristine);
        let n = spans.len();
        assert!(n >= 6, "fixture needs several BGZF blocks, got {n}");

        let mut mid_batch_cases = 0usize;
        for threads in 1..=4usize {
            let shared = pool(threads);
            // Every data block except the EOF marker.
            for (j, &span) in spans.iter().enumerate().take(n - 1).skip(1) {
                let mut bad = pristine.clone();
                corrupt_crc(&mut bad, span);
                fs::write(&fix.bam_path, &bad)?;
                let (want, stock_errored) = stock_prefix(&bad);
                assert!(stock_errored, "stock reader must trip over block {j}");
                assert!(!want.is_empty() && want.len() < records.len());

                let reader = ParallelReader::builder(&fix.bam_path)
                    .thread_pool(shared.clone())
                    .plan_config(small_chunks())
                    .build()?;
                for (f, name) in FLAVOURS.iter().enumerate() {
                    let ctx = format!("threads={threads} bad_block={j}/{n} {name}");
                    let mut pull = make_puller(&reader, &header, f)?;
                    let mut got = Vec::new();
                    let err = loop {
                        match pull() {
                            Some(Ok(r)) => got.push(r),
                            Some(Err(e)) => break e,
                            None => panic!("{ctx}: ended without reporting the error"),
                        }
                    };
                    assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{ctx}: {err}");
                    assert_eq!(
                        got.len(),
                        want.len(),
                        "{ctx}: delivered {} records before the error, stock reads {}",
                        got.len(),
                        want.len()
                    );
                    assert!(
                        got == want,
                        "{ctx}: records differ from the file-order prefix"
                    );
                    for _ in 0..3 {
                        assert!(
                            pull().is_none(),
                            "{ctx}: must stay finished after the error"
                        );
                    }
                    if threads > 1 && j > 1 {
                        mid_batch_cases += 1;
                    }
                }
            }
        }
        assert!(mid_batch_cases > 0);
        Ok(())
    }

    // ----- A2: cancellation = strict prefix, one Interrupted, then None --------------------

    #[test]
    fn cycle6_pull_iterators_cancel_from_consumer_is_prefix_then_interrupted() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let records = make_synthetic_records(false);
        let fix = TempBamFixture::create(&header, &records, true)?;
        let (want, errored) = stock_prefix(&fs::read(&fix.bam_path)?);
        assert!(!errored);
        assert_eq!(want.len(), records.len());

        for threads in [1usize, 2, 3, 5] {
            let shared = pool(threads);
            let token = CancelToken::new();
            let reader = ParallelReader::builder(&fix.bam_path)
                .thread_pool(shared)
                .plan_config(small_chunks())
                .cancel_token(token.clone())
                .build()?;
            for (f, name) in FLAVOURS.iter().enumerate() {
                for stop_after in [0usize, 1, 7, 100, 777, want.len() - 1] {
                    let ctx = format!("threads={threads} {name} cancel_after={stop_after}");
                    token.reset();
                    let mut pull = make_puller(&reader, &header, f)?;
                    let mut got = Vec::new();
                    if stop_after == 0 {
                        token.cancel();
                    }
                    while got.len() < stop_after {
                        got.push(pull().expect("record").expect("no error before cancel"));
                    }
                    if stop_after > 0 {
                        token.cancel();
                    }
                    let err = pull()
                        .unwrap_or_else(|| panic!("{ctx}: cancelled iteration ended silently"))
                        .expect_err(&format!("{ctx}: expected Interrupted, got a record"));
                    assert_eq!(err.kind(), io::ErrorKind::Interrupted, "{ctx}: {err}");
                    assert!(
                        got == want[..stop_after],
                        "{ctx}: delivered records not a prefix"
                    );
                    for _ in 0..3 {
                        assert!(pull().is_none(), "{ctx}: must stay finished");
                    }
                    // A reset token does not revive the finished iterator, but a NEW one works.
                    token.reset();
                    assert!(pull().is_none(), "{ctx}: finished iterator stays finished");
                    let mut fresh = make_puller(&reader, &header, f)?;
                    let mut all = Vec::new();
                    while let Some(r) = fresh() {
                        all.push(r?);
                    }
                    assert!(
                        all == want,
                        "{ctx}: new iterator after reset must be complete"
                    );
                }
            }
            // Cancelling after the last record was delivered is a clean end.
            token.reset();
            let mut it = reader.raw_records()?;
            let mut n = 0usize;
            while n < want.len() {
                it.next().expect("record")?;
                n += 1;
            }
            token.cancel();
            assert!(it.next().is_none());
            token.reset();
        }
        Ok(())
    }

    /// Cancels the shared token when the `trigger`-th read (counted after arming) happens.
    struct CancelOnRead {
        data: Vec<u8>,
        token: CancelToken,
        countdown: std::sync::atomic::AtomicIsize,
    }
    impl ReadAt for CancelOnRead {
        fn len(&self) -> u64 {
            self.data.len() as u64
        }
        fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
            if self.countdown.fetch_sub(1, Ordering::SeqCst) == 1 {
                self.token.cancel();
            }
            self.data.read_at(offset, buf)
        }
    }

    #[test]
    fn cycle6_pull_iterators_cancel_during_batch_never_gappy() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let records = make_synthetic_records(false);
        let fix = TempBamFixture::create(&header, &records, true)?;
        let bytes = fs::read(&fix.bam_path)?;
        let (want, _) = stock_prefix(&bytes);

        let mut interrupted = 0usize;
        for threads in [2usize, 4] {
            for trigger in [1isize, 2, 3, 4, 6, 9, 14, 25, 60] {
                let token = CancelToken::new();
                let src = Arc::new(CancelOnRead {
                    data: bytes.clone(),
                    token: token.clone(),
                    countdown: std::sync::atomic::AtomicIsize::new(isize::MAX),
                });
                let reader = ParallelReaderBuilder::from_source(src.clone())
                    .allow_unindexed(true)
                    .threads(threads)
                    .plan_config(small_chunks())
                    .cancel_token(token.clone())
                    .build()?;
                let mut it = reader.raw_records()?;
                src.countdown.store(trigger, Ordering::SeqCst);
                let mut got = Vec::new();
                let mut err = None;
                for item in it.by_ref() {
                    match item {
                        Ok(r) => got.push(r.into_vec()),
                        Err(e) => {
                            err = Some(e);
                            break;
                        }
                    }
                }
                let ctx = format!("threads={threads} trigger={trigger}");
                assert!(
                    got[..] == want[..got.len()],
                    "{ctx}: gap or reordering in output"
                );
                if let Some(e) = err {
                    interrupted += 1;
                    assert_eq!(e.kind(), io::ErrorKind::Interrupted, "{ctx}: {e}");
                    assert!(got.len() < want.len(), "{ctx}");
                } else {
                    assert_eq!(got.len(), want.len(), "{ctx}: silent truncation");
                }
                assert!(it.next().is_none(), "{ctx}");
            }
        }
        assert!(interrupted > 0, "no cancellation took effect mid-iteration");
        Ok(())
    }

    // ----- A3: writer APIs must not turn failures/cancellation into a valid-looking BAM ----

    fn fresh_writer(
        reader: &ParallelReader,
    ) -> io::Result<(ParallelWriter<SharedSink>, SharedSink)> {
        let sink = SharedSink::default();
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .threads(2)
            .batch_blocks(2)
            .build(sink.clone())?;
        pw.write_header(reader.header())?;
        Ok((pw, sink))
    }

    /// After a failed call: the writer rejects further writes and `Drop` appends nothing.
    fn assert_writer_poisoned(mut pw: ParallelWriter<SharedSink>, sink: &SharedSink, ctx: &str) {
        let before = sink.bytes();
        assert!(
            pw.write_raw_record(&[0u8; 40]).is_err(),
            "{ctx}: writes after a failed call must error"
        );
        assert!(pw.try_finish().is_err(), "{ctx}: try_finish must error");
        drop(pw);
        let after = sink.bytes();
        assert_eq!(before, after, "{ctx}: Drop must not touch the sink");
        assert!(
            !after.ends_with(&BGZF_EOF),
            "{ctx}: a truncated output must not carry a BGZF EOF marker"
        );
    }

    fn whole_genome_regions() -> Vec<Region> {
        vec![
            "chr1:1-200000".parse().unwrap(),
            "chr2:1-150000".parse().unwrap(),
        ]
    }

    #[test]
    fn cycle6_writer_apis_cancel_returns_interrupted_and_poisons_writer() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
        let regions = whole_genome_regions();

        for threads in [1usize, 3] {
            for after in [1usize, 200, 900] {
                let token = CancelToken::new();
                let reader = ParallelReader::builder(&fix.bam_path)
                    .threads(threads)
                    .plan_config(small_chunks())
                    .cancel_token(token.clone())
                    .build()?;
                for query in [false, true] {
                    token.reset();
                    let (mut pw, sink) = fresh_writer(&reader)?;
                    let seen = AtomicUsize::new(0);
                    let pred = |_: noodles_bam::RecordRef<'_>| {
                        if seen.fetch_add(1, Ordering::SeqCst) + 1 == after {
                            token.cancel();
                        }
                        Ok(true)
                    };
                    let ctx = format!("threads={threads} cancel_after={after} query={query}");
                    let res = if query {
                        reader.par_query_to_writer(&regions, &mut pw, pred)
                    } else {
                        reader.par_filter_to_writer(&mut pw, pred)
                    };
                    let err = res.expect_err(&format!("{ctx}: cancelled call returned Ok"));
                    assert_eq!(err.kind(), io::ErrorKind::Interrupted, "{ctx}: {err}");
                    assert_writer_poisoned(pw, &sink, &ctx);
                }
            }
        }

        // A token cancelled before the call is reported the same way.
        let token = CancelToken::new();
        token.cancel();
        let reader = ParallelReader::builder(&fix.bam_path)
            .threads(2)
            .cancel_token(token)
            .build()?;
        let (mut pw, sink) = fresh_writer(&reader)?;
        let err = reader
            .par_filter_to_writer(&mut pw, |_| Ok(true))
            .expect_err("pre-cancelled filter");
        assert_eq!(err.kind(), io::ErrorKind::Interrupted);
        assert_writer_poisoned(pw, &sink, "pre-cancelled filter");
        let (mut pw, sink) = fresh_writer(&reader)?;
        let err = reader
            .par_query_to_writer(&regions, &mut pw, |_| Ok(true))
            .expect_err("pre-cancelled query");
        assert_eq!(err.kind(), io::ErrorKind::Interrupted);
        assert_writer_poisoned(pw, &sink, "pre-cancelled query");
        Ok(())
    }

    #[test]
    fn cycle6_writer_apis_input_and_predicate_errors_poison_writer() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
        let pristine = fs::read(&fix.bam_path)?;
        let spans = bgzf_block_spans(&pristine);
        let regions = whole_genome_regions();

        // Predicate errors.
        let reader = ParallelReader::builder(&fix.bam_path)
            .threads(3)
            .plan_config(small_chunks())
            .build()?;
        let (mut pw, sink) = fresh_writer(&reader)?;
        let err = reader
            .par_filter_to_writer(&mut pw, |r| {
                if r.template_length() % 5 == 0 {
                    Err(io::Error::other("predicate says no"))
                } else {
                    Ok(true)
                }
            })
            .unwrap_err();
        assert_eq!(err.to_string(), "predicate says no");
        assert_writer_poisoned(pw, &sink, "filter predicate error");
        let (mut pw, sink) = fresh_writer(&reader)?;
        let err = reader
            .par_query_to_writer(&regions, &mut pw, |r| {
                if r.template_length() % 5 == 0 {
                    Err(io::Error::other("query says no"))
                } else {
                    Ok(true)
                }
            })
            .unwrap_err();
        assert_eq!(err.to_string(), "query says no");
        assert_writer_poisoned(pw, &sink, "query predicate error");

        // A CRC-corrupt block in the middle of the input.
        let mut bad = pristine.clone();
        corrupt_crc(&mut bad, spans[spans.len() / 2]);
        fs::write(&fix.bam_path, &bad)?;
        let reader = ParallelReader::builder(&fix.bam_path)
            .threads(3)
            .plan_config(small_chunks())
            .build()?;
        let (mut pw, sink) = fresh_writer(&reader)?;
        let err = reader
            .par_filter_to_writer(&mut pw, |_| Ok(true))
            .expect_err("corrupt block must fail the filter");
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{err}");
        assert_writer_poisoned(pw, &sink, "filter over corrupt block");
        let (mut pw, sink) = fresh_writer(&reader)?;
        let err = reader
            .par_query_to_writer(&regions, &mut pw, |_| Ok(true))
            .expect_err("corrupt block must fail the query");
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{err}");
        assert_writer_poisoned(pw, &sink, "query over corrupt block");

        // Unrelated argument errors (unknown contig) leave the writer usable.
        let (mut pw, _sink) = fresh_writer(&reader)?;
        let bad_region: Vec<Region> = vec!["chrNope:1-10".parse().unwrap()];
        assert!(
            reader
                .par_query_to_writer(&bad_region, &mut pw, |_| Ok(true))
                .is_err()
        );
        pw.write_raw_record(&[0u8; 40])?;
        Ok(())
    }

    #[test]
    fn cycle6_callback_ordered_apis_keep_ok_with_strict_prefix_on_cancel() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
        let token = CancelToken::new();
        let reader = ParallelReader::builder(&fix.bam_path)
            .threads(3)
            .plan_config(small_chunks())
            .cancel_token(token.clone())
            .build()?;
        let n_chunks = reader.plan_whole_file_chunks(&token)?.len();
        assert!(n_chunks > 4, "need several chunks, got {n_chunks}");

        let mut seen = Vec::new();
        reader.par_chunks_ordered(
            2,
            || (),
            |_, s| {
                let mut n = 0usize;
                s.for_each_record(|_| {
                    n += 1;
                    Ok(())
                })?;
                Ok(n)
            },
            |idx, _| {
                seen.push(idx);
                if idx == 1 {
                    token.cancel();
                }
                Ok(())
            },
        )?;
        assert_eq!(seen, vec![0, 1], "strict prefix, no error");

        token.reset();
        let regions = whole_genome_regions();
        let mut seen = Vec::new();
        reader.par_fetch_regions_ordered(
            &regions,
            2,
            || (),
            |_, _, s| {
                let mut n = 0usize;
                s.for_each_raw_record(|_, _, _| {
                    n += 1;
                    Ok(())
                })?;
                Ok(n)
            },
            |idx, _| {
                seen.push(idx);
                if seen.len() == 2 {
                    token.cancel();
                }
                Ok(())
            },
        )?;
        assert_eq!(seen.len(), 2);
        assert!(seen.windows(2).all(|w| w[0] < w[1]));
        Ok(())
    }

    // ----- A4: ordered executor must not deadlock when user code runs rayon work -----------

    fn ordered_hammer(
        shared: &Arc<rayon::ThreadPool>,
        window: usize,
        from_worker: bool,
        n_tasks: u64,
    ) {
        use crate::ordered::run_ordered_bounded;
        let tasks: Vec<u64> = (0..n_tasks).collect();
        let cancel = CancelToken::new();
        let mut seen: Vec<(usize, u64)> = Vec::new();
        let mut run = || {
            run_ordered_bounded(
                Some(shared),
                &tasks,
                window,
                &cancel,
                || false,
                || Ok(()),
                |_, &t| {
                    Ok(shared.install(|| {
                        (0..8u32)
                            .into_par_iter()
                            .with_max_len(1)
                            .map(|x| u64::from(x) ^ t)
                            .sum::<u64>()
                    }))
                },
                |idx, v| {
                    let s = shared.install(|| {
                        (0..32u32)
                            .into_par_iter()
                            .with_max_len(1)
                            .map(u64::from)
                            .sum::<u64>()
                    });
                    assert_eq!(s, 496);
                    seen.push((idx, v));
                    Ok(())
                },
            )
        };
        let res = if from_worker {
            shared.install(run)
        } else {
            run()
        };
        res.expect("ordered run");
        assert_eq!(seen.len(), n_tasks as usize);
        for (i, &(idx, v)) in seen.iter().enumerate() {
            assert_eq!(idx, i);
            assert_eq!(v, (0..8u64).map(|x| x ^ i as u64).sum::<u64>());
        }
    }

    #[test]
    fn cycle6_ordered_consumer_running_rayon_work_does_not_deadlock() {
        for threads in [1usize, 2, 3, 4] {
            for window in [1usize, 2, 3, 4] {
                for from_worker in [false, true] {
                    let shared = pool(threads);
                    let label = format!("threads={threads} window={window} worker={from_worker}");
                    watchdog(&label, move || {
                        for _ in 0..20 {
                            ordered_hammer(&shared, window, from_worker, 200);
                        }
                    });
                }
            }
        }
    }

    #[test]
    fn cycle6_filter_to_writer_with_shared_pools_does_not_deadlock() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
        let (want, _) = stock_prefix(&fs::read(&fix.bam_path)?);
        let regions = whole_genome_regions();
        let extra = RawRecord::from_alignment_record(
            &header,
            &RecordBuf::builder()
                .set_name("extra")
                .set_flags(Flags::UNMAPPED)
                .build(),
        )?
        .into_vec();
        for threads in [1usize, 2] {
            let shared = pool(threads);
            let path = fix.bam_path.clone();
            let header = header.clone();
            let want = want.clone();
            let regions = regions.clone();
            let extra = extra.clone();
            watchdog(&format!("shared pool threads={threads}"), move || {
                let reader = ParallelReader::builder(&path)
                    .thread_pool(shared.clone())
                    .plan_config(small_chunks())
                    .build()
                    .unwrap();
                for rep in 0..5 {
                    for query in [false, true] {
                        let sink = SharedSink::default();
                        let mut pw = ParallelWriter::builder()
                            .thread_pool(shared.clone())
                            .batch_blocks(2)
                            .build(sink.clone())
                            .unwrap();
                        pw.write_header(&header).unwrap();
                        // A staged raw record forces the writer to compress through the pool
                        // from inside the ordered consumer.
                        pw.write_raw_record(&extra).unwrap();
                        let kept = if query {
                            reader.par_query_to_writer(&regions, &mut pw, |_| Ok(true))
                        } else {
                            reader.par_filter_to_writer(&mut pw, |_| Ok(true))
                        }
                        .unwrap();
                        pw.finish().unwrap();
                        let (got, errored) = stock_prefix(&sink.bytes());
                        assert!(!errored, "rep={rep} query={query}");
                        // Region queries only reach placed records (tid >= 0).
                        let expected: Vec<&Vec<u8>> = want
                            .iter()
                            .filter(|r| !query || i32::from_le_bytes([r[0], r[1], r[2], r[3]]) >= 0)
                            .collect();
                        assert_eq!(kept as usize, expected.len(), "rep={rep} query={query}");
                        assert_eq!(got.len(), expected.len() + 1);
                        assert!(got[0] == extra);
                        assert!(got[1..].iter().zip(&expected).all(|(a, b)| a == *b));
                    }
                }
            });
        }
        Ok(())
    }

    // ----- A5: raw and decoded filter paths agree on invalid reference IDs ------------------

    fn raw_with_tid(tid: i32, flags: u16) -> Vec<u8> {
        let mut raw = vec![0u8; 34];
        raw[0..4].copy_from_slice(&tid.to_le_bytes());
        raw[4..8].copy_from_slice(&(-1i32).to_le_bytes());
        raw[8] = 2;
        raw[9] = 0xFF;
        raw[14..16].copy_from_slice(&flags.to_le_bytes());
        raw[20..24].copy_from_slice(&(-1i32).to_le_bytes());
        raw[24..28].copy_from_slice(&(-1i32).to_le_bytes());
        raw[32] = b'*';
        raw
    }

    #[test]
    fn cycle6_filter_paths_agree_for_invalid_reference_ids() {
        let with_ref = |f: RecordFilter, r: i32| RecordFilter {
            ref_id: Some(r),
            ..f
        };
        let filters = [
            RecordFilter::all(),
            RecordFilter::mapped_primary(),
            RecordFilter::mapped_primary().min_mapq(0),
            RecordFilter::unplaced_unmapped(),
            RecordFilter::all().only_ref_id(0),
            RecordFilter::all().only_ref_id(7),
            RecordFilter::all().only_ref_id(usize::MAX),
            RecordFilter::mapped_primary().only_ref_id(usize::MAX),
            RecordFilter::mapped_primary().only_ref_id(3),
            with_ref(RecordFilter::all(), -2),
            with_ref(RecordFilter::mapped_primary(), -5),
            with_ref(RecordFilter::mapped_primary(), i32::MIN),
        ];
        let tids = [i32::MIN, -1_000_000, -5, -2, -1, 0, 1, 3, 7];
        for tid in tids {
            let raw = raw_with_tid(tid, 0);
            let rec_ref = noodles_bam::RecordRef::new(&raw).unwrap();
            let mut rec = Record::default();
            crate::raw_record::raw_bytes_into_bam_record(&raw, &mut rec).unwrap();
            for f in filters {
                // Independent oracle: without a `ref_id` constraint the tid is irrelevant; with one,
                // only a valid (`>= -1`) and equal tid matches.
                let expect = f.ref_id.is_none_or(|want| want >= -1 && want == tid);
                let ctx = format!("tid={tid} filter={f:?}");
                assert_eq!(f.matches_raw_head(&raw), expect, "raw path: {ctx}");
                assert_eq!(
                    f.matches_record_ref(&rec_ref),
                    expect,
                    "RecordRef path: {ctx}"
                );
                assert_eq!(f.matches_record(&rec), expect, "Record path: {ctx}");
            }
        }
        // Flag-based rejection is unaffected by a bad tid.
        let raw = raw_with_tid(-2, Flags::UNMAPPED.bits());
        let rec_ref = noodles_bam::RecordRef::new(&raw).unwrap();
        assert!(!RecordFilter::mapped_primary().matches_raw_head(&raw));
        assert!(!RecordFilter::mapped_primary().matches_record_ref(&rec_ref));
    }

    // ----- A6: mmap length validation and ReadAt over-reporting ----------------------------

    #[test]
    fn cycle6_mmap_rejects_length_beyond_real_file_size() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), false)?;
        let real_len = fs::metadata(&fix.bam_path)?.len();
        let file = Arc::new(File::open(&fix.bam_path)?);

        let err = BlockStream::with_options(
            file.clone(),
            real_len + (1 << 20),
            IoMode::Mmap,
            true,
            RecordFilter::all(),
        )
        .map(|_| ())
        .expect_err("oversized mmap length must be rejected");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");

        let mut reader = noodles_bam::io::Reader::new(File::open(&fix.bam_path)?);
        let hdr = reader.read_header()?;
        let header_end = reader.get_ref().virtual_position();
        let err = crate::sync::plan_unindexed_file(
            &hdr,
            header_end,
            file.clone(),
            real_len + (1 << 20),
            IoMode::Mmap,
            true,
            PlanConfig::default(),
        )
        .map(|_| ())
        .expect_err("plan_unindexed_file must reject oversized mmap length");
        assert_eq!(err.kind(), io::ErrorKind::InvalidInput, "{err}");

        // The exact length (and an empty one) still map fine.
        let mut stream = BlockStream::with_options(
            file.clone(),
            real_len,
            IoMode::Mmap,
            true,
            RecordFilter::all(),
        )?;
        let mut n = 0usize;
        stream.stream_raw_while(header_end, bgzf::VirtualPosition::MAX, |_, _| {
            n += 1;
            Ok(true)
        })?;
        assert_eq!(n, make_synthetic_records(false).len());
        BlockStream::with_options(file, 0, IoMode::Mmap, true, RecordFilter::all())?;
        Ok(())
    }

    /// Claims to have read one byte more than the buffer it was given.
    struct OverReporting(Vec<u8>);
    impl ReadAt for OverReporting {
        fn len(&self) -> u64 {
            self.0.len() as u64
        }
        fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
            let n = self.0.read_at(offset, buf)?;
            Ok(if n == buf.len() { n + 1 } else { n })
        }
    }

    #[test]
    fn cycle6_read_at_over_reporting_is_an_error_not_a_panic() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), false)?;
        let bytes = fs::read(&fix.bam_path)?;
        let src: Arc<dyn ReadAt> = Arc::new(OverReporting(bytes));

        let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            ParallelReaderBuilder::from_source(src.clone())
                .allow_unindexed(true)
                .build()
                .map(|_| ())
        }));
        let err = res
            .expect("over-reporting ReadAt must not panic")
            .expect_err("over-reporting ReadAt must be reported");
        assert_eq!(err.kind(), io::ErrorKind::InvalidData, "{err}");

        let res = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let mut stream = BlockStream::from_read_at(src.clone(), true, RecordFilter::all())?;
            stream.stream_raw_while(
                bgzf::VirtualPosition::MIN,
                bgzf::VirtualPosition::MAX,
                |_, _| Ok(true),
            )
        }));
        match res.expect("over-reporting ReadAt must not panic") {
            Err(e) => assert_eq!(e.kind(), io::ErrorKind::InvalidData, "{e}"),
            Ok(_) => panic!("scan over an over-reporting ReadAt must fail"),
        }
        Ok(())
    }

    // ----- A7: htslib-style CSI (linear offsets from mapped reads only) + placed-unmapped -----

    type PlacedUnmappedFixture = (sam::Header, Vec<RecordBuf>, Vec<(usize, usize)>);

    /// Sorted records: sparse mapped 100M reads, plus placed-unmapped reads that are the FIRST
    /// record of their 16 KiB window (a mapped read follows in the same window).
    fn placed_unmapped_fixture() -> PlacedUnmappedFixture {
        let header = make_coord_sorted_header();
        let bases = *b"ACGT";
        let seq: Vec<u8> = (0..100).map(|i| bases[i & 3]).collect();
        let qual = vec![30u8; 100];
        let unmapped_at = [
            (0usize, 16_450usize),
            (0, 98_450),
            (0, 131_090),
            (0, 131_095),
            (0, 180_300),
            (1, 16_450),
        ];
        let mut recs: Vec<(usize, usize, RecordBuf)> = Vec::new();
        for (rid, n) in [(0usize, 399usize), (1, 299)] {
            for i in 0..n {
                let pos = 100 + 500 * i;
                // Keep every mapped read inside a single 16 KiB window.
                if (pos - 1) >> 14 != (pos + 98) >> 14 {
                    continue;
                }
                recs.push((
                    rid,
                    pos,
                    RecordBuf::builder()
                        .set_name(format!("m_{rid}_{pos}"))
                        .set_flags(Flags::empty())
                        .set_reference_sequence_id(rid)
                        .set_alignment_start(Position::try_from(pos).unwrap())
                        .set_mapping_quality(MappingQuality::new(60).unwrap())
                        .set_cigar([Op::new(Kind::Match, 100)].into_iter().collect())
                        .set_sequence(Sequence::from(seq.clone()))
                        .set_quality_scores(QualityScores::from(qual.clone()))
                        .build(),
                ));
            }
        }
        for &(rid, pos) in &unmapped_at {
            recs.push((
                rid,
                pos,
                RecordBuf::builder()
                    .set_name(format!("u_{rid}_{pos}"))
                    .set_flags(Flags::UNMAPPED)
                    .set_reference_sequence_id(rid)
                    .set_alignment_start(Position::try_from(pos).unwrap())
                    .build(),
            ));
        }
        recs.sort_by_key(|&(rid, pos, _)| (rid, pos));
        (
            header,
            recs.into_iter().map(|(_, _, r)| r).collect(),
            unmapped_at.to_vec(),
        )
    }

    /// Builds a CSI whose bins hold every record but whose per-bin `loffset`s (and hence
    /// `min_offset`) come from MAPPED reads only, like htslib. Returns the index and, for every
    /// placed-unmapped record, its start virtual position.
    fn htslib_style_csi(
        bam: &[u8],
    ) -> io::Result<(
        csi::binning_index::Index<
            csi::binning_index::index::reference_sequence::index::BinnedIndex,
        >,
        Vec<bgzf::VirtualPosition>,
    )> {
        use csi::binning_index::{
            Indexer, ReferenceSequence as _,
            index::{ReferenceSequence, reference_sequence::index::BinnedIndex},
        };
        let mut reader = noodles_bam::io::Reader::new(Cursor::new(bam));
        let hdr = reader.read_header()?;
        let mut full = Indexer::<BinnedIndex>::default();
        let mut mapped_only = Indexer::<BinnedIndex>::default();
        let mut unmapped_starts = Vec::new();
        let mut chunk_start = reader.get_ref().virtual_position();
        let mut rec = Record::default();
        while reader.read_record(&mut rec)? != 0 {
            let chunk_end = reader.get_ref().virtual_position();
            let chunk = Chunk::new(chunk_start, chunk_end);
            let unmapped = rec.flags().is_unmapped();
            let start = rec.alignment_start().transpose()?.expect("placed");
            let end = if unmapped {
                start
            } else {
                rec.alignment_end().transpose()?.expect("mapped end")
            };
            let ctx = Some((
                rec.reference_sequence_id().transpose()?.expect("tid"),
                start,
                end,
                !unmapped,
            ));
            full.add_record(ctx, chunk).map_err(io::Error::other)?;
            if unmapped {
                unmapped_starts.push(chunk_start);
            } else {
                mapped_only
                    .add_record(ctx, chunk)
                    .map_err(io::Error::other)?;
            }
            chunk_start = chunk_end;
        }
        let n_ref = hdr.reference_sequences().len();
        let (full, mapped_only) = (full.build(n_ref), mapped_only.build(n_ref));
        let refs: Vec<_> = full
            .reference_sequences()
            .iter()
            .zip(mapped_only.reference_sequences())
            .map(|(f, m)| {
                ReferenceSequence::new(f.bins().clone(), m.index().clone(), f.metadata().cloned())
            })
            .collect();
        let idx = csi::binning_index::index::Index::builder()
            .set_min_shift(14)
            .set_depth(5)
            .set_reference_sequences(refs)
            .set_unplaced_unmapped_record_count(0)
            .build();
        Ok((idx, unmapped_starts))
    }

    /// Names of stock-scanned records overlapping any of `intervals` (`(tid, start, end)`).
    fn overlap_oracle(path: &Path, intervals: &[(usize, usize, usize)]) -> io::Result<Vec<String>> {
        let mut reader = File::open(path).map(noodles_bam::io::Reader::new)?;
        reader.read_header()?;
        let mut out = Vec::new();
        let mut rec = Record::default();
        while reader.read_record(&mut rec)? != 0 {
            let (Some(Ok(tid)), Some(Ok(start))) =
                (rec.reference_sequence_id(), rec.alignment_start())
            else {
                continue;
            };
            let end = if rec.flags().is_unmapped() {
                start
            } else {
                rec.alignment_end().transpose()?.unwrap_or(start)
            };
            if intervals
                .iter()
                .any(|&(t, s, e)| t == tid && start.get() <= e && end.get() >= s)
            {
                out.push(rec.name().map(|n| n.to_string()).unwrap());
            }
        }
        out.sort();
        out.dedup();
        Ok(out)
    }

    #[test]
    fn cycle6_csi_region_queries_find_placed_unmapped_with_mapped_only_linear_offsets()
    -> io::Result<()> {
        let (header, records, unmapped_at) = placed_unmapped_fixture();
        let fix = TempBamFixture::create(&header, &records, false)?;
        let bam = fs::read(&fix.bam_path)?;
        let (idx, unmapped_starts) = htslib_style_csi(&bam)?;
        csi::fs::write(fix.dir.join("test.bam.csi"), &idx)?;

        // Precondition: each placed-unmapped read precedes the first mapped read of its window, so
        // the mapped-only linear offset of that window lies AFTER the placed-unmapped read.
        let mut hidden = 0usize;
        for (&(rid, pos), &vpos) in unmapped_at.iter().zip(
            // `unmapped_at` is in (ref, pos) order, like the file.
            unmapped_starts.iter(),
        ) {
            use csi::binning_index::{
                ReferenceSequence as _, index::reference_sequence::Index as _,
            };
            let rs = &idx.reference_sequences()[rid];
            assert!(rs.metadata().is_some_and(|m| m.unmapped_record_count() > 0));
            let loff = rs
                .index()
                .min_offset(14, 5, Position::try_from(pos).unwrap());
            if loff > vpos {
                hidden += 1;
            }
        }
        assert_eq!(
            hidden,
            unmapped_at.len(),
            "fixture must hide every placed-unmapped read"
        );

        let reader = ParallelReader::builder(&fix.bam_path)
            .threads(2)
            .filter(RecordFilter::all())
            .build()?;
        assert!(matches!(reader.index(), Some(noodles_bam::Index::Csi(_))));

        let name_of = |rec: &noodles_bam::RecordRef<'_>| rec.name().map(|n| n.to_string());
        let region_of = |rid: usize, s: usize, e: usize| -> Region {
            let name = if rid == 0 { "chr1" } else { "chr2" };
            format!("{name}:{s}-{e}").parse().unwrap()
        };

        let mut queries: Vec<(usize, usize, usize)> = unmapped_at
            .iter()
            .map(|&(rid, pos)| (rid, pos - 5, pos + 5))
            .collect();
        queries.push((0, 16_390, 16_700)); // placed-unmapped + following mapped reads
        queries.push((0, 131_080, 131_200)); // two consecutive placed-unmapped reads
        queries.push((1, 16_449, 16_451));

        // par_query, one region at a time.
        for &(rid, s, e) in &queries {
            let want = overlap_oracle(&fix.bam_path, &[(rid, s, e)])?;
            assert!(
                want.iter().any(|n| n.starts_with('u')),
                "oracle must see an unmapped read"
            );
            let mut got =
                reader.par_query_filter_map(&region_of(rid, s, e), |rec| Ok(name_of(&rec)))?;
            got.sort();
            got.dedup();
            assert_eq!(got, want, "par_query tid={rid} {s}-{e}");
        }

        // par_fetch_regions, all regions at once.
        let regions: Vec<Region> = queries
            .iter()
            .map(|&(r, s, e)| region_of(r, s, e))
            .collect();
        let want = overlap_oracle(&fix.bam_path, &queries)?;
        let per_task = reader.par_fetch_regions(&regions, |_task, stream| {
            let mut names = Vec::new();
            stream.for_each_raw_record(|_, _, rec| {
                names.extend(name_of(rec));
                Ok(())
            })?;
            Ok(names)
        })?;
        let mut got: Vec<String> = per_task.into_iter().flatten().collect();
        got.sort();
        got.dedup();
        assert_eq!(got, want, "par_fetch_regions");

        // par_query_to_writer, all regions at once.
        let sink = SharedSink::default();
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .threads(2)
            .build(sink.clone())?;
        pw.write_header(reader.header())?;
        let kept = reader.par_query_to_writer(&regions, &mut pw, |_| Ok(true))?;
        pw.finish()?;
        let mut stock = noodles_bam::io::Reader::new(Cursor::new(sink.bytes()));
        stock.read_header()?;
        let mut written = Vec::new();
        let mut rec = Record::default();
        while stock.read_record(&mut rec)? != 0 {
            written.push(rec.name().map(|n| n.to_string()).unwrap());
        }
        assert_eq!(kept as usize, written.len());
        let mut sorted = written.clone();
        sorted.sort();
        sorted.dedup();
        assert_eq!(sorted.len(), written.len(), "no duplicates in query output");
        assert_eq!(sorted, want, "par_query_to_writer");
        Ok(())
    }

    // ----- A4 (cont.): relaxed bounds, cancellation prefix, panics ---------------------------

    #[test]
    fn cycle6_ordered_consumer_need_not_be_send() -> io::Result<()> {
        use crate::ordered::run_ordered_bounded_checked;
        use std::{cell::RefCell, rc::Rc};

        // `Rc` is neither `Send` nor `Sync`: the consumer runs on the calling thread only.
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
        let reader = ParallelReader::builder(&fix.bam_path)
            .threads(3)
            .plan_config(small_chunks())
            .build()?;
        let log = Rc::new(RefCell::new(Vec::new()));
        let sink = Rc::clone(&log);
        reader.par_chunks_ordered(
            3,
            || (),
            |_, s| {
                let mut n = 0usize;
                s.for_each_record(|_| {
                    n += 1;
                    Ok(())
                })?;
                Ok(n)
            },
            move |idx, n| {
                sink.borrow_mut().push((idx, n));
                Ok(())
            },
        )?;
        let log = log.borrow();
        assert!(log.len() > 4);
        assert!(log.iter().enumerate().all(|(i, &(idx, _))| i == idx));
        assert_eq!(
            log.iter().map(|&(_, n)| n).sum::<usize>(),
            make_synthetic_records(false).len()
        );

        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap();
        let tasks: Vec<usize> = (0..40).collect();
        let seen = Rc::new(RefCell::new(Vec::new()));
        let seen_in = Rc::clone(&seen);
        let completed = run_ordered_bounded_checked(
            Some(&pool),
            &tasks,
            3,
            &CancelToken::new(),
            || false,
            || Ok(()),
            |_, &t| Ok(t),
            move |idx, v| {
                assert_eq!(idx, v);
                seen_in.borrow_mut().push(idx);
                Ok(())
            },
        )?;
        assert!(completed);
        assert_eq!(*seen.borrow(), tasks);
        Ok(())
    }

    #[test]
    fn cycle6_ordered_cancel_gives_strict_prefix_and_reports_incomplete() {
        use crate::ordered::run_ordered_bounded_checked;

        for threads in [1usize, 2, 3] {
            for window in [1usize, 2, 5] {
                for stop_at in [0usize, 1, 7, 38] {
                    let pool = rayon::ThreadPoolBuilder::new()
                        .num_threads(threads)
                        .build()
                        .unwrap();
                    let tasks: Vec<usize> = (0..40).collect();
                    let user_cancel = std::sync::atomic::AtomicBool::new(false);
                    let mut seen = Vec::new();
                    let completed = run_ordered_bounded_checked(
                        Some(&pool),
                        &tasks,
                        window,
                        &CancelToken::new(),
                        || user_cancel.load(Ordering::SeqCst),
                        || Ok(()),
                        |_, &t| Ok(t),
                        |idx, v| {
                            assert_eq!(idx, v);
                            seen.push(idx);
                            if idx == stop_at {
                                user_cancel.store(true, Ordering::SeqCst);
                            }
                            Ok(())
                        },
                    )
                    .unwrap();
                    let ctx = format!("threads={threads} window={window} stop_at={stop_at}");
                    assert!(!completed, "{ctx}");
                    assert_eq!(seen, (0..=stop_at).collect::<Vec<_>>(), "{ctx}");
                }
            }
        }
    }

    #[test]
    fn cycle6_ordered_panics_and_errors_do_not_hang() {
        use crate::ordered::run_ordered_bounded;

        for threads in [1usize, 2, 3] {
            let shared = pool(threads);
            watchdog(&format!("panics threads={threads}"), move || {
                let tasks: Vec<usize> = (0..64).collect();
                let run = |panic_in: &'static str| {
                    let cancel = CancelToken::new();
                    std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
                        run_ordered_bounded(
                            Some(&shared),
                            &tasks,
                            3,
                            &cancel,
                            || false,
                            || Ok(()),
                            |_, &t| {
                                if panic_in == "producer" && t == 9 {
                                    panic!("producer boom");
                                }
                                Ok(t)
                            },
                            |idx, _| {
                                if panic_in == "consumer" && idx == 5 {
                                    panic!("consumer boom");
                                }
                                Ok(())
                            },
                        )
                    }))
                };
                assert!(run("producer").is_err(), "producer panic must propagate");
                assert!(run("consumer").is_err(), "consumer panic must propagate");
                // The pool stays usable afterwards.
                assert!(run("none").unwrap().is_ok());
                // First error wins and cancels the rest.
                let cancel = CancelToken::new();
                let err = run_ordered_bounded(
                    Some(&shared),
                    &tasks,
                    3,
                    &cancel,
                    || false,
                    || Ok(()),
                    |_, &t| {
                        if t == 20 {
                            Err(io::Error::other("producer says no"))
                        } else {
                            Ok(t)
                        }
                    },
                    |_, _| Ok(()),
                )
                .unwrap_err();
                assert_eq!(err.to_string(), "producer says no");
                assert!(cancel.is_cancelled());
            });
        }
    }
}

/// Pull-iterator pipeline (C1) and allocation-free `bam::Record` decoding (C2).
mod cycle7_perf {
    use super::*;
    use crate::raw_record::BamRecordDecoder;
    use std::{alloc::GlobalAlloc, cell::Cell, time::Duration};

    // ----- per-thread allocation counter ---------------------------------------------------

    struct CountingAlloc;

    thread_local! {
        static ALLOCS: Cell<usize> = const { Cell::new(0) };
    }

    // SAFETY: forwards every call to `System` unchanged; the counter is a const-initialized
    // thread-local `Cell`, which never allocates.
    unsafe impl GlobalAlloc for CountingAlloc {
        unsafe fn alloc(&self, layout: std::alloc::Layout) -> *mut u8 {
            let _ = ALLOCS.try_with(|c| c.set(c.get() + 1));
            unsafe { std::alloc::System.alloc(layout) }
        }
        unsafe fn dealloc(&self, ptr: *mut u8, layout: std::alloc::Layout) {
            unsafe { std::alloc::System.dealloc(ptr, layout) }
        }
        unsafe fn realloc(&self, ptr: *mut u8, layout: std::alloc::Layout, new: usize) -> *mut u8 {
            let _ = ALLOCS.try_with(|c| c.set(c.get() + 1));
            unsafe { std::alloc::System.realloc(ptr, layout, new) }
        }
        unsafe fn alloc_zeroed(&self, layout: std::alloc::Layout) -> *mut u8 {
            let _ = ALLOCS.try_with(|c| c.set(c.get() + 1));
            unsafe { std::alloc::System.alloc_zeroed(layout) }
        }
    }

    #[global_allocator]
    static COUNTING: CountingAlloc = CountingAlloc;

    fn allocs_during<R>(f: impl FnOnce() -> R) -> (R, usize) {
        let before = ALLOCS.with(Cell::get);
        let r = f();
        (r, ALLOCS.with(Cell::get) - before)
    }

    // ----- helpers -------------------------------------------------------------------------

    fn watchdog<R: Send + 'static>(label: &str, f: impl FnOnce() -> R + Send + 'static) -> R {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(std::panic::catch_unwind(std::panic::AssertUnwindSafe(f)));
        });
        match rx.recv_timeout(Duration::from_secs(120)) {
            Ok(Ok(v)) => v,
            Ok(Err(p)) => std::panic::resume_unwind(p),
            Err(_) => panic!("{label}: no completion within 120s (deadlock)"),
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

    /// Raw payloads of every record of the BAM at `path`, read by stock noodles.
    pub(super) fn stock_payloads(path: &Path) -> io::Result<Vec<Vec<u8>>> {
        let mut reader = File::open(path).map(noodles_bam::io::Reader::new)?;
        let header = reader.read_header()?;
        let mut out = Vec::new();
        let mut rec = Record::default();
        while reader.read_record(&mut rec)? != 0 {
            out.push(RawRecord::from_alignment_record(&header, &rec)?.into_vec());
        }
        Ok(out)
    }

    /// Number of non-empty BGZF blocks of the BAM at `path` that contain no record start, i.e.
    /// blocks lying entirely inside one (long) record. Planning such a file must sync across them.
    fn blocks_without_record_start(path: &Path) -> io::Result<usize> {
        let mut reader = File::open(path).map(noodles_bam::io::Reader::new)?;
        reader.read_header()?;
        let mut starts = std::collections::BTreeSet::new();
        let mut rec = Record::default();
        loop {
            let start = reader.get_ref().virtual_position();
            if reader.read_record(&mut rec)? == 0 {
                break;
            }
            // A record starting exactly at the end of a block belongs to the next block.
            starts.insert(start.compressed());
        }
        let bytes = fs::read(path)?;
        let (mut off, mut n) = (0usize, 0usize);
        while off + 18 <= bytes.len() {
            let bsize = usize::from(u16::from_le_bytes([bytes[off + 16], bytes[off + 17]])) + 1;
            let isize = u32::from_le_bytes(bytes[off + bsize - 4..off + bsize].try_into().unwrap());
            if isize > 0 && !starts.contains(&(off as u64)) {
                n += 1;
            }
            off += bsize;
        }
        Ok(n)
    }

    /// Every record through the four pull flavours, as raw payloads.
    fn drain_all_flavours(
        reader: &ParallelReader,
        header: &sam::Header,
    ) -> io::Result<Vec<Vec<Vec<u8>>>> {
        let mut all = Vec::new();
        let mut v = Vec::new();
        for r in reader.raw_records()? {
            v.push(r?.into_vec());
        }
        all.push(v);
        let mut v = Vec::new();
        for r in reader.records() {
            v.push(RawRecord::from_alignment_record(header, &r?)?.into_vec());
        }
        all.push(v);
        let mut v = Vec::new();
        let mut it = reader.raw_records()?;
        let mut dst = RawRecord::default();
        while it.read_raw_record(&mut dst)? != 0 {
            v.push(dst.as_bytes().to_vec());
        }
        all.push(v);
        let mut v = Vec::new();
        let mut it = reader.records();
        let mut dst = Record::default();
        while it.read_record(&mut dst)? != 0 {
            v.push(RawRecord::from_alignment_record(header, &dst)?.into_vec());
        }
        all.push(v);
        Ok(all)
    }

    // ----- C1 ------------------------------------------------------------------------------

    #[test]
    fn cycle7_pull_iterators_run_inside_pool_install_without_deadlock() -> io::Result<()> {
        let header = make_coord_sorted_header();
        // Debug builds use a shorter long read: with `target = 1` the planner's record-boundary
        // sync across a multi-block record costs seconds per plan there (see
        // `cycle7_pull_iterators_match_stock_for_many_chunk_plans`, which covers that case).
        // This test is about pool re-entrancy, which does not depend on the record length.
        let long_len = if cfg!(debug_assertions) {
            16_000
        } else {
            140_000
        };
        let records = make_synthetic_records_with_long_len(true, long_len);
        let fix = TempBamFixture::create(&header, &records, true)?;
        let want = stock_payloads(&fix.bam_path)?;
        assert_eq!(want.len(), records.len());

        // (reader pool threads, consumer pool threads); `None` = reader without its own pool.
        for (reader_threads, consumer_threads) in [
            (1usize, 1usize),
            (2, 2),
            (4, 4),
            (1, 2),
            (2, 1),
            (0, 1),
            (0, 3),
        ] {
            let reader_pool = (reader_threads > 0).then(|| pool(reader_threads));
            let consumer_pool = if reader_threads > 0 && reader_threads == consumer_threads {
                reader_pool.clone().unwrap()
            } else {
                pool(consumer_threads)
            };
            let mut b = ParallelReader::builder(&fix.bam_path)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(1));
            if let Some(p) = &reader_pool {
                b = b.thread_pool(p.clone());
            }
            let reader = b.build()?;
            let hdr = header.clone();
            let label = format!("reader={reader_threads} consumer={consumer_threads}");
            let got = watchdog(&label, move || {
                consumer_pool.install(|| drain_all_flavours(&reader, &hdr))
            })?;
            for (i, g) in got.iter().enumerate() {
                assert!(*g == want, "{label}: flavour {i} differs from stock");
            }
        }
        Ok(())
    }

    #[test]
    fn cycle7_pull_iterators_dropped_midstream_do_not_block_and_leave_reader_usable()
    -> io::Result<()> {
        let header = make_coord_sorted_header();
        let records = make_synthetic_records(false);
        let fix = TempBamFixture::create(&header, &records, true)?;
        let want = stock_payloads(&fix.bam_path)?;

        for threads in [1usize, 2, 4] {
            let reader = ParallelReader::builder(&fix.bam_path)
                .thread_pool(pool(threads))
                .plan_config(PlanConfig::default().with_target_chunk_bytes(1))
                .build()?;
            let hdr = header.clone();
            let want = want.clone();
            watchdog(&format!("threads={threads}"), move || -> io::Result<()> {
                for stop_after in [0usize, 1, 5, 123, 500] {
                    let mut it = reader.raw_records()?;
                    for _ in 0..stop_after {
                        it.next().expect("record")?;
                    }
                    drop(it);
                    let mut it = reader.records();
                    for _ in 0..stop_after {
                        it.next().expect("record")?;
                    }
                    drop(it);
                }
                // The reader (and its pool) is fully usable afterwards.
                let all = drain_all_flavours(&reader, &hdr)?;
                for g in &all {
                    assert!(*g == want);
                }
                Ok(())
            })?;
        }
        Ok(())
    }

    #[test]
    fn cycle7_pull_iterators_match_stock_for_many_chunk_plans() -> io::Result<()> {
        let header = make_coord_sorted_header();
        // Planning cost around a record that spans several BGZF blocks is huge in debug builds
        // (the record-boundary sync probes every byte), so debug builds use a shorter read for
        // the full thread x target matrix and run the multi-block read only for the heaviest
        // splitting plan (`target = 1`) on a wide pool. Release builds run the full matrix with
        // the 140 kB read.
        let (matrix_long_len, heavy_cases): (usize, &[(usize, u64)]) = if cfg!(debug_assertions) {
            (16_000, &[(7, 1)])
        } else {
            (140_000, &[])
        };

        let records = make_synthetic_records_with_long_len(true, matrix_long_len);
        let fix = TempBamFixture::create(&header, &records, true)?;
        if !cfg!(debug_assertions) {
            assert!(
                blocks_without_record_start(&fix.bam_path)? >= 1,
                "fixture must contain a record spanning a whole BGZF block"
            );
        }
        let want = stock_payloads(&fix.bam_path)?;
        for threads in [1usize, 3, 7] {
            for target in [1u64, 4096, 1 << 20] {
                let reader = ParallelReader::builder(&fix.bam_path)
                    .thread_pool(pool(threads))
                    .plan_config(PlanConfig::default().with_target_chunk_bytes(target))
                    .build()?;
                for (i, g) in drain_all_flavours(&reader, &header)?.iter().enumerate() {
                    assert!(*g == want, "threads={threads} target={target} flavour {i}");
                }
            }
        }

        if !heavy_cases.is_empty() {
            let records = make_synthetic_records_with_long_len(true, 70_000);
            let fix = TempBamFixture::create(&header, &records, true)?;
            assert!(
                blocks_without_record_start(&fix.bam_path)? >= 1,
                "fixture must contain a record spanning a whole BGZF block"
            );
            let want = stock_payloads(&fix.bam_path)?;
            for &(threads, target) in heavy_cases {
                let reader = ParallelReader::builder(&fix.bam_path)
                    .thread_pool(pool(threads))
                    .plan_config(PlanConfig::default().with_target_chunk_bytes(target))
                    .build()?;
                for (i, g) in drain_all_flavours(&reader, &header)?.iter().enumerate() {
                    assert!(
                        *g == want,
                        "heavy threads={threads} target={target} flavour {i}"
                    );
                }
            }
        }
        Ok(())
    }

    // ----- C2 ------------------------------------------------------------------------------

    /// The pre-C2 implementation, kept as the behavioural reference.
    pub(super) fn legacy_raw_bytes_into_bam_record(raw: &[u8], dst: &mut Record) -> io::Result<()> {
        use std::io::Read as _;
        let len_u32 = u32::try_from(raw.len()).map_err(|_| {
            io::Error::new(io::ErrorKind::InvalidData, "BAM record exceeds u32::MAX")
        })?;
        let chain = Cursor::new(len_u32.to_le_bytes()).chain(Cursor::new(raw));
        let mut reader = noodles_bam::io::Reader::from(chain);
        let n = reader.read_record(dst)?;
        if n == 0 {
            return Err(io::Error::new(
                io::ErrorKind::UnexpectedEof,
                "empty BAM raw record",
            ));
        }
        Ok(())
    }

    fn same_result(a: &io::Result<()>, b: &io::Result<()>) -> bool {
        match (a, b) {
            (Ok(()), Ok(())) => true,
            (Err(x), Err(y)) => x.kind() == y.kind() && x.to_string() == y.to_string(),
            _ => false,
        }
    }

    #[test]
    fn cycle7_bam_record_decoder_matches_stock_and_validates_identically() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let records = make_synthetic_records(true);
        let fix = TempBamFixture::create(&header, &records, false)?;
        let payloads = stock_payloads(&fix.bam_path)?;

        let mut dec = BamRecordDecoder::default();
        let mut dst = Record::default();
        for (i, raw) in payloads.iter().enumerate() {
            dec.decode_into(raw, &mut dst)?;
            let mut want = Record::default();
            legacy_raw_bytes_into_bam_record(raw, &mut want)?;
            assert!(dst == want, "decode_into differs at record {i}");
            let owned = dec.decode_owned(raw)?;
            assert!(owned == want, "decode_owned differs at record {i}");
            let via_raw = RawRecord::from_raw_bytes(raw)?.to_bam_record()?;
            assert!(via_raw == want, "RawRecord::to_bam_record differs at {i}");
        }

        // Malformed payloads: identical results and errors, and the decoder stays usable.
        let good = payloads[3].clone();
        let mut bad: Vec<Vec<u8>> = vec![
            Vec::new(),
            vec![0u8; 1],
            vec![0u8; 31],
            vec![0u8; 32],
            good[..32].to_vec(),
            good[..good.len() - 1].to_vec(),
        ];
        let mut huge_lseq = good.clone();
        huge_lseq[16..20].copy_from_slice(&u32::MAX.to_le_bytes());
        bad.push(huge_lseq);
        let mut long_name = good.clone();
        long_name[8] = 255;
        bad.push(long_name);
        let mut many_cigar = good.clone();
        many_cigar[12..14].copy_from_slice(&u16::MAX.to_le_bytes());
        bad.push(many_cigar);
        for (i, raw) in bad.iter().enumerate() {
            let mut a = Record::default();
            let mut b = Record::default();
            let got = dec.decode_into(raw, &mut a);
            let want = legacy_raw_bytes_into_bam_record(raw, &mut b);
            assert!(
                same_result(&got, &want),
                "bad payload {i}: {got:?} vs {want:?}"
            );
            if got.is_ok() {
                assert!(a == b, "bad payload {i}: accepted records differ");
            }
            assert!(dec.decode_owned(raw).is_ok() == want.is_ok());
            // Still fine afterwards.
            dec.decode_into(&good, &mut a)?;
            assert!(a == RawRecord::from_raw_bytes(&good)?.to_bam_record()?);
        }
        Ok(())
    }

    #[test]
    fn cycle7_bam_record_decoder_is_allocation_free_after_warm_up() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let records = make_synthetic_records(true);
        let fix = TempBamFixture::create(&header, &records, false)?;
        let mut payloads = stock_payloads(&fix.bam_path)?;
        if payloads.len() % 2 == 0 {
            payloads.pop();
        }
        assert!(payloads.iter().any(|p| p.len() > 4000), "needs a long read");

        let mut dec = BamRecordDecoder::default();
        let mut dst = Record::default();
        for _ in 0..3 {
            for raw in &payloads {
                dec.decode_into(raw, &mut dst)?;
            }
        }
        let (res, n) = allocs_during(|| -> io::Result<()> {
            for raw in &payloads {
                dec.decode_into(raw, &mut dst)?;
            }
            Ok(())
        });
        res?;
        assert_eq!(n, 0, "decode_into must not allocate after warm-up");

        // The owning form costs exactly one (exact-size) allocation per record.
        for _ in 0..3 {
            for raw in &payloads {
                drop(dec.decode_owned(raw)?);
            }
        }
        let mut owned = Vec::with_capacity(payloads.len());
        let (res, n) = allocs_during(|| -> io::Result<()> {
            for raw in &payloads {
                owned.push(dec.decode_owned(raw)?);
            }
            Ok(())
        });
        res?;
        assert_eq!(n, payloads.len(), "decode_owned: one allocation per record");
        for (o, raw) in owned.iter().zip(&payloads) {
            assert!(*o == RawRecord::from_raw_bytes(raw)?.to_bam_record()?);
        }
        Ok(())
    }

    #[test]
    fn cycle7_stream_reader_records_match_stock() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let records = make_synthetic_records(true);
        let fix = TempBamFixture::create(&header, &records, false)?;
        let want = stock_payloads(&fix.bam_path)?;
        let mut sr = StreamReader::new(File::open(&fix.bam_path)?)?;
        let mut got = Vec::new();
        for r in sr.records() {
            got.push(RawRecord::from_alignment_record(&header, &r?)?.into_vec());
        }
        assert!(got == want);
        let mut sr = StreamReader::new(File::open(&fix.bam_path)?)?;
        let mut dst = Record::default();
        let mut got = Vec::new();
        while sr.read_record(&mut dst)? != 0 {
            got.push(RawRecord::from_alignment_record(&header, &dst)?.into_vec());
        }
        assert!(got == want);
        Ok(())
    }

    // ----- C3: unindexed planning on long-read BAMs ----------------------------------------

    struct XorShift(u64);
    impl XorShift {
        fn next(&mut self) -> u64 {
            let mut x = self.0;
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            self.0 = x;
            x
        }
    }

    #[derive(Clone, Copy, Debug)]
    enum Kind {
        ShortAligned,
        ShortUnaligned,
        LongUnaligned,
        LongAligned,
    }

    /// Builds one raw BAM record (`refID..aux`, no `block_size`) with random `SEQ`/`QUAL` and
    /// ONT-like `MM`/`ML`/`RG`/`qs` aux tags.
    fn synth_record(rng: &mut XorShift, idx: usize, kind: Kind, long_len: usize) -> Vec<u8> {
        let (aligned, l_seq) = match kind {
            Kind::ShortAligned => (true, 100 + (rng.next() % 100) as usize),
            Kind::ShortUnaligned => (false, 100 + (rng.next() % 100) as usize),
            Kind::LongUnaligned => (false, long_len - (rng.next() % 2000) as usize),
            Kind::LongAligned => (true, long_len - (rng.next() % 2000) as usize),
        };
        let name = format!("read_{idx:08}_{}", rng.next() % 1_000_000);
        let l_read_name = name.len() + 1;
        let mut r = Vec::with_capacity(l_seq * 2 + 1024);
        let (ref_id, pos): (i32, i32) = if aligned {
            (0, (rng.next() % 1_000_000) as i32)
        } else {
            (-1, -1)
        };
        r.extend_from_slice(&ref_id.to_le_bytes());
        r.extend_from_slice(&pos.to_le_bytes());
        r.push(l_read_name as u8);
        r.push(if aligned { 60 } else { 0 });
        r.extend_from_slice(&4680u16.to_le_bytes());
        r.extend_from_slice(&u16::from(aligned).to_le_bytes()); // n_cigar_op
        r.extend_from_slice(&(if aligned { 0u16 } else { 4u16 }).to_le_bytes()); // flag
        r.extend_from_slice(&(l_seq as u32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&(-1i32).to_le_bytes());
        r.extend_from_slice(&0i32.to_le_bytes());
        r.extend_from_slice(name.as_bytes());
        r.push(0);
        if aligned {
            r.extend_from_slice(&((l_seq as u32) << 4).to_le_bytes()); // l_seq M
        }
        const NIBBLES: [u8; 4] = [1, 2, 4, 8];
        let mut i = 0;
        while i < l_seq.div_ceil(2) {
            let w = rng.next();
            for k in 0..8 {
                if i < l_seq.div_ceil(2) {
                    let b = (w >> (k * 8)) as u8;
                    r.push((NIBBLES[usize::from(b & 3)] << 4) | NIBBLES[usize::from((b >> 2) & 3)]);
                    i += 1;
                }
            }
        }
        for _ in 0..l_seq {
            r.push(5 + (rng.next() % 36) as u8);
        }
        // Aux: RG, MM (long string), ML (B:C array), qs.
        r.extend_from_slice(b"RGZgroup_1\0");
        let mm_len = l_seq / 40;
        r.extend_from_slice(b"MMZC+m?");
        for _ in 0..mm_len {
            r.push(b',');
            r.extend_from_slice((rng.next() % 40).to_string().as_bytes());
        }
        r.push(0);
        r.extend_from_slice(b"MLBC");
        r.extend_from_slice(&(mm_len as u32).to_le_bytes());
        for _ in 0..mm_len {
            r.push((rng.next() & 0xff) as u8);
        }
        r.extend_from_slice(b"qsf");
        r.extend_from_slice(&12.5f32.to_le_bytes());
        r
    }

    fn synth_header() -> sam::Header {
        sam::Header::builder()
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(NonZero::new(10_000_000).unwrap()),
            )
            .build()
    }

    /// Writes `kinds.len()` synthetic records to a fresh BAM (no index); returns the path guard.
    fn write_synth_bam(kinds: &[Kind], long_len: usize, seed: u64) -> io::Result<TempBamFixture> {
        let header = synth_header();
        let fix = TempBamFixture::create(&header, &[], false)?;
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .threads(4)
            .build_from_path(&fix.bam_path)?;
        pw.write_header(&header)?;
        let mut rng = XorShift(seed);
        for (i, &k) in kinds.iter().enumerate() {
            pw.write_raw_record(&synth_record(&mut rng, i, k, long_len))?;
        }
        pw.finish()?;
        Ok(fix)
    }

    fn fnv(bytes: &[u8]) -> u64 {
        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for &b in bytes {
            h = (h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3);
        }
        h
    }

    /// Per-record hashes in file order, as read by stock noodles (`MultithreadedReader`).
    fn stock_hashes(path: &Path) -> io::Result<Vec<u64>> {
        let f = File::open(path)?;
        let mut r = noodles_bam::io::Reader::from(
            bgzf::io::MultithreadedReader::with_worker_count(NonZero::new(4).unwrap(), f),
        );
        r.read_header()?;
        let mut rec = Record::default();
        let mut out = Vec::new();
        // Raw framing straight off the BGZF stream (byte-exact record payloads).
        let inner = r.get_mut();
        loop {
            let mut len = [0u8; 4];
            match io::Read::read_exact(inner, &mut len) {
                Ok(()) => {}
                Err(e) if e.kind() == io::ErrorKind::UnexpectedEof => break,
                Err(e) => return Err(e),
            }
            let mut buf = vec![0u8; u32::from_le_bytes(len) as usize];
            io::Read::read_exact(inner, &mut buf)?;
            out.push(fnv(&buf));
        }
        // Cross-check the record count with the stock record decoder.
        let mut r2 = File::open(path).map(noodles_bam::io::Reader::new)?;
        r2.read_header()?;
        let mut n = 0usize;
        while r2.read_record(&mut rec)? != 0 {
            n += 1;
        }
        assert_eq!(n, out.len());
        Ok(out)
    }

    /// Plans `path` unindexed and scans it with `par_map_chunks`, returning the chunk count and
    /// the per-record hashes in file order.
    fn parallel_hashes(
        path: &Path,
        threads: usize,
        cfg: Option<PlanConfig>,
    ) -> io::Result<(usize, Vec<u64>)> {
        let mut b = ParallelReader::builder(path)
            .allow_unindexed(true)
            .thread_pool(pool(threads));
        if let Some(cfg) = cfg {
            b = b.plan_config(cfg);
        }
        let reader = b.build()?;
        let n_chunks = reader.plan_whole_file_chunks(&CancelToken::new())?.len();
        let parts = reader.par_map_chunks(|_, stream| {
            let mut v = Vec::new();
            stream.for_each_raw_record(|raw, _| {
                v.push(fnv(raw));
                Ok(())
            })?;
            Ok(v)
        })?;
        Ok((n_chunks, parts.into_iter().flatten().collect()))
    }

    #[test]
    fn cycle7_unindexed_long_read_bam_plans_many_chunks_and_matches_stock() -> io::Result<()> {
        // ~300 KB unaligned ONT-like records, ~50 MB compressed.
        let kinds = vec![Kind::LongUnaligned; 300];
        let fix = write_synth_bam(&kinds, 300_000, 0x1234_5678_9abc_def1)?;
        let size = fs::metadata(&fix.bam_path)?.len();
        assert!(size >= 40 << 20, "fixture too small: {size}");

        let want = stock_hashes(&fix.bam_path)?;
        assert_eq!(want.len(), kinds.len());

        let threads = 8;
        let (n_chunks, got) = parallel_hashes(&fix.bam_path, threads, None)?;
        assert!(
            n_chunks >= 8 && n_chunks >= threads,
            "long-read BAM of {size} bytes planned only {n_chunks} chunks"
        );
        assert_eq!(got.len(), want.len());
        assert!(
            got == want,
            "parallel scan differs from the stock record sequence"
        );

        // The public planner entry point splits it too.
        let file = Arc::new(File::open(&fix.bam_path)?);
        let hdr = synth_header();
        let mut rd = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
        rd.read_header()?;
        let header_end = rd.get_ref().virtual_position();
        let chunks = crate::sync::plan_unindexed_file(
            &hdr,
            header_end,
            file,
            size,
            crate::IoMode::Mmap,
            true,
            PlanConfig::default(),
        )?;
        assert!(
            chunks.len() >= threads,
            "plan_unindexed_file: {} chunks",
            chunks.len()
        );
        Ok(())
    }

    #[test]
    fn cycle7_unindexed_short_and_mixed_bams_match_stock() -> io::Result<()> {
        // Debug builds run ~10-100x slower on record synthesis, record-boundary sync and
        // inflation, so they use scaled-down fixtures (still several 256 KiB chunks each, with
        // the same record mixes); release builds run the full sizes.
        let (n_short, n_short_unaligned, n_mixed, mixed_long, n_mid, mid_len) =
            if cfg!(debug_assertions) {
                (
                    6_000usize,
                    5_000usize,
                    800usize,
                    100_000usize,
                    8usize,
                    300_000usize,
                )
            } else {
                (40_000, 30_000, 6_000, 300_000, 40, 1_000_000)
            };
        for (label, kinds, long_len) in [
            ("short", vec![Kind::ShortAligned; n_short], 0usize),
            (
                "short-unaligned",
                (0..n_short_unaligned)
                    .map(|i| {
                        if i % 3 == 0 {
                            Kind::ShortAligned
                        } else {
                            Kind::ShortUnaligned
                        }
                    })
                    .collect::<Vec<_>>(),
                0,
            ),
            (
                "mixed",
                (0..n_mixed)
                    .map(|i| match i % 400 {
                        0 => Kind::LongUnaligned,
                        1 => Kind::LongAligned,
                        k if k % 2 == 0 => Kind::ShortAligned,
                        _ => Kind::ShortUnaligned,
                    })
                    .collect::<Vec<_>>(),
                mixed_long,
            ),
            ("mid-length", vec![Kind::LongUnaligned; n_mid], mid_len),
        ] {
            let fix = write_synth_bam(&kinds, long_len, 0xdead_beef_1234_5678)?;
            let want = stock_hashes(&fix.bam_path)?;
            let cfg = PlanConfig::default().with_target_chunk_bytes(256 * 1024);
            for threads in [1usize, 4] {
                let (n_chunks, got) = parallel_hashes(&fix.bam_path, threads, Some(cfg))?;
                assert_eq!(got.len(), want.len(), "{label} t={threads}: record count");
                assert!(got == want, "{label} t={threads}: sequence differs");
                if threads == 4 {
                    assert!(
                        n_chunks > 1,
                        "{label}: expected a split plan, got {n_chunks}"
                    );
                }
            }
        }
        Ok(())
    }

    #[test]
    fn cycle7_unindexed_pull_iterators_on_long_reads_match_stock() -> io::Result<()> {
        let kinds: Vec<Kind> = (0..80)
            .map(|i| {
                if i % 5 == 0 {
                    Kind::ShortAligned
                } else {
                    Kind::LongUnaligned
                }
            })
            .collect();
        let fix = write_synth_bam(&kinds, 300_000, 77)?;
        let want = stock_hashes(&fix.bam_path)?;
        let reader = ParallelReader::builder(&fix.bam_path)
            .allow_unindexed(true)
            .thread_pool(pool(4))
            .build()?;
        let got: Vec<u64> = reader
            .raw_records()?
            .map(|r| r.map(|r| fnv(r.as_bytes())))
            .collect::<io::Result<_>>()?;
        assert!(got == want);
        Ok(())
    }

    // ----- C4: bounded thread-local stream pool ----------------------------------------------

    #[test]
    fn cycle7_thread_local_stream_pool_is_bounded_and_shrinks_spill_buffers() -> io::Result<()> {
        use crate::block_stream::{
            clear_local_stream_buffers, local_stream_buffer_count, local_stream_spill_capacity_max,
            max_thread_local_streams,
        };
        let cap = max_thread_local_streams();
        assert_eq!(cap, 4);

        // ~1.5 MB records straddle many BGZF blocks, so the spill buffer grows past 1 MiB.
        let kinds = vec![Kind::LongUnaligned; 12];
        let fix = write_synth_bam(&kinds, 1_500_000, 4242)?;
        let reader = ParallelReader::builder(&fix.bam_path)
            .allow_unindexed(true)
            .thread_pool(pool(1))
            .build()?;
        clear_local_stream_buffers();

        // Many simultaneously live streams: only `cap` buffer sets are kept afterwards.
        let mut streams = Vec::new();
        for _ in 0..cap * 3 {
            streams.push(reader.checkout_stream(None)?);
        }
        let chunks = reader.plan_whole_file_chunks(&CancelToken::new())?;
        let mut n = 0usize;
        let mut max_spill = 0usize;
        for s in &mut streams {
            for c in &chunks {
                s.stream_raw_while(c.start, c.end, |_, _| {
                    n += 1;
                    Ok(true)
                })?;
            }
            max_spill = max_spill.max(s.spill_capacity());
        }
        assert_eq!(n, kinds.len() * streams.len());
        assert!(
            max_spill > 1 << 20,
            "fixture must grow the spill buffer past 1 MiB (got {max_spill})"
        );
        drop(streams);
        assert_eq!(local_stream_buffer_count(), cap);
        assert!(
            local_stream_spill_capacity_max() <= 1 << 20,
            "pooled spill buffers must be shrunk, found {}",
            local_stream_spill_capacity_max()
        );

        // The pool still hands buffers back out (TLS reuse keeps working).
        let s = reader.checkout_stream(None)?;
        assert_eq!(local_stream_buffer_count(), cap - 1);
        drop(s);
        assert_eq!(local_stream_buffer_count(), cap);
        clear_local_stream_buffers();
        Ok(())
    }
}

// ---- Cycle 8: panics inside owned pool jobs reach the caller instead of aborting the process --

mod cycle8_job_panics {
    use super::*;
    use std::{
        any::Any,
        io::Read,
        panic::{AssertUnwindSafe, catch_unwind},
        sync::atomic::AtomicBool,
        time::Duration,
    };

    /// Runs `f` on its own thread and fails (instead of hanging the suite) if it does not finish.
    fn watchdog(label: &str, f: impl FnOnce() + Send + 'static) {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(catch_unwind(AssertUnwindSafe(f)));
        });
        match rx.recv_timeout(Duration::from_secs(60)) {
            Ok(Ok(())) => {}
            Ok(Err(p)) => std::panic::resume_unwind(p),
            Err(_) => panic!("{label}: no completion within 60s (hang)"),
        }
    }

    fn panic_message(p: &(dyn Any + Send)) -> String {
        p.downcast_ref::<&str>()
            .map(|s| (*s).to_string())
            .or_else(|| p.downcast_ref::<String>().cloned())
            .unwrap_or_else(|| "<non-string payload>".into())
    }

    /// A private pool WITHOUT a `panic_handler`: a panic escaping a spawned job would abort the
    /// whole process (Rayon's default), so merely surviving these tests proves the fix.
    fn plain_pool(n: usize) -> rayon::ThreadPoolBuilder {
        rayon::ThreadPoolBuilder::new().num_threads(n)
    }

    fn bam_bytes() -> io::Result<(Vec<u8>, Vec<Vec<u8>>)> {
        let header = make_coord_sorted_header();
        let records = make_synthetic_records(false);
        let fix = TempBamFixture::create(&header, &records, false)?;
        let bytes = fs::read(&fix.bam_path)?;
        let mut reader = noodles_bam::io::Reader::new(Cursor::new(&bytes));
        let hdr = reader.read_header()?;
        let mut want = Vec::new();
        let mut rec = Record::default();
        while reader.read_record(&mut rec)? != 0 {
            want.push(RawRecord::from_alignment_record(&hdr, &rec)?.into_vec());
        }
        Ok((bytes, want))
    }

    // ----- ParallelReader pull iterators: panic inside a `ReadAt` called by a chunk job -----------

    /// `ReadAt` that panics on its `k`-th call after being armed.
    struct PanickingReadAt {
        data: Vec<u8>,
        armed: AtomicBool,
        calls: AtomicUsize,
        k: usize,
    }

    impl ReadAt for PanickingReadAt {
        fn len(&self) -> u64 {
            self.data.len() as u64
        }
        fn read_at(&self, offset: u64, buf: &mut [u8]) -> io::Result<usize> {
            if self.armed.load(Ordering::SeqCst)
                && self.calls.fetch_add(1, Ordering::SeqCst) == self.k
            {
                panic!("injected ReadAt panic");
            }
            // Short reads (allowed by the contract) make the number of calls independent of the
            // read-ahead window, so the k-th call is reached deterministically.
            let n = buf.len().min(Self::MAX_READ);
            self.data.read_at(offset, &mut buf[..n])
        }
    }

    impl PanickingReadAt {
        const MAX_READ: usize = 64;
    }

    #[test]
    fn cycle8_parallel_reader_pull_job_panic_reaches_caller_without_abort_or_hang() -> io::Result<()>
    {
        let (bytes, want) = bam_bytes()?;
        let want = Arc::new(want);
        assert!(
            bytes.len() / PanickingReadAt::MAX_READ > 200,
            "fixture too small for the k-th call to be reached"
        );
        // (pool threads, k-th ReadAt call that panics, consume inside `pool.install`, bam flavour)
        for (threads, k, on_pool, bam) in [
            (1usize, 0usize, false, false),
            (2, 7, false, false),
            (2, 60, false, true),
            (3, 20, true, false),
            (1, 90, true, true),
        ] {
            let src = Arc::new(PanickingReadAt {
                data: bytes.clone(),
                armed: AtomicBool::new(false),
                calls: AtomicUsize::new(0),
                k,
            });
            let pool = Arc::new(plain_pool(threads).build().unwrap());
            let reader =
                crate::reader::ParallelReaderBuilder::from_source(src.clone() as Arc<dyn ReadAt>)
                    .allow_unindexed(true)
                    .thread_pool(pool.clone())
                    .plan_config(PlanConfig::default().with_target_chunk_bytes(4096))
                    .build()?;
            let want = want.clone();
            let label = format!("threads={threads} k={k} on_pool={on_pool} bam={bam}");
            let l2 = label.clone();
            watchdog(&label, move || {
                let drive = |reader: &ParallelReader| {
                    // Planning (done while creating the iterator) must not hit the panic.
                    let (mut raw, mut bamit) = if bam {
                        (None, Some(reader.records()))
                    } else {
                        (Some(reader.raw_records().unwrap()), None)
                    };
                    src.armed.store(true, Ordering::SeqCst);
                    let res = catch_unwind(AssertUnwindSafe(|| {
                        let mut n = 0usize;
                        loop {
                            let item = match (&mut raw, &mut bamit) {
                                (Some(it), _) => it.next().map(|r| r.map(|_| ())),
                                (_, Some(it)) => it.next().map(|r| r.map(|_| ())),
                                _ => unreachable!(),
                            };
                            match item {
                                Some(r) => r.unwrap(),
                                None => break n,
                            }
                            n += 1;
                        }
                    }));
                    let payload = res.expect_err("the job panic must reach the caller");
                    assert!(
                        panic_message(&*payload).contains("injected ReadAt panic"),
                        "{l2}: unexpected payload {:?}",
                        panic_message(&*payload)
                    );
                    // The iterator is finished: no hang, nothing more is delivered.
                    for _ in 0..3 {
                        let again = match (&mut raw, &mut bamit) {
                            (Some(it), _) => it.next().is_none(),
                            (_, Some(it)) => it.next().is_none(),
                            _ => unreachable!(),
                        };
                        assert!(again, "{l2}: poisoned iterator yielded again");
                    }
                    drop((raw, bamit));
                    // The reader and its pool survive: a fresh, disarmed run is complete.
                    src.armed.store(false, Ordering::SeqCst);
                    let got: Vec<Vec<u8>> = reader
                        .raw_records()
                        .unwrap()
                        .map(|r| r.unwrap().into_vec())
                        .collect();
                    assert!(got == *want, "{l2}: reader unusable after the panic");
                };
                if on_pool {
                    pool.install(|| drive(&reader));
                } else {
                    drive(&reader);
                }
            });
        }
        Ok(())
    }

    // ----- StreamReader: panic inside an inflate job on the pool --------------------------------

    #[test]
    fn cycle8_stream_reader_inflate_job_panic_reaches_caller_without_abort_or_hang()
    -> io::Result<()> {
        use crate::stream_reader::test_hooks::arm_inflate_panic;

        let (bytes, want) = bam_bytes()?;
        let want = Arc::new(want);
        // (pool threads, k-th inflate_batch call that panics, consumption style)
        for (threads, k, style) in [
            (1usize, 0usize, 0u8),
            (2, 0, 1),
            (2, 2, 0),
            (3, 3, 2),
            (1, 1, 1),
        ] {
            let calls = Arc::new(AtomicUsize::new(0));
            let c2 = calls.clone();
            let pool = Arc::new(
                plain_pool(threads)
                    .start_handler(move |_| arm_inflate_panic(c2.clone(), k))
                    .build()
                    .unwrap(),
            );
            let bytes = bytes.clone();
            let want = want.clone();
            let label = format!("threads={threads} k={k} style={style}");
            let l2 = label.clone();
            watchdog(&label, move || {
                let build = |bytes: Vec<u8>| {
                    StreamReader::builder()
                        .thread_pool(pool.clone())
                        .batch_blocks(1)
                        .read_ahead_batches(3)
                        .build(Cursor::new(bytes))
                        .unwrap()
                };
                let mut sr = build(bytes.clone());
                let mut dst = Record::default();
                let mut raw = RawRecord::default();
                let res = catch_unwind(AssertUnwindSafe(|| match style {
                    0 => while sr.read_record(&mut dst).unwrap() != 0 {},
                    1 => while sr.read_raw_record(&mut raw).unwrap() != 0 {},
                    _ => sr.for_each_raw_record(|_, _| Ok(())).unwrap(),
                }));
                let payload = res.expect_err("the job panic must reach the caller");
                assert!(
                    panic_message(&*payload).contains("injected inflate_batch panic"),
                    "{l2}: unexpected payload {:?}",
                    panic_message(&*payload)
                );
                // The reader is finished: no hang, no further records.
                for _ in 0..3 {
                    assert!(
                        sr.read_record(&mut dst).unwrap() == 0,
                        "{l2}: yielded again"
                    );
                }
                sr.for_each_raw_record(|_, _| panic!("{l2}: record after poison"))
                    .unwrap();
                drop(sr);

                // The pool survives: later readers on it work (the hook fired exactly once).
                let mut sr = build(bytes);
                let mut got = Vec::new();
                while sr.read_raw_record(&mut raw).unwrap() != 0 {
                    got.push(raw.as_bytes().to_vec());
                }
                assert!(got == *want, "{l2}: pool unusable after the panic");
            });
        }
        Ok(())
    }

    // ----- StreamReader: panic inside the caller-side `Read` ------------------------------------

    /// `Read` that panics on the `k`-th `read` call after construction was finished. It gives at
    /// most 500 bytes per call, so that the reader needs that many calls.
    struct PanickingRead {
        inner: Cursor<Vec<u8>>,
        calls: Arc<AtomicUsize>,
        trigger: Arc<AtomicUsize>,
    }

    impl Read for PanickingRead {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            if self.calls.fetch_add(1, Ordering::SeqCst) == self.trigger.load(Ordering::SeqCst) {
                panic!("injected Read panic");
            }
            let n = buf.len().min(500);
            self.inner.read(&mut buf[..n])
        }
    }

    #[test]
    fn cycle8_stream_reader_read_panic_reaches_caller_and_poisons_reader() -> io::Result<()> {
        let (bytes, _) = bam_bytes()?;
        for (threads, k) in [(1usize, 0usize), (2, 3), (3, 6)] {
            let calls = Arc::new(AtomicUsize::new(0));
            let trigger = Arc::new(AtomicUsize::new(usize::MAX));
            let src = PanickingRead {
                inner: Cursor::new(bytes.clone()),
                calls: calls.clone(),
                trigger: trigger.clone(),
            };
            let pool = Arc::new(plain_pool(threads).build().unwrap());
            let label = format!("threads={threads} k={k}");
            let l2 = label.clone();
            watchdog(&label, move || {
                let mut sr = StreamReader::builder()
                    .thread_pool(pool)
                    .batch_blocks(1)
                    .read_ahead_batches(3)
                    .build(src)
                    .unwrap();
                trigger.store(calls.load(Ordering::SeqCst) + k, Ordering::SeqCst);
                let mut dst = Record::default();
                let res = catch_unwind(AssertUnwindSafe(|| {
                    while sr.read_record(&mut dst).unwrap() != 0 {}
                }));
                let payload = res.expect_err("the Read panic must reach the caller");
                assert!(
                    panic_message(&*payload).contains("injected Read panic"),
                    "{l2}: unexpected payload {:?}",
                    panic_message(&*payload)
                );
                // Poisoned: the half-read frame stream is never resumed (no garbage, no hang).
                for _ in 0..3 {
                    assert!(
                        sr.read_record(&mut dst).unwrap() == 0,
                        "{l2}: yielded again"
                    );
                }
            });
        }
        Ok(())
    }
}

// ---------------------------------------------------------------------------------------------
// Stage 1 building blocks: effective CIGAR (CG tag), htslib `bam_plp` admission (`max_depth`),
// leaf-invariance of index queries. Nothing here is wired into the pileup engines yet.
// ---------------------------------------------------------------------------------------------
mod admission_suite {
    use super::*;
    use crate::{
        admission::{Admission, Complete, Verdict},
        ext::{EffCigar, effective_cigar, effective_cigar_bytes, effective_ref_span},
        planner::{leaf_end, leaf_floor, query_index_fast},
    };
    use noodles_csi::binning_index::index::reference_sequence::index::{BinnedIndex, LinearIndex};

    /// Iteration scale: full counts in release, small in debug so the suite stays fast.
    fn scaled(release: usize, debug: usize) -> usize {
        if cfg!(debug_assertions) {
            debug
        } else {
            release
        }
    }

    /// Deterministic splitmix64.
    pub(super) struct Rng(u64);

    impl Rng {
        pub(super) fn new(seed: u64) -> Self {
            Self(seed)
        }
        fn next(&mut self) -> u64 {
            self.0 = self.0.wrapping_add(0x9E37_79B9_7F4A_7C15);
            let mut z = self.0;
            z = (z ^ (z >> 30)).wrapping_mul(0xBF58_476D_1CE4_E5B9);
            z = (z ^ (z >> 27)).wrapping_mul(0x94D0_49BB_1331_11EB);
            z ^ (z >> 31)
        }
        /// Uniform in `lo..=hi`.
        pub(super) fn range(&mut self, lo: u64, hi: u64) -> u64 {
            lo + self.next() % (hi - lo + 1)
        }
        pub(super) fn chance(&mut self, pct: u64) -> bool {
            self.next() % 100 < pct
        }
        pub(super) fn pick<T: Copy>(&mut self, xs: &[T]) -> T {
            xs[(self.next() % xs.len() as u64) as usize]
        }
    }

    // ------------------------------------------------------------------------------------------
    // effective_cigar / effective_ref_span
    // ------------------------------------------------------------------------------------------

    fn op(code: u32, len: u32) -> u32 {
        (len << 4) | code
    }

    const M: u32 = 0;
    const I: u32 = 1;
    const D: u32 = 2;
    const N: u32 = 3;
    const S: u32 = 4;
    const H: u32 = 5;
    const P: u32 = 6;
    const EQ: u32 = 7;
    const X: u32 = 8;

    /// Raw BAM record bytes (no `block_size`) with arbitrary stored CIGAR and aux bytes.
    fn raw_rec(tid: i32, pos: i32, flag: u16, cigar: &[u32], l_seq: i32, aux: &[u8]) -> Vec<u8> {
        let name = b"r\0";
        let mut v = Vec::new();
        v.extend(tid.to_le_bytes());
        v.extend(pos.to_le_bytes());
        v.push(name.len() as u8);
        v.push(30);
        v.extend(0u16.to_le_bytes());
        v.extend((cigar.len() as u16).to_le_bytes());
        v.extend(flag.to_le_bytes());
        v.extend(l_seq.to_le_bytes());
        v.extend((-1i32).to_le_bytes());
        v.extend((-1i32).to_le_bytes());
        v.extend(0i32.to_le_bytes());
        v.extend(name);
        for c in cigar {
            v.extend(c.to_le_bytes());
        }
        let l = l_seq.max(0) as usize;
        v.extend(vec![0x11u8; l.div_ceil(2)]);
        v.extend(vec![30u8; l]);
        v.extend(aux);
        v
    }

    /// `CG:B:<sub>` aux field holding `ops`.
    fn cg_aux(sub: u8, ops: &[u32]) -> Vec<u8> {
        let mut a = vec![b'C', b'G', b'B', sub];
        a.extend((ops.len() as u32).to_le_bytes());
        for o in ops {
            a.extend(o.to_le_bytes());
        }
        a
    }

    /// Fake stored CIGAR `[l_seq S, ref_span N]` as written by htslib for long CIGARs.
    fn fake(l_seq: u32, ref_span: u32) -> Vec<u32> {
        vec![op(S, l_seq), op(N, ref_span)]
    }

    fn ops_at(raw: &[u8], c: &EffCigar) -> Vec<u32> {
        raw[c.off..c.off + 4 * c.n_ops as usize]
            .as_chunks::<4>()
            .0
            .iter()
            .map(|b| u32::from_le_bytes(*b))
            .collect()
    }

    /// Reference implementation of `bam_cigar2rlen` independent of the bit-mask trick.
    fn ref_span_naive(ops: &[u32]) -> u64 {
        ops.iter()
            .filter(|&&o| matches!(o & 15, M | D | N | EQ | X))
            .map(|&o| u64::from(o >> 4))
            .sum()
    }

    #[test]
    #[allow(clippy::vec_init_then_push)]
    fn effective_cigar_detection_branches() {
        let l_seq = 8i32;
        let real = vec![op(S, 2), op(M, 4), op(I, 1), op(M, 1)];
        let stored_fake = fake(l_seq as u32, 5);
        let cg = cg_aux(b'I', &real);

        // (label, raw, expect from_cg)
        let mut cases: Vec<(&str, Vec<u8>, bool)> = Vec::new();
        cases.push((
            "positive CG:B,I",
            raw_rec(0, 100, 0, &stored_fake, l_seq, &cg),
            true,
        ));
        cases.push((
            "positive CG:B,i",
            raw_rec(0, 100, 0, &stored_fake, l_seq, &cg_aux(b'i', &real)),
            true,
        ));
        cases.push((
            "no aux at all",
            raw_rec(0, 100, 0, &stored_fake, l_seq, &[]),
            false,
        ));
        cases.push(("n_cigar == 0", raw_rec(0, 100, 0, &[], l_seq, &cg), false));
        cases.push((
            "first op not soft clip",
            raw_rec(0, 100, 0, &[op(M, l_seq as u32), op(N, 5)], l_seq, &cg),
            false,
        ));
        cases.push((
            "soft clip len != l_seq",
            raw_rec(0, 100, 0, &[op(S, l_seq as u32 - 1), op(N, 5)], l_seq, &cg),
            false,
        ));
        cases.push((
            "hard clip with l_seq len",
            raw_rec(0, 100, 0, &[op(H, l_seq as u32), op(N, 5)], l_seq, &cg),
            false,
        ));
        cases.push((
            "tid < 0",
            raw_rec(-1, 100, 0, &stored_fake, l_seq, &cg),
            false,
        ));
        cases.push((
            "pos < 0",
            raw_rec(0, -1, 0, &stored_fake, l_seq, &cg),
            false,
        ));
        cases.push((
            "tid 0 pos 0 is fine",
            raw_rec(0, 0, 0, &stored_fake, l_seq, &cg),
            true,
        ));
        cases.push((
            "flag unmapped does not matter (htslib does not check it)",
            raw_rec(0, 100, 4, &stored_fake, l_seq, &cg),
            true,
        ));
        cases.push((
            "CG is a Z string",
            raw_rec(0, 100, 0, &stored_fake, l_seq, b"CGZ4M\0"),
            false,
        ));
        cases.push((
            "CG is an int",
            raw_rec(
                0,
                100,
                0,
                &stored_fake,
                l_seq,
                &[b'C', b'G', b'I', 1, 0, 0, 0],
            ),
            false,
        ));
        for sub in *b"SsCcf" {
            let mut a = vec![b'C', b'G', b'B', sub];
            let w = if matches!(sub, b'S' | b's') {
                2
            } else if matches!(sub, b'f') {
                4
            } else {
                1
            };
            a.extend(4u32.to_le_bytes());
            a.extend(vec![0u8; 4 * w]);
            cases.push((
                "CG array subtype not I/i",
                raw_rec(0, 100, 0, &stored_fake, l_seq, &a),
                false,
            ));
        }
        cases.push((
            "CG array shorter than n_cigar",
            raw_rec(0, 100, 0, &stored_fake, l_seq, &cg_aux(b'I', &[op(M, 8)])),
            false,
        ));
        cases.push((
            "CG array len == n_cigar",
            raw_rec(
                0,
                100,
                0,
                &stored_fake,
                l_seq,
                &cg_aux(b'I', &[op(S, 8), op(M, 3)]),
            ),
            true,
        ));
        cases.push((
            "CG array empty",
            raw_rec(0, 100, 0, &stored_fake, l_seq, &cg_aux(b'I', &[])),
            false,
        ));
        cases.push((
            "other tags before CG",
            raw_rec(
                0,
                100,
                0,
                &stored_fake,
                l_seq,
                &[
                    b"NMC\x03".as_slice(),
                    b"XAZhello\0",
                    b"XBBs\x02\0\0\0\x01\0\x02\0",
                    b"XCf\0\0\x80\x3f",
                    &cg,
                ]
                .concat(),
            ),
            true,
        ));
        cases.push((
            "first of two CG tags wins (htslib bam_aux_get)",
            raw_rec(
                0,
                100,
                0,
                &stored_fake,
                l_seq,
                &[cg.clone(), cg_aux(b'I', &[op(S, 8), op(M, 9)])].concat(),
            ),
            true,
        ));
        cases.push((
            "first CG is not B,I, second is: first wins -> stored",
            raw_rec(
                0,
                100,
                0,
                &stored_fake,
                l_seq,
                &[b"CGC\x01".to_vec(), cg.clone()].concat(),
            ),
            false,
        ));
        cases.push((
            "n_cigar == 1 with CG (htslib handles any n_cigar >= 1)",
            raw_rec(0, 100, 0, &[op(S, 8)], l_seq, &cg),
            true,
        ));
        cases.push((
            "n_cigar == 3 with CG",
            raw_rec(0, 100, 0, &[op(S, 8), op(N, 1), op(N, 2)], l_seq, &cg),
            true,
        ));
        cases.push((
            "l_seq == 0, zero-length soft clip",
            raw_rec(0, 100, 0, &[op(S, 0), op(N, 5)], 0, &cg),
            true,
        ));

        for (label, raw, expect_cg) in &cases {
            let c = effective_cigar(raw).unwrap_or_else(|e| panic!("{label}: {e}"));
            assert_eq!(c.from_cg, *expect_cg, "{label}");
            if c.from_cg {
                assert_eq!(c.n_ops as usize * 4 + c.off, c.off + 4 * c.n_ops as usize);
                assert!(c.off + 4 * c.n_ops as usize <= raw.len(), "{label} oob");
            } else {
                assert_eq!(c.off, 32 + 2, "{label}: stored CIGAR starts after the name");
                assert_eq!(
                    c.n_ops,
                    u32::from(u16::from_le_bytes([raw[12], raw[13]])),
                    "{label}"
                );
            }
            let bytes = effective_cigar_bytes(raw).unwrap();
            assert_eq!(bytes.len(), 4 * c.n_ops as usize, "{label}");
            assert_eq!(
                effective_ref_span(raw).unwrap(),
                ref_span_naive(&ops_at(raw, &c)),
                "{label}"
            );
        }

        // The resolved ops are exactly the CG payload.
        let raw = raw_rec(0, 100, 0, &stored_fake, l_seq, &cg);
        let c = effective_cigar(&raw).unwrap();
        assert_eq!(ops_at(&raw, &c), real);
        assert_eq!(effective_ref_span(&raw).unwrap(), 4 + 1);
    }

    #[test]
    fn effective_cigar_more_than_65535_ops_and_span_sums() {
        // 70,000 ops cannot live in the u16 n_cigar_op field: this is the CG use case.
        let l_seq = 70_000u32;
        let mut ops = Vec::with_capacity(70_000);
        let mut expect = 0u64;
        for i in 0..70_000u32 {
            let code = [M, I, D, N, S, EQ, X, H, P][(i % 9) as usize];
            let len = 1 + (i % 1000);
            ops.push(op(code, len));
            if matches!(code, M | D | N | EQ | X) {
                expect += u64::from(len);
            }
        }
        for sub in *b"Ii" {
            let raw = raw_rec(
                2,
                12_345,
                0,
                &fake(l_seq, 77),
                l_seq as i32,
                &[b"NMC\x01".to_vec(), cg_aux(sub, &ops)].concat(),
            );
            let c = effective_cigar(&raw).unwrap();
            assert!(c.from_cg);
            assert_eq!(c.n_ops, 70_000);
            assert_eq!(ops_at(&raw, &c), ops);
            assert_eq!(effective_ref_span(&raw).unwrap(), expect);
        }
        // Without CG the fake stored CIGAR would claim a span of only 77.
        let raw = raw_rec(2, 12_345, 0, &fake(l_seq, 77), l_seq as i32, &[]);
        assert_eq!(effective_ref_span(&raw).unwrap(), 77);
        // Op codes above 8 contribute nothing (bam_cigar_type == 0), like htslib.
        let raw = raw_rec(0, 0, 0, &[op(9, 5), op(15, 7), op(M, 3)], 0, &[]);
        assert_eq!(effective_ref_span(&raw).unwrap(), 3);
        // Zero span is reported as zero (not clamped to 1 like bam_endpos).
        let raw = raw_rec(0, 0, 0, &[op(S, 5), op(I, 5)], 0, &[]);
        assert_eq!(effective_ref_span(&raw).unwrap(), 0);
    }

    #[test]
    fn effective_cigar_malformed_inputs_error_without_panic() {
        let l_seq = 8i32;
        let stored = fake(l_seq as u32, 5);
        let real = [op(S, 2), op(M, 6)];
        let cg = cg_aux(b'I', &real);

        // Record structure.
        assert!(effective_cigar(&[]).is_err());
        assert!(effective_cigar(&[0u8; 31]).is_err());
        let good = raw_rec(0, 100, 0, &stored, l_seq, &cg);
        // Stored CIGAR / seq / qual running past the record.
        assert!(effective_cigar(&good[..34 + 4]).is_err());
        assert!(effective_cigar(&good[..34 + 8 + 4]).is_err());
        let mut neg = good.clone();
        neg[16..20].copy_from_slice(&(-1i32).to_le_bytes());
        assert!(effective_cigar(&neg).is_err());
        // Easy cases never look at the aux block: a corrupt aux is irrelevant without a candidate.
        let junk_aux = raw_rec(0, 100, 0, &[op(M, 8)], l_seq, b"\xff\xff\xff\xff\xff");
        assert!(!effective_cigar(&junk_aux).unwrap().from_cg);
        let junk_aux = raw_rec(-1, 100, 0, &stored, l_seq, b"\xff\xff\xff\xff\xff");
        assert!(!effective_cigar(&junk_aux).unwrap().from_cg);

        // Corrupt aux *before* any CG tag is an error (htslib: bam_aux_get -> -1).
        for bad in [
            b"XX".as_slice(),            // truncated tag header
            b"XXZunterminated",          // unterminated Z
            b"XXQ\x01\x02\x03",          // unknown type
            b"XXB\x7f\x01\0\0\0\0",      // bad array subtype
            b"XXBc\xff\xff\xff\x7f\x00", // array count past the end
            b"XXI\x01\x02",              // truncated int
            b"XXBI\x02\0\0\0\x01\0\0\0", // array payload truncated
        ] {
            let raw = raw_rec(0, 100, 0, &stored, l_seq, &[bad, &cg].concat());
            assert!(effective_cigar(&raw).is_err(), "{bad:?}");
            let raw = raw_rec(0, 100, 0, &stored, l_seq, bad);
            assert!(effective_cigar(&raw).is_err(), "{bad:?} alone");
        }
        // CG found first: garbage after it is never inspected (same as htslib).
        let raw = raw_rec(
            0,
            100,
            0,
            &stored,
            l_seq,
            &[cg.clone(), b"\xff\xfe".to_vec()].concat(),
        );
        assert!(effective_cigar(&raw).unwrap().from_cg);

        // CG payload not fully present: error (htslib would read out of bounds).
        let mut short = cg.clone();
        short.truncate(short.len() - 3);
        let raw = raw_rec(0, 100, 0, &stored, l_seq, &short);
        assert!(effective_cigar(&raw).is_err());
        // CG count claiming >= 2^29 entries, but only a few present.
        let mut huge = vec![b'C', b'G', b'B', b'I'];
        huge.extend((1u32 << 29).to_le_bytes());
        huge.extend(real[0].to_le_bytes());
        let raw = raw_rec(0, 100, 0, &stored, l_seq, &huge);
        assert!(effective_cigar(&raw).is_err());

        // Exhaustive truncation + random mutation: never panics, results always in bounds.
        let full = raw_rec(
            3,
            7,
            0,
            &stored,
            l_seq,
            &[b"NMC\x01".to_vec(), b"XAZab\0".to_vec(), cg.clone()].concat(),
        );
        let check = |raw: &[u8]| {
            if let Ok(c) = effective_cigar(raw) {
                assert!(c.off + 4 * c.n_ops as usize <= raw.len());
                let _ = effective_ref_span(raw);
            } else {
                assert!(effective_ref_span(raw).is_err());
            }
        };
        for len in 0..=full.len() {
            check(&full[..len]);
        }
        let mut rng = Rng::new(0xC16_A12);
        for _ in 0..scaled(60_000, 20_000) {
            let mut m = full.clone();
            for _ in 0..rng.range(1, 4) {
                let i = rng.range(0, m.len() as u64 - 1) as usize;
                m[i] = rng.next() as u8;
            }
            let cut = rng.range(m.len() as u64 - 6, m.len() as u64) as usize;
            check(&m[..cut]);
        }
    }

    #[test]
    fn effective_cigar_agrees_with_noodles_bam_record_cigar() -> io::Result<()> {
        let l_seq = 10i32;
        let real = [op(S, 3), op(M, 4), op(D, 2), op(M, 3)];
        let bytes_of = |raw: &[u8]| -> io::Result<Vec<u8>> {
            let rec = RawRecord::from_raw_bytes(raw)?.to_bam_record()?;
            Ok(rec.cigar().as_bytes().to_vec())
        };

        // Canonical htslib/BAM-spec layout (`[l_seq S, ref_span N]` + CG:B,I): both resolve CG.
        for (sub, tid, pos) in [(b'I', 0, 0), (b'i', 1, 5), (b'I', 7, 1 << 20)] {
            let aux = [b"NMC\x01".to_vec(), cg_aux(sub, &real)].concat();
            let raw = raw_rec(tid, pos, 0, &fake(l_seq as u32, 9), l_seq, &aux);
            let c = effective_cigar(&raw)?;
            assert!(c.from_cg);
            assert_eq!(effective_cigar_bytes(&raw)?, bytes_of(&raw)?.as_slice());
            assert_eq!(effective_ref_span(&raw)?, 9);
            let rec = RawRecord::from_raw_bytes(&raw)?;
            assert_eq!(
                rec.alignment_span_fast()?,
                Some(effective_ref_span(&raw)? as usize)
            );
        }

        // Plain stored CIGARs: identical.
        for stored in [
            vec![],
            vec![op(M, 10)],
            vec![op(M, 4), op(I, 1), op(M, 5)],
            vec![op(S, 10), op(M, 5)], // soft clip of l_seq but no CG tag
            vec![op(S, 10), op(N, 5)],
        ] {
            let raw = raw_rec(0, 5, 0, &stored, l_seq, &[]);
            assert_eq!(effective_cigar_bytes(&raw)?, bytes_of(&raw)?.as_slice());
        }

        // Documented divergences: noodles' `RecordRef::cigar` only resolves CG for exactly
        // `[l_seq S, N]` and does not look at tid/pos nor at the CG subtype. htslib
        // (`bam_tag2cigar`), which the pileup must reproduce, is a superset for n_cigar != 2 and
        // stricter for tid/pos < 0 and for subtypes other than I/i. We follow htslib.
        let aux = cg_aux(b'I', &real);
        let one = raw_rec(0, 5, 0, &[op(S, 10)], l_seq, &aux);
        assert!(effective_cigar(&one)?.from_cg);
        assert_eq!(bytes_of(&one)?, op(S, 10).to_le_bytes());
        let three = raw_rec(0, 5, 0, &[op(S, 10), op(N, 1), op(N, 1)], l_seq, &aux);
        assert!(effective_cigar(&three)?.from_cg);
        assert_eq!(bytes_of(&three)?.len(), 12);
        let unplaced = raw_rec(-1, -1, 4, &fake(l_seq as u32, 9), l_seq, &aux);
        assert!(!effective_cigar(&unplaced)?.from_cg);
        assert_eq!(
            bytes_of(&unplaced)?.len(),
            16,
            "noodles resolves CG for unplaced reads"
        );
        let sub_s = raw_rec(
            0,
            5,
            0,
            &fake(l_seq as u32, 9),
            l_seq,
            &[b'C', b'G', b'B', b'S', 2, 0, 0, 0, 0x10, 0, 0x20, 0],
        );
        assert!(!effective_cigar(&sub_s)?.from_cg);
        Ok(())
    }

    // ------------------------------------------------------------------------------------------
    // HtsPlpSim: literal port of htslib's `bam_plp` iterator (sam.c, htslib 1.2x) used as oracle.
    // ------------------------------------------------------------------------------------------

    /// Synthetic read: `(id, tid, pos, flag, cigar ops (code, len))`. The CIGAR is the
    /// *effective* one (CG already resolved).
    #[derive(Clone, Debug)]
    pub(super) struct SimRead {
        pub(super) id: u32,
        pub(super) tid: i32,
        pub(super) pos: i64,
        pub(super) flag: u16,
        pub(super) cigar: Vec<(u8, u32)>,
    }

    impl SimRead {
        /// Port of `bam_cigar2rlen` (sam.c L665): `bam_cigar_type(op) & 2`.
        pub(super) fn rlen(&self) -> i64 {
            self.cigar
                .iter()
                .filter(|(c, _)| matches!(*c, 0 | 2 | 3 | 7 | 8))
                .map(|&(_, l)| i64::from(l))
                .sum()
        }
        /// Mapped, placed, i.e. what `bam_plp_push` does not skip.
        pub(super) fn mapped(&self) -> bool {
            self.tid >= 0 && self.flag & 4 == 0
        }
    }

    const NIL: usize = usize::MAX;

    /// `lbnode_t` (sam.c L5338): only the fields that influence list structure.
    #[derive(Clone, Copy, Default)]
    struct LbNode {
        tid: i32, // b.core.tid (stale after reuse, like htslib's recycled nodes)
        id: u32,
        beg: i64,
        end: i64,
        next: usize,
    }

    /// `bam_plp_s` + `mempool_t`.
    struct HtsPlpSim {
        // mempool: calloc'ed nodes are appended to `nodes`; `pool` is the LIFO free stack (`buf`).
        nodes: Vec<LbNode>,
        pool: Vec<usize>,
        cnt: i64,
        head: usize,
        tail: usize,
        tid: i32,
        max_tid: i32,
        pos: i64,
        max_pos: i64,
        is_eof: bool,
        error: bool,
        maxcnt: i64,
        /// `iter->plp`, ids of the reads of the last emitted column.
        plp: Vec<u32>,
        /// ids of reads appended to the list (i.e. kept), in push order.
        kept: Vec<u32>,
    }

    impl HtsPlpSim {
        /// `mp_alloc` (L5367).
        fn mp_alloc(&mut self) -> usize {
            self.cnt += 1;
            if let Some(p) = self.pool.pop() {
                p
            } else {
                self.nodes.push(LbNode {
                    next: NIL,
                    ..LbNode::default()
                });
                self.nodes.len() - 1
            }
        }

        /// `mp_free` (L5373).
        fn mp_free(&mut self, p: usize) {
            self.cnt -= 1;
            self.nodes[p].next = NIL;
            self.pool.push(p);
        }

        /// `bam_plp_init` (L5647) + `bam_plp_set_maxcnt` (L6175). `calloc` zeroes tid/pos.
        fn new(maxcnt: i64) -> Self {
            let mut s = Self {
                nodes: Vec::new(),
                pool: Vec::new(),
                cnt: 0,
                head: NIL,
                tail: NIL,
                tid: 0,
                max_tid: -1,
                pos: 0,
                max_pos: -1,
                is_eof: false,
                error: false,
                maxcnt,
                plp: Vec::new(),
                kept: Vec::new(),
            };
            let n = s.mp_alloc();
            s.head = n;
            s.tail = n;
            s
        }

        /// `bam_plp_push` (L6063). `Err(())` mirrors a `-1` return.
        fn push(&mut self, b: Option<&SimRead>) -> Result<(), ()> {
            if self.error {
                return Err(());
            }
            if let Some(b) = b {
                if b.tid < 0 {
                    return Ok(()); // L6066
                }
                if b.flag & 4 != 0 {
                    return Ok(()); // L6068 BAM_FUNMAP
                }
                // L6070: the maxcnt check.
                if self.tid == b.tid && self.pos == b.pos && self.cnt > self.maxcnt {
                    return Ok(());
                }
                // L6074-6081: bam_copy1 into the tail node (even if it is not appended below).
                let tail = self.tail;
                self.nodes[tail].id = b.id;
                self.nodes[tail].tid = b.tid;
                self.nodes[tail].beg = b.pos;
                self.nodes[tail].end = b.pos + b.rlen();
                if b.tid < self.max_tid {
                    self.error = true; // L6082
                    return Err(());
                }
                if b.tid == self.max_tid && self.nodes[tail].beg < self.max_pos {
                    self.error = true; // L6087
                    return Err(());
                }
                self.max_tid = b.tid; // L6092
                self.max_pos = self.nodes[tail].beg;
                // L6093: append only if end > iter->pos (or a later tid).
                if self.nodes[tail].end > self.pos || self.nodes[tail].tid > self.tid {
                    let next = self.mp_alloc();
                    self.kept.push(b.id);
                    self.nodes[tail].next = next;
                    self.tail = next;
                }
            } else {
                self.is_eof = true; // L6114
            }
            Ok(())
        }

        /// `bam_plp64_next` (L5993). Emitted ids are left in `self.plp`.
        fn next(&mut self) -> Option<(i32, i64)> {
            if self.error {
                return None;
            }
            if self.is_eof && self.head == self.tail {
                return None; // L5997
            }
            // L5998
            while self.is_eof
                || self.max_tid > self.tid
                || (self.max_tid == self.tid && self.max_pos > self.pos)
            {
                self.plp.clear();
                // L6001-6025: walk the list through a "pointer to pointer".
                let mut prev = NIL;
                let mut cur = self.head;
                while cur != self.tail {
                    let p = cur;
                    let n = self.nodes[p];
                    if n.tid < self.tid || (n.tid == self.tid && n.end <= self.pos) {
                        // L6006: then remove
                        if prev == NIL {
                            self.head = n.next;
                        } else {
                            self.nodes[prev].next = n.next;
                        }
                        self.mp_free(p);
                        cur = n.next;
                    } else {
                        if n.tid == self.tid && n.beg <= self.pos {
                            self.plp.push(n.id); // L6016: add to pileup
                        }
                        prev = p;
                        cur = n.next;
                    }
                }
                let (out_tid, out_pos) = (self.tid, self.pos); // L6024
                // L6026: update iter->tid and iter->pos
                if self.head != self.tail && self.tid > self.nodes[self.head].tid {
                    self.error = true; // "Unsorted input. Pileup aborts"
                    return None;
                }
                let h = self.nodes[self.head];
                if self.tid < h.tid {
                    self.tid = h.tid;
                    self.pos = h.beg;
                } else if self.pos < h.beg {
                    self.pos = h.beg;
                } else {
                    self.pos += 1;
                }
                if !self.plp.is_empty() {
                    return Some((out_tid, out_pos)); // L6041
                }
                if self.is_eof && self.head == self.tail {
                    break; // L6042
                }
            }
            None
        }

        /// `bam_plp64_auto` (L6119): pull the next column, feeding reads on demand.
        fn auto(&mut self, src: &mut std::slice::Iter<'_, SimRead>) -> Option<(i32, i64)> {
            if self.error {
                return None;
            }
            if let Some(c) = self.next() {
                return Some(c);
            }
            if self.is_eof {
                return None;
            }
            for r in src {
                if self.push(Some(r)).is_err() {
                    return None;
                }
                if let Some(c) = self.next() {
                    return Some(c);
                }
            }
            if self.push(None).is_err() {
                return None;
            }
            self.next()
        }
    }

    /// Maximal run of consecutive columns with the same read ids.
    #[derive(Clone, Debug, Eq, PartialEq)]
    struct Run {
        tid: i32,
        start: u64,
        end: u64, // exclusive
        ids: Vec<u32>,
    }

    fn push_run(runs: &mut Vec<Run>, tid: i32, pos: u64, len: u64, ids: &[u32]) {
        if let Some(l) = runs.last_mut()
            && l.tid == tid
            && l.end == pos
            && l.ids == ids
        {
            l.end += len;
            return;
        }
        runs.push(Run {
            tid,
            start: pos,
            end: pos + len,
            ids: ids.to_vec(),
        });
    }

    pub(super) struct SimOut {
        runs: Vec<Run>,
        pub(super) kept: Vec<u32>,
        pub(super) errored: bool,
    }

    /// Drives the simulator like `bam_plp_auto`. Columns (non-empty only, as htslib returns them)
    /// are run-length merged on the fly; `columns_of` below expands them for tiny unit tests.
    pub(super) fn run_sim(reads: &[SimRead], maxcnt: usize) -> SimOut {
        let mut sim = HtsPlpSim::new(maxcnt.min(i32::MAX as usize) as i64);
        let mut it = reads.iter();
        let mut runs = Vec::new();
        while let Some((tid, pos)) = sim.auto(&mut it) {
            push_run(&mut runs, tid, pos as u64, 1, &sim.plp);
        }
        SimOut {
            runs,
            kept: sim.kept,
            errored: sim.error,
        }
    }

    fn columns_of(runs: &[Run]) -> Vec<(i32, u64, Vec<u32>)> {
        runs.iter()
            .flat_map(|r| (r.start..r.end).map(move |p| (r.tid, p, r.ids.clone())))
            .collect()
    }

    // ------------------------------------------------------------------------------------------
    // Column derivation from admission verdicts
    // ------------------------------------------------------------------------------------------

    #[derive(Clone, Copy, Debug)]
    struct KeptRead {
        id: u32,
        start: u64,
        end: u64,
    }

    /// Runs of columns of the kept reads of one contig (file order, start-sorted).
    fn runs_from_kept(tid: i32, kept: &[KeptRead], runs: &mut Vec<Run>) {
        let spanning: Vec<KeptRead> = kept.iter().copied().filter(|k| k.end > k.start).collect();
        let mut bounds: Vec<u64> = spanning.iter().flat_map(|k| [k.start, k.end]).collect();
        bounds.sort_unstable();
        bounds.dedup();
        let mut active: Vec<KeptRead> = Vec::new();
        let mut next = 0;
        for w in bounds.windows(2) {
            let b = w[0];
            active.retain(|a| a.end > b);
            while next < spanning.len() && spanning[next].start <= b {
                active.push(spanning[next]);
                next += 1;
            }
            if active.is_empty() {
                continue;
            }
            let ids: Vec<u32> = active.iter().map(|a| a.id).collect();
            push_run(runs, tid, b, w[1] - b, &ids);
        }
    }

    struct AdmissionOut {
        runs: Vec<Run>,
        kept: Vec<u32>,
        unknown: usize,
    }

    /// Feeds every contig of a (sorted) stream to `Admission` from its first record.
    fn run_admission_full(reads: &[SimRead], maxcnt: usize) -> AdmissionOut {
        let mut adm = Admission::new(maxcnt);
        let mut out = AdmissionOut {
            runs: Vec::new(),
            kept: Vec::new(),
            unknown: 0,
        };
        let mut cur_tid = -1;
        let mut kept: Vec<KeptRead> = Vec::new();
        for r in reads.iter().filter(|r| r.mapped()) {
            if r.tid != cur_tid {
                runs_from_kept(cur_tid, &kept, &mut out.runs);
                kept.clear();
                cur_tid = r.tid;
                adm.begin_contig(r.tid as usize, Complete::All);
            }
            let (s, e) = (r.pos as u64, (r.pos + r.rlen()) as u64);
            match adm.admit(s, e) {
                Verdict::Keep => {
                    out.kept.push(r.id);
                    kept.push(KeptRead {
                        id: r.id,
                        start: s,
                        end: e,
                    });
                }
                Verdict::Drop | Verdict::NotKept => {}
                Verdict::Unknown => out.unknown += 1,
            }
        }
        runs_from_kept(cur_tid, &kept, &mut out.runs);
        out
    }

    // ------------------------------------------------------------------------------------------
    // Generators
    // ------------------------------------------------------------------------------------------

    #[derive(Clone, Copy, Debug, Eq, PartialEq)]
    pub(super) enum Class {
        Shallow,
        PileNearMaxcnt,
        DeepSaturated,
        ZeroSpanHeavy,
        LongMixed,
        BigN,
        MaxcntZero,
        Unlimited,
    }

    const CLASSES: [Class; 8] = [
        Class::Shallow,
        Class::PileNearMaxcnt,
        Class::DeepSaturated,
        Class::ZeroSpanHeavy,
        Class::LongMixed,
        Class::BigN,
        Class::MaxcntZero,
        Class::Unlimited,
    ];

    impl Class {
        fn maxcnt(self, rng: &mut Rng) -> usize {
            match self {
                Class::Shallow => rng.pick(&[8000, 8000, 8000, 50]),
                Class::PileNearMaxcnt => rng.pick(&[2, 3, 7, 8]),
                Class::DeepSaturated => rng.pick(&[1, 2, 3]),
                Class::ZeroSpanHeavy => rng.pick(&[0, 1, 2, 3, 7, 8000]),
                Class::LongMixed => rng.pick(&[3, 7, 8, 50, 8000]),
                Class::BigN => rng.pick(&[1, 3, 8, 8000]),
                Class::MaxcntZero => 0,
                Class::Unlimited => usize::MAX,
            }
        }
    }

    fn gen_cigar(rng: &mut Rng, class: Class, bign_left: &mut u32) -> Vec<(u8, u32)> {
        let (w_zero, w_long, w_deep) = match class {
            Class::ZeroSpanHeavy | Class::MaxcntZero => (45, 5, 5),
            Class::LongMixed => (5, 35, 5),
            Class::DeepSaturated => (5, 0, 5),
            _ => (8, 4, 6),
        };
        let r = rng.range(0, 99);
        if class == Class::BigN && *bign_left > 0 && rng.chance(8) {
            *bign_left -= 1;
            return vec![(0, 10), (3, 100_000), (0, 10)];
        }
        if r < w_zero {
            return match rng.range(0, 3) {
                0 => vec![],
                1 => vec![(4, 10)],
                2 => vec![(4, 5), (1, 5)],
                _ => vec![(5, 7), (1, 3)],
            };
        }
        if r < w_zero + w_long {
            return vec![(0, rng.range(100, 3000) as u32)];
        }
        if r < w_zero + w_long + w_deep {
            return vec![
                (0, rng.range(1, 20) as u32),
                (2, rng.range(1, 9) as u32),
                (0, rng.range(1, 20) as u32),
            ];
        }
        match rng.range(0, 5) {
            0 => vec![(7, rng.range(1, 15) as u32), (8, rng.range(1, 5) as u32)],
            1 => vec![
                (4, 3),
                (0, rng.range(1, 40) as u32),
                (1, 2),
                (0, rng.range(1, 10) as u32),
                (4, 2),
            ],
            2 => vec![
                (0, rng.range(1, 6) as u32),
                (3, rng.range(1, 300) as u32),
                (0, 5),
            ],
            _ => vec![(0, rng.range(1, 60) as u32)],
        }
    }

    /// One contig: start-sorted reads (ids unassigned), including placed-unmapped reads.
    fn gen_contig(rng: &mut Rng, class: Class, tid: i32, start_at_zero: bool) -> Vec<SimRead> {
        let mut reads = Vec::new();
        let groups = match class {
            Class::BigN => rng.range(1, 12),
            Class::Shallow => rng.range(1, 40),
            _ => rng.range(1, 30),
        };
        let mut pos: i64 = if start_at_zero {
            0
        } else {
            rng.range(1, 40) as i64
        };
        let mut bign_left = 1u32;
        for _ in 0..groups {
            let pile = match class {
                Class::DeepSaturated | Class::PileNearMaxcnt => {
                    if rng.chance(55) {
                        rng.range(2, 16)
                    } else {
                        1
                    }
                }
                Class::Shallow => {
                    if rng.chance(15) {
                        rng.range(2, 5)
                    } else {
                        1
                    }
                }
                _ => {
                    if rng.chance(30) {
                        rng.range(2, 12)
                    } else {
                        1
                    }
                }
            };
            for _ in 0..pile {
                let flag = if rng.chance(8) {
                    4
                } else {
                    rng.pick(&[0u16, 0, 0, 16, 1024])
                };
                reads.push(SimRead {
                    id: 0,
                    tid,
                    pos,
                    flag,
                    cigar: gen_cigar(rng, class, &mut bign_left),
                });
            }
            pos += match rng.range(0, 99) {
                0..=49 => 1,
                50..=79 => rng.range(2, 10) as i64,
                80..=94 => rng.range(11, 200) as i64,
                _ => rng.range(2000, 3000) as i64,
            };
        }
        reads
    }

    /// Several contigs (skipping tids), placed-unmapped and unplaced reads, ids assigned.
    pub(super) fn gen_stream(rng: &mut Rng) -> (Vec<SimRead>, usize, Class) {
        let class = rng.pick(&CLASSES);
        let maxcnt = if rng.chance(25) {
            rng.pick(&[0usize, 1, 2, 3, 7, 8000, usize::MAX])
        } else {
            class.maxcnt(rng)
        };
        let mut reads = Vec::new();
        let mut tid = rng.pick(&[0, 0, 0, 1, 4]);
        for _ in 0..rng.range(1, 3) {
            let zero = rng.chance(45);
            reads.extend(gen_contig(rng, class, tid, zero));
            tid += rng.range(1, 3) as i32;
        }
        for _ in 0..rng.range(0, 2) {
            reads.push(SimRead {
                id: 0,
                tid: -1,
                pos: -1,
                flag: 4,
                cigar: vec![],
            });
        }
        for (i, r) in reads.iter_mut().enumerate() {
            r.id = i as u32;
        }
        (reads, maxcnt, class)
    }

    fn kind_code(k: Kind) -> u8 {
        match k {
            Kind::Match => 0,
            Kind::Insertion => 1,
            Kind::Deletion => 2,
            Kind::Skip => 3,
            Kind::SoftClip => 4,
            Kind::HardClip => 5,
            Kind::Pad => 6,
            Kind::SequenceMatch => 7,
            Kind::SequenceMismatch => 8,
        }
    }

    /// `SimRead` of a decoded record (`id` = index into the slice). Unplaced records get `tid -1`.
    pub(super) fn sim_read_of(id: usize, rec: &RecordBuf) -> SimRead {
        let placed = rec.reference_sequence_id().zip(rec.alignment_start());
        SimRead {
            id: id as u32,
            tid: placed.map_or(-1, |(t, _)| t as i32),
            pos: placed.map_or(-1, |(_, p)| p.get() as i64 - 1),
            flag: rec.flags().bits(),
            cigar: rec
                .cigar()
                .as_ref()
                .iter()
                .map(|op| (kind_code(op.kind()), op.len() as u32))
                .collect(),
        }
    }

    /// Which of `records` (coordinate-sorted, already filtered, possibly several contigs) an
    /// `htslib` `bam_plp` iterator with `maxcnt` keeps.
    pub(super) fn htslib_kept_flags(records: &[RecordBuf], maxcnt: usize) -> Vec<bool> {
        let all: Vec<usize> = (0..records.len()).collect();
        htslib_kept_of(records, &all, maxcnt)
    }

    /// Like [`htslib_kept_flags`] for the subset `idxs` of `records` (ascending file order); the
    /// result has one flag per record of `records`, `false` outside `idxs`.
    pub(super) fn htslib_kept_of(
        records: &[RecordBuf],
        idxs: &[usize],
        maxcnt: usize,
    ) -> Vec<bool> {
        let reads: Vec<SimRead> = idxs.iter().map(|&i| sim_read_of(i, &records[i])).collect();
        let out = run_sim(&reads, maxcnt);
        assert!(!out.errored, "HtsPlpSim: unsorted oracle input");
        let mut kept = vec![false; records.len()];
        for id in out.kept {
            kept[id as usize] = true;
        }
        kept
    }

    // ------------------------------------------------------------------------------------------
    // Port sanity checks
    // ------------------------------------------------------------------------------------------

    fn rd(id: u32, tid: i32, pos: i64, len: u32) -> SimRead {
        SimRead {
            id,
            tid,
            pos,
            flag: 0,
            cigar: vec![(0, len)],
        }
    }

    #[test]
    fn hts_plp_sim_basic_columns_and_maxcnt() {
        // Two reads overlapping on 2 columns: classic pileup.
        let reads = vec![rd(0, 0, 10, 4), rd(1, 0, 12, 4)];
        let out = run_sim(&reads, 8000);
        assert_eq!(out.kept, vec![0, 1]);
        let cols = columns_of(&out.runs);
        let got: Vec<(u64, Vec<u32>)> = cols.iter().map(|c| (c.1, c.2.clone())).collect();
        assert_eq!(
            got,
            vec![
                (10, vec![0]),
                (11, vec![0]),
                (12, vec![0, 1]),
                (13, vec![0, 1]),
                (14, vec![1]),
                (15, vec![1]),
            ]
        );

        // maxcnt 2: R1 at 5 (kept), then #kept with end >= 5 is 1 < 2 keep, then 2 >= 2 drop.
        let reads: Vec<SimRead> = (0..5).map(|i| rd(i, 0, 5, 3)).collect();
        let out = run_sim(&reads, 2);
        assert_eq!(out.kept, vec![0, 1]);
        // R1 is always kept even with maxcnt 0 (when not at chr0:0) ...
        let reads: Vec<SimRead> = (0..3).map(|i| rd(i, 0, 5, 3)).collect();
        assert_eq!(run_sim(&reads, 0).kept, vec![0]);
        // ... but at tid 0 / pos 0 the calloc'ed iterator state makes R1 a checked read.
        let reads: Vec<SimRead> = (0..3).map(|i| rd(i, 0, 0, 3)).collect();
        assert!(run_sim(&reads, 0).kept.is_empty());
        let reads: Vec<SimRead> = (0..3).map(|i| rd(i, 1, 0, 3)).collect();
        assert_eq!(run_sim(&reads, 0).kept, vec![0]);
        // A read whose last base is P-1 still counts at P (end0 == P).
        let reads = vec![rd(0, 0, 5, 5), rd(1, 0, 10, 1), rd(2, 0, 10, 1)];
        assert_eq!(run_sim(&reads, 1).kept, vec![0, 1]);
        // ... but one ending at P-1 (last base P-2) is gone.
        let reads = vec![rd(0, 0, 5, 4), rd(1, 0, 10, 1), rd(2, 0, 10, 1)];
        assert_eq!(run_sim(&reads, 1).kept, vec![0, 1]);
        // Zero-span non-R1 read: passes the check but is not appended.
        let mut z = rd(1, 0, 5, 3);
        z.cigar = vec![(4, 3)];
        let reads = vec![rd(0, 0, 5, 3), z.clone(), rd(2, 0, 5, 3)];
        assert_eq!(run_sim(&reads, 8000).kept, vec![0, 2]);
        // Zero-span R1 is kept.
        let mut z0 = z.clone();
        z0.id = 0;
        let reads = vec![z0, rd(1, 0, 5, 3)];
        assert_eq!(run_sim(&reads, 8000).kept, vec![0, 1]);
        // Unmapped and tid<0 reads are skipped.
        let mut u = rd(0, 0, 5, 3);
        u.flag = 4;
        let mut t = rd(1, -1, -1, 3);
        t.flag = 4;
        assert!(run_sim(&[u, t], 8000).kept.is_empty());
    }

    // ------------------------------------------------------------------------------------------
    // Oracle tests
    // ------------------------------------------------------------------------------------------

    #[test]
    fn admission_full_stream_equals_htslib_simulation() {
        let n = scaled(12_000, 4_000);
        let mut per_class = [0usize; 8];
        let mut with_drops = 0usize;
        for seed in 0..n as u64 {
            let mut rng = Rng::new(0xAD_0000 + seed);
            let (reads, maxcnt, class) = gen_stream(&mut rng);
            let sim = run_sim(&reads, maxcnt);
            assert!(!sim.errored, "seed {seed}: sim error");
            let ours = run_admission_full(&reads, maxcnt);
            assert_eq!(ours.unknown, 0, "seed {seed}");
            assert_eq!(
                ours.kept, sim.kept,
                "seed {seed} class {class:?} maxcnt {maxcnt}: kept set differs\nreads {reads:?}"
            );
            assert_eq!(
                ours.runs, sim.runs,
                "seed {seed} class {class:?} maxcnt {maxcnt}: columns differ\nreads {reads:?}"
            );
            let mapped = reads.iter().filter(|r| r.mapped()).count();
            if mapped != sim.kept.len() {
                with_drops += 1;
            }
            per_class[CLASSES.iter().position(|c| *c == class).unwrap()] += 1;
        }
        eprintln!(
            "full-stream oracle: {n} streams, {with_drops} with a non-kept read; per class {per_class:?}"
        );
        assert!(with_drops > n / 10, "generators must exercise drops");
    }

    #[test]
    fn admission_deliberate_corner_streams_equal_htslib_simulation() {
        let check = |label: &str, reads: Vec<SimRead>, maxcnt: usize| {
            let mut reads = reads;
            for (i, r) in reads.iter_mut().enumerate() {
                r.id = i as u32;
            }
            let sim = run_sim(&reads, maxcnt);
            let ours = run_admission_full(&reads, maxcnt);
            assert_eq!(ours.kept, sim.kept, "{label} maxcnt {maxcnt}");
            assert_eq!(ours.runs, sim.runs, "{label} maxcnt {maxcnt}");
        };
        let cg = |cigar: Vec<(u8, u32)>, tid: i32, pos: i64| SimRead {
            id: 0,
            tid,
            pos,
            flag: 0,
            cigar,
        };
        for maxcnt in [0usize, 1, 2, 3, 7, 8000, usize::MAX] {
            // Zero-span read first at chr0:0, then spanning reads at chr0:0.
            check(
                "zero-span@0:0",
                vec![
                    cg(vec![(4, 10)], 0, 0),
                    cg(vec![(0, 5)], 0, 0),
                    cg(vec![(0, 5)], 0, 0),
                ],
                maxcnt,
            );
            check(
                "empty cigar @0:0 then later",
                vec![
                    cg(vec![], 0, 0),
                    cg(vec![(0, 5)], 0, 3),
                    cg(vec![(0, 5)], 0, 3),
                ],
                maxcnt,
            );
            // 100 kb N op reads.
            check(
                "N 100k",
                vec![
                    cg(vec![(0, 10), (3, 100_000), (0, 10)], 0, 0),
                    cg(vec![(0, 10)], 0, 5),
                    cg(vec![(0, 10)], 0, 5),
                    cg(vec![(0, 10)], 0, 99_000),
                    cg(vec![(0, 10)], 0, 99_000),
                    cg(vec![(0, 10)], 0, 120_000),
                ],
                maxcnt,
            );
            // Same start, mixed spans and ends exactly at the next start.
            check(
                "end == next start",
                vec![
                    cg(vec![(0, 5)], 2, 10),
                    cg(vec![(0, 5)], 2, 10),
                    cg(vec![(0, 5)], 2, 15),
                    cg(vec![(0, 5)], 2, 15),
                    cg(vec![(0, 5)], 2, 15),
                    cg(vec![(0, 5)], 2, 16),
                ],
                maxcnt,
            );
            // Contig change with leftover long reads of the previous contig.
            check(
                "contig switch",
                vec![
                    cg(vec![(0, 1000)], 0, 5),
                    cg(vec![(0, 1000)], 0, 5),
                    cg(vec![(0, 1000)], 0, 5),
                    cg(vec![(0, 10)], 3, 0),
                    cg(vec![(0, 10)], 3, 0),
                    cg(vec![(0, 10)], 3, 0),
                ],
                maxcnt,
            );
        }
        // A real default-depth pile larger than maxcnt (8000) at one start, plus staggered starts.
        let big = scaled(9_000, 1_200);
        let mc = if cfg!(debug_assertions) { 1_000 } else { 8000 };
        let mut reads: Vec<SimRead> = (0..big).map(|_| cg(vec![(0, 40)], 1, 1000)).collect();
        reads.extend(
            (0..big / 4).map(|i| cg(vec![(0, 40 + (i % 7) as u32)], 1, 1001 + (i / 50) as i64)),
        );
        check("big pile", reads, mc);
    }

    // ------------------------------------------------------------------------------------------
    // Certificate soundness on index-like suffix streams
    // ------------------------------------------------------------------------------------------

    #[derive(Clone, Default)]
    struct CertStats {
        cases: usize,
        skipped_empty: usize,
        cases_with_unknown: usize,
        unknown_reads: usize,
        stream_reads: usize,
        cols: usize,
        cols_uncertain: usize,
        /// Uncertain columns that no incomplete-start read can explain (depth-induced).
        cols_uncertain_depth: usize,
        complete_unknown_reads: usize,
        low_cases: usize,
        low_cases_with_unknown: usize,
    }

    /// Ids of the oracle column at `(tid, c)`.
    fn ids_at(runs: &[Run], tid: i32, c: u64) -> &[u32] {
        let i = runs.partition_point(|r| (r.tid, r.end) <= (tid, c));
        match runs.get(i) {
            Some(r) if r.tid == tid && r.start <= c && c < r.end => &r.ids,
            _ => &[],
        }
    }

    fn cert_case(rng: &mut Rng, class: Class, stats: &mut CertStats, ctx: &str) {
        let tid = rng.pick(&[0, 0, 1, 3]);
        let start_zero = rng.chance(35);
        let mut reads = gen_contig(rng, class, tid, start_zero);
        for (i, r) in reads.iter_mut().enumerate() {
            r.id = i as u32;
        }
        let maxcnt = class.maxcnt(rng);
        let sim = run_sim(&reads, maxcnt);
        assert!(!sim.errored);
        let kept_set: std::collections::HashSet<u32> = sim.kept.iter().copied().collect();
        let pass: Vec<&SimRead> = reads.iter().filter(|r| r.mapped()).collect();
        if pass.is_empty() {
            stats.skipped_empty += 1;
            return;
        }
        let span = |r: &SimRead| (r.pos as u64, (r.pos + r.rlen()) as u64);
        let max_end = pass.iter().map(|r| span(r).1).max().unwrap();
        let ctx = format!("{ctx} class {class:?} maxcnt {maxcnt} tid {tid}");

        // (d) from the contig's first record everything is exact, with and without `Some(0)`.
        let full = run_admission_full(&reads, maxcnt);
        assert_eq!(full.unknown, 0, "{ctx}");
        assert_eq!(full.kept, sim.kept, "{ctx}: full kept");
        assert_eq!(full.runs, sim.runs, "{ctx}: full runs");
        if tid != 0 {
            // No iterator quirk for tid > 0: `Some(0)` (all starts complete) is also exact.
            let mut adm = Admission::new(maxcnt);
            adm.begin_contig(tid as usize, Complete::From(0));
            for r in &pass {
                let (s, e) = span(r);
                let v = adm.admit(s, e);
                assert_ne!(v, Verdict::Unknown, "{ctx}: Some(0) must be exact");
                assert_eq!(
                    v == Verdict::Keep,
                    kept_set.contains(&r.id),
                    "{ctx}: Some(0) r{}",
                    r.id
                );
            }
        }

        // The index-like suffix stream.
        let ms: u8 = rng.pick(&[4, 5, 6, 6, 14]);
        let limit = max_end.min(4000) + 40;
        let yq = leaf_floor(rng.range(0, limit), ms);
        let q = yq + 1;
        let f = pass
            .iter()
            .position(|r| span(r).1 > yq)
            .unwrap_or(pass.len());
        let s = match rng.range(0, 2) {
            0 => f,
            1 => 0,
            _ => rng.range(0, f as u64) as usize,
        };
        let stream = &pass[s..];

        // Candidate columns: dense around the leaf, plus every read boundary.
        let mut cands: Vec<u64> = (yq.saturating_sub(3)..yq + 300).collect();
        for r in stream {
            let (a, b) = span(r);
            for c in [a, a + 1, b.saturating_sub(1), b, b + 1] {
                if c + 3 >= yq {
                    cands.push(c);
                }
            }
        }
        cands.sort_unstable();
        cands.dedup();

        let mut adm = Admission::new(maxcnt);
        adm.begin_contig(tid as usize, Complete::From(q));
        let mut verdicts: Vec<Verdict> = Vec::with_capacity(stream.len());
        let mut kept_list: Vec<KeptRead> = Vec::new();
        let mut i = 0;
        let admit_next = |adm: &mut Admission,
                          verdicts: &mut Vec<Verdict>,
                          kept: &mut Vec<KeptRead>,
                          i: &mut usize| {
            let r = stream[*i];
            let (a, b) = span(r);
            let v = adm.admit(a, b);
            if v == Verdict::Keep {
                kept.push(KeptRead {
                    id: r.id,
                    start: a,
                    end: b,
                });
            }
            verdicts.push(v);
            *i += 1;
        };
        let mut cols = 0usize;
        let mut uncertain = 0usize;
        let mut uncertain_depth = 0usize;
        let max_unknown_end_by_construction = stream
            .iter()
            .filter(|r| span(r).0 < q && span(r).1 > span(r).0)
            .map(|r| span(r).1)
            .max()
            .unwrap_or(0);
        // L_j for the liveness precondition (complete-start reads only).
        let low = (0..stream.len()).all(|j| {
            let p = span(stream[j]).0;
            if p < q {
                return true;
            }
            let cnt = (0..=j).filter(|&k| span(stream[k]).1 >= p).count();
            cnt < maxcnt
        });
        for &c in &cands {
            while i < stream.len() && span(stream[i]).0 <= c {
                admit_next(&mut adm, &mut verdicts, &mut kept_list, &mut i);
            }
            let certain = adm.is_certain(c);
            if c < yq {
                assert!(!certain, "{ctx}: column {c} < Yq {yq} must not be certain");
                continue;
            }
            cols += 1;
            if certain {
                // (b) the column content equals the htslib column exactly.
                let ours: Vec<u32> = kept_list
                    .iter()
                    .filter(|k| k.start <= c && c < k.end)
                    .map(|k| k.id)
                    .collect();
                assert_eq!(
                    ours,
                    ids_at(&sim.runs, tid, c),
                    "{ctx}: certain column {c} wrong (Yq {yq} ms {ms} stream from #{s}/{})\nreads {reads:?}",
                    pass.len()
                );
            } else {
                uncertain += 1;
                uncertain_depth += usize::from(c >= max_unknown_end_by_construction);
                assert!(
                    !low || c < max_unknown_end_by_construction,
                    "{ctx}: (c) low-depth stream has uncertain column {c} >= {max_unknown_end_by_construction}"
                );
            }
        }
        while i < stream.len() {
            admit_next(&mut adm, &mut verdicts, &mut kept_list, &mut i);
        }

        // (a) every non-Unknown verdict equals the oracle's kept status.
        let mut n_unknown = 0;
        let mut n_complete_unknown = 0;
        for (r, v) in stream.iter().zip(&verdicts) {
            let oracle_kept = kept_set.contains(&r.id);
            match v {
                Verdict::Keep => assert!(
                    oracle_kept,
                    "{ctx}: Keep but oracle dropped r{}\nreads {reads:?}",
                    r.id
                ),
                Verdict::Drop | Verdict::NotKept => {
                    assert!(
                        !oracle_kept,
                        "{ctx}: {v:?} but oracle kept r{}\nreads {reads:?}",
                        r.id
                    )
                }
                Verdict::Unknown => {
                    n_unknown += 1;
                    n_complete_unknown += usize::from(span(r).0 >= q);
                }
            }
            // (c) liveness: complete starts are never Unknown in low-depth streams.
            if low && span(r).0 >= q {
                assert_ne!(
                    *v,
                    Verdict::Unknown,
                    "{ctx}: (c) Unknown at complete start in low-depth stream"
                );
            }
        }

        stats.cases += 1;
        stats.cases_with_unknown += usize::from(n_unknown > 0);
        stats.unknown_reads += n_unknown;
        stats.stream_reads += stream.len();
        stats.cols += cols;
        stats.cols_uncertain += uncertain;
        stats.cols_uncertain_depth += uncertain_depth;
        stats.complete_unknown_reads += n_complete_unknown;
        if low {
            stats.low_cases += 1;
            stats.low_cases_with_unknown += usize::from(n_unknown > 0);
        }
    }

    #[test]
    fn admission_certificate_soundness_and_liveness_on_suffix_streams() {
        let n_per_class = scaled(1_600, 500);
        let mut table: Vec<(Class, CertStats)> =
            CLASSES.iter().map(|c| (*c, CertStats::default())).collect();
        for (ci, (class, stats)) in table.iter_mut().enumerate() {
            for k in 0..n_per_class as u64 {
                let seed = 0xCE_0000 + (ci as u64) * 1_000_003 + k;
                let mut rng = Rng::new(seed);
                cert_case(&mut rng, *class, stats, &format!("seed {seed}"));
            }
        }
        eprintln!("certificate failure rates per generator class (index-like suffix streams):");
        eprintln!(
            "{:<16} {:>6} {:>10} {:>13} {:>13} {:>14} {:>14} {:>9} {:>9}",
            "class",
            "cases",
            "w/Unknown",
            "unknown/rds",
            "complete-unk",
            "uncertain/cols",
            "depth-uncert",
            "low",
            "low+unk"
        );
        let mut tot_unknown_low = 0;
        for (class, s) in &table {
            eprintln!(
                "{:<16} {:>6} {:>9.1}% {:>6}/{:<6} {:>13} {:>6}/{:<7} {:>14} {:>9} {:>9}",
                format!("{class:?}"),
                s.cases,
                100.0 * s.cases_with_unknown as f64 / s.cases.max(1) as f64,
                s.unknown_reads,
                s.stream_reads,
                s.complete_unknown_reads,
                s.cols_uncertain,
                s.cols,
                s.cols_uncertain_depth,
                s.low_cases,
                s.low_cases_with_unknown
            );
            tot_unknown_low += s.low_cases_with_unknown;
            assert!(s.cases > n_per_class / 2, "{class:?}: too many empty cases");
        }
        let _ = tot_unknown_low;
        // Saturated classes must actually produce Unknowns (otherwise the test proves nothing).
        for (class, s) in &table {
            if matches!(
                class,
                Class::DeepSaturated | Class::PileNearMaxcnt | Class::MaxcntZero
            ) {
                assert!(
                    s.unknown_reads > 0,
                    "{class:?} never produced Unknown reads"
                );
            }
        }
    }

    // ------------------------------------------------------------------------------------------
    // Direct unit checks of Admission semantics
    // ------------------------------------------------------------------------------------------

    #[test]
    fn admission_verdict_semantics_unit() {
        use Verdict::*;
        // Complete stream, maxcnt 2: R1 keep, 2nd keep (K=1<2), 3rd drop (K=2).
        let mut a = Admission::new(2);
        a.begin_contig(1, Complete::All);
        assert_eq!(a.admit(10, 20), Keep);
        assert_eq!(a.admit(10, 20), Keep);
        assert_eq!(a.admit(10, 20), Drop);
        // New start: R1 always kept even though 2 live reads exist.
        assert_eq!(a.admit(11, 12), Keep);
        // Zero-span non-R1: dropped by count (K = 3 >= 2), nothing is pushed.
        assert_eq!(a.admit(11, 11), Drop);
        // Reads ending exactly at P still count (end0 == P).
        let mut a = Admission::new(1);
        a.begin_contig(1, Complete::All);
        assert_eq!(a.admit(0, 5), Keep);
        assert_eq!(a.admit(5, 6), Keep); // R1
        assert_eq!(a.admit(5, 6), Drop); // read (0,5) and R1 (5,6) count: K = 2
        let mut a = Admission::new(1);
        a.begin_contig(1, Complete::All);
        assert_eq!(a.admit(0, 4), Keep);
        assert_eq!(a.admit(5, 6), Keep);
        assert_eq!(a.admit(5, 7), Drop); // only R1 counts (K=1 >= 1)
        // Zero-span non-R1 below the limit is NotKept and does not count afterwards.
        let mut a = Admission::new(2);
        a.begin_contig(1, Complete::All);
        assert_eq!(a.admit(5, 9), Keep);
        assert_eq!(a.admit(5, 5), NotKept);
        assert_eq!(a.admit(5, 9), Keep);
        assert_eq!(a.admit(5, 9), Drop);
        // Zero-span R1 is kept and counts for the same start only.
        let mut a = Admission::new(1);
        a.begin_contig(1, Complete::All);
        assert_eq!(a.admit(5, 5), Keep);
        assert_eq!(a.admit(5, 9), Drop);
        assert_eq!(a.admit(6, 9), Keep);
        // tid 0 / pos 0 quirk.
        let mut a = Admission::new(0);
        a.begin_contig(0, Complete::All);
        assert_eq!(a.admit(0, 5), Drop);
        assert_eq!(a.admit(0, 5), Drop);
        assert_eq!(a.admit(1, 5), Keep);
        a.begin_contig(1, Complete::All);
        assert_eq!(a.admit(0, 5), Keep);
        let mut a = Admission::new(8000);
        a.begin_contig(0, Complete::All);
        assert_eq!(a.admit(0, 0), NotKept); // zero-span "R1" at chr0:0 is generic
        assert_eq!(a.admit(0, 3), Keep);
        // Unlimited.
        let mut a = Admission::new(usize::MAX);
        a.begin_contig(0, Complete::All);
        for _ in 0..50 {
            assert_eq!(a.admit(3, 9), Keep);
        }
        assert_eq!(a.admit(3, 3), NotKept);
        assert_eq!(a.admit(4, 4), Keep);
        assert_eq!(Admission::new(i32::MAX as usize).admit(0, 1), Keep);
    }

    #[test]
    fn admission_suffix_stream_semantics_unit() {
        use Verdict::*;
        // Leaf starts at Yq = 10 => q = 11. maxcnt 2.
        let mut a = Admission::new(2);
        a.begin_contig(3, Complete::From(11));
        assert_eq!(a.admit(4, 30), Unknown); // incomplete start
        assert_eq!(a.admit(10, 40), Unknown);
        assert_eq!(a.unknown_min_start0(), Some(4));
        assert_eq!(a.unknown_max_end0(), Some(40));
        assert!(!a.is_certain(5)); // < Yq
        assert!(!a.is_certain(10)); // covered by Unknown reads
        assert!(!a.is_certain(39));
        assert!(a.is_certain(40));
        // First read at a complete start is always kept.
        assert_eq!(a.admit(12, 14), Keep);
        // K = 1, U = 2 (both unknown reads still cover 12): K + U >= 2 and K < 2 => Unknown.
        assert_eq!(a.admit(12, 15), Unknown);
        // Zero-span non-R1 can never matter: NotKept without becoming Unknown.
        assert_eq!(a.admit(12, 12), NotKept);
        // At 45 nothing but the new R1 is live.
        assert_eq!(a.admit(45, 50), Keep);
        assert_eq!(a.admit(45, 50), Keep);
        assert_eq!(a.admit(45, 50), Drop); // K = 2
        // Zero-span read at an incomplete start: Unknown but untracked (never in a column).
        let mut a = Admission::new(2);
        a.begin_contig(3, Complete::From(11));
        assert_eq!(a.admit(7, 7), Unknown);
        assert_eq!(a.unknown_max_end0(), None);
        assert!(a.is_certain(10));
        assert!(!a.is_certain(9));
        // Low depth: complete starts are decided even with Unknown reads around.
        let mut a = Admission::new(8000);
        a.begin_contig(3, Complete::From(11));
        assert_eq!(a.admit(0, 100), Unknown);
        assert_eq!(a.admit(11, 20), Keep);
        assert_eq!(a.admit(11, 20), Keep);
        assert_eq!(a.admit(30, 31), Keep);
        // Unlimited keeps span>0 reads at incomplete starts (no history needed).
        let mut a = Admission::new(usize::MAX);
        a.begin_contig(3, Complete::From(11));
        assert_eq!(a.admit(2, 9), Keep);
        assert_eq!(a.admit(2, 2), Unknown);
        assert!(a.is_certain(10));
        // maxcnt 0: complete non-R1 reads are dropped (K = 0 >= 0), R1 stays.
        let mut a = Admission::new(0);
        a.begin_contig(3, Complete::From(11));
        assert_eq!(a.admit(12, 20), Keep);
        assert_eq!(a.admit(12, 20), Drop);
        // begin_contig resets everything.
        a.begin_contig(4, Complete::All);
        assert_eq!(a.unknown_min_start0(), None);
        assert!(a.is_certain(0));
    }

    #[test]
    fn admission_queue_memory_stays_bounded_with_huge_maxcnt() {
        // maxcnt just below "unlimited": the exact path is never needed, yet the queue must not
        // grow with the number of reads of the contig.
        let mut a = Admission::new(i32::MAX as usize - 1);
        a.begin_contig(1, Complete::All);
        for i in 0..200_000u64 {
            assert_eq!(a.admit(i * 3, i * 3 + 100), Verdict::Keep);
        }
        assert!(a.queue_len() <= 4 * 1024, "queue len {}", a.queue_len());
    }

    /// `cargo test --release admission_microbench -- --ignored --nocapture`
    #[test]
    #[ignore = "microbenchmark, prints ns per admit"]
    fn admission_microbench() {
        use std::{hint::black_box, time::Instant};
        // (label, start step, reads per start, read length, maxcnt); live depth = len / step * per.
        for (label, step, per, len, maxcnt) in [
            (
                "depth 30, 1 read/start, maxcnt 8000",
                100u64,
                1u64,
                3_000u64,
                8000usize,
            ),
            ("depth 30, 4 reads/start, maxcnt 8000", 400, 4, 3_000, 8000),
            ("depth 8000, 2 reads/start, maxcnt 8000", 2, 2, 8_000, 8000),
            (
                "depth 20000, 2 reads/start, maxcnt 8000",
                1,
                2,
                10_000,
                8000,
            ),
            (
                "depth 20000, 1 read/start (all R1), maxcnt 8000",
                1,
                1,
                20_000,
                8000,
            ),
        ] {
            let n = 3_000_000u64;
            let mut a = Admission::new(maxcnt);
            a.begin_contig(1, Complete::All);
            let t = Instant::now();
            let mut keep = 0u64;
            let mut total = 0u64;
            for i in 0..n / per {
                let s = i * step;
                for _ in 0..per {
                    let v = a.admit(black_box(s), black_box(s + len));
                    keep += u64::from(black_box(v) == Verdict::Keep);
                    total += 1;
                }
            }
            let ns = t.elapsed().as_nanos() as f64 / total as f64;
            eprintln!("admit {label}: {ns:.1} ns/read ({keep}/{total} kept)");
        }
    }

    /// Writes a corpus of random streams plus the simulator's expected columns, to be replayed
    /// through the real htslib `bam_plp` by an out-of-tree checker (rust-htslib), see stage 1 notes:
    /// `ADMISSION_CORPUS_OUT=/path/corpus.txt cargo test --release dump_admission_corpus -- --ignored`.
    #[test]
    #[ignore = "writes $ADMISSION_CORPUS_OUT for the real-htslib cross-check"]
    fn dump_admission_corpus_for_real_htslib() {
        use std::fmt::Write as _;
        let Ok(path) = std::env::var("ADMISSION_CORPUS_OUT") else {
            return;
        };
        let n: u64 = std::env::var("ADMISSION_CORPUS_N")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or(3000);
        let mut out = String::new();
        for seed in 0..n {
            let mut rng = Rng::new(0xAD_0000 + seed);
            let (reads, maxcnt, _) = gen_stream(&mut rng);
            let sim = run_sim(&reads, maxcnt);
            let _ = writeln!(out, "STREAM {seed} {}", maxcnt.min(i32::MAX as usize));
            for r in &reads {
                let cig: String = if r.cigar.is_empty() {
                    "*".into()
                } else {
                    r.cigar
                        .iter()
                        .map(|&(c, l)| format!("{l}{}", b"MIDNSHP=X"[c as usize] as char))
                        .collect()
                };
                let _ = writeln!(out, "READ {} {} {} {} {}", r.id, r.tid, r.pos, r.flag, cig);
            }
            for run in &sim.runs {
                let ids: Vec<String> = run.ids.iter().map(u32::to_string).collect();
                let _ = writeln!(
                    out,
                    "EXPECT {} {} {} {}",
                    run.tid,
                    run.start,
                    run.end,
                    ids.join(",")
                );
            }
            let _ = writeln!(out, "END");
        }
        std::fs::write(path, out).unwrap();
    }

    // ------------------------------------------------------------------------------------------
    // Leaf invariance of query_index_fast
    // ------------------------------------------------------------------------------------------

    #[derive(Clone, Copy, Debug)]
    enum IdxKind {
        Bai,
        Csi { min_shift: u8, depth: u8 },
    }

    /// Builds a BAI/CSI over synthetic records `(tid, start1, end1_inclusive, mapped)`
    /// (start-sorted per tid) with strictly increasing fake virtual positions.
    fn synthetic_index(
        kind: IdxKind,
        n_refs: usize,
        recs: &[(usize, usize, usize, bool)],
        rng: &mut Rng,
    ) -> noodles_bam::Index {
        let mut vpos = Vec::with_capacity(recs.len() + 1);
        let mut coff = 0u64;
        for _ in 0..=recs.len() {
            coff += rng.range(1, 3);
            vpos.push(bgzf::VirtualPosition::from(
                (coff << 16) | rng.range(0, 60_000),
            ));
        }
        let ctx = |&(tid, s, e, mapped): &(usize, usize, usize, bool)| {
            Some((
                tid,
                Position::try_from(s).unwrap(),
                Position::try_from(e).unwrap(),
                mapped,
            ))
        };
        match kind {
            IdxKind::Bai => {
                let mut ix = Indexer::<LinearIndex>::default();
                for (i, r) in recs.iter().enumerate() {
                    ix.add_record(ctx(r), Chunk::new(vpos[i], vpos[i + 1]))
                        .unwrap();
                }
                noodles_bam::Index::Bai(ix.build(n_refs))
            }
            IdxKind::Csi { min_shift, depth } => {
                let mut ix = Indexer::<BinnedIndex>::new(min_shift, depth).unwrap();
                for (i, r) in recs.iter().enumerate() {
                    ix.add_record(ctx(r), Chunk::new(vpos[i], vpos[i + 1]))
                        .unwrap();
                }
                noodles_bam::Index::Csi(ix.build(n_refs))
            }
        }
    }

    #[test]
    fn leaf_helpers_and_query_index_fast_leaf_invariance() {
        assert_eq!((leaf_floor(0, 14), leaf_end(0, 14)), (0, 16_384));
        assert_eq!((leaf_floor(16_383, 14), leaf_end(16_383, 14)), (0, 16_384));
        assert_eq!(
            (leaf_floor(16_384, 14), leaf_end(16_384, 14)),
            (16_384, 32_768)
        );
        assert_eq!((leaf_floor(37, 5), leaf_end(37, 5)), (32, 64));

        let kinds = [
            IdxKind::Bai,
            IdxKind::Csi {
                min_shift: 14,
                depth: 5,
            },
            IdxKind::Csi {
                min_shift: 14,
                depth: 6,
            },
            IdxKind::Csi {
                min_shift: 12,
                depth: 5,
            },
            IdxKind::Csi {
                min_shift: 12,
                depth: 6,
            },
        ];
        let n_idx = scaled(60, 15);
        let n_q = scaled(400, 150);
        let mut checked = 0usize;
        let mut nonempty = 0usize;
        let mut widened_differs = 0usize;
        for (ki, kind) in kinds.iter().enumerate() {
            for it in 0..n_idx as u64 {
                let seed = 0x1EAF_0000 + (ki as u64) * 10_007 + it;
                let mut rng = Rng::new(seed);
                let n_refs = 3usize;
                let mut recs: Vec<(usize, usize, usize, bool)> = Vec::new();
                for tid in 0..n_refs {
                    for _ in 0..rng.range(0, 60) {
                        let start = rng.range(1, 300_000) as usize;
                        let len = match rng.range(0, 9) {
                            0 => rng.range(20_000, 150_000),
                            1..=2 => rng.range(1_000, 20_000),
                            _ => rng.range(1, 400),
                        } as usize;
                        let mapped = !rng.chance(8);
                        recs.push((
                            tid,
                            start,
                            if mapped { start + len - 1 } else { start },
                            mapped,
                        ));
                    }
                }
                recs.sort_by_key(|r| (r.0, r.1));
                let index = synthetic_index(*kind, n_refs, &recs, &mut rng);
                let min_shift = match &index {
                    noodles_bam::Index::Bai(_) => 14,
                    noodles_bam::Index::Csi(c) => noodles_csi::BinningIndex::min_shift(c),
                };
                assert_eq!(crate::planner::index_shift(&index), usize::from(min_shift));
                for _ in 0..n_q {
                    let tid = rng.range(0, n_refs as u64 - 1) as usize;
                    // 0-based inclusive query [y0, e0] ...
                    let y0 = rng.range(0, 450_000);
                    let e0 = y0
                        + match rng.range(0, 3) {
                            0 => 0,
                            1 => rng.range(0, 60),
                            2 => rng.range(0, 20_000),
                            _ => rng.range(0, 200_000),
                        };
                    // ... as the 1-based inclusive Positions query_index_fast takes.
                    let (y1, e1) = (y0 as usize + 1, e0 as usize + 1);
                    // Leaf-widened interval: first position of Y's leaf, last position of E's leaf
                    // (`leaf_end` is exclusive 0-based == inclusive 1-based).
                    let (wy1, we1) = (
                        leaf_floor(y0, min_shift) as usize + 1,
                        leaf_end(e0, min_shift) as usize,
                    );
                    if wy1 != y1 || we1 != e1 {
                        widened_differs += 1;
                    }
                    for exclude_unmapped in [false, true] {
                        let a = query_index_fast(
                            &index,
                            tid,
                            Position::try_from(y1).unwrap(),
                            Position::try_from(e1).unwrap(),
                            exclude_unmapped,
                        );
                        let b = query_index_fast(
                            &index,
                            tid,
                            Position::try_from(wy1).unwrap(),
                            Position::try_from(we1).unwrap(),
                            exclude_unmapped,
                        );
                        match (a, b) {
                            (Ok(a), Ok(b)) => {
                                nonempty += usize::from(!a.is_empty());
                                assert_eq!(
                                    a, b,
                                    "seed {seed} {kind:?} tid {tid} 1-based [{y1},{e1}] vs leaf [{wy1},{we1}] excl {exclude_unmapped}"
                                );
                            }
                            (Err(a), Err(b)) => assert_eq!(a.kind(), b.kind()),
                            (a, b) => panic!(
                                "seed {seed} {kind:?} [{y1},{e1}] vs [{wy1},{we1}]: {a:?} vs {b:?}"
                            ),
                        }
                        checked += 1;
                    }
                }
            }
        }
        eprintln!(
            "leaf invariance: {checked} query pairs ({nonempty} non-empty, {widened_differs} actually widened)"
        );
        assert!(nonempty > checked / 4 && widened_differs > 0);
    }
}

/// Long-CIGAR (`CG` tag) coverage: reads with more than 65,535 ops are stored as the placeholder
/// `<l_seq>S <ref_span>N` plus a `CG:B,I`/`CG:B,i` tag, and `htslib` walks the real CIGAR. Every
/// span / CIGAR consumer in the crate has to agree with an oracle that works from the decoded ops.
mod cg_long_cigar {
    use super::*;
    use crate::ext::effective_cigar;
    use std::collections::BTreeMap;

    type Cols = BTreeMap<usize, Vec<OracleSegment>>;
    type ColList = Vec<(usize, Vec<OracleSegment>)>;

    const CHR1_LEN: usize = 2_000_000;
    const CHR2_LEN: usize = 100_000;

    fn cg_header() -> sam::Header {
        let mut hdr_map = Map::<SamHeaderRecord>::default();
        hdr_map
            .other_fields_mut()
            .insert(SORT_ORDER, COORDINATE.into());
        sam::Header::builder()
            .set_header(hdr_map)
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(NonZero::new(CHR1_LEN).unwrap()),
            )
            .add_reference_sequence(
                "chr2",
                Map::<ReferenceSequence>::new(NonZero::new(CHR2_LEN).unwrap()),
            )
            .build()
    }

    /// How a truth record is turned into raw BAM bytes.
    #[derive(Clone, Copy, Debug, Eq, PartialEq)]
    enum Layout {
        /// Whatever noodles' encoder writes (placeholder + `CG:B,I` above 65,535 ops, else stored).
        Native,
        /// Native, then the `CG` array subtype is rewritten from `I` to `i`.
        NativeSignedCg,
        /// Real CIGAR moved into `CG:B,<sub>`, stored CIGAR replaced by the 2-op placeholder.
        ForceCg(u8),
        /// Like `ForceCg`, but the placeholder's `N` length is 1 instead of the reference span
        /// (the stored CIGAR is meaningless for `htslib`, which never looks at it).
        ForceCgShortPlaceholder(u8),
    }

    struct Entry {
        tid: usize,
        rec: RecordBuf,
        layout: Layout,
    }

    struct CgData {
        header: sam::Header,
        /// Truth records per contig in file order (real, decoded CIGARs).
        truth: [Vec<RecordBuf>; 2],
        raws: Vec<Vec<u8>>,
        /// `(tid, start, end)` of every record in file order, end from the decoded ops.
        spans: Vec<(usize, Position, Position)>,
        /// 1-based inclusive `(start, end)` of the named CG reads on chr1.
        cg_spans: Vec<(String, usize, usize)>,
    }

    fn ref_span(rec: &RecordBuf) -> usize {
        rec.cigar()
            .as_ref()
            .iter()
            .filter(|op| {
                matches!(
                    op.kind(),
                    Kind::Match
                        | Kind::SequenceMatch
                        | Kind::SequenceMismatch
                        | Kind::Deletion
                        | Kind::Skip
                )
            })
            .map(|op| op.len())
            .sum()
    }

    fn true_end(rec: &RecordBuf) -> usize {
        let start = rec.alignment_start().unwrap().get();
        start + ref_span(rec).max(1) - 1
    }

    fn rand_seq(rng: &mut TestRng, n: usize) -> Vec<u8> {
        const B: [u8; 5] = *b"ACGTN";
        (0..n).map(|_| B[rng.gen_range(B.len())]).collect()
    }

    /// A read whose CIGAR is `head S`, `n_ops - 2` ops cycling through `pattern`, `tail S`.
    fn long_read(
        rng: &mut TestRng,
        name: &str,
        start: usize,
        pattern: &[(Kind, usize)],
        n_ops: usize,
        (head, tail): (usize, usize),
    ) -> RecordBuf {
        let mut ops = vec![Op::new(Kind::SoftClip, head)];
        let mut qlen = head + tail;
        for i in 0..n_ops - 2 {
            let (k, l) = pattern[i % pattern.len()];
            ops.push(Op::new(k, l));
            if matches!(
                k,
                Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch | Kind::Insertion
            ) {
                qlen += l;
            }
        }
        ops.push(Op::new(Kind::SoftClip, tail));
        assert_eq!(ops.len(), n_ops);
        let quals: Vec<u8> = (0..qlen).map(|_| rng.gen_range(42) as u8).collect();
        let mut data = Data::default();
        data.insert(Tag::EDIT_DISTANCE, Value::Int32(7));
        RecordBuf::builder()
            .set_name(name)
            .set_flags(Flags::empty())
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(start).unwrap())
            .set_mapping_quality(MappingQuality::new(60).unwrap())
            .set_cigar(ops.into_iter().collect())
            .set_sequence(Sequence::from(rand_seq(rng, qlen)))
            .set_quality_scores(QualityScores::from(quals))
            .set_data(data)
            .build()
    }

    /// Moves the real CIGAR of `raw` into a `CG:B,<sub>` tag (appended after the existing aux) and
    /// stores the 2-op placeholder `<l_seq>S <ref_span>N`, like minimap2 does.
    fn to_cg_layout(raw: &[u8], sub: u8, placeholder_n: Option<u32>) -> Vec<u8> {
        let l_name = usize::from(raw[8]);
        let n = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
        let l_seq = u32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]);
        let cig = 32 + l_name;
        let ops: Vec<u32> = raw[cig..cig + n * 4]
            .as_chunks::<4>()
            .0
            .iter()
            .map(|c| u32::from_le_bytes(*c))
            .collect();
        let span: u64 = ops
            .iter()
            .filter(|w| matches!(*w & 0xF, 0 | 2 | 3 | 7 | 8))
            .map(|w| u64::from(w >> 4))
            .sum();
        let mut out = raw[..cig].to_vec();
        out[12..14].copy_from_slice(&2u16.to_le_bytes());
        out.extend(((l_seq << 4) | 4).to_le_bytes());
        out.extend(((placeholder_n.unwrap_or(span as u32) << 4) | 3).to_le_bytes());
        out.extend_from_slice(&raw[cig + n * 4..]);
        out.extend_from_slice(b"CG");
        out.push(b'B');
        out.push(sub);
        out.extend((n as u32).to_le_bytes());
        for w in ops {
            out.extend(w.to_le_bytes());
        }
        out
    }

    /// Rewrites the first `CGBI` aux header of a noodles-encoded record to `CGBi`.
    fn patch_cg_signed(raw: &mut [u8]) {
        let l_name = usize::from(raw[8]);
        let n = usize::from(u16::from_le_bytes([raw[12], raw[13]]));
        let l_seq = u32::from_le_bytes([raw[16], raw[17], raw[18], raw[19]]) as usize;
        let aux = 32 + l_name + n * 4 + l_seq.div_ceil(2) + l_seq;
        let at = raw[aux..]
            .windows(4)
            .position(|w| w == b"CGBI")
            .expect("CG:B,I present");
        raw[aux + at + 3] = b'i';
    }

    #[allow(clippy::vec_init_then_push)]
    fn make_data() -> io::Result<CgData> {
        let header = cg_header();
        let mut rng = TestRng::new(0xC0DE_0001_5EED_0002);
        let mut entries: Vec<Entry> = Vec::new();

        // (1) > 65,535 ops, noodles' own placeholder + `CG:B,I`, payload offset > 65,535.
        entries.push(Entry {
            tid: 0,
            rec: long_read(
                &mut rng,
                "cgI_long",
                20_001,
                &[
                    (Kind::Match, 2),
                    (Kind::Insertion, 1),
                    (Kind::Deletion, 1),
                    (Kind::Skip, 3),
                ],
                70_000,
                (5, 7),
            ),
            layout: Layout::Native,
        });
        // (2) > 65,535 ops with `CG:B,i`, `=`/`X` ops, starting inside read (1).
        entries.push(Entry {
            tid: 0,
            rec: long_read(
                &mut rng,
                "cgi_long",
                60_001,
                &[
                    (Kind::SequenceMatch, 3),
                    (Kind::Insertion, 2),
                    (Kind::Deletion, 2),
                    (Kind::SequenceMismatch, 1),
                    (Kind::Skip, 5),
                ],
                66_000,
                (11, 3),
            ),
            layout: Layout::NativeSignedCg,
        });
        // (3) Few ops but a huge SEQ: the CG payload sits beyond byte 65,535 of the record.
        entries.push(Entry {
            tid: 0,
            rec: long_read(
                &mut rng,
                "cgI_bigseq",
                30_001,
                &[
                    (Kind::Match, 12_000),
                    (Kind::Insertion, 100),
                    (Kind::Deletion, 37),
                    (Kind::Match, 3_000),
                    (Kind::Skip, 500),
                ],
                17,
                (5, 7),
            ),
            layout: Layout::ForceCg(b'I'),
        });
        // (4) A tiny read forced into the CG layout with `B,i`.
        entries.push(Entry {
            tid: 0,
            rec: long_read(
                &mut rng,
                "cgi_tiny",
                90_001,
                &[(Kind::Match, 6), (Kind::Insertion, 2), (Kind::Deletion, 3)],
                8,
                (2, 3),
            ),
            layout: Layout::ForceCg(b'i'),
        });
        // (4b) Placeholder with a bogus `N` length: only the CG CIGAR defines the span.
        entries.push(Entry {
            tid: 0,
            rec: long_read(
                &mut rng,
                "cgI_shortph",
                100_001,
                &[
                    (Kind::Match, 50),
                    (Kind::Insertion, 3),
                    (Kind::Deletion, 4),
                    (Kind::Skip, 20),
                ],
                40,
                (4, 6),
            ),
            layout: Layout::ForceCgShortPlaceholder(b'I'),
        });
        // (5) The placeholder shape without any CG tag: the stored CIGAR stays authoritative.
        entries.push(Entry {
            tid: 0,
            rec: RecordBuf::builder()
                .set_name("cg_absent")
                .set_flags(Flags::empty())
                .set_reference_sequence_id(0)
                .set_alignment_start(Position::try_from(70_001).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap())
                .set_cigar(
                    [Op::new(Kind::SoftClip, 10), Op::new(Kind::Skip, 20)]
                        .into_iter()
                        .collect(),
                )
                .set_sequence(Sequence::from(rand_seq(&mut rng, 10)))
                .set_quality_scores(QualityScores::from(vec![30u8; 10]))
                .build(),
            layout: Layout::Native,
        });

        // Normal reads: a sparse grid, plus a dense band around the tails of the long reads.
        let tails: Vec<usize> = entries.iter().take(3).map(|e| true_end(&e.rec)).collect();
        let mut push_normal =
            |rng: &mut TestRng, name: String, tid: usize, pos: usize, len: usize| {
                let rec = build_random_read(
                    rng,
                    &name,
                    Some(tid),
                    Some(Position::try_from(pos).unwrap()),
                    None,
                    None,
                    len,
                )
                .unwrap();
                entries.push(Entry {
                    tid,
                    rec,
                    layout: Layout::Native,
                });
            };
        for i in 0..260usize {
            push_normal(&mut rng, format!("n1_{i}"), 0, 500 + i * 757, CHR1_LEN);
        }
        for (t, tail) in tails.into_iter().enumerate() {
            for i in 0..60usize {
                push_normal(
                    &mut rng,
                    format!("nt_{t}_{i}"),
                    0,
                    tail - 1_100 + i * 37,
                    CHR1_LEN,
                );
            }
        }
        for i in 0..80usize {
            push_normal(&mut rng, format!("n2_{i}"), 1, 100 + i * 1_100, CHR2_LEN);
        }

        entries.sort_by_key(|e| (e.tid, e.rec.alignment_start().unwrap().get()));

        let mut truth: [Vec<RecordBuf>; 2] = [Vec::new(), Vec::new()];
        let mut raws = Vec::new();
        let mut spans = Vec::new();
        let mut cg_spans = Vec::new();
        for e in entries {
            let mut raw = RawRecord::from_alignment_record(&header, &e.rec)?.into_vec();
            match e.layout {
                Layout::Native => {}
                Layout::NativeSignedCg => patch_cg_signed(&mut raw),
                Layout::ForceCg(sub) => raw = to_cg_layout(&raw, sub, None),
                Layout::ForceCgShortPlaceholder(sub) => raw = to_cg_layout(&raw, sub, Some(1)),
            }
            let name = e.rec.name().unwrap().to_string();
            let start = e.rec.alignment_start().unwrap();
            let end = true_end(&e.rec);
            if e.layout != Layout::Native || name.starts_with("cgI_long") {
                cg_spans.push((name, start.get(), end));
            }
            spans.push((e.tid, start, Position::try_from(end).unwrap()));
            truth[e.tid].push(e.rec);
            raws.push(raw);
        }
        Ok(CgData {
            header,
            truth,
            raws,
            spans,
            cg_spans,
        })
    }

    #[derive(Clone, Copy, Debug, Eq, PartialEq)]
    enum IdxKind {
        Bai,
        Csi,
    }

    /// Writes the BAM with raw records and builds its index with the *decoded* true end of every
    /// read (so the index covers the real span regardless of how noodles resolves `CG`).
    fn write_fixture(data: &CgData, kind: IdxKind) -> io::Result<TempBamFixture> {
        let fix = TempBamFixture::create(&data.header, &[], false)?;
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .threads(2)
            .build_from_path(&fix.bam_path)?;
        pw.write_header(&data.header)?;
        for raw in &data.raws {
            pw.write_raw_record(raw)?;
        }
        pw.finish()?;

        let mut reader = File::open(&fix.bam_path).map(noodles_bam::io::Reader::new)?;
        let hdr = reader.read_header()?;
        let n_ref = hdr.reference_sequences().len();
        let mut bai_indexer = Indexer::default();
        let mut csi_indexer = csi::binning_index::Indexer::<
            csi::binning_index::index::reference_sequence::index::BinnedIndex,
        >::default();
        let mut records: Vec<(usize, usize, usize, bgzf::VirtualPosition)> = Vec::new();
        let mut chunk_start = reader.get_ref().virtual_position();
        let mut rec = Record::default();
        let mut i = 0usize;
        while reader.read_record(&mut rec)? != 0 {
            let chunk_end = reader.get_ref().virtual_position();
            let (tid, start, end) = data.spans[i];
            assert_eq!(rec.reference_sequence_id().transpose()?, Some(tid));
            assert_eq!(rec.alignment_start().transpose()?, Some(start));
            let ctx = Some((tid, start, end, true));
            let chunk = Chunk::new(chunk_start, chunk_end);
            match kind {
                IdxKind::Bai => bai_indexer.add_record(ctx, chunk),
                IdxKind::Csi => csi_indexer.add_record(ctx, chunk),
            }
            .map_err(io::Error::other)?;
            records.push((tid, start.get(), end.get(), chunk_start));
            chunk_start = chunk_end;
            i += 1;
        }
        assert_eq!(i, data.raws.len());
        match kind {
            IdxKind::Bai => bai::fs::write(&fix.bai_path, &bai_indexer.build(n_ref))?,
            IdxKind::Csi => {
                use csi::binning_index::{
                    ReferenceSequence as _,
                    index::{ReferenceSequence, reference_sequence::index::BinnedIndex},
                };
                // htslib semantics for the per-bin `loffset`: the first offset of any read that
                // overlaps the bin's first 16 kb window (long reads included). noodles' own
                // `BinnedIndex::update` only looks at the read's *own* bin subtree, which drops
                // long reads from queries that start inside a later, non-empty leaf bin.
                let full = csi_indexer.build(n_ref);
                let mut refs = Vec::new();
                for (tid, f) in full.reference_sequences().iter().enumerate() {
                    let recs: Vec<_> = records.iter().filter(|r| r.0 == tid).collect();
                    let n_win = recs
                        .iter()
                        .map(|r| ((r.2 - 1) >> 14) + 1)
                        .max()
                        .unwrap_or(0);
                    let mut off = vec![u64::MAX; n_win];
                    for &&(_, s, e, cs) in &recs {
                        for slot in &mut off[((s - 1) >> 14)..=((e - 1) >> 14)] {
                            if *slot == u64::MAX {
                                *slot = u64::from(cs);
                            }
                        }
                    }
                    for l in (0..n_win.saturating_sub(1)).rev() {
                        if off[l] == u64::MAX {
                            off[l] = off[l + 1];
                        }
                    }
                    let first_bin = [0usize, 1, 9, 73, 585, 4681];
                    let mut loffs = BinnedIndex::default();
                    for &bin in f.bins().keys() {
                        let lvl = (0..6).rev().find(|&l| first_bin[l] <= bin).unwrap();
                        let bot = (bin - first_bin[lvl]) << (3 * (5 - lvl));
                        let v = if bot < n_win { off[bot] } else { 0 };
                        loffs.insert(bin, bgzf::VirtualPosition::from(v));
                    }
                    refs.push(ReferenceSequence::new(
                        f.bins().clone(),
                        loffs,
                        f.metadata().cloned(),
                    ));
                }
                let idx = csi::binning_index::index::Index::builder()
                    .set_min_shift(14)
                    .set_depth(5)
                    .set_reference_sequences(refs)
                    .set_unplaced_unmapped_record_count(0)
                    .build();
                csi::fs::write(fix.dir.join("test.bam.csi"), &idx)?;
            }
        }
        Ok(fix)
    }

    fn reader_for(
        fix: &TempBamFixture,
        threads: usize,
        window_bp: usize,
        chunk_bytes: u64,
    ) -> io::Result<ParallelReader> {
        ParallelReader::builder(&fix.bam_path)
            .threads(threads)
            .filter(RecordFilter::all())
            .plan_config(
                PlanConfig::default()
                    .with_target_chunk_bytes(chunk_bytes)
                    .with_max_window_bp(window_bp),
            )
            .build()
    }

    fn oracle_cols(data: &CgData, tid: usize, min_q: u8) -> Cols {
        let mut cols = build_oracle_columns(&data.truth[tid], 1, CHR1_LEN.max(CHR2_LEN));
        if min_q > 0 {
            for segs in cols.values_mut() {
                segs.retain(|s| s.is_del || s.is_refskip || s.qual.is_none_or(|q| q >= min_q));
            }
            cols.retain(|_, s| !s.is_empty());
        }
        cols
    }

    fn oracle_depth(recs: &[RecordBuf], lo: usize, hi: usize) -> Vec<u32> {
        let mut d = vec![0u32; hi - lo + 1];
        for rec in recs {
            let mut rp = rec.alignment_start().unwrap().get();
            for op in rec.cigar().as_ref() {
                match op.kind() {
                    Kind::Match | Kind::SequenceMatch | Kind::SequenceMismatch => {
                        for p in rp.max(lo)..(rp + op.len()).min(hi + 1) {
                            d[p - lo] += 1;
                        }
                        rp += op.len();
                    }
                    Kind::Deletion | Kind::Skip => rp += op.len(),
                    _ => {}
                }
            }
        }
        d
    }

    fn expect_range(cols: &Cols, lo: usize, hi: usize) -> ColList {
        cols.range(lo..=hi).map(|(p, s)| (*p, s.clone())).collect()
    }

    #[track_caller]
    fn assert_cols_eq(
        got: &[(usize, Vec<OracleSegment>)],
        exp: &[(usize, Vec<OracleSegment>)],
        ctx: &str,
    ) {
        for (i, (g, e)) in got.iter().zip(exp).enumerate() {
            assert!(
                g == e,
                "{ctx}: column #{i} differs\n got pos {} ({} segs): {:?}\n exp pos {} ({} segs): {:?}",
                g.0,
                g.1.len(),
                g.1,
                e.0,
                e.1.len(),
                e.1
            );
        }
        assert_eq!(got.len(), exp.len(), "{ctx}: column count");
    }

    fn region(spec: &str) -> Region {
        spec.parse().unwrap()
    }

    #[test]
    fn cg_fixture_has_the_intended_layouts() -> io::Result<()> {
        let data = make_data()?;
        let mut seen = 0;
        for (raw, rec) in data.raws.iter().zip(
            data.truth[0]
                .iter()
                .chain(data.truth[1].iter())
                .collect::<Vec<_>>(),
        ) {
            let Some(name) = rec.name().map(|n| n.to_string()) else {
                continue;
            };
            let eff = effective_cigar(raw)?;
            match name.as_str() {
                "cgI_long" | "cgi_long" => {
                    assert!(eff.from_cg && eff.n_ops > 65_535, "{name}: {eff:?}");
                    assert!(eff.off > 65_535, "{name}: payload offset {}", eff.off);
                    assert_eq!(u16::from_le_bytes([raw[12], raw[13]]), 2);
                    seen += 1;
                }
                "cgI_bigseq" => {
                    assert!(
                        eff.from_cg && eff.n_ops == 17 && eff.off > 65_535,
                        "{eff:?}"
                    );
                    seen += 1;
                }
                "cgi_tiny" => {
                    assert!(eff.from_cg && eff.n_ops == 8);
                    seen += 1;
                }
                "cgI_shortph" => {
                    assert!(eff.from_cg && eff.n_ops == 40);
                    let c = 32 + usize::from(raw[8]) + 4;
                    assert_eq!(
                        u32::from_le_bytes([raw[c], raw[c + 1], raw[c + 2], raw[c + 3]]),
                        (1 << 4) | 3
                    );
                    seen += 1;
                }
                "cg_absent" => {
                    assert!(!eff.from_cg);
                    seen += 1;
                }
                _ => assert!(!eff.from_cg || name.starts_with("cg"), "{name}"),
            }
        }
        assert_eq!(seen, 6);
        // CG:B,i really is a signed array.
        let signed = data
            .raws
            .iter()
            .any(|r| effective_cigar(r).is_ok_and(|e| e.from_cg && r[e.off - 5] == b'i'));
        assert!(signed, "no CG:B,i record in fixture");
        Ok(())
    }

    /// `par_pileup_windows` / `_fold` / `par_pileup` over several thread counts, window sizes,
    /// chunk sizes and `min_base_quality`, plus regions that only touch the tail of a CG read.
    #[test]
    fn cg_par_pileup_windows_match_decoded_oracle() -> io::Result<()> {
        let data = make_data()?;
        let fix = write_fixture(&data, IdxKind::Bai)?;
        let oracle0 = oracle_cols(&data, 0, 0);
        let oracle20 = oracle_cols(&data, 0, 20);
        let l1_end = data.cg_spans.iter().find(|s| s.0 == "cgI_long").unwrap().2;
        assert!(l1_end > 120_000);

        let regions = [
            (region("chr1:1-215000"), 1usize, 215_000usize),
            (
                region(&format!("chr1:{}-{}", l1_end - 40, l1_end + 60)),
                l1_end - 40,
                l1_end + 60,
            ),
            (
                region(&format!("chr1:{}-{}", l1_end, l1_end)),
                l1_end,
                l1_end,
            ),
            (region("chr1:95000-100000"), 95_000, 100_000),
        ];
        let configs: [(usize, usize, u64, u8); 4] = [
            (1, 1_000_000, 1 << 20, 0),
            (2, 40_000, 1 << 16, 0),
            (4, 7_001, 4096, 20),
            (8, 997, 1024, 0),
        ];
        for (ri, (reg, lo, hi)) in regions.iter().enumerate() {
            for &(threads, win, chunk, min_q) in &configs {
                if ri == 0 && win < 5_000 {
                    continue; // keep the debug runtime in check
                }
                let par = reader_for(&fix, threads, win, chunk)?;
                let cfg = PileupConfig::default().with_min_base_quality(min_q);
                let oracle = if min_q == 0 { &oracle0 } else { &oracle20 };
                let exp = expect_range(oracle, *lo, *hi);
                let ctx =
                    format!("region {ri} threads {threads} win {win} chunk {chunk} minq {min_q}");

                let parts = par.par_pileup_windows(
                    Some(std::slice::from_ref(reg)),
                    cfg,
                    Vec::new,
                    |acc, _t, col| {
                        acc.push((col.pos(), collect_col_segments(&col)));
                        Ok(())
                    },
                )?;
                let got: ColList = parts.into_iter().flatten().collect();
                assert_cols_eq(&got, &exp, &format!("par_pileup_windows {ctx}"));

                let parts = par.par_pileup_windows_fold(
                    Some(std::slice::from_ref(reg)),
                    cfg,
                    Vec::new,
                    |acc: &mut ColList, _t, col| {
                        acc.push((col.pos(), collect_col_segments(&col)));
                        Ok(())
                    },
                )?;
                let mut got: ColList = parts.into_iter().flatten().collect();
                got.sort_by_key(|c| c.0);
                assert_cols_eq(&got, &exp, &format!("par_pileup_windows_fold {ctx}"));

                if threads == 2 || ri > 0 {
                    let parts = par
                        .pileup(reg)
                        .config(cfg)
                        .map(|col| Ok((col.pos(), collect_col_segments(&col))))?;
                    let got: ColList = parts.into_iter().collect();
                    assert_cols_eq(&got, &exp, &format!("pileup().map {ctx}"));
                }
            }
        }
        Ok(())
    }

    #[test]
    fn cg_par_pileup_sites_match_decoded_oracle() -> io::Result<()> {
        let data = make_data()?;
        let fix = write_fixture(&data, IdxKind::Bai)?;
        let oracle = oracle_cols(&data, 0, 0);

        let mut targets: Vec<usize> = (15_000..215_000).step_by(1_009).collect();
        for (_, s, e) in &data.cg_spans {
            for d in [s.saturating_sub(1), *s, s + 1, e - 1, *e, e + 1] {
                targets.push(d);
            }
        }
        targets.sort_unstable();
        targets.dedup();
        let mut sites: Vec<Region> = targets
            .iter()
            .map(|&p| {
                let pos = Position::try_from(p).unwrap();
                Region::new("chr1", pos..=pos)
            })
            .collect();
        // A multi-base interval straddling the end of the first long read.
        let l1_end = data.cg_spans.iter().find(|s| s.0 == "cgI_long").unwrap().2;
        let a = Position::try_from(l1_end - 3).unwrap();
        let b = Position::try_from(l1_end + 3).unwrap();
        sites.push(Region::new("chr1", a..=b));
        let mut mask = vec![false; CHR1_LEN + 2];
        for &p in &targets {
            mask[p] = true;
        }
        for flag in &mut mask[l1_end - 3..=l1_end + 3] {
            *flag = true;
        }
        let exp: ColList = (1..=CHR1_LEN)
            .filter(|&p| mask[p])
            .filter_map(|p| oracle.get(&p).map(|s| (p, s.clone())))
            .collect();
        assert!(exp.len() > 100);

        for &(threads, chunk, merge_gap) in &[
            (1usize, 1u64 << 20, 1u64 << 20),
            (4, 4096, 0),
            (8, 1024, 64),
        ] {
            let par = ParallelReader::builder(&fix.bam_path)
                .threads(threads)
                .filter(RecordFilter::all())
                .plan_config(
                    PlanConfig::default()
                        .with_target_chunk_bytes(chunk)
                        .with_merge_gap_bytes(merge_gap),
                )
                .build()?;
            let cfg = PileupConfig::default();
            let parts = par.par_pileup_sites(&sites, cfg, Vec::new, |acc: &mut ColList, col| {
                acc.push((col.pos(), collect_col_segments(&col)));
                Ok(())
            })?;
            let got: ColList = parts.into_iter().flatten().collect();
            assert_cols_eq(&got, &exp, &format!("par_pileup_sites threads {threads}"));

            let parts =
                par.par_pileup_sites_fold(&sites, cfg, Vec::new, |acc: &mut ColList, col| {
                    acc.push((col.pos(), collect_col_segments(&col)));
                    Ok(())
                })?;
            let mut got: ColList = parts.into_iter().flatten().collect();
            got.sort_by_key(|c| c.0);
            assert_cols_eq(
                &got,
                &exp,
                &format!("par_pileup_sites_fold threads {threads}"),
            );
        }
        Ok(())
    }

    #[test]
    fn cg_par_depth_matches_decoded_oracle() -> io::Result<()> {
        let data = make_data()?;
        for kind in [IdxKind::Bai, IdxKind::Csi] {
            let fix = write_fixture(&data, kind)?;
            let l1_end = data.cg_spans.iter().find(|s| s.0 == "cgI_long").unwrap().2;
            let regs: [(usize, usize); 5] = [
                (1, 215_000),
                (l1_end - 100, l1_end + 100),
                (l1_end, l1_end),
                (95_000, 99_999),
                (l1_end + 5_000, l1_end + 6_000),
            ];
            for (threads, win, chunk) in [
                (1usize, 1_000_000usize, 1u64 << 20),
                (4, 9_001, 4096),
                (8, 1_000, 1024),
            ] {
                let par = reader_for(&fix, threads, win, chunk)?;
                for &(lo, hi) in &regs {
                    let reg = region(&format!("chr1:{lo}-{hi}"));
                    let exp = oracle_depth(&data.truth[0], lo, hi);
                    assert_eq!(
                        par.par_depth(&reg)?,
                        exp,
                        "par_depth {kind:?} threads {threads} win {win} [{lo},{hi}]"
                    );
                    let cat: Vec<u32> = par
                        .par_depth_windows(Some(std::slice::from_ref(&reg)), |_, d| Ok(d.to_vec()))?
                        .into_iter()
                        .flatten()
                        .collect();
                    assert_eq!(
                        cat, exp,
                        "par_depth_windows {kind:?} threads {threads} win {win} [{lo},{hi}]"
                    );
                }
            }
        }
        Ok(())
    }

    /// Same data through BAI *and* CSI readers in one `MultiBamReader`.
    #[test]
    fn cg_multi_bam_pileup_matches_decoded_oracle() -> io::Result<()> {
        let data = make_data()?;
        let fix_bai = write_fixture(&data, IdxKind::Bai)?;
        let fix_csi = write_fixture(&data, IdxKind::Csi)?;
        let oracle = oracle_cols(&data, 0, 0);
        let l1_end = data.cg_spans.iter().find(|s| s.0 == "cgI_long").unwrap().2;

        for &(threads, win, chunk) in &[(2usize, 30_001usize, 1u64 << 16), (4, 4_001, 4096)] {
            let multi = MultiBamReader::new(vec![
                reader_for(&fix_bai, threads, win, chunk)?,
                reader_for(&fix_csi, threads, win, chunk)?,
            ])?;
            for (lo, hi) in [(1usize, 215_000usize), (l1_end - 30, l1_end + 30)] {
                let reg = region(&format!("chr1:{lo}-{hi}"));
                let exp = expect_range(&oracle, lo, hi);
                let parts = multi.par_pileup_windows(
                    Some(std::slice::from_ref(&reg)),
                    PileupConfig::default(),
                    Vec::new,
                    |acc: &mut Vec<(usize, [Vec<OracleSegment>; 2])>, _t, col| {
                        let s0 = collect_col_segments(&col.sample(0));
                        let s1 = collect_col_segments(&col.sample(1));
                        assert_eq!(col.total_depth(), s0.len() + s1.len());
                        acc.push((col.pos(), [s0, s1]));
                        Ok(())
                    },
                )?;
                let got: Vec<_> = parts.into_iter().flatten().collect();
                for s in 0..2 {
                    let sample: ColList = got.iter().map(|(p, c)| (*p, c[s].clone())).collect();
                    assert_cols_eq(
                        &sample,
                        &exp,
                        &format!(
                            "multi windows sample {s} threads {threads} win {win} [{lo},{hi}]"
                        ),
                    );
                }
            }

            let mut targets: Vec<usize> = (20_000..215_000).step_by(1_511).collect();
            targets.extend([l1_end - 1, l1_end, l1_end + 1]);
            targets.sort_unstable();
            let sites: Vec<Region> = targets
                .iter()
                .map(|&p| {
                    let pos = Position::try_from(p).unwrap();
                    Region::new("chr1", pos..=pos)
                })
                .collect();
            let exp: ColList = targets
                .iter()
                .filter_map(|p| oracle.get(p).map(|s| (*p, s.clone())))
                .collect();
            let parts = multi.par_pileup_sites(
                &sites,
                PileupConfig::default(),
                Vec::new,
                |acc: &mut Vec<(usize, [Vec<OracleSegment>; 2])>, col| {
                    acc.push((
                        col.pos(),
                        [
                            collect_col_segments(&col.sample(0)),
                            collect_col_segments(&col.sample(1)),
                        ],
                    ));
                    Ok(())
                },
            )?;
            let got: Vec<_> = parts.into_iter().flatten().collect();
            for s in 0..2 {
                let sample: ColList = got.iter().map(|(p, c)| (*p, c[s].clone())).collect();
                assert_cols_eq(
                    &sample,
                    &exp,
                    &format!("multi sites sample {s} threads {threads}"),
                );
            }
        }
        Ok(())
    }

    /// Region queries, `par_query` and window record streams must select reads by their *true*
    /// reference span: a region touching only the tail of a CG read still returns it.
    #[test]
    fn cg_region_queries_use_the_resolved_span() -> io::Result<()> {
        let data = make_data()?;
        for kind in [IdxKind::Bai, IdxKind::Csi] {
            let fix = write_fixture(&data, kind)?;
            let all: Vec<(String, usize, usize)> = data.truth[0]
                .iter()
                .map(|r| {
                    (
                        r.name().unwrap().to_string(),
                        r.alignment_start().unwrap().get(),
                        true_end(r),
                    )
                })
                .collect();
            let overlapping = |lo: usize, hi: usize| -> Vec<String> {
                let mut v: Vec<String> = all
                    .iter()
                    .filter(|(_, s, e)| *s <= hi && *e >= lo)
                    .map(|(n, _, _)| n.clone())
                    .collect();
                v.sort();
                v
            };
            let mut ranges: Vec<(usize, usize)> = Vec::new();
            for (_, s, e) in &data.cg_spans {
                ranges.extend([
                    (*e, *e),
                    (e - 10, e + 10),
                    (e + 1, e + 500),
                    (*s - 20, *s),
                    (s + 5, s + 6),
                ]);
            }
            ranges.push((110_000, 112_000));

            for threads in [1usize, 4] {
                let par = reader_for(&fix, threads, 5_000, 8192)?;
                for &(lo, hi) in &ranges {
                    let exp = overlapping(lo, hi);
                    let reg = region(&format!("chr1:{lo}-{hi}"));

                    let rs = par.par_fetch_regions(std::slice::from_ref(&reg), |_t, stream| {
                        let mut v = Vec::new();
                        stream.for_each_record(|_i, rec| {
                            v.push(rec.name().unwrap().to_string());
                            Ok(())
                        })?;
                        Ok(v)
                    })?;
                    let mut got: Vec<String> = rs.into_iter().flatten().collect();
                    got.sort();
                    assert_eq!(
                        got, exp,
                        "par_fetch_regions {kind:?} threads {threads} [{lo},{hi}]"
                    );

                    let mut got: Vec<String> = par.par_query_filter_map(&reg, |rec| {
                        Ok(Some(rec.name().unwrap().to_string()))
                    })?;
                    got.sort();
                    assert_eq!(
                        got, exp,
                        "par_query_filter_map {kind:?} threads {threads} [{lo},{hi}]"
                    );

                    // Window streams: reads overlapping each fetch interval, deduplicated by emit start.
                    let wins = par.par_windows(Some(std::slice::from_ref(&reg)), |task, ws| {
                        let (fs, fe) = task.fetch_range();
                        let mut v = Vec::new();
                        ws.for_each_record(|rec| {
                            v.push(rec.name().unwrap().to_string());
                            Ok(())
                        })?;
                        v.sort();
                        Ok((fs, fe, v))
                    })?;
                    for (fs, fe, got) in wins {
                        assert_eq!(
                            got,
                            overlapping(fs, fe),
                            "par_windows {kind:?} threads {threads} fetch [{fs},{fe}] of [{lo},{hi}]"
                        );
                    }
                }
            }
        }
        Ok(())
    }

    fn mk_raw(tid: i32, pos: i32, stored: &[u32], l_seq: i32, aux: &[u8]) -> Vec<u8> {
        let name = b"r\0";
        let mut v = Vec::new();
        v.extend(tid.to_le_bytes());
        v.extend(pos.to_le_bytes());
        v.push(name.len() as u8);
        v.push(30);
        v.extend(0u16.to_le_bytes());
        v.extend((stored.len() as u16).to_le_bytes());
        v.extend(0u16.to_le_bytes());
        v.extend(l_seq.to_le_bytes());
        v.extend((-1i32).to_le_bytes());
        v.extend((-1i32).to_le_bytes());
        v.extend(0i32.to_le_bytes());
        v.extend(name);
        for c in stored {
            v.extend(c.to_le_bytes());
        }
        let l = l_seq.max(0) as usize;
        v.extend(vec![0x11u8; l.div_ceil(2)]);
        v.extend(vec![30u8; l]);
        v.extend(aux);
        v
    }

    fn cg_tag(sub: u8, ops: &[u32]) -> Vec<u8> {
        let mut a = vec![b'C', b'G', b'B', sub];
        a.extend((ops.len() as u32).to_le_bytes());
        for o in ops {
            a.extend(o.to_le_bytes());
        }
        a
    }

    /// Public span APIs follow `htslib` (`bam_tag2cigar`) for every raw layout.
    #[test]
    fn cg_public_span_apis_are_htslib_exact_for_raw_records() -> io::Result<()> {
        const M: u32 = 0;
        const D: u32 = 2;
        const N: u32 = 3;
        const S: u32 = 4;
        let op = |c: u32, l: u32| (l << 4) | c;
        let real = [op(M, 10), op(D, 3), op(M, 7)]; // span 20, query 17
        let l_seq = 17;
        let ph = |k: u32, n: u32| [op(S, k), op(N, n)];

        // The stored placeholder says 99N so a resolved CG (span 20) is distinguishable from the
        // stored CIGAR (span 99).
        // (stored, aux, tid, pos, expected span, expected query span, noodles agrees, label)
        type Case = (
            Vec<u32>,
            Vec<u8>,
            i32,
            i32,
            usize,
            usize,
            bool,
            &'static str,
        );
        let cases: Vec<Case> = vec![
            (
                ph(17, 99).to_vec(),
                cg_tag(b'I', &real),
                0,
                5,
                20,
                17,
                true,
                "canonical B,I",
            ),
            (
                ph(17, 99).to_vec(),
                cg_tag(b'i', &real),
                0,
                5,
                20,
                17,
                true,
                "canonical B,i",
            ),
            (
                ph(17, 99).to_vec(),
                cg_tag(b'S', &[0]),
                0,
                5,
                99,
                17,
                false,
                "B,S stays stored",
            ),
            (ph(17, 99).to_vec(), vec![], 0, 5, 99, 17, true, "no CG tag"),
            (
                ph(17, 99).to_vec(),
                cg_tag(b'I', &real),
                -1,
                5,
                99,
                17,
                false,
                "tid < 0 stays stored",
            ),
            (
                ph(17, 99).to_vec(),
                cg_tag(b'I', &real),
                0,
                -1,
                99,
                17,
                false,
                "pos < 0 stays stored",
            ),
            (
                ph(17, 99).to_vec(),
                cg_tag(b'I', &[op(M, 17)]),
                0,
                5,
                99,
                17,
                false,
                "CG shorter than n_cigar",
            ),
            (
                vec![op(S, 17), op(M, 4), op(N, 99)],
                cg_tag(b'I', &real),
                0,
                5,
                20,
                17,
                true,
                "3-op stored, CG resolves",
            ),
            (
                vec![op(S, 17), op(M, 99)],
                cg_tag(b'I', &real),
                0,
                5,
                20,
                17,
                true,
                "2-op, second op not N",
            ),
            (
                vec![op(S, 17)],
                cg_tag(b'I', &real),
                0,
                5,
                20,
                17,
                true,
                "lone l_seq S resolves",
            ),
            (
                vec![op(M, 17)],
                cg_tag(b'I', &real),
                0,
                5,
                17,
                17,
                true,
                "normal 1-op ignores CG",
            ),
        ];
        for (stored, aux, tid, pos, span, qspan, noodles_agrees, what) in cases {
            let raw = mk_raw(tid, pos, &stored, l_seq, &aux);
            let rr = RawRecord::from_raw_bytes(&raw)?;
            assert_eq!(rr.alignment_span_fast()?, Some(span), "{what}: raw span");
            assert_eq!(
                rr.query_alignment_span_fast()?,
                Some(qspan),
                "{what}: raw qspan"
            );
            if pos >= 0 {
                assert_eq!(
                    rr.alignment_end_fast().transpose()?.map(|p| p.get()),
                    Some(pos as usize + span),
                    "{what}: raw end"
                );
            }
            // `RecordRef` / `Record` only see noodles' accessors: identical except where noodles
            // itself already resolved the canonical layout against `htslib`'s rules (documented).
            if noodles_agrees {
                let rf = rr.as_record_ref();
                assert_eq!(rf.alignment_span_fast()?, Some(span), "{what}: ref span");
                assert_eq!(
                    rf.query_alignment_span_fast()?,
                    Some(qspan),
                    "{what}: ref qspan"
                );
                let owned = rr.to_bam_record()?;
                assert_eq!(
                    owned.alignment_span_fast()?,
                    Some(span),
                    "{what}: owned span"
                );
                assert_eq!(
                    owned.alignment_end_fast().transpose()?,
                    rr.alignment_end_fast().transpose()?,
                    "{what}: owned end"
                );
            }
        }
        Ok(())
    }

    /// `PileupSegment` exposes both CIGARs; the stored one is the placeholder.
    #[test]
    fn cg_pileup_segment_cigar_accessors() -> io::Result<()> {
        let data = make_data()?;
        let fix = write_fixture(&data, IdxKind::Bai)?;
        let par = reader_for(&fix, 2, 50_000, 1 << 16)?;
        let reg = region("chr1:20001-20010");
        let long_truth = data.truth[0]
            .iter()
            .find(|r| r.name().unwrap() == "cgI_long")
            .unwrap();
        let mut real_bytes = Vec::new();
        for op in long_truth.cigar().as_ref() {
            let c = match op.kind() {
                Kind::Match => 0u32,
                Kind::Insertion => 1,
                Kind::Deletion => 2,
                Kind::Skip => 3,
                Kind::SoftClip => 4,
                _ => unreachable!(),
            };
            real_bytes.extend((((op.len() as u32) << 4) | c).to_le_bytes());
        }
        let seen = AtomicUsize::new(0);
        par.par_pileup(&reg, |col| {
            for seg in col.segments() {
                if seg.raw_name_bytes() == b"cgI_long" {
                    assert_eq!(seg.cigar_bytes().len(), 8, "stored placeholder");
                    assert!(
                        seg.effective_cigar_bytes() == real_bytes.as_slice(),
                        "effective CIGAR is not the decoded CG CIGAR ({} vs {} bytes)",
                        seg.effective_cigar_bytes().len(),
                        real_bytes.len()
                    );
                    seen.fetch_add(1, Ordering::Relaxed);
                } else {
                    assert!(seg.effective_cigar_bytes() == seg.cigar_bytes());
                }
            }
            Ok(())
        })?;
        assert!(seen.load(Ordering::Relaxed) >= 8);
        Ok(())
    }

    // ------------------------------------------------------------------------------------------
    // Normal-read regression: output must be byte-identical to the pre-CG implementation.
    // ------------------------------------------------------------------------------------------

    fn fnv_update(h: &mut u64, bytes: &[u8]) {
        for &b in bytes {
            *h = (*h ^ u64::from(b)).wrapping_mul(0x0000_0100_0000_01b3);
        }
    }

    /// Hashes every observable of every pileup column / depth / region-record of a fixture made of
    /// normal reads only. The golden constants were produced by the implementation before the CG
    /// changes (`git stash`-free: a worktree of the previous HEAD).
    #[test]
    fn cg_normal_reads_output_is_byte_identical_to_before() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let mut rng = TestRng::new(0x6011_DE17_0000_0001);
        let mut recs: Vec<RecordBuf> = Vec::new();
        for i in 0..900usize {
            let pos = Position::try_from(rng.gen_range(150_000) + 1).unwrap();
            recs.push(build_random_read(
                &mut rng,
                &format!("g_{i}"),
                Some(0),
                Some(pos),
                None,
                None,
                200_000,
            )?);
        }
        // Plain long-ish reads (single op) so the 1-op fast paths are covered too.
        for i in 0..300usize {
            let pos = 1_000 + i * 411;
            recs.push(
                RecordBuf::builder()
                    .set_name(format!("p_{i}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(pos).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar([Op::new(Kind::Match, 250)].into_iter().collect())
                    .set_sequence(Sequence::from(rand_seq(&mut rng, 250)))
                    .set_quality_scores(QualityScores::from(vec![33u8; 250]))
                    .build(),
            );
        }
        recs.sort_by_key(|r| r.alignment_start().unwrap().get());
        let fix = TempBamFixture::create(&header, &recs, true)?;

        let mut h = 0xcbf2_9ce4_8422_2325u64;
        for (threads, win) in [(1usize, 1_000_000usize), (4, 3_001)] {
            let par = reader_for(&fix, threads, win, 8192)?;
            let reg = region("chr1:1-160000");
            let parts = par.par_pileup_windows(
                Some(std::slice::from_ref(&reg)),
                PileupConfig::default(),
                Vec::new,
                |acc: &mut Vec<u8>, _t, col| {
                    acc.extend((col.pos() as u64).to_le_bytes());
                    for s in col.segments() {
                        fnv_update_seg(acc, &s);
                    }
                    Ok(())
                },
            )?;
            for p in parts {
                fnv_update(&mut h, &p);
            }
            let depth = par.par_depth(&reg)?;
            for d in depth {
                fnv_update(&mut h, &d.to_le_bytes());
            }
            let mut names = par.par_query_filter_map(&region("chr1:50000-60000"), |r| {
                Ok(Some((
                    r.alignment_end_fast().transpose()?.map(|p| p.get()),
                    r.alignment_span_fast()?,
                )))
            })?;
            names.sort();
            fnv_update(&mut h, format!("{names:?}").as_bytes());
        }
        eprintln!("normal-read golden hash: {h:#018x}");
        assert_eq!(h, GOLDEN_NORMAL_HASH, "normal-read output changed");
        Ok(())
    }

    fn fnv_update_seg(acc: &mut Vec<u8>, s: &crate::PileupSegment<'_>) {
        acc.extend(s.raw_name_bytes());
        acc.extend((s.query_pos().map_or(u64::MAX, |q| q as u64)).to_le_bytes());
        acc.push(s.base().unwrap_or(0));
        acc.push(s.qual().unwrap_or(0xFF));
        acc.push(
            u8::from(s.is_del())
                | u8::from(s.is_refskip()) << 1
                | u8::from(s.is_head()) << 2
                | u8::from(s.is_tail()) << 3,
        );
        match s.indel() {
            Indel::None => acc.push(0),
            Indel::Insertion(n) => {
                acc.push(1);
                acc.extend((n as u64).to_le_bytes());
            }
            Indel::Deletion(n) => {
                acc.push(2);
                acc.extend((n as u64).to_le_bytes());
            }
        }
        let mut ins = Vec::new();
        let _ = s.write_inserted_bases(&mut ins);
        acc.extend(ins);
        acc.extend(s.cigar_bytes());
    }

    /// Re-baselined when `indel()` / inserted bases were made htslib-exact for adjacent `D` / `I`
    /// ops, `I P I` and `N` + `D`/`I` (random reads contain them). With the indel fields left out
    /// of the hash, the old (`0xb1fc_500b_8855_49e1`) and the new implementation hash identically.
    const GOLDEN_NORMAL_HASH: u64 = 0x681a_06de_d98f_6ea5;
}

// =============================================================================================
// Stage 3a: htslib-exact `max_depth` admission in the window-mode single-BAM pileup.
//
// Oracle: the whole-contig filtered, mapped reads in file order go through `HtsPlpSim` (a literal
// port of htslib's `bam_plp` iterator); the columns are rebuilt from the kept reads with
// `build_oracle_columns`. Every API / window / index configuration must reproduce them exactly.
//
// `NOODLES_BAM_PAR_FULL_MATRIX=1` runs the full cartesian matrix (release builds; debug builds run
// a larger sample), `NOODLES_BAM_PAR_MATRIX_SEED=<u64>` replays a sample (the seed is printed).
// =============================================================================================
mod pileup_admission_windows {
    use super::admission_suite::htslib_kept_of;
    use super::depth_per_region::plan_and_forced_restarts;
    use super::*;
    use csi::binning_index::index::reference_sequence::index::BinnedIndex;
    use noodles_bam::Index as BamIndex;
    use std::{collections::HashMap, sync::Mutex};

    pub(super) const LENS: [usize; 4] = [150_000, 90_000, 60_000, 30_000];
    pub(super) const FNV: u64 = 0xcbf2_9ce4_8422_2325;
    pub(super) const FNV_P: u64 = 0x0000_0100_0000_01b3;
    pub(super) const DEPTHS: [usize; 6] = [0, 1, 5, 50, 8000, usize::MAX];

    pub(super) fn scaled<T>(release: T, debug: T) -> T {
        if cfg!(debug_assertions) {
            debug
        } else {
            release
        }
    }

    pub(super) fn full_matrix() -> bool {
        std::env::var("NOODLES_BAM_PAR_FULL_MATRIX").is_ok_and(|v| v == "1")
    }

    pub(super) fn matrix_seed() -> u64 {
        let seed = std::env::var("NOODLES_BAM_PAR_MATRIX_SEED")
            .ok()
            .and_then(|v| v.parse().ok())
            .unwrap_or_else(|| {
                std::time::SystemTime::now()
                    .duration_since(std::time::UNIX_EPOCH)
                    .map_or(1, |d| d.as_nanos() as u64)
            });
        eprintln!("NOODLES_BAM_PAR_MATRIX_SEED={seed}");
        seed
    }

    // ---------------------------------------------------------------------------------------
    // Synthetic reads
    // ---------------------------------------------------------------------------------------

    pub(super) type Cigar = Vec<(Kind, usize)>;

    #[derive(Clone, Debug)]
    pub(super) struct Fx {
        pub(super) tid: Option<usize>,
        pub(super) pos0: usize,
        pub(super) flag: u16,
        pub(super) cigar: Cigar,
    }

    pub(super) fn m(n: usize) -> Cigar {
        vec![(Kind::Match, n)]
    }

    pub(super) fn zero_span(rng: &mut TestRng) -> Cigar {
        match rng.gen_range(3) {
            0 => vec![],
            1 => vec![(Kind::SoftClip, 10)],
            _ => vec![(Kind::SoftClip, 5), (Kind::Insertion, 5)],
        }
    }

    /// Short-read CIGARs (reference span <= 150 when `short`, up to 250 otherwise).
    pub(super) fn varied(rng: &mut TestRng, short: bool) -> Cigar {
        match rng.gen_range(6) {
            0 => m(60),
            1 => vec![(Kind::SoftClip, 5), (Kind::Match, 50)],
            2 => vec![(Kind::Match, 30), (Kind::Insertion, 2), (Kind::Match, 30)],
            3 => vec![(Kind::Match, 20), (Kind::Deletion, 3), (Kind::Match, 40)],
            4 if short => m(80),
            4 => vec![(Kind::Match, 25), (Kind::Skip, 200), (Kind::Match, 25)],
            _ => vec![
                (Kind::SequenceMatch, 10),
                (Kind::SequenceMismatch, 3),
                (Kind::Match, 30),
            ],
        }
    }

    /// Mostly plain flags, ~15% rejected by `RecordFilter::mapped_primary` (secondary, duplicate,
    /// QC-fail, supplementary).
    pub(super) fn flag_mix(rng: &mut TestRng) -> u16 {
        match rng.gen_range(24) {
            0 => 1024,
            1 => 256,
            2 => 512,
            3 => 2048,
            4..=6 => 16,
            _ => 0,
        }
    }

    pub(super) fn push(v: &mut Vec<Fx>, tid: usize, pos0: usize, flag: u16, cigar: Cigar) {
        v.push(Fx {
            tid: Some(tid),
            pos0,
            flag,
            cigar,
        });
    }

    /// `n` reads at one start with the filter/zero-span/unmapped mix; the first read is
    /// `first_zero_span` (zero reference span) when asked, so the first *kept* read at the start
    /// has no span.
    pub(super) fn pile(
        v: &mut Vec<Fx>,
        rng: &mut TestRng,
        tid: usize,
        pos0: usize,
        n: usize,
        len: usize,
        first_zero_span: bool,
    ) {
        for i in 0..n {
            let (flag, cigar) = if i == 0 && first_zero_span {
                (0, vec![(Kind::SoftClip, 10)])
            } else if i % 97 == 50 {
                (0, zero_span(rng))
            } else if i % 53 == 9 {
                (4, m(len))
            } else if i % 11 == 5 {
                (1024, m(len))
            } else if i % 13 == 7 {
                (256, m(len))
            } else {
                ([0, 16][i % 2], m(len))
            };
            push(v, tid, pos0, flag, cigar);
        }
    }

    /// Deep piles, long reads, leaf-boundary reads, gaps, zero-span / unmapped / filtered reads on
    /// 3 contigs plus an empty fourth contig and trailing unplaced reads.
    pub(super) fn deep_reads(rng: &mut TestRng) -> Vec<Fx> {
        let mut v = Vec::new();

        // Contig 0: the `tid 0 / pos 0` iterator quirk. Mapped, placed-unmapped, zero-span at 0.
        push(&mut v, 0, 0, 0, m(30));
        push(&mut v, 0, 0, 4, m(30));
        push(&mut v, 0, 0, 0, vec![(Kind::SoftClip, 10)]);
        for _ in 0..11 {
            push(&mut v, 0, 0, 0, m(30));
        }
        // Background with a gap (100k..110k and the tail) and every flavour of flag.
        for i in 0..scaled(2500, 1200) {
            let pos0 = 20 + i * 37 + rng.gen_range(30);
            if pos0 > 99_000 {
                break;
            }
            let (flag, cigar) = match rng.gen_range(40) {
                0 => (0, zero_span(rng)),
                1 => (4, m(25)),
                _ => (flag_mix(rng), varied(rng, false)),
            };
            push(&mut v, 0, pos0, flag, cigar);
        }
        // Reads at leaf starts +-1 and +1024 +-1 for 2^14 and 2^12 leaves (two reads per start).
        for (shift, ks) in [
            (14usize, vec![1usize, 2, 3, 5, 8]),
            (12, vec![1, 3, 9, 20, 30]),
        ] {
            for k in ks {
                let y = k << shift;
                for off in [-1i64, 0, 1, 1023, 1024, 1025] {
                    for _ in 0..2 {
                        push(&mut v, 0, (y as i64 + off) as usize, 0, m(70));
                    }
                }
            }
        }
        // Long reads (20-60 kb) starting at leaf-ish positions; one with a 30 kb `N`.
        for (pos0, cigar) in [
            (16_383, m(20_000)),
            (17_408, m(25_000)),
            (32_769, m(35_000)),
            (40_000, m(60_000)),
            (4_097, m(21_000)),
            (
                50_000,
                vec![(Kind::Match, 100), (Kind::Skip, 30_000), (Kind::Match, 100)],
            ),
            (70_000, m(20_000)),
        ] {
            push(&mut v, 0, pos0, 0, cigar);
        }
        // Piles: far above max_depth 8000 (with a zero-span first read), then piles at nearby starts
        // whose predecessors still count (end == next start), then one far enough to be free.
        let big = scaled(20_000, 9_000);
        pile(&mut v, rng, 0, 66_036, big, 20, true);
        pile(&mut v, rng, 0, 66_041, 20, 20, false);
        pile(&mut v, rng, 0, 66_056, 20, 20, false);
        pile(&mut v, rng, 0, 66_070, 15, 20, false);
        // Piles of d-1, d, d+1, d+2 reads for max_depth d in {1, 5, 50}.
        let mut at = 104_000;
        for d in [1usize, 5, 50] {
            for sz in [d.saturating_sub(1).max(1), d, d + 1, d + 2] {
                pile(&mut v, rng, 0, at, sz, 20, false);
                at += 1_500;
            }
        }
        if !cfg!(debug_assertions) {
            for sz in [7_999usize, 8_000, 8_001] {
                pile(&mut v, rng, 0, at, sz, 20, false);
                at += 1_500;
            }
        }
        // Placed-unmapped reads anywhere (some inside piles' starts).
        for _ in 0..60 {
            let pos0 = rng.gen_range(100_000);
            push(
                &mut v,
                0,
                pos0,
                4,
                if pos0.is_multiple_of(3) {
                    vec![]
                } else {
                    m(25)
                },
            );
        }
        push(&mut v, 0, 66_036, 4, m(20));
        push(&mut v, 0, 66_041, 4, m(20));

        // Contig 1: reads at 0 (tid != 0, no quirk), a 40 kb read from 0, long read to 80 kb.
        push(&mut v, 1, 0, 0, vec![(Kind::SoftClip, 10)]);
        for _ in 0..6 {
            push(&mut v, 1, 0, 0, m(25));
        }
        push(&mut v, 1, 0, 0, m(40_000));
        push(&mut v, 1, 20_000, 0, m(60_000));
        for i in 0..scaled(1500, 800) {
            let pos0 = 100 + i * 55 + rng.gen_range(20);
            push(&mut v, 1, pos0, flag_mix(rng), varied(rng, false));
        }
        pile(&mut v, rng, 1, 70_000, 6, 20, false);
        pile(&mut v, rng, 1, 72_000, 51, 20, false);

        // Contig 2: reads at 0, a 25 kb read, background.
        push(&mut v, 2, 0, 0, vec![]);
        for _ in 0..5 {
            push(&mut v, 2, 0, 0, m(25));
        }
        push(&mut v, 2, 10_000, 0, m(25_000));
        for i in 0..scaled(600, 300) {
            push(&mut v, 2, 100 + i * 90, flag_mix(rng), varied(rng, false));
        }

        // Contig 3 stays empty. Trailing unplaced unmapped reads.
        for _ in 0..4 {
            v.push(Fx {
                tid: None,
                pos0: 0,
                flag: 4,
                cigar: vec![],
            });
        }
        v
    }

    /// 30x of ~100 bp reads on three contigs (all reads <= 150 bp, ~5% filtered, a few zero-span
    /// and placed-unmapped reads).
    pub(super) fn short30x_reads(rng: &mut TestRng) -> Vec<Fx> {
        let mut v = Vec::new();
        let lens = [
            scaled(60_000, 20_000),
            scaled(20_000, 8_000),
            scaled(10_000, 4_000),
        ];
        push(&mut v, 0, 0, 0, m(100));
        push(&mut v, 0, 0, 0, m(100));
        for (tid, &len) in lens.iter().enumerate() {
            for j in 0..(len - 120) / 10 {
                for _ in 0..3 {
                    let pos0 = j * 10 + rng.gen_range(10);
                    let (flag, cigar) = match rng.gen_range(150) {
                        0 => (0, zero_span(rng)),
                        1 => (4, m(100)),
                        2..=7 => (1024, m(100)),
                        _ if rng.gen_range(8) == 0 => {
                            ([0, 16][rng.gen_range(2)], varied(rng, true))
                        }
                        _ => ([0, 16][rng.gen_range(2)], m(100)),
                    };
                    push(&mut v, tid, pos0, flag, cigar);
                }
            }
        }
        v
    }

    pub(super) fn header() -> sam::Header {
        let mut hdr_map = Map::<SamHeaderRecord>::default();
        hdr_map
            .other_fields_mut()
            .insert(SORT_ORDER, COORDINATE.into());
        let mut b = sam::Header::builder().set_header(hdr_map);
        for (i, len) in LENS.iter().enumerate() {
            b = b.add_reference_sequence(
                format!("c{i}"),
                Map::<ReferenceSequence>::new(NonZero::new(*len).unwrap()),
            );
        }
        b.build()
    }

    pub(super) fn ref_span(cigar: &Cigar) -> usize {
        cigar
            .iter()
            .filter(|(k, _)| {
                matches!(
                    k,
                    Kind::Match
                        | Kind::SequenceMatch
                        | Kind::SequenceMismatch
                        | Kind::Deletion
                        | Kind::Skip
                )
            })
            .map(|c| c.1)
            .sum()
    }

    pub(super) fn to_record(i: usize, f: &Fx, rng: &mut TestRng) -> RecordBuf {
        let qlen = if f.cigar.is_empty() {
            6
        } else {
            f.cigar
                .iter()
                .filter(|(k, _)| {
                    matches!(
                        k,
                        Kind::Match
                            | Kind::Insertion
                            | Kind::SoftClip
                            | Kind::SequenceMatch
                            | Kind::SequenceMismatch
                    )
                })
                .map(|c| c.1)
                .sum()
        };
        let seq: Vec<u8> = (0..qlen).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
        let qual: Vec<u8> = (0..qlen).map(|_| 2 + rng.gen_range(40) as u8).collect();
        let mut b = RecordBuf::builder()
            .set_name(format!("r{i}"))
            .set_flags(Flags::from(f.flag))
            .set_cigar(f.cigar.iter().map(|&(k, l)| Op::new(k, l)).collect())
            .set_sequence(Sequence::from(seq))
            .set_quality_scores(QualityScores::from(qual));
        if let Some(tid) = f.tid {
            b = b
                .set_reference_sequence_id(tid)
                .set_alignment_start(Position::try_from(f.pos0 + 1).unwrap())
                .set_mapping_quality(MappingQuality::new(60).unwrap());
        }
        b.build()
    }

    // ---------------------------------------------------------------------------------------
    // Fixture: one BAM, BAI + CSI(14) + CSI(12) built from the true spans (htslib semantics)
    // ---------------------------------------------------------------------------------------

    pub(super) fn build_indexes(bam: &Path, fxs: &[Fx]) -> io::Result<[Arc<BamIndex>; 3]> {
        let mut reader = File::open(bam).map(noodles_bam::io::Reader::new)?;
        let hdr = reader.read_header()?;
        let n_ref = hdr.reference_sequences().len();
        let mut bai_ix = Indexer::default();
        let mut csi_ix = [
            Indexer::<BinnedIndex>::new(14, 5).unwrap(),
            Indexer::<BinnedIndex>::new(12, 5).unwrap(),
        ];
        // (tid, start1, end1, chunk start) of mapped reads, for the htslib-style CSI `loffset`s.
        let mut mapped: Vec<(usize, usize, usize, bgzf::VirtualPosition)> = Vec::new();
        let mut chunk_start = reader.get_ref().virtual_position();
        let mut rec = Record::default();
        for f in fxs {
            assert_ne!(reader.read_record(&mut rec)?, 0, "BAM shorter than fixture");
            let chunk_end = reader.get_ref().virtual_position();
            let is_mapped = f.flag & 4 == 0;
            let ctx = f.tid.map(|tid| {
                let s = f.pos0 + 1;
                let e = if is_mapped {
                    s + ref_span(&f.cigar).max(1) - 1
                } else {
                    s
                };
                (
                    tid,
                    Position::try_from(s).unwrap(),
                    Position::try_from(e).unwrap(),
                    is_mapped,
                )
            });
            let chunk = Chunk::new(chunk_start, chunk_end);
            bai_ix.add_record(ctx, chunk).map_err(io::Error::other)?;
            for ix in &mut csi_ix {
                ix.add_record(ctx, chunk).map_err(io::Error::other)?;
            }
            if let (Some((tid, s, e, true)), true) = (ctx, is_mapped) {
                mapped.push((tid, s.get(), e.get(), chunk_start));
            }
            chunk_start = chunk_end;
        }
        let bai_idx: bai::Index = bai_ix.build(n_ref);
        let [c14, c12] = csi_ix;
        let csi_of =
            |ix: Indexer<BinnedIndex>, ms: u8| -> csi::binning_index::index::Index<BinnedIndex> {
                use csi::binning_index::{ReferenceSequence as _, index::ReferenceSequence};
                let full = ix.build(n_ref);
                let mut refs = Vec::new();
                for (tid, f) in full.reference_sequences().iter().enumerate() {
                    let recs: Vec<_> = mapped.iter().filter(|r| r.0 == tid).collect();
                    let n_win = recs
                        .iter()
                        .map(|r| ((r.2 - 1) >> ms) + 1)
                        .max()
                        .unwrap_or(0);
                    let mut off = vec![u64::MAX; n_win];
                    for &&(_, s, e, cs) in &recs {
                        for slot in &mut off[((s - 1) >> ms)..=((e - 1) >> ms)] {
                            if *slot == u64::MAX {
                                *slot = u64::from(cs);
                            }
                        }
                    }
                    for l in (0..n_win.saturating_sub(1)).rev() {
                        if off[l] == u64::MAX {
                            off[l] = off[l + 1];
                        }
                    }
                    let first_bin = [0usize, 1, 9, 73, 585, 4681];
                    let mut loffs = BinnedIndex::default();
                    for &bin in f.bins().keys() {
                        let lvl = (0..6).rev().find(|&l| first_bin[l] <= bin).unwrap();
                        let bot = (bin - first_bin[lvl]) << (3 * (5 - lvl));
                        let v = if bot < n_win { off[bot] } else { 0 };
                        loffs.insert(bin, bgzf::VirtualPosition::from(v));
                    }
                    refs.push(ReferenceSequence::new(
                        f.bins().clone(),
                        loffs,
                        f.metadata().cloned(),
                    ));
                }
                csi::binning_index::index::Index::builder()
                    .set_min_shift(ms)
                    .set_depth(5)
                    .set_reference_sequences(refs)
                    .set_unplaced_unmapped_record_count(0)
                    .build()
            };
        Ok([
            Arc::new(BamIndex::Bai(bai_idx)),
            Arc::new(BamIndex::Csi(csi_of(c14, 14))),
            Arc::new(BamIndex::Csi(csi_of(c12, 12))),
        ])
    }

    pub(super) fn filter_of(id: u8) -> RecordFilter {
        if id == 0 {
            RecordFilter::all()
        } else {
            RecordFilter::mapped_primary()
        }
    }

    #[derive(Clone, Copy, Debug, Eq, PartialEq)]
    pub(super) struct ColSig {
        pub(super) tid: u32,
        pub(super) pos: u32,
        pub(super) depth: u32,
        pub(super) hash: u64,
    }

    #[allow(clippy::too_many_arguments)]
    pub(super) fn seg_hash(
        name: &[u8],
        qpos: Option<usize>,
        base: Option<u8>,
        qual: Option<u8>,
        flags: [bool; 4],
        indel: Indel,
        inserted: &[u8],
    ) -> u64 {
        let mut h = FNV;
        let mut mix = |v: u64| {
            h = (h ^ v).wrapping_mul(FNV_P);
            h ^= h >> 29;
        };
        for &b in name {
            mix(u64::from(b));
        }
        mix(qpos.map_or(u64::MAX, |q| q as u64));
        mix(base.map_or(1 << 20, u64::from));
        mix(qual.map_or(1 << 21, u64::from));
        for f in flags {
            mix(u64::from(f));
        }
        mix(match indel {
            Indel::None => 0,
            Indel::Insertion(n) => 1 + 4 * n as u64,
            Indel::Deletion(n) => 2 + 4 * n as u64,
        });
        for &b in inserted {
            mix(u64::from(b) | 1 << 24);
        }
        h
    }

    pub(super) fn fold(h: u64, seg: u64) -> u64 {
        (h ^ seg).wrapping_mul(FNV_P).rotate_left(17)
    }

    pub(super) fn col_sig(col: &crate::PileupColumn<'_>) -> ColSig {
        let mut h = FNV;
        let mut ins = Vec::new();
        for s in col.segments() {
            ins.clear();
            let _ = s.write_inserted_bases(&mut ins);
            h = fold(
                h,
                seg_hash(
                    s.raw_name_bytes(),
                    s.query_pos(),
                    s.base(),
                    s.qual(),
                    [s.is_del(), s.is_refskip(), s.is_head(), s.is_tail()],
                    s.indel(),
                    &ins,
                ),
            );
        }
        ColSig {
            tid: col.reference_sequence_id() as u32,
            pos: col.pos() as u32,
            depth: col.depth() as u32,
            hash: h,
        }
    }

    /// What one read adds to one column: its segment hash (and what `min_base_quality` needs).
    pub(super) struct Contrib {
        pub(super) pos: u32,
        pub(super) hash: u64,
        pub(super) qual: Option<u8>,
        pub(super) del_or_skip: bool,
    }

    /// `(filter id, max_depth, min_base_quality)` -> expected columns.
    pub(super) type ExpectedCache = HashMap<(u8, usize, u8), Arc<Vec<ColSig>>>;

    pub(super) struct Scn {
        pub(super) recs: Vec<RecordBuf>,
        pub(super) fix: TempBamFixture,
        pub(super) idx: [Arc<BamIndex>; 3],
        /// `build_oracle_columns` of each read on its own, computed once.
        pub(super) contribs: std::sync::OnceLock<Vec<Vec<Contrib>>>,
        pub(super) exp: Mutex<ExpectedCache>,
    }

    impl Scn {
        pub(super) fn build(mut fxs: Vec<Fx>, seed: u64) -> Scn {
            fxs.sort_by_key(|f| (f.tid.unwrap_or(usize::MAX), f.pos0));
            let mut rng = TestRng::new(seed);
            let recs: Vec<RecordBuf> = fxs
                .iter()
                .enumerate()
                .map(|(i, f)| to_record(i, f, &mut rng))
                .collect();
            let fix = TempBamFixture::create(&header(), &recs, false).unwrap();
            let idx = build_indexes(&fix.bam_path, &fxs).unwrap();
            Scn {
                recs,
                fix,
                idx,
                contribs: std::sync::OnceLock::new(),
                exp: Mutex::new(HashMap::new()),
            }
        }

        /// What every read adds to each column it covers (`build_oracle_columns` of the read on
        /// its own), computed once.
        pub(super) fn contribs(&self) -> &[Vec<Contrib>] {
            self.contribs.get_or_init(|| {
                self.recs
                    .iter()
                    .map(|rec| {
                        let Some(tid) = rec.reference_sequence_id() else {
                            return Vec::new();
                        };
                        let mut out = Vec::new();
                        for (pos, segs) in
                            build_oracle_columns(std::slice::from_ref(rec), 1, LENS[tid])
                        {
                            for seg in segs {
                                out.push(Contrib {
                                    pos: pos as u32,
                                    hash: seg_hash(
                                        seg.name.as_bytes(),
                                        seg.qpos,
                                        seg.base,
                                        seg.qual,
                                        [seg.is_del, seg.is_refskip, seg.is_head, seg.is_tail],
                                        seg.indel,
                                        &seg.inserted,
                                    ),
                                    qual: seg.qual,
                                    del_or_skip: seg.is_del || seg.is_refskip,
                                });
                            }
                        }
                        out
                    })
                    .collect()
            })
        }

        /// Whole-contig expected columns (non-empty only), sorted by `(tid, pos)`: one `bam_plp`
        /// iterator over every read of a contig. The suites that check regions use
        /// `Scn::expected_fetches` (`depth_per_region`) instead.
        pub(super) fn expected(
            &self,
            filter_id: u8,
            max_depth: usize,
            min_bq: u8,
        ) -> Arc<Vec<ColSig>> {
            let key = (filter_id, max_depth.min(i32::MAX as usize), min_bq);
            if let Some(v) = self.exp.lock().unwrap().get(&key) {
                return v.clone();
            }
            let filter = filter_of(filter_id);
            let idxs: Vec<usize> = (0..self.recs.len())
                .filter(|&i| {
                    let r = &self.recs[i];
                    filter.matches_decoded(
                        r.flags(),
                        r.mapping_quality(),
                        r.reference_sequence_id(),
                        r.sequence().as_ref().len(),
                        r.template_length(),
                    )
                })
                .collect();
            let kept = htslib_kept_of(&self.recs, &idxs, max_depth);
            let contribs = self.contribs();
            let mut acc: Vec<Vec<(u32, u64)>> =
                LENS.iter().map(|&l| vec![(0, FNV); l + 2]).collect();
            for (i, rec) in self.recs.iter().enumerate() {
                if !kept[i] {
                    continue;
                }
                let Some(tid) = rec.reference_sequence_id() else {
                    continue;
                };
                for c in &contribs[i] {
                    if min_bq > 0 && !c.del_or_skip && c.qual.is_none_or(|q| q < min_bq) {
                        continue;
                    }
                    let e = &mut acc[tid][c.pos as usize];
                    e.0 += 1;
                    e.1 = fold(e.1, c.hash);
                }
            }
            let mut out = Vec::new();
            for (tid, cols) in acc.iter().enumerate() {
                for (pos, &(depth, hash)) in cols.iter().enumerate() {
                    if depth > 0 {
                        out.push(ColSig {
                            tid: tid as u32,
                            pos: pos as u32,
                            depth,
                            hash,
                        });
                    }
                }
            }
            let out = Arc::new(out);
            self.exp.lock().unwrap().insert(key, out.clone());
            out
        }
    }

    // ---------------------------------------------------------------------------------------
    // Regions
    // ---------------------------------------------------------------------------------------

    /// 1-based inclusive region on contig `tid`.
    #[derive(Clone, Copy, Debug, Eq, PartialEq)]
    pub(super) struct Spec {
        pub(super) tid: usize,
        pub(super) start: usize,
        pub(super) end: usize,
    }

    impl Spec {
        pub(super) fn new(tid: usize, start: usize, end: usize) -> Spec {
            Spec {
                tid,
                start: start.max(1),
                end: end.min(LENS[tid]).max(start.max(1)),
            }
        }
        pub(super) fn region(&self) -> Region {
            Region::new(
                format!("c{}", self.tid),
                Position::try_from(self.start).unwrap()..=Position::try_from(self.end).unwrap(),
            )
        }
    }

    pub(super) fn whole_contigs() -> Vec<Spec> {
        (0..4).map(|t| Spec::new(t, 1, LENS[t])).collect()
    }

    /// Regions whose starts sit at `leaf start + {0, 1, 2, 1023, 1024, 1025}` for 2^14 and 2^12
    /// leaves (a read of <= 1023 bp that starts before the leaf can reach the first column only
    /// when the start is within a read length of the leaf start).
    pub(super) fn leaf_offset_regions(rng: &mut TestRng, tid: usize, n: usize) -> Vec<Spec> {
        let mut v = Vec::new();
        // All six offsets on one fixed leaf, so every run covers each of them.
        for off in [0usize, 1, 2, 1023, 1024, 1025] {
            v.push(Spec::new(
                tid,
                (2 << 14) + off + 1,
                (2 << 14) + off + 1 + 9_000,
            ));
        }
        for _ in 0..n {
            let shift = [14usize, 12][rng.gen_range(2)];
            let k = 1 + rng.gen_range((LENS[tid] >> shift) - 2);
            let off = [0usize, 1, 2, 1023, 1024, 1025][rng.gen_range(6)];
            let start = (k << shift) + off + 1;
            let len = 200 + rng.gen_range(30_000);
            v.push(Spec::new(tid, start, start + len));
        }
        v
    }

    pub(super) fn mixed_regions(rng: &mut TestRng, n: usize) -> Vec<Spec> {
        let mut v = Vec::new();
        for _ in 0..n {
            let tid = rng.gen_range(4);
            let start = 1 + rng.gen_range(LENS[tid]);
            let len = [50usize, 3_000, 40_000][rng.gen_range(3)];
            v.push(Spec::new(tid, start, start + len));
        }
        v
    }

    // ---------------------------------------------------------------------------------------
    // Running a configuration
    // ---------------------------------------------------------------------------------------

    #[derive(Clone, Copy, Debug, Eq, PartialEq)]
    pub(super) enum Api {
        Windows,
        WindowsFold,
        ForEach,
        Map,
        FilterMap,
        Reduce,
        ParPileup,
        ParPileupWith,
        ParPileupMap,
        ParPileupFilterMap,
        ParPileupReduce,
    }

    pub(super) const APIS: [Api; 11] = [
        Api::Windows,
        Api::WindowsFold,
        Api::ForEach,
        Api::Map,
        Api::FilterMap,
        Api::Reduce,
        Api::ParPileup,
        Api::ParPileupWith,
        Api::ParPileupMap,
        Api::ParPileupFilterMap,
        Api::ParPileupReduce,
    ];

    impl Api {
        /// `par_pileup*` take one region.
        pub(super) fn single(self) -> bool {
            matches!(
                self,
                Api::ParPileup
                    | Api::ParPileupWith
                    | Api::ParPileupMap
                    | Api::ParPileupFilterMap
                    | Api::ParPileupReduce
            )
        }
        /// Results arrive in genomic order (the others are per-worker / unordered).
        pub(super) fn ordered(self) -> bool {
            !matches!(
                self,
                Api::WindowsFold | Api::ForEach | Api::ParPileup | Api::ParPileupWith
            )
        }
    }

    #[derive(Clone, Debug)]
    pub(super) struct Cfg {
        pub(super) max_depth: usize,
        pub(super) threads: usize,
        pub(super) chunk: u64,
        pub(super) max_win: Option<usize>,
        pub(super) halo: usize,
        pub(super) io: IoMode,
        pub(super) idx: usize,
        pub(super) filter: u8,
        pub(super) api: Api,
        pub(super) rset: usize,
        pub(super) min_bq: u8,
        pub(super) skip_empty: bool,
    }

    impl Cfg {
        pub(super) fn base(max_depth: usize) -> Cfg {
            Cfg {
                max_depth,
                threads: 2,
                chunk: 256,
                max_win: None,
                halo: 0,
                io: IoMode::Pread,
                idx: 0,
                filter: 0,
                api: Api::Windows,
                rset: 0,
                min_bq: 0,
                skip_empty: true,
            }
        }
    }

    pub(super) struct Run {
        pub(super) sigs: Vec<ColSig>,
        pub(super) restarts: u64,
        pub(super) restart_bytes: u64,
        /// Number of windows (only for [`Api::Windows`]).
        pub(super) windows: usize,
    }

    /// The plan configuration of `cfg`.
    pub(super) fn plan_of(cfg: &Cfg) -> PlanConfig {
        let mut plan = PlanConfig::default()
            .with_target_chunk_bytes(cfg.chunk)
            .with_halo_bp(cfg.halo);
        if let Some(w) = cfg.max_win {
            plan = plan.with_max_window_bp(w);
        }
        plan
    }

    pub(super) fn run_cfg(
        scn: &Scn,
        cfg: &Cfg,
        specs: &[Spec],
        pool: Option<Arc<rayon::ThreadPool>>,
    ) -> io::Result<Run> {
        let progress = Progress::new();
        let plan = plan_of(cfg);
        let pcfg = PileupConfig::default()
            .with_max_depth(cfg.max_depth)
            .with_min_base_quality(cfg.min_bq)
            .with_skip_empty(cfg.skip_empty);
        let b = ParallelReader::builder(&scn.fix.bam_path)
            .index(scn.idx[cfg.idx].clone())
            .io_mode(cfg.io)
            .filter(filter_of(cfg.filter))
            .plan_config(plan)
            .pileup_config(pcfg)
            .progress(progress.clone());
        let reader = match pool {
            Some(p) => b.thread_pool(p),
            None => b.threads(cfg.threads),
        }
        .build()?;
        let specs = if cfg.api.single() { &specs[..1] } else { specs };
        let regions: Vec<Region> = specs.iter().map(Spec::region).collect();
        let cell = Mutex::new(Vec::<ColSig>::new());
        let mut windows = 0;
        let sigs: Vec<ColSig> = match cfg.api {
            Api::Windows => {
                let parts = reader.par_pileup_windows(
                    Some(&regions),
                    pcfg,
                    Vec::new,
                    |acc: &mut Vec<ColSig>, _t, col| {
                        acc.push(col_sig(&col));
                        Ok(())
                    },
                )?;
                windows = parts.len();
                parts.into_iter().flatten().collect()
            }
            Api::WindowsFold => reader
                .par_pileup_windows_fold(
                    Some(&regions),
                    pcfg,
                    Vec::new,
                    |acc: &mut Vec<ColSig>, _t, col| {
                        acc.push(col_sig(&col));
                        Ok(())
                    },
                )?
                .into_iter()
                .flatten()
                .collect(),
            Api::ForEach => {
                reader.pileup_regions(&regions).for_each(|col| {
                    cell.lock().unwrap().push(col_sig(&col));
                    Ok(())
                })?;
                cell.into_inner().unwrap()
            }
            Api::Map => reader
                .pileup_regions(&regions)
                .map(|col| Ok(col_sig(&col)))?,
            Api::FilterMap => reader
                .pileup_regions(&regions)
                .filter_map(|col| Ok(Some(col_sig(&col))))?,
            Api::Reduce => reader.pileup_regions(&regions).reduce(
                Vec::new,
                |acc: &mut Vec<ColSig>, col| {
                    acc.push(col_sig(&col));
                    Ok(())
                },
                |mut a, mut b| {
                    a.append(&mut b);
                    a
                },
            )?,
            Api::ParPileup => {
                reader.par_pileup(&regions[0], |col| {
                    cell.lock().unwrap().push(col_sig(&col));
                    Ok(())
                })?;
                cell.into_inner().unwrap()
            }
            Api::ParPileupWith => {
                reader.par_pileup_with(&regions[0], pcfg, |col| {
                    cell.lock().unwrap().push(col_sig(&col));
                    Ok(())
                })?;
                cell.into_inner().unwrap()
            }
            Api::ParPileupMap => reader.par_pileup_map(&regions[0], |col| Ok(col_sig(&col)))?,
            Api::ParPileupFilterMap => {
                reader.par_pileup_filter_map(&regions[0], |col| Ok(Some(col_sig(&col))))?
            }
            Api::ParPileupReduce => reader.par_pileup_reduce(
                &regions[0],
                Vec::new,
                |acc: &mut Vec<ColSig>, col| {
                    acc.push(col_sig(&col));
                    Ok(())
                },
                |mut a, mut b| {
                    a.append(&mut b);
                    a
                },
            )?,
        };
        Ok(Run {
            sigs,
            restarts: progress.pileup_restarts(),
            restart_bytes: progress.pileup_restart_comp_bytes(),
            windows,
        })
    }

    /// Every column of `exp` exactly once; in order if `ordered`.
    pub(super) fn check(
        mut got: Vec<ColSig>,
        exp: &[ColSig],
        ordered: bool,
        what: &dyn Fn() -> String,
    ) {
        if !ordered {
            got.sort_by_key(|c| (c.tid, c.pos));
        }
        let n = got.len().min(exp.len());
        let first_diff = (0..n).find(|&i| got[i] != exp[i]);
        if first_diff.is_none() && got.len() == exp.len() {
            return;
        }
        let i = first_diff.unwrap_or(n);
        panic!(
            "{}\ncolumns: got {} expected {}; first difference at index {i}:\n  got      {:?}\n  expected {:?}",
            what(),
            got.len(),
            exp.len(),
            got.get(i),
            exp.get(i),
        );
    }

    /// Runs `cfg` and compares with the oracle; returns the run (for restart assertions).
    pub(super) fn run_and_check(
        scn: &Scn,
        rsets: &[Vec<Spec>],
        cfg: &Cfg,
        pool: Option<Arc<rayon::ThreadPool>>,
    ) -> Run {
        let specs = &rsets[cfg.rset];
        let run = run_cfg(scn, cfg, specs, pool)
            .unwrap_or_else(|e| panic!("run failed: {e}\nconfig {cfg:?}"));
        let used = if cfg.api.single() { &specs[..1] } else { specs };
        let exp = scn.expected_fetches(cfg.filter, cfg.max_depth, cfg.min_bq, used, cfg.skip_empty);
        check(run.sigs.clone(), &exp, cfg.api.ordered(), &|| {
            format!("config {cfg:?}\nregions {used:?}")
        });
        run
    }

    pub(super) const CHUNKS: [u64; 4] = [256, 4 * 1024, 64 * 1024, 4 * 1024 * 1024];
    pub(super) const MAX_WINS: [Option<usize>; 3] = [None, Some(997), Some(20_000)];
    pub(super) const THREADS: [usize; 3] = [1, 2, 8];

    pub(super) fn random_cfg(rng: &mut TestRng, n_rsets: usize) -> Cfg {
        Cfg {
            max_depth: DEPTHS[rng.gen_range(DEPTHS.len())],
            threads: THREADS[rng.gen_range(3)],
            chunk: CHUNKS[rng.gen_range(4)],
            max_win: MAX_WINS[rng.gen_range(3)],
            halo: [0, 500][rng.gen_range(2)],
            io: [IoMode::Pread, IoMode::Mmap][rng.gen_range(2)],
            idx: rng.gen_range(3),
            filter: rng.gen_range(2) as u8,
            api: APIS[rng.gen_range(APIS.len())],
            rset: rng.gen_range(n_rsets),
            min_bq: 0,
            skip_empty: true,
        }
    }

    /// The matrix: anchors (every `max_depth` on the leaf-offset regions) plus a random sample, or
    /// the full cartesian product of depth x threads x chunk x max_window x halo (432) with the
    /// remaining dimensions (api, index, io, filter, region list) rotated pseudo-randomly.
    pub(super) fn matrix(n_rsets: usize, sample: usize) -> Vec<Cfg> {
        let mut rng = TestRng::new(matrix_seed());
        let mut cfgs = Vec::new();
        for (i, d) in DEPTHS.iter().enumerate() {
            let mut c = Cfg::base(*d);
            c.rset = 1.min(n_rsets - 1);
            c.idx = i % 3;
            c.filter = (i % 2) as u8;
            cfgs.push(c);
        }
        if full_matrix() && !cfg!(debug_assertions) {
            for &d in &DEPTHS {
                for &t in &THREADS {
                    for &chunk in &CHUNKS {
                        for &mw in &MAX_WINS {
                            for &halo in &[0usize, 500] {
                                let mut c = random_cfg(&mut rng, n_rsets);
                                c.max_depth = d;
                                c.threads = t;
                                c.chunk = chunk;
                                c.max_win = mw;
                                c.halo = halo;
                                cfgs.push(c);
                            }
                        }
                    }
                }
            }
        } else {
            let n = if full_matrix() { sample * 6 } else { sample };
            for _ in 0..n {
                cfgs.push(random_cfg(&mut rng, n_rsets));
            }
        }
        cfgs
    }

    pub(super) fn deep_scn() -> (Scn, Vec<Vec<Spec>>) {
        let mut rng = TestRng::new(0x5EED_0003);
        let scn = Scn::build(deep_reads(&mut rng), 0xABCD_1234);
        let mut rng = TestRng::new(0x0B0E_0001);
        let mut offsets = leaf_offset_regions(&mut rng, 0, 6);
        // Contig starts (restarts end at the contig's first record, `All`), incl. tid 0 / pos 0.
        offsets.push(Spec::new(1, 30_001, 33_000));
        offsets.push(Spec::new(2, 20_001, 22_000));
        offsets.push(Spec::new(0, 20_001, 21_000));
        let piles = vec![
            Spec::new(0, 66_037, 66_050),
            Spec::new(0, 66_040, 66_100),
            Spec::new(0, 66_041, 66_041),
            Spec::new(0, 104_001, 104_050),
            Spec::new(1, 70_001, 70_030),
            Spec::new(1, 72_001, 72_030),
            Spec::new(0, 66_030, 66_036),
        ];
        let rsets = vec![whole_contigs(), offsets, piles, mixed_regions(&mut rng, 8)];
        (scn, rsets)
    }

    pub(super) fn short_scn() -> (Scn, Vec<Vec<Spec>>) {
        let mut rng = TestRng::new(0x5407_0030);
        let scn = Scn::build(short30x_reads(&mut rng), 0x1357_9BDF);
        let mut rng = TestRng::new(0x0B0E_0002);
        let mut leaf = leaf_offset_regions(&mut rng, 0, 4);
        leaf.push(Spec::new(1, 5_000, 7_500));
        let rsets = vec![whole_contigs(), leaf, mixed_regions(&mut rng, 6)];
        (scn, rsets)
    }

    // ---------------------------------------------------------------------------------------
    // Tests
    // ---------------------------------------------------------------------------------------

    #[test]
    fn deep_matrix_equals_htslib_oracle() {
        let (scn, rsets) = deep_scn();
        let cfgs = matrix(rsets.len(), scaled(40, 10));
        let mut restarts = 0;
        for cfg in &cfgs {
            restarts += run_and_check(&scn, &rsets, cfg, None).restarts;
        }
        eprintln!("deep matrix: {} runs, {restarts} restarts", cfgs.len());
    }

    #[test]
    fn short_reads_30x_are_exact_and_never_restart() {
        let (scn, rsets) = short_scn();
        let mut rng = TestRng::new(matrix_seed());
        let mut n_windows = 0;
        let depths: &[usize] = if cfg!(debug_assertions) {
            &[8000, 5]
        } else {
            &DEPTHS
        };
        for idx in 0..3 {
            for &depth in depths {
                for &halo in &[0usize, 500] {
                    let mut cfg = Cfg::base(depth);
                    cfg.idx = idx;
                    cfg.halo = halo;
                    cfg.threads = THREADS[rng.gen_range(3)];
                    cfg.chunk = [256, 1024][rng.gen_range(2)];
                    cfg.api = if rng.gen_range(2) == 0 {
                        Api::Windows
                    } else {
                        APIS[rng.gen_range(APIS.len())]
                    };
                    cfg.filter = rng.gen_range(2) as u8;
                    // Whole contigs: internal window boundaries come from the planner only.
                    let run = run_and_check(&scn, &rsets, &cfg, None);
                    if cfg.api == Api::Windows {
                        n_windows += run.windows;
                    }
                    if depth == 8000 || depth == 5 {
                        assert_eq!(
                            run.restarts, 0,
                            "restart on 30x short reads: {cfg:?} ({} windows)",
                            run.windows
                        );
                        assert_eq!(run.restart_bytes, 0);
                    }
                }
            }
        }
        assert!(
            n_windows >= scaled(30, 12),
            "need many internal boundaries ({n_windows})"
        );
        // The generic matrix on the same fixture.
        for cfg in matrix(rsets.len(), scaled(24, 8)) {
            run_and_check(&scn, &rsets, &cfg, None);
        }
    }

    #[test]
    fn deep_piles_and_long_reads_restart_and_stay_exact() {
        let (scn, rsets) = deep_scn();
        let mut total = 0;
        let mut forced_total = 0;
        for (i, &depth) in [0usize, 1, 5, 50, 8000].iter().enumerate() {
            let mut cfg = Cfg::base(depth);
            cfg.rset = 1;
            cfg.idx = i % 3;
            cfg.threads = [1, 2, 8][i % 3];
            let run = run_and_check(&scn, &rsets, &cfg, None);
            // A window that starts in a later index leaf than its region needs a restart when a
            // read of the region that starts before that leaf covers its first column (derived
            // from the reads, see `plan_and_forced_restarts`). Windows that start in their
            // region's own leaf never restart. For the 2^14 indexes some window has such a read; for the 2^12 index none does, so only the lower bound
            // `restarts >= forced` is checked.
            let (windows, forced) = plan_and_forced_restarts(&scn, &cfg, &rsets[1]);
            assert_eq!(windows, run.windows, "the plan is the reader's");
            assert!(
                run.restarts >= forced as u64 && (forced == 0 || run.restart_bytes > 0),
                "finite max_depth {depth}, index {}: {} restarts, {forced} windows must restart",
                cfg.idx,
                run.restarts
            );
            if cfg.idx < 2 {
                assert!(forced > 0, "index {}: no window needs a restart", cfg.idx);
            }
            total += run.restarts;
            forced_total += forced;
            // Unlimited depth needs no certificate at all.
            let mut unl = cfg.clone();
            unl.max_depth = usize::MAX;
            let run = run_and_check(&scn, &rsets, &unl, None);
            assert_eq!(run.restarts, 0, "unlimited depth must never restart");
        }
        assert!(forced_total > 0 && total >= forced_total as u64);
        // Internal window boundaries crossing 20-60 kb reads restart even for whole contigs: the
        // planner's own (snapped) split at 66,560 and capped windows.
        let mut cfg = Cfg::base(5);
        cfg.idx = 2;
        let run = run_and_check(&scn, &rsets, &cfg, None);
        assert!(
            run.windows >= 3 && run.restarts > 0,
            "{} windows",
            run.windows
        );
        cfg.max_win = Some(5_000);
        let capped = run_and_check(&scn, &rsets, &cfg, None);
        assert!(capped.windows > 20 && capped.restarts > run.restarts);
        eprintln!(
            "deep/long restarts: {total} (+ {} whole-contig, {} capped)",
            run.restarts, capped.restarts
        );
    }

    /// Hand-built restart chain of a later window of one big region.
    ///
    /// Region `c0:40_001-100_000` (one fetch, first leaf 32_768 for 2^14 leaves) is planned as two
    /// windows with `max_window_bp` 58_000: `40_001-98_000` and `98_001-100_000` (checked below).
    /// Reads (0-based starts, `end0` exclusive, `max_depth` 2):
    ///
    /// ```text
    /// F1, F2  at 20_000, 50_500 bp  -> end0 70_500   (start before the region's first leaf)
    /// E0      at 70_000,     50 bp  -> end0 70_050
    /// E       at 70_000, 30_000 bp  -> end0 100_000   covers the first column of window 2
    /// ```
    ///
    /// Window 1 starts in the region's own leaf, so its stream holds every read of the fetch and
    /// it never restarts. Window 2 (BAI, query leaf 81_920) sees only E, a read at an incomplete
    /// start, so its first column is uncertain: restart 1 looks back to leaf 65_536, which holds
    /// E0 and E but F1/F2 at incomplete starts: E is the second read at its start and K = 1 (E0)
    /// <= max_depth 2 <= K + U = 3, still undecided: restart 2 (4x look-back) is capped at the
    /// region's first leaf 32_768, where the stream is complete. F1, F2 and E0 are kept (the
    /// first read at a start, then 1 < 2) and E is dropped (3 >= 2). So a BAI index restarts
    /// exactly twice; the chain can never be longer, and the second restart never goes before
    /// the region's first leaf although F1/F2 start before it. A CSI index may already hold
    /// F1/F2 in the first stream (its bins' lower offsets), so it restarts once or twice.
    #[test]
    fn restart_chain_reaches_exact_stream() {
        let mut rng = TestRng::new(7);
        let mut v = Vec::new();
        for _ in 0..2 {
            push(&mut v, 0, 20_000, 0, m(50_500)); // F1, F2
        }
        push(&mut v, 0, 70_000, 0, m(50)); // E0 (R1)
        push(&mut v, 0, 70_000, 0, m(30_000)); // E: ambiguous until F1/F2 are complete
        for i in 0..40 {
            push(&mut v, 0, 98_000 + i * 90, 0, varied(&mut rng, true));
        }
        let scn = Scn::build(v, 11);
        let rsets = vec![vec![Spec::new(0, 40_001, 100_000)]];
        for idx in 0..3 {
            let mut cfg = Cfg::base(2);
            cfg.idx = idx;
            cfg.threads = 1;
            cfg.chunk = 4 << 20;
            cfg.max_win = Some(58_000);
            // `mapped_primary` excludes UNMAPPED, so the index query keeps its exact start (with
            // `RecordFilter::all` CSI backs off to earlier windows, which can save a restart).
            cfg.filter = 1;
            // Two windows; only the second has a read at an incomplete start over its first
            // column.
            assert_eq!(
                plan_and_forced_restarts(&scn, &cfg, &rsets[0]),
                (2, 1),
                "index kind {idx}"
            );
            let run = run_and_check(&scn, &rsets, &cfg, None);
            if idx == 0 {
                assert_eq!(run.restarts, 2, "index kind {idx}");
            } else {
                assert!((1..=2).contains(&run.restarts), "index kind {idx}");
            }
            assert!(run.restart_bytes > 0);
            cfg.filter = 0;
            let run = run_and_check(&scn, &rsets, &cfg, None);
            assert!((1..=2).contains(&run.restarts), "index kind {idx}");
            // With max_depth 1 E0 alone already fills the start: same chain, still exact.
            cfg.max_depth = 1;
            run_and_check(&scn, &rsets, &cfg, None);
            cfg.max_depth = usize::MAX;
            assert_eq!(run_and_check(&scn, &rsets, &cfg, None).restarts, 0);
            cfg.filter = 1;
            cfg.max_depth = 0;
            run_and_check(&scn, &rsets, &cfg, None);
        }
    }

    #[test]
    fn min_base_quality_skip_empty_false_and_empty_contig() {
        let (scn, rsets) = deep_scn();
        let mut rng = TestRng::new(matrix_seed());
        for i in 0..scaled(24, 8) {
            let mut cfg = random_cfg(&mut rng, rsets.len());
            cfg.min_bq = [10, 25, 38][i % 3];
            cfg.skip_empty = i % 2 == 0;
            // Dense empty columns over whole contigs are huge: use the small region lists.
            cfg.rset = 1 + (i % 3);
            cfg.max_depth = [0usize, 5, 8000, usize::MAX][i % 4];
            run_and_check(&scn, &rsets, &cfg, None);
        }
        // Empty contig c3 (no reads, no chunks) with and without `skip_empty`.
        for skip_empty in [true, false] {
            let mut cfg = Cfg::base(5);
            cfg.skip_empty = skip_empty;
            cfg.chunk = 4 << 20;
            let r = [vec![Spec::new(3, 1, 3_000), Spec::new(3, 20_000, 21_000)]];
            let run = run_and_check(&scn, &r, &cfg.clone(), None);
            assert_eq!(run.restarts, 0);
            assert_eq!(run.sigs.len(), if skip_empty { 0 } else { 3_000 + 1_001 });
        }
    }

    /// Engines are pooled per Rayon thread: reuse one pool across back-to-back calls with
    /// different `max_depth` / filters / regions and check nothing leaks between tasks.
    #[test]
    fn pooled_engines_do_not_leak_state_between_tasks() {
        let (scn, rsets) = deep_scn();
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(3)
                .build()
                .unwrap(),
        );
        let mut rng = TestRng::new(matrix_seed());
        for _ in 0..scaled(16, 8) {
            let mut cfg = random_cfg(&mut rng, rsets.len());
            cfg.api = [Api::Windows, Api::WindowsFold, Api::Map][rng.gen_range(3)];
            run_and_check(&scn, &rsets, &cfg, Some(pool.clone()));
        }
    }

    #[test]
    fn restarts_honour_cancellation() {
        let (scn, rsets) = deep_scn();
        let progress = Progress::new();
        let token = CancelToken::new();
        let reader = ParallelReader::builder(&scn.fix.bam_path)
            .index(scn.idx[0].clone())
            .threads(2)
            .cancel_token(token.clone())
            .progress(progress.clone())
            .plan_config(PlanConfig::default().with_target_chunk_bytes(256))
            .pileup_config(PileupConfig::default().with_max_depth(5))
            .build()
            .unwrap();
        let regions: Vec<Region> = rsets[1].iter().map(Spec::region).collect();
        let seen = std::sync::atomic::AtomicUsize::new(0);
        // Cancelling from inside the first column: the call returns Ok promptly, with a prefix.
        let out = reader
            .pileup_regions(&regions)
            .map(|col| {
                if seen.fetch_add(1, Ordering::Relaxed) == 0 {
                    token.cancel();
                }
                Ok(col.pos())
            })
            .unwrap();
        assert!(token.is_cancelled());
        let full = scn.expected_fetches(0, 5, 0, &rsets[1], true).len();
        assert!(out.len() < full, "cancelled run must be partial");
        // A pre-cancelled reader does no work at all.
        let before = progress.pileup_restarts();
        let out = reader
            .pileup_regions(&regions)
            .map(|c| Ok(c.pos()))
            .unwrap();
        assert!(out.is_empty());
        assert_eq!(progress.pileup_restarts(), before);
        // A cancelled *call* token (a worker error) stops the restart loop too: injected via an
        // erroring callback, which must surface as the error, not hang.
        token.reset();
        let err = reader
            .pileup_regions(&regions)
            .map(|_col| -> io::Result<usize> { Err(io::Error::other("boom")) })
            .unwrap_err();
        assert_eq!(err.to_string(), "boom");
    }

    /// Pileup-planned windows put internal byte-balanced splits at `leaf start + 1024`; the public
    /// planner (and every non-pileup caller) keeps splitting exactly on leaf starts, and user
    /// region starts are never moved.
    #[test]
    fn pileup_planner_snaps_internal_splits_only() {
        use crate::planner::{plan_windows, plan_windows_for_pileup};
        let (scn, _) = short_scn();
        let plan = PlanConfig::default().with_target_chunk_bytes(256);
        let mut internal_total = 0;
        for (idx, shift) in [(0usize, 14usize), (1, 14), (2, 12)] {
            let leaf = 1usize << shift;
            let reader = ParallelReader::builder(&scn.fix.bam_path)
                .index(scn.idx[idx].clone())
                .threads(2)
                .plan_config(plan)
                .build()
                .unwrap();
            let genomic = |mut w: Vec<crate::WindowTask>| {
                w.sort_by_key(|t| t.window_index);
                w
            };
            let plain = genomic(plan_windows(reader.header(), &scn.idx[idx], None, plan).unwrap());
            let (snapped, _) = plan_windows_for_pileup(
                reader.header(),
                &scn.idx[idx],
                None,
                plan,
                false,
                false,
                None,
            )
            .unwrap();
            let snapped = genomic(snapped);
            assert_eq!(plain.len(), snapped.len(), "same number of windows");
            for (p, q) in plain.iter().zip(&snapped) {
                assert_eq!(p.reference_sequence_id, q.reference_sequence_id);
                let (ps, pe) = p.emit_range();
                let (qs, qe) = q.emit_range();
                // Window i ends where window i + 1 starts: a split moves both by the same offset.
                assert!(qs >= ps && qe >= pe);
                // Internal splits only: contig starts / ends are never moved.
                assert!(ps == 1 && qs == 1 || qs - ps == 1024, "{ps} -> {qs}");
                assert!(qe == pe || qe - pe == 1024);
                if ps > 1 {
                    assert_eq!((ps - 1) % leaf, 0, "public planner splits on leaf starts");
                    assert_eq!(
                        (qs - 1) % leaf,
                        1024,
                        "pileup planner splits at leaf + 1024"
                    );
                    internal_total += 1;
                }
                // Fetch intervals follow the emit interval (halo 0) and the chunks are re-queried.
                assert_eq!(q.fetch_range(), (qs, qe));
            }
            // Disjoint, gap-free cover of every non-empty contig.
            for (tid, &len) in LENS.iter().enumerate().take(3) {
                let ws: Vec<_> = snapped
                    .iter()
                    .filter(|w| w.reference_sequence_id == tid)
                    .map(|w| w.emit_range())
                    .collect();
                assert_eq!(ws.first().map(|w| w.0), Some(1));
                assert_eq!(ws.last().map(|w| w.1), Some(len));
                assert!(ws.windows(2).all(|w| w[0].1 + 1 == w[1].0));
            }
            // A user region start inside a leaf stays where the user put it.
            let r = [Spec::new(0, 1_234, 19_999).region()];
            let (w, _) = plan_windows_for_pileup(
                reader.header(),
                &scn.idx[idx],
                Some(&r),
                plan,
                false,
                false,
                None,
            )
            .unwrap();
            let first = w.iter().map(|t| t.emit_range().0).min().unwrap();
            assert_eq!(first, 1_234);
        }
        assert!(internal_total > 6, "{internal_total} internal splits");
    }
}

// =============================================================================================
// Stage 3b: htslib-exact `max_depth` admission in the site-mode single-BAM pileup
// (`par_pileup_sites`, `par_pileup_sites_fold`).
//
// Same oracle and fixtures as `pileup_admission_windows`: the whole-contig filtered, mapped reads
// in file order go through `HtsPlpSim`; the expected columns are restricted to the site positions.
// Every API / task-batching / thread / index configuration must reproduce them exactly, once per
// site column.
//
// `NOODLES_BAM_PAR_FULL_MATRIX=1` runs the full cartesian matrix (release builds; debug builds run
// a larger sample), `NOODLES_BAM_PAR_MATRIX_SEED=<u64>` replays a sample (the seed is printed).
// =============================================================================================
mod pileup_admission_sites {
    use super::depth_per_region::has_touching_fetches;
    use super::pileup_admission_windows::{
        ColSig, DEPTHS, Scn, Spec, THREADS, col_sig, deep_reads, filter_of, full_matrix, m,
        matrix_seed, mixed_regions, push, scaled, short30x_reads, varied,
    };
    use super::*;
    use crate::planner::{merge_bgzf_chunks, plan_sites_for_pileup, query_index_fast};
    use noodles_bam::Index as BamIndex;

    const CHUNKS: [u64; 4] = [256, 4 * 1024, 64 * 1024, 4 * 1024 * 1024];
    const MAX_TARGETS: [Option<usize>; 4] = [None, Some(1), Some(3), Some(50)];

    // ---------------------------------------------------------------------------------------
    // Site layouts
    // ---------------------------------------------------------------------------------------

    pub(super) fn site(tid: usize, pos1: usize) -> Spec {
        Spec::new(tid, pos1, pos1)
    }

    /// Where reads exist on each contig of the deep fixture (1-based upper bound for random sites).
    pub(super) const READ_HI: [usize; 4] = [110_000, 85_000, 55_000, 29_000];

    pub(super) fn single_bp_sites(rng: &mut TestRng, n: usize) -> Vec<Spec> {
        (0..n)
            .map(|_| {
                let tid = rng.gen_range(4);
                site(tid, 1 + rng.gen_range(READ_HI[tid]))
            })
            .collect()
    }

    pub(super) fn short_intervals(rng: &mut TestRng, n: usize) -> Vec<Spec> {
        (0..n)
            .map(|_| {
                let tid = rng.gen_range(4);
                let start = 1 + rng.gen_range(READ_HI[tid]);
                Spec::new(tid, start, start + 1 + rng.gen_range(60))
            })
            .collect()
    }

    /// Dense clusters inside the deep piles (66,037 with 20k reads, the d-1..d+2 piles at
    /// 104,001.., the contig-1 piles) with single bp sites 2 bp apart plus short intervals.
    pub(super) fn pile_clusters() -> Vec<Spec> {
        let mut v = Vec::new();
        for p in (66_020..66_130).step_by(3) {
            v.push(site(0, p));
        }
        for j in 0..9 {
            let base = 104_001 + 1_500 * j;
            for p in (base..base + 40).step_by(2) {
                v.push(site(0, p));
            }
            v.push(Spec::new(0, base + 50, base + 80));
        }
        for p in (70_001..70_030).step_by(2) {
            v.push(site(1, p));
        }
        for p in (72_001..72_030).step_by(2) {
            v.push(site(1, p));
        }
        v
    }

    /// Sites at `leaf start + {0, 1, 2, 100, 1023, 1024}` (1-based: `+ 1`) for 2^14 and 2^12 leaves,
    /// plus the last base of the previous leaf and the second base of the next one (adjacent leaves
    /// of separate queries).
    pub(super) fn leaf_offset_sites() -> Vec<Spec> {
        let mut v = Vec::new();
        for (shift, ks) in [
            (14usize, vec![1usize, 2, 3, 5, 8]),
            (12, vec![1, 3, 9, 20, 30]),
        ] {
            for k in ks {
                let y = k << shift;
                for off in [0usize, 1, 2, 100, 1023, 1024] {
                    v.push(site(0, y + off + 1));
                }
                v.push(site(0, y));
                v.push(site(0, y + 2));
            }
        }
        for k in [1usize, 2, 4] {
            for off in [0usize, 1, 2, 100, 1023, 1024] {
                v.push(site(1, (k << 14) + off + 1));
            }
        }
        v
    }

    /// Sites where no read starts or covers anything (gaps), an empty contig and a tail.
    pub(super) fn gap_sites() -> Vec<Spec> {
        let mut v = Vec::new();
        for p in (100_100..103_900).step_by(400) {
            v.push(site(0, p));
        }
        v.push(Spec::new(0, 101_000, 101_040));
        for p in (1_000..29_000).step_by(3_000) {
            v.push(site(3, p));
        }
        for p in (56_500..59_900).step_by(500) {
            v.push(site(2, p));
        }
        v
    }

    pub(super) fn spread_sites() -> Vec<Spec> {
        let mut v = Vec::new();
        for (tid, &hi) in READ_HI.iter().enumerate() {
            for p in (100..hi).step_by(2_500) {
                v.push(site(tid, p));
            }
        }
        v
    }

    /// Duplicates, nested and overlapping intervals (the API merges them into disjoint spans).
    pub(super) fn dup_overlap(base: &[Spec], rng: &mut TestRng) -> Vec<Spec> {
        let mut v = base.to_vec();
        v.extend(base.iter().rev());
        for s in base {
            if rng.gen_range(2) == 0 {
                v.push(Spec::new(s.tid, s.start.saturating_sub(3), s.end + 3));
            } else {
                v.push(Spec::new(s.tid, s.start + 1, s.end + 1));
            }
        }
        v
    }

    /// Long multi-leaf intervals (internal byte-balanced splits with small chunk budgets).
    pub(super) fn wide_intervals() -> Vec<Spec> {
        vec![
            Spec::new(0, 20_001, 70_000),
            Spec::new(1, 5_000, 80_000),
            Spec::new(2, 100, 59_000),
            Spec::new(0, 66_030, 66_200),
        ]
    }

    /// Site lists on the deep fixture and which of them are "big" (tens of thousands of columns).
    struct Sets {
        lists: Vec<Vec<Spec>>,
        big: Vec<usize>,
    }

    fn deep_sets() -> Sets {
        let mut rng = TestRng::new(0x517E_0003);
        let singles = single_bp_sites(&mut rng, scaled(150, 80));
        let shorts = short_intervals(&mut rng, scaled(70, 40));
        let mut small = vec![
            singles.clone(),
            shorts,
            pile_clusters(),
            leaf_offset_sites(),
            gap_sites(),
            spread_sites(),
        ];
        let dup = dup_overlap(&small[2], &mut rng);
        small.push(dup);
        let dup = dup_overlap(&small[0], &mut rng);
        small.push(dup);
        let n_small = small.len();
        let mut lists = small;
        lists.push(wide_intervals());
        lists.push(mixed_regions(&mut rng, 8));
        Sets {
            big: (n_small..lists.len()).collect(),
            lists,
        }
    }

    /// The positions the targets of `tasks` cover, as `(contig, start, end)` runs (pieces and
    /// touching targets joined).
    fn covered(tasks: &[crate::RegionTask]) -> Vec<(usize, usize, usize)> {
        let mut v: Vec<(usize, usize, usize)> = tasks
            .iter()
            .flat_map(|t| {
                t.targets
                    .iter()
                    .map(|g| (t.reference_sequence_id, g.start.get(), g.end.get()))
            })
            .collect();
        v.sort_unstable();
        let mut out: Vec<(usize, usize, usize)> = Vec::new();
        for (tid, start, end) in v {
            match out.last_mut() {
                Some(last) if last.0 == tid && start <= last.2 + 1 => last.2 = last.2.max(end),
                _ => out.push((tid, start, end)),
            }
        }
        out
    }

    fn count_targets(tasks: &[crate::RegionTask]) -> usize {
        tasks.iter().map(|t| t.targets.len()).sum()
    }

    // ---------------------------------------------------------------------------------------
    // Running a configuration
    // ---------------------------------------------------------------------------------------

    #[derive(Clone, Debug)]
    struct SCfg {
        max_depth: usize,
        threads: usize,
        chunk: u64,
        max_targets: Option<usize>,
        io: IoMode,
        idx: usize,
        filter: u8,
        fold: bool,
        rset: usize,
        min_bq: u8,
        skip_empty: bool,
    }

    impl SCfg {
        fn base(max_depth: usize) -> SCfg {
            SCfg {
                max_depth,
                threads: 2,
                chunk: 256,
                max_targets: None,
                io: IoMode::Pread,
                idx: 0,
                filter: 0,
                fold: false,
                rset: 0,
                min_bq: 0,
                skip_empty: true,
            }
        }
    }

    struct SRun {
        sigs: Vec<ColSig>,
        restarts: u64,
        restart_bytes: u64,
    }

    fn reader_for(
        scn: &Scn,
        cfg: &SCfg,
        pool: Option<Arc<rayon::ThreadPool>>,
        progress: Arc<Progress>,
    ) -> io::Result<ParallelReader> {
        let mut plan = PlanConfig::default().with_target_chunk_bytes(cfg.chunk);
        if let Some(n) = cfg.max_targets {
            plan = plan.with_max_targets_per_task(n);
        }
        let b = ParallelReader::builder(&scn.fix.bam_path)
            .index(scn.idx[cfg.idx].clone())
            .io_mode(cfg.io)
            .filter(filter_of(cfg.filter))
            .plan_config(plan)
            .pileup_config(
                PileupConfig::default()
                    .with_max_depth(cfg.max_depth)
                    .with_min_base_quality(cfg.min_bq)
                    .with_skip_empty(cfg.skip_empty),
            )
            .progress(progress);
        match pool {
            Some(p) => b.thread_pool(p),
            None => b.threads(cfg.threads),
        }
        .build()
    }

    fn pcfg_of(cfg: &SCfg) -> PileupConfig {
        PileupConfig::default()
            .with_max_depth(cfg.max_depth)
            .with_min_base_quality(cfg.min_bq)
            .with_skip_empty(cfg.skip_empty)
    }

    fn run_sites(
        scn: &Scn,
        cfg: &SCfg,
        specs: &[Spec],
        pool: Option<Arc<rayon::ThreadPool>>,
    ) -> io::Result<SRun> {
        let progress = Progress::new();
        let reader = reader_for(scn, cfg, pool, progress.clone())?;
        let regions: Vec<Region> = specs.iter().map(Spec::region).collect();
        let pcfg = pcfg_of(cfg);
        let parts = if cfg.fold {
            reader.par_pileup_sites_fold(
                &regions,
                pcfg,
                Vec::new,
                |acc: &mut Vec<ColSig>, col| {
                    acc.push(col_sig(&col));
                    Ok(())
                },
            )?
        } else {
            reader.par_pileup_sites(&regions, pcfg, Vec::new, |acc: &mut Vec<ColSig>, col| {
                acc.push(col_sig(&col));
                Ok(())
            })?
        };
        Ok(SRun {
            sigs: parts.into_iter().flatten().collect(),
            restarts: progress.pileup_restarts(),
            restart_bytes: progress.pileup_restart_comp_bytes(),
        })
    }

    /// Every site column of the oracle exactly once; in genomic order unless `fold`.
    fn check(mut got: Vec<ColSig>, exp: &[ColSig], ordered: bool, what: &dyn Fn() -> String) {
        if !ordered {
            got.sort_by_key(|c| (c.tid, c.pos));
        }
        let n = got.len().min(exp.len());
        let first_diff = (0..n).find(|&i| got[i] != exp[i]);
        if first_diff.is_none() && got.len() == exp.len() {
            return;
        }
        let i = first_diff.unwrap_or(n);
        panic!(
            "{}\ncolumns: got {} expected {}; first difference at index {i}:\n  got      {:?}\n  expected {:?}",
            what(),
            got.len(),
            exp.len(),
            got.get(i),
            exp.get(i),
        );
    }

    fn run_and_check(
        scn: &Scn,
        sets: &[Vec<Spec>],
        cfg: &SCfg,
        pool: Option<Arc<rayon::ThreadPool>>,
    ) -> SRun {
        let specs = &sets[cfg.rset];
        let run = run_sites(scn, cfg, specs, pool)
            .unwrap_or_else(|e| panic!("run failed: {e}\nconfig {cfg:?}"));
        let exp =
            scn.expected_fetches(cfg.filter, cfg.max_depth, cfg.min_bq, specs, cfg.skip_empty);
        check(run.sigs.clone(), &exp, !cfg.fold, &|| {
            format!("config {cfg:?}\nsites {specs:?}")
        });
        run
    }

    fn random_cfg(rng: &mut TestRng, sets: &Sets) -> SCfg {
        let skip_empty = rng.gen_range(5) != 0;
        let mut rset = rng.gen_range(sets.lists.len());
        // Materialised empty columns over tens of thousands of bp are large: small lists only.
        while !skip_empty && sets.big.contains(&rset) {
            rset = rng.gen_range(sets.lists.len());
        }
        SCfg {
            max_depth: DEPTHS[rng.gen_range(DEPTHS.len())],
            threads: THREADS[rng.gen_range(3)],
            chunk: CHUNKS[rng.gen_range(4)],
            max_targets: MAX_TARGETS[rng.gen_range(4)],
            io: [IoMode::Pread, IoMode::Mmap][rng.gen_range(2)],
            idx: rng.gen_range(3),
            filter: rng.gen_range(2) as u8,
            fold: rng.gen_range(2) == 0,
            rset,
            min_bq: 0,
            skip_empty,
        }
    }

    /// Anchors (every `max_depth` on the leaf-offset sites and the pile clusters) plus a random
    /// sample, or the full cartesian product of depth x threads x chunk x max_targets (288) with
    /// the remaining dimensions (api, index, io, filter, site list, skip_empty) rotated randomly.
    fn matrix(sets: &Sets, sample: usize) -> Vec<SCfg> {
        let mut rng = TestRng::new(matrix_seed());
        let mut cfgs = Vec::new();
        for (i, d) in DEPTHS.iter().enumerate() {
            for (j, rset) in [2usize, 3].into_iter().enumerate() {
                let mut c = SCfg::base(*d);
                c.rset = rset;
                c.idx = (i + j) % 3;
                c.filter = (i % 2) as u8;
                c.fold = (i + j) % 2 == 1;
                cfgs.push(c);
            }
        }
        if full_matrix() && !cfg!(debug_assertions) {
            for &d in &DEPTHS {
                for &t in &THREADS {
                    for &chunk in &CHUNKS {
                        for &mt in &MAX_TARGETS {
                            let mut c = random_cfg(&mut rng, sets);
                            c.max_depth = d;
                            c.threads = t;
                            c.chunk = chunk;
                            c.max_targets = mt;
                            cfgs.push(c);
                        }
                    }
                }
            }
        } else {
            let n = if full_matrix() { sample * 6 } else { sample };
            for _ in 0..n {
                cfgs.push(random_cfg(&mut rng, sets));
            }
        }
        cfgs
    }

    fn deep_scn() -> (Scn, Sets) {
        let mut rng = TestRng::new(0x5EED_0003);
        let scn = Scn::build(deep_reads(&mut rng), 0xABCD_1234);
        (scn, deep_sets())
    }

    /// Single bp sites and short intervals starting `>= 200` bp past their leaf start (for both
    /// 2^14 and 2^12 leaves) on the 30x short-read fixture.
    fn short_sites(rng: &mut TestRng, n: usize) -> Vec<Spec> {
        let lens = [
            scaled(60_000usize, 20_000),
            scaled(20_000, 8_000),
            scaled(10_000, 4_000),
        ];
        let mut v = Vec::new();
        while v.len() < n {
            let tid = rng.gen_range(3);
            let pos1 = 1 + rng.gen_range(lens[tid] - 3_200);
            // 0-based offset into the 2^12 (and so 2^14) leaf.
            if (pos1 - 1) % 4096 < 200 {
                continue;
            }
            let len = [0usize, 0, 1, 40, 700, 3_000][rng.gen_range(6)];
            v.push(Spec::new(tid, pos1, pos1 + len));
        }
        v
    }

    // ---------------------------------------------------------------------------------------
    // Tests
    // ---------------------------------------------------------------------------------------

    #[test]
    fn deep_matrix_equals_htslib_oracle() {
        let (scn, sets) = deep_scn();
        let cfgs = matrix(&sets, scaled(40, 10));
        let mut restarts = 0;
        for cfg in &cfgs {
            restarts += run_and_check(&scn, &sets.lists, cfg, None).restarts;
        }
        eprintln!("deep site matrix: {} runs, {restarts} restarts", cfgs.len());
    }

    #[test]
    fn short_reads_30x_are_exact_and_never_restart() {
        let mut rng = TestRng::new(0x5407_0031);
        let scn = Scn::build(short30x_reads(&mut rng), 0x1357_9BDF);
        let mut rng = TestRng::new(matrix_seed());
        let lists = vec![
            short_sites(&mut rng, scaled(120, 50)),
            short_sites(&mut rng, scaled(60, 20)),
        ];
        let depths: &[usize] = if cfg!(debug_assertions) {
            &[8000, 5]
        } else {
            &DEPTHS
        };
        let mut n_tasks = 0;
        for idx in 0..3 {
            for &depth in depths {
                for chunk in [256u64, 64 * 1024] {
                    let mut cfg = SCfg::base(depth);
                    cfg.idx = idx;
                    cfg.chunk = chunk;
                    cfg.threads = THREADS[rng.gen_range(3)];
                    cfg.max_targets = MAX_TARGETS[rng.gen_range(4)];
                    cfg.fold = rng.gen_range(2) == 0;
                    cfg.filter = rng.gen_range(2) as u8;
                    cfg.rset = rng.gen_range(2);
                    let run = run_and_check(&scn, &lists, &cfg, None);
                    assert_eq!(
                        run.restarts, 0,
                        "restart on 30x short reads with sites >= 200 bp past the leaf: {cfg:?}"
                    );
                    assert_eq!(run.restart_bytes, 0);
                    n_tasks += 1;
                }
            }
        }
        assert!(n_tasks >= scaled(36, 12));
        // Whole-contig sites (multi-leaf intervals split at `leaf + 1024`) never restart either.
        let whole = vec![vec![
            Spec::new(0, 5_000, 18_000),
            Spec::new(1, 300, 19_000),
            Spec::new(2, 1_000, 9_000),
        ]];
        for idx in 0..3 {
            for depth in [8000usize, 5] {
                let mut cfg = SCfg::base(depth);
                cfg.idx = idx;
                cfg.chunk = 256;
                cfg.filter = 1;
                let run = run_and_check(&scn, &whole, &cfg, None);
                assert_eq!(run.restarts, 0, "multi-leaf sites: {cfg:?}");
            }
        }
    }

    /// Every site is its own fetch whose stream holds all of its reads, so sites never restart.
    #[test]
    fn deep_piles_and_long_reads_stay_exact_without_restarts() {
        let (scn, sets) = deep_scn();
        for (i, &depth) in [0usize, 1, 5, 50, 8000].iter().enumerate() {
            for rset in [2usize, 3, 0] {
                let mut cfg = SCfg::base(depth);
                cfg.rset = rset;
                cfg.idx = (i + rset) % 3;
                cfg.threads = [1, 2, 8][i % 3];
                cfg.fold = (i + rset) % 2 == 0;
                let run = run_and_check(&scn, &sets.lists, &cfg, None);
                assert_eq!(
                    run.restarts, 0,
                    "max_depth {depth} on set {rset} restarted: {cfg:?}"
                );
                assert_eq!(run.restart_bytes, 0);
            }
        }
    }

    /// One task with several targets, the middle ones covered by long reads that start before
    /// their leaves (at an incomplete start of an index query). Every target is a fetch of its
    /// own whose stream holds all of its reads, so nothing restarts; every column of every target
    /// is emitted exactly once, and the output does not depend on how the targets are batched.
    #[test]
    fn later_targets_in_one_task_are_emitted_exactly_once_without_restarts() {
        let mut rng = TestRng::new(0x31D1);
        let mut v = Vec::new();
        for (base, n) in [
            (16_500usize, 30usize),
            (90_000, 40),
            (135_000, 40),
            (20_000, 20),
        ] {
            for i in 0..n {
                push(&mut v, 0, base + i * 40, 0, varied(&mut rng, true));
            }
        }
        // Piles from incomplete starts: 2 of 3 are kept at max_depth 2; they cover the later targets.
        for _ in 0..3 {
            push(&mut v, 0, 50_000, 0, m(45_000)); // ends 95_000: covers T1..T3 (leaf 5)
            push(&mut v, 0, 110_000, 0, m(30_000)); // ends 140_000: covers T4, T5 (leaf 8)
        }
        let scn = Scn::build(v, 17);
        let sets = vec![vec![
            site(0, 17_001),
            site(0, 90_001),
            site(0, 90_500),
            site(0, 97_001),
            site(0, 135_001),
            site(0, 135_200),
        ]];
        for idx in 0..3 {
            for depth in [0usize, 1, 2, 3, 50, usize::MAX] {
                for (chunk, mt) in [
                    (4u64 << 20, None),
                    (4 << 20, Some(1)),
                    (4 << 20, Some(3)),
                    (256, Some(50)),
                ] {
                    for fold in [false, true] {
                        let mut cfg = SCfg::base(depth);
                        cfg.idx = idx;
                        cfg.chunk = chunk;
                        cfg.max_targets = mt;
                        cfg.threads = 1;
                        cfg.fold = fold;
                        cfg.filter = 1;
                        let run = run_and_check(&scn, &sets, &cfg, None);
                        assert_eq!(run.restarts, 0, "{cfg:?}");
                    }
                }
            }
        }
    }

    #[test]
    fn output_is_identical_across_batching_threads_and_io() {
        let (scn, sets) = deep_scn();
        let mut rng = TestRng::new(matrix_seed());
        for &depth in &[5usize, 50, usize::MAX] {
            let rset = [2usize, 3, 7][rng.gen_range(3)];
            let mut reference: Option<Vec<ColSig>> = None;
            for _ in 0..scaled(24, 8) {
                let mut cfg = random_cfg(&mut rng, &sets);
                cfg.max_depth = depth;
                cfg.rset = rset;
                cfg.skip_empty = true;
                cfg.filter = 1;
                cfg.idx = 0;
                cfg.fold = false;
                let run = run_and_check(&scn, &sets.lists, &cfg, None);
                match &reference {
                    None => reference = Some(run.sigs),
                    Some(r) => assert_eq!(r, &run.sigs, "output depends on {cfg:?}"),
                }
            }
        }
    }

    #[test]
    fn min_base_quality_skip_empty_false_and_empty_contig() {
        let (scn, sets) = deep_scn();
        let mut rng = TestRng::new(matrix_seed());
        for i in 0..scaled(24, 8) {
            let mut cfg = random_cfg(&mut rng, &sets);
            cfg.min_bq = [10, 25, 38][i % 3];
            cfg.skip_empty = i % 2 == 0;
            cfg.rset = [2usize, 3, 4, 6][i % 4];
            cfg.max_depth = [0usize, 5, 8000, usize::MAX][(i / 2) % 4];
            run_and_check(&scn, &sets.lists, &cfg, None);
        }
        // Empty contig c3 (no reads, no chunks) with and without `skip_empty`.
        for skip_empty in [true, false] {
            let mut cfg = SCfg::base(5);
            cfg.skip_empty = skip_empty;
            cfg.chunk = 4 << 20;
            let r = [vec![Spec::new(3, 1, 3_000), Spec::new(3, 20_000, 21_000)]];
            let run = run_and_check(&scn, &r, &cfg, None);
            assert_eq!(run.restarts, 0);
            assert_eq!(run.sigs.len(), if skip_empty { 0 } else { 3_000 + 1_001 });
        }
    }

    /// Engines are pooled per Rayon thread and shared by the window and site paths: reuse one pool
    /// across back-to-back calls with different `max_depth` / filters / sites and check nothing
    /// leaks between tasks.
    #[test]
    fn pooled_engines_do_not_leak_state_between_site_tasks() {
        let (scn, sets) = deep_scn();
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(3)
                .build()
                .unwrap(),
        );
        let mut rng = TestRng::new(matrix_seed());
        for i in 0..scaled(16, 8) {
            let mut cfg = random_cfg(&mut rng, &sets);
            cfg.skip_empty = true;
            if cfg.max_depth == usize::MAX {
                cfg.max_depth = 5;
            }
            run_and_check(&scn, &sets.lists, &cfg, Some(pool.clone()));
            // A window-mode call on the same pooled engines in between.
            if i % 3 == 0 {
                let reader = reader_for(&scn, &cfg, Some(pool.clone()), Progress::new()).unwrap();
                let region: Region = "c1:30001-31000".parse().unwrap();
                let n = reader
                    .par_pileup_windows(
                        Some(std::slice::from_ref(&region)),
                        pcfg_of(&cfg),
                        || 0usize,
                        |acc, _t, _col| {
                            *acc += 1;
                            Ok(())
                        },
                    )
                    .unwrap()
                    .into_iter()
                    .sum::<usize>();
                assert!(n > 0);
            }
        }
    }

    #[test]
    fn site_restarts_honour_cancellation() {
        let (scn, sets) = deep_scn();
        let progress = Progress::new();
        let token = CancelToken::new();
        let reader = ParallelReader::builder(&scn.fix.bam_path)
            .index(scn.idx[0].clone())
            .threads(2)
            .cancel_token(token.clone())
            .progress(progress.clone())
            .plan_config(PlanConfig::default().with_target_chunk_bytes(256))
            .pileup_config(PileupConfig::default().with_max_depth(5))
            .build()
            .unwrap();
        let regions: Vec<Region> = sets.lists[3].iter().map(Spec::region).collect();
        let pcfg = PileupConfig::default().with_max_depth(5);
        let seen = std::sync::atomic::AtomicUsize::new(0);
        // Cancelling from inside the first column: the call returns Ok promptly, with a prefix.
        let out = reader
            .par_pileup_sites_fold(&regions, pcfg, Vec::new, |acc: &mut Vec<usize>, col| {
                if seen.fetch_add(1, Ordering::Relaxed) == 0 {
                    token.cancel();
                }
                acc.push(col.pos());
                Ok(())
            })
            .unwrap();
        assert!(token.is_cancelled());
        let full = scn.expected_fetches(0, 5, 0, &sets.lists[3], true).len();
        assert!(out.iter().map(Vec::len).sum::<usize>() < full);
        // A pre-cancelled reader does no work at all.
        let before = progress.pileup_restarts();
        let out = reader
            .par_pileup_sites(&regions, pcfg, Vec::new, |acc: &mut Vec<usize>, col| {
                acc.push(col.pos());
                Ok(())
            })
            .unwrap();
        assert!(out.is_empty());
        assert_eq!(progress.pileup_restarts(), before);
        // An erroring callback surfaces as the error (and does not hang in the restart loop).
        token.reset();
        let err = reader
            .par_pileup_sites(
                &regions,
                pcfg,
                || (),
                |_, _col| Err(io::Error::other("boom")),
            )
            .unwrap_err();
        assert_eq!(err.to_string(), "boom");
    }

    /// The side table of the site planner: for every task the merged index queries of its
    /// intervals are exactly its chunks, every target lies inside one of them, and tasks that do
    /// not split multi-leaf sites are identical to the public planner's. The pileup plan keeps
    /// sites that only touch as separate targets (one fetch each), so for site lists with
    /// touching sites it covers the same positions as the public plan, in more targets.
    #[test]
    fn site_planner_side_table_matches_the_task_chunks() {
        let (scn, sets) = deep_scn();
        let reader = ParallelReader::builder(&scn.fix.bam_path)
            .index(scn.idx[0].clone())
            .threads(1)
            .build()
            .unwrap();
        let header = reader.header();
        let mut n_tasks = 0;
        let mut rng = TestRng::new(matrix_seed());
        for (idx, index) in scn.idx.iter().enumerate() {
            let index: &BamIndex = index;
            for &chunk in &CHUNKS {
                for &mt in &MAX_TARGETS {
                    for excl in [false, true] {
                        for include_empty in [false, true] {
                            let mut plan = PlanConfig::default()
                                .with_target_chunk_bytes(chunk)
                                .with_merge_gap_bytes([0, 4096, 512 * 1024][rng.gen_range(3)]);
                            if let Some(n) = mt {
                                plan = plan.with_max_targets_per_task(n);
                            }
                            for (li, list) in sets.lists.iter().enumerate() {
                                if include_empty && sets.big.contains(&li) {
                                    continue;
                                }
                                let regions: Vec<Region> = list.iter().map(Spec::region).collect();
                                let (tasks, _, queries) = plan_sites_for_pileup(
                                    header,
                                    index,
                                    &regions,
                                    plan,
                                    excl,
                                    include_empty,
                                    None,
                                )
                                .unwrap();
                                assert_eq!(tasks.len(), queries.len());
                                for t in &tasks {
                                    let q = &queries[t.task_index];
                                    assert!(!q.is_empty());
                                    let mut chunks = Vec::new();
                                    for &(a, b) in q {
                                        chunks.extend(
                                            query_index_fast(
                                                index,
                                                t.reference_sequence_id,
                                                a,
                                                b,
                                                excl,
                                            )
                                            .unwrap(),
                                        );
                                    }
                                    assert_eq!(
                                        merge_bgzf_chunks(chunks, 0),
                                        t.bgzf_chunks,
                                        "idx {idx} chunk {chunk} mt {mt:?} list {li}"
                                    );
                                    for tg in &t.targets {
                                        assert!(
                                            q.iter().any(|&(a, b)| a <= tg.start && tg.end <= b),
                                            "target {tg:?} outside every query {q:?}"
                                        );
                                    }
                                    n_tasks += 1;
                                }
                                // The public plan is what the pileup plans without the leaf + 1024
                                // snap; they agree whenever no multi-leaf site is byte-split.
                                if !sets.big.contains(&li) && chunk == 4 * 1024 * 1024 {
                                    let public =
                                        crate::planner::plan_regions_for_sites_with_filter(
                                            header,
                                            index,
                                            &regions,
                                            plan,
                                            excl,
                                            include_empty,
                                            None,
                                        )
                                        .unwrap()
                                        .0;
                                    if has_touching_fetches(list) {
                                        assert_eq!(
                                            covered(&public),
                                            covered(&tasks),
                                            "idx {idx} mt {mt:?} list {li}"
                                        );
                                        assert!(
                                            count_targets(&public) < count_targets(&tasks),
                                            "touching sites must stay separate targets, list {li}"
                                        );
                                    } else {
                                        assert_eq!(public, tasks);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
        assert!(n_tasks > 500, "{n_tasks} tasks checked");
    }

    /// Pileup-planned multi-leaf sites are split at `leaf + 1024`; the public planner splits on
    /// leaf starts and its output is unchanged.
    #[test]
    fn site_planner_snaps_internal_splits_for_the_pileup_only() {
        let mut rng = TestRng::new(0x5407_0030);
        let scn = Scn::build(short30x_reads(&mut rng), 0x1357_9BDF);
        let regions = vec![Spec::new(0, 5_000, scaled(55_000, 19_000)).region()];
        let plan = PlanConfig::default().with_target_chunk_bytes(256);
        for (idx, shift) in [(0usize, 14usize), (1, 14), (2, 12)] {
            let reader = ParallelReader::builder(&scn.fix.bam_path)
                .index(scn.idx[idx].clone())
                .threads(1)
                .build()
                .unwrap();
            let leaf = 1usize << shift;
            let (snapped, _, queries) = plan_sites_for_pileup(
                reader.header(),
                &scn.idx[idx],
                &regions,
                plan,
                false,
                false,
                None,
            )
            .unwrap();
            let plain =
                crate::plan_regions_for_sites(reader.header(), &scn.idx[idx], &regions, plan)
                    .unwrap();
            let starts = |ts: &[crate::RegionTask]| {
                let mut s: Vec<usize> = ts
                    .iter()
                    .flat_map(|t| t.targets.iter().map(|g| g.start.get()))
                    .collect();
                s.sort_unstable();
                s
            };
            let (ss, ps) = (starts(&snapped), starts(&plain));
            assert_eq!(ss.len(), ps.len());
            assert!(ss.len() > if idx == 2 { 3 } else { 1 }, "{ss:?}");
            assert_eq!(ss[0], 5_000);
            assert_eq!(ps[0], 5_000);
            for (a, b) in ss[1..].iter().zip(&ps[1..]) {
                assert_eq!((b - 1) % leaf, 0, "public planner splits on leaf starts");
                assert_eq!((a - 1) % leaf, 1024, "pileup planner splits at leaf + 1024");
            }
            assert_eq!(queries.len(), snapped.len());
        }
    }

    /// Random small fixtures (piles of equal starts, long reads, zero-span / unmapped / filtered
    /// reads, a read at 0) with random sites, depths and task shapes against the oracle.
    #[test]
    fn random_fixtures_and_sites_equal_htslib_oracle() {
        let mut rng = TestRng::new(matrix_seed());
        for trial in 0..scaled(40, 12) {
            let mut v = Vec::new();
            for tid in 0..3 {
                if rng.gen_range(3) == 0 {
                    push(&mut v, tid, 0, 0, m(60));
                }
                let n = 30 + rng.gen_range(scaled(120, 60));
                for _ in 0..n {
                    let pos0 = rng.gen_range(45_000);
                    let len = [20usize, 100, 100, 100, 700, 1_500][rng.gen_range(6)];
                    let copies = if rng.gen_range(6) == 0 {
                        1 + rng.gen_range(30)
                    } else {
                        1
                    };
                    for c in 0..copies {
                        let flag = [0u16, 0, 0, 16, 1024, 256, 4][rng.gen_range(7)];
                        let cigar = match rng.gen_range(12) {
                            0 => vec![(Kind::SoftClip, 10)],
                            1 => vec![],
                            _ => m(len + c),
                        };
                        push(&mut v, tid, pos0, flag, cigar);
                    }
                }
            }
            // A few long reads (the oracle costs per column: keep the fixtures small).
            for _ in 0..rng.gen_range(4) {
                push(
                    &mut v,
                    rng.gen_range(3),
                    rng.gen_range(40_000),
                    0,
                    m(12_000),
                );
            }
            let scn = Scn::build(v, 0x9000 + trial as u64);
            let mut specs = Vec::new();
            for _ in 0..(5 + rng.gen_range(40)) {
                let tid = rng.gen_range(3);
                let start = 1 + rng.gen_range(48_000);
                let len = [0usize, 0, 0, 2, 40, 900][rng.gen_range(6)];
                specs.push(Spec::new(tid, start, start + len));
            }
            if rng.gen_range(3) == 0 {
                // Sites hugging leaf boundaries.
                for _ in 0..6 {
                    let tid = rng.gen_range(3);
                    let y = [16_384usize, 32_768, 4_096, 12_288][rng.gen_range(4)];
                    let off = rng.gen_range(3000);
                    specs.push(Spec::new(tid, y + off, y + off + rng.gen_range(2)));
                }
            }
            let sets = vec![specs];
            let mut cfg = random_cfg(
                &mut rng,
                &Sets {
                    lists: vec![Vec::new()],
                    big: vec![],
                },
            );
            cfg.rset = 0;
            cfg.max_depth = DEPTHS[rng.gen_range(5)];
            run_and_check(&scn, &sets, &cfg, None);
        }
    }

    /// Placed-unmapped reads, filtered reads and zero-span reads at sites inside piles do not
    /// count; checked against many tiny task configurations at once, none of which restarts.
    #[test]
    fn tiny_tasks_in_deep_piles_are_exact_without_restarts() {
        let (scn, sets) = deep_scn();
        let mut rng = TestRng::new(matrix_seed());
        for _ in 0..scaled(24, 8) {
            let mut cfg = random_cfg(&mut rng, &sets);
            cfg.rset = 2;
            cfg.chunk = 256;
            cfg.max_targets = [Some(1), Some(3)][rng.gen_range(2)];
            cfg.max_depth = [0usize, 1, 5, 50][rng.gen_range(4)];
            cfg.skip_empty = true;
            let run = run_and_check(&scn, &sets.lists, &cfg, None);
            assert_eq!(run.restarts, 0, "{cfg:?}");
        }
    }
}

// =============================================================================================
// Stage 4: htslib-exact `max_depth` admission in the multi-BAM pileups
// (`MultiBamReader::par_pileup`, `par_pileup_windows[_fold]`, `par_pileup_sites[_fold]`).
//
// Every sample (BAM) of a multi-column must equal the column an `htslib` `bam_plp` iterator
// over the whole contig yields for that BAM alone (`maxcnt = max_depth`, the reader's own
// `RecordFilter`, unmapped reads skipped). Oracle: the per-sample `HtsPlpSim` columns, combined
// with the multi API's `skip_empty` rule.
//
// Fixtures: four BAMs with different contents (30x short reads, a deep pile + long reads, long
// reads only, plain 20x with empty contigs), different headers (reference order, an extra contig,
// missing contigs, so the same contig has different tids and `tid 0` is a different contig per
// BAM), different indexes (BAI / CSI14 / CSI12, rotated per configuration) and different
// `RecordFilter`s per reader.
//
// `NOODLES_BAM_PAR_FULL_MATRIX=1` runs the full cartesian matrix (release builds; debug builds run
// a larger sample), `NOODLES_BAM_PAR_MATRIX_SEED=<u64>` replays a sample (the seed is printed).
// =============================================================================================
mod pileup_admission_multi {
    use super::depth_per_region::{Sample, fetch_columns, merge_fetches};
    use super::pileup_admission_sites::{
        READ_HI, dup_overlap, gap_sites, leaf_offset_sites, pile_clusters, short_intervals,
        single_bp_sites, site, spread_sites, wide_intervals,
    };
    use super::pileup_admission_windows::{
        CHUNKS, Contrib, DEPTHS, FNV, Fx, LENS, MAX_WINS, Spec, THREADS, build_indexes, col_sig,
        deep_reads, filter_of, flag_mix, full_matrix, leaf_offset_regions, m, matrix_seed,
        mixed_regions, pile, push, scaled, seg_hash, short30x_reads, to_record, varied,
        whole_contigs,
    };
    use super::*;
    use crate::MultiPileupColumn;
    use crate::multi::MultiSiteTask;
    use noodles_bam::Index as BamIndex;
    use std::sync::{Mutex, OnceLock, Weak};

    const N: usize = 4;
    const XLEN: usize = 20_000;
    const MAX_TARGETS: [Option<usize>; 4] = [None, Some(1), Some(3), Some(50)];

    /// Canonical contigs: `c0..c3` of the single-BAM fixtures plus the extra contig `4` (`x4`).
    fn canon_len(c: usize) -> usize {
        if c < 4 { LENS[c] } else { XLEN }
    }

    fn canon_name(c: usize) -> String {
        if c < 4 {
            format!("c{c}")
        } else {
            format!("x{c}")
        }
    }

    fn header_for(order: &[usize]) -> sam::Header {
        let mut hdr_map = Map::<SamHeaderRecord>::default();
        hdr_map
            .other_fields_mut()
            .insert(SORT_ORDER, COORDINATE.into());
        let mut b = sam::Header::builder().set_header(hdr_map);
        for &c in order {
            b = b.add_reference_sequence(
                canon_name(c),
                Map::<ReferenceSequence>::new(NonZero::new(canon_len(c)).unwrap()),
            );
        }
        b.build()
    }

    // ---------------------------------------------------------------------------------------
    // Fixture
    // ---------------------------------------------------------------------------------------

    /// `(canonical contig, 1-based position, depth, hash)` of a non-empty expected column.
    type SCol = (u32, u32, u32, u64);

    struct Samp {
        /// Canonical contig of every tid of this BAM's header.
        order: Vec<usize>,
        recs: Vec<RecordBuf>,
        fix: TempBamFixture,
        idx: [Arc<BamIndex>; 3],
        contribs: OnceLock<Vec<Vec<Contrib>>>,
    }

    impl Samp {
        /// `fxs` use canonical contig numbers; reads on contigs absent from `order` are dropped.
        fn build(order: &[usize], fxs: Vec<Fx>, seed: u64) -> Samp {
            let mut fxs: Vec<Fx> = fxs
                .into_iter()
                .filter_map(|mut f| {
                    if let Some(c) = f.tid {
                        f.tid = Some(order.iter().position(|&o| o == c)?);
                    }
                    Some(f)
                })
                .collect();
            fxs.sort_by_key(|f| (f.tid.unwrap_or(usize::MAX), f.pos0));
            let mut rng = TestRng::new(seed);
            let recs: Vec<RecordBuf> = fxs
                .iter()
                .enumerate()
                .map(|(i, f)| to_record(i, f, &mut rng))
                .collect();
            let fix = TempBamFixture::create(&header_for(order), &recs, false).unwrap();
            let idx = build_indexes(&fix.bam_path, &fxs).unwrap();
            Samp {
                order: order.to_vec(),
                recs,
                fix,
                idx,
                contribs: OnceLock::new(),
            }
        }

        /// What every read adds to each column it covers, computed once.
        fn contribs(&self) -> &[Vec<Contrib>] {
            self.contribs.get_or_init(|| {
                self.recs
                    .iter()
                    .map(|rec| {
                        let Some(tid) = rec.reference_sequence_id() else {
                            return Vec::new();
                        };
                        let len = canon_len(self.order[tid]);
                        let mut out = Vec::new();
                        for (pos, segs) in build_oracle_columns(std::slice::from_ref(rec), 1, len) {
                            for seg in segs {
                                out.push(Contrib {
                                    pos: pos as u32,
                                    hash: seg_hash(
                                        seg.name.as_bytes(),
                                        seg.qpos,
                                        seg.base,
                                        seg.qual,
                                        [seg.is_del, seg.is_refskip, seg.is_head, seg.is_tail],
                                        seg.indel,
                                        &seg.inserted,
                                    ),
                                    qual: seg.qual,
                                    del_or_skip: seg.is_del || seg.is_refskip,
                                });
                            }
                        }
                        out
                    })
                    .collect()
            })
        }

        /// Non-empty columns of this BAM alone when every merged region of `specs` (canonical
        /// contigs) is one htslib `fetch` + `pileup` of it (`depth_per_region::fetch_columns`),
        /// sorted by `(canonical contig, pos)`.
        fn expected_fetches(
            &self,
            filter_id: u8,
            max_depth: usize,
            min_bq: u8,
            specs: &[Spec],
        ) -> Vec<SCol> {
            let tid_of = |c: usize| self.order.iter().position(|&o| o == c);
            let sample = Sample {
                recs: &self.recs,
                contribs: self.contribs(),
                tid_of: &tid_of,
            };
            fetch_columns(
                &sample,
                &filter_of(filter_id),
                max_depth,
                min_bq,
                specs,
                true,
            )
            .into_iter()
            .map(|c| (c.tid, c.pos, c.depth, c.hash))
            .collect()
        }
    }

    /// 20x of 100 bp reads on every canonical contig listed in `contigs` (`span` bp each).
    fn plain20x_reads(rng: &mut TestRng, contigs: &[usize], span: usize) -> Vec<Fx> {
        let mut v = Vec::new();
        for &tid in contigs {
            push(&mut v, tid, 0, 0, m(100));
            for j in 0..span / 5 {
                let pos0 = j * 5 + rng.gen_range(5);
                let flag = if rng.gen_range(40) == 0 { 1024 } else { 0 };
                push(&mut v, tid, pos0, flag, m(100));
            }
        }
        v
    }

    /// Long reads only: 2-45 kb reads, piles of identical-start long reads next to leaf boundaries
    /// and reads from position 0, on canonical contigs 0 and 2.
    fn long_reads(rng: &mut TestRng) -> Vec<Fx> {
        let mut v = Vec::new();
        for (tid, hi) in [(0usize, 140_000usize), (2, 55_000)] {
            push(&mut v, tid, 0, 0, m(scaled(30_000, 12_000)));
            for _ in 0..scaled(90, 14) {
                let len = [1_500usize, 6_000, 20_000, scaled(45_000, 24_000)][rng.gen_range(4)];
                let pos0 = rng.gen_range(hi);
                let flag = flag_mix(rng);
                push(&mut v, tid, pos0, flag, m(len));
            }
            // Identical starts, long, near the 2^14 leaf starts.
            for k in [1usize, 3] {
                for off in [-3i64, 0, 700] {
                    let pos0 = ((k << 14) as i64 + off) as usize;
                    pile(
                        &mut v,
                        rng,
                        tid,
                        pos0,
                        scaled(7, 5),
                        scaled(12_000, 5_000),
                        false,
                    );
                }
            }
        }
        v
    }

    struct MFix {
        samples: Vec<Samp>,
    }

    /// Per-reader filter id `filters[i]` (see `filter_of`: 0 = all, 1 = mapped primary).
    const BASE_FILTERS: [u8; N] = [1, 0, 1, 0];

    impl MFix {
        fn build() -> MFix {
            let mut rng = TestRng::new(0x4D55_1717);
            // S0: 30x short reads on c0..c2, the reference order of the primary header.
            let s0 = Samp::build(&[0, 1, 2, 3], short30x_reads(&mut rng), 0x51);
            // S1: deep piles + long reads; an extra contig first (its tid 0 is not c0), c0 is tid 2.
            let mut deep = deep_reads(&mut rng);
            push(&mut deep, 4, 0, 0, m(40));
            push(&mut deep, 4, 0, 0, m(40));
            for i in 0..scaled(400, 150) {
                let pos0 = 50 + i * 40 + rng.gen_range(30);
                push(
                    &mut deep,
                    4,
                    pos0,
                    flag_mix(&mut rng),
                    varied(&mut rng, false),
                );
            }
            pile(&mut deep, &mut rng, 4, 5_000, 30, 20, false);
            let s1 = Samp::build(&[4, 1, 0, 3, 2], deep, 0x52);
            // S2: long reads, lacks c1 and c3; c0 is tid 0 (the iterator quirk applies to it).
            let s2 = Samp::build(&[0, 2], long_reads(&mut rng), 0x53);
            // S3: reversed order, all contigs in the header but reads on c0 and c3 only.
            let span = scaled(30_000, 10_000);
            let s3 = Samp::build(&[3, 2, 1, 0], plain20x_reads(&mut rng, &[0, 3], span), 0x54);
            MFix {
                samples: vec![s0, s1, s2, s3],
            }
        }
    }

    /// Shares one fixture between concurrently running tests; it is removed with the last user.
    fn fix() -> Arc<MFix> {
        static SHARED: Mutex<Weak<MFix>> = Mutex::new(Weak::new());
        let mut g = SHARED.lock().unwrap();
        if let Some(a) = g.upgrade() {
            return a;
        }
        let a = Arc::new(MFix::build());
        *g = Arc::downgrade(&a);
        a
    }

    // ---------------------------------------------------------------------------------------
    // Columns
    // ---------------------------------------------------------------------------------------

    /// A multi-column: canonical contig, position and `(depth, hash)` of every sample.
    #[derive(Clone, Debug, Eq, PartialEq)]
    struct MCol {
        c: u32,
        pos: u32,
        per: Vec<(u32, u64)>,
    }

    fn mcol_of(col: &MultiPileupColumn<'_>) -> MCol {
        let name = col.reference_name();
        let c: u32 = std::str::from_utf8(&name[1..]).unwrap().parse().unwrap();
        let per = (0..col.len())
            .map(|i| {
                let s = col_sig(&col.sample(i));
                assert_eq!(s.pos as usize, col.pos());
                (s.depth, s.hash)
            })
            .collect();
        MCol {
            c,
            pos: col.pos() as u32,
            per,
        }
    }

    /// The multi-columns inside `specs` (canonical contigs = the primary reader's tids) from the
    /// per-sample expected columns, with the multi API's `skip_empty` rule. Each merged fetch
    /// region (`merge_fetches`) is emitted on its own, in genomic order.
    fn combine(per_sample: &[Vec<SCol>], specs: &[Spec], skip_empty: bool) -> Vec<MCol> {
        let mut out = Vec::new();
        for Spec {
            tid: c,
            start: s,
            end: e,
        } in merge_fetches(specs)
        {
            let mut cur: Vec<&[SCol]> = per_sample
                .iter()
                .map(|v| {
                    let lo = v.partition_point(|x| (x.0 as usize, x.1 as usize) < (c, s));
                    let hi = v.partition_point(|x| (x.0 as usize, x.1 as usize) <= (c, e));
                    &v[lo..hi]
                })
                .collect();
            let mut emit = |pos: usize, cur: &mut Vec<&[SCol]>| {
                let mut per = Vec::with_capacity(cur.len());
                for sl in cur.iter_mut() {
                    match sl.first() {
                        Some(x) if x.1 as usize == pos => {
                            per.push((x.2, x.3));
                            *sl = &sl[1..];
                        }
                        _ => per.push((0, FNV)),
                    }
                }
                out.push(MCol {
                    c: c as u32,
                    pos: pos as u32,
                    per,
                });
            };
            if skip_empty {
                while let Some(pos) = cur
                    .iter()
                    .filter_map(|sl| sl.first().map(|x| x.1 as usize))
                    .min()
                {
                    emit(pos, &mut cur);
                }
            } else {
                for pos in s..=e {
                    emit(pos, &mut cur);
                }
            }
        }
        out
    }

    // ---------------------------------------------------------------------------------------
    // Running a configuration
    // ---------------------------------------------------------------------------------------

    #[derive(Clone, Copy, Debug, Eq, PartialEq)]
    enum MApi {
        Windows,
        WindowsFold,
        ParPileup,
        Sites,
        SitesFold,
    }

    impl MApi {
        fn sites(self) -> bool {
            matches!(self, MApi::Sites | MApi::SitesFold)
        }
        /// Results arrive in genomic order (the fold variants are per worker).
        fn ordered(self) -> bool {
            matches!(self, MApi::Windows | MApi::Sites)
        }
        /// `par_pileup` takes one region.
        fn single(self) -> bool {
            self == MApi::ParPileup
        }
    }

    #[derive(Clone, Debug)]
    struct MCfg {
        max_depth: usize,
        threads: usize,
        chunk: u64,
        max_win: Option<usize>,
        halo: usize,
        max_targets: Option<usize>,
        /// `PlanConfig::merge_gap_bytes` override (a huge value merges all site tiles of a contig).
        merge_gap: Option<u64>,
        io: IoMode,
        /// Index flavour of sample `i` is `(i + rot) % 3` of its `[BAI, CSI14, CSI12]`.
        rot: usize,
        filters: [u8; N],
        api: MApi,
        rset: usize,
        min_bq: u8,
        skip_empty: bool,
    }

    impl MCfg {
        fn base(max_depth: usize, api: MApi) -> MCfg {
            MCfg {
                max_depth,
                threads: 2,
                chunk: 256,
                max_win: None,
                halo: 0,
                max_targets: None,
                merge_gap: None,
                io: IoMode::Pread,
                rot: 0,
                filters: BASE_FILTERS,
                api,
                rset: 0,
                min_bq: 0,
                skip_empty: true,
            }
        }

        fn pileup_config(&self) -> PileupConfig {
            PileupConfig::default()
                .with_max_depth(self.max_depth)
                .with_min_base_quality(self.min_bq)
                .with_skip_empty(self.skip_empty)
        }

        fn plan(&self) -> PlanConfig {
            let mut plan = PlanConfig::default()
                .with_target_chunk_bytes(self.chunk)
                .with_halo_bp(self.halo);
            if let Some(w) = self.max_win {
                plan = plan.with_max_window_bp(w);
            }
            if let Some(n) = self.max_targets {
                plan = plan.with_max_targets_per_task(n);
            }
            if let Some(g) = self.merge_gap {
                plan = plan.with_merge_gap_bytes(g);
            }
            plan
        }
    }

    struct MRun {
        cols: Vec<MCol>,
        /// `Progress::pileup_restarts()` of every reader.
        restarts: Vec<u64>,
    }

    fn build_multi(
        fix: &MFix,
        cfg: &MCfg,
        progress: &[Arc<Progress>],
        cancel: Option<&CancelToken>,
    ) -> io::Result<MultiBamReader> {
        let pool = Arc::new(
            rayon::ThreadPoolBuilder::new()
                .num_threads(cfg.threads)
                .build()
                .unwrap(),
        );
        let mut readers = Vec::new();
        for (i, s) in fix.samples.iter().enumerate() {
            let mut b = ParallelReader::builder(&s.fix.bam_path)
                .index(s.idx[(i + cfg.rot) % 3].clone())
                .io_mode(cfg.io)
                .filter(filter_of(cfg.filters[i]))
                .plan_config(cfg.plan())
                .progress(progress[i].clone())
                .thread_pool(pool.clone());
            if let Some(t) = cancel {
                b = b.cancel_token(t.clone());
            }
            readers.push(b.build()?);
        }
        MultiBamReader::new(readers)
    }

    fn run_multi(fix: &MFix, cfg: &MCfg, specs: &[Spec]) -> io::Result<MRun> {
        let progress: Vec<Arc<Progress>> = (0..N).map(|_| Progress::new()).collect();
        let multi = build_multi(fix, cfg, &progress, None)?;
        let pcfg = cfg.pileup_config();
        let specs = if cfg.api.single() { &specs[..1] } else { specs };
        let regions: Vec<Region> = specs.iter().map(Spec::region).collect();
        let cell = Mutex::new(Vec::<MCol>::new());
        let cols: Vec<MCol> = match cfg.api {
            MApi::Windows => multi
                .par_pileup_windows(
                    Some(&regions),
                    pcfg,
                    Vec::new,
                    |acc: &mut Vec<MCol>, _t, col| {
                        acc.push(mcol_of(&col));
                        Ok(())
                    },
                )?
                .into_iter()
                .flatten()
                .collect(),
            MApi::WindowsFold => multi
                .par_pileup_windows_fold(
                    Some(&regions),
                    pcfg,
                    Vec::new,
                    |acc: &mut Vec<MCol>, _t, col| {
                        acc.push(mcol_of(&col));
                        Ok(())
                    },
                )?
                .into_iter()
                .flatten()
                .collect(),
            MApi::ParPileup => {
                multi.par_pileup(&regions[0], pcfg, |col| {
                    cell.lock().unwrap().push(mcol_of(&col));
                    Ok(())
                })?;
                cell.into_inner().unwrap()
            }
            MApi::Sites => multi
                .par_pileup_sites(&regions, pcfg, Vec::new, |acc: &mut Vec<MCol>, col| {
                    acc.push(mcol_of(&col));
                    Ok(())
                })?
                .into_iter()
                .flatten()
                .collect(),
            MApi::SitesFold => multi
                .par_pileup_sites_fold(&regions, pcfg, Vec::new, |acc: &mut Vec<MCol>, col| {
                    acc.push(mcol_of(&col));
                    Ok(())
                })?
                .into_iter()
                .flatten()
                .collect(),
        };
        Ok(MRun {
            cols,
            restarts: progress.iter().map(|p| p.pileup_restarts()).collect(),
        })
    }

    fn check(mut got: Vec<MCol>, exp: &[MCol], ordered: bool, what: &dyn Fn() -> String) {
        if !ordered {
            got.sort_by_key(|c| (c.c, c.pos));
        }
        let n = got.len().min(exp.len());
        let first_diff = (0..n).find(|&i| got[i] != exp[i]);
        if first_diff.is_none() && got.len() == exp.len() {
            return;
        }
        let i = first_diff.unwrap_or(n);
        panic!(
            "{}\ncolumns: got {} expected {}; first difference at index {i}:\n  got      {:?}\n  expected {:?}",
            what(),
            got.len(),
            exp.len(),
            got.get(i),
            exp.get(i),
        );
    }

    fn run_and_check(fix: &MFix, rsets: &[Vec<Spec>], cfg: &MCfg) -> MRun {
        let specs = &rsets[cfg.rset];
        let run = run_multi(fix, cfg, specs)
            .unwrap_or_else(|e| panic!("run failed: {e}\nconfig {cfg:?}"));
        let used = if cfg.api.single() { &specs[..1] } else { specs };
        let per: Vec<Vec<SCol>> = fix
            .samples
            .iter()
            .enumerate()
            .map(|(i, s)| s.expected_fetches(cfg.filters[i], cfg.max_depth, cfg.min_bq, used))
            .collect();
        let exp = combine(&per, used, cfg.skip_empty);
        check(run.cols.clone(), &exp, cfg.api.ordered(), &|| {
            format!("config {cfg:?}\nregions {used:?}")
        });
        run
    }

    // ---------------------------------------------------------------------------------------
    // Regions and the matrix
    // ---------------------------------------------------------------------------------------

    /// Sites at least 400 bp away from every `2^12` / `2^14` leaf start (a read of <= 250 bp that
    /// starts in the previous leaf cannot reach them).
    fn far_sites(rng: &mut TestRng, n: usize) -> Vec<Spec> {
        let mut v = Vec::new();
        while v.len() < n {
            let tid = rng.gen_range(3);
            let pos0 = 400 + rng.gen_range(READ_HI[tid] - 800);
            if (400..3_900).contains(&(pos0 % 4_096)) {
                v.push(site(tid, pos0 + 1));
            }
        }
        v
    }

    fn window_rsets() -> Vec<Vec<Spec>> {
        let mut rng = TestRng::new(0x0B0E_0004);
        let small = vec![
            Spec::new(0, 66_037, 66_050),
            Spec::new(0, 66_040, 66_100),
            Spec::new(1, 70_001, 70_030),
            Spec::new(1, 30_001, 33_000),
            Spec::new(2, 20_001, 22_000),
            Spec::new(0, 16_000, 17_500),
            Spec::new(3, 1, 3_000),
        ];
        vec![
            whole_contigs(),
            leaf_offset_regions(&mut rng, 0, 4),
            mixed_regions(&mut rng, 8),
            small,
        ]
    }

    /// Window region lists that stay small enough for `skip_empty = false`.
    const WINDOW_SMALL: [usize; 1] = [3];

    fn site_rsets() -> Vec<Vec<Spec>> {
        let mut rng = TestRng::new(0x517E_0004);
        let singles = single_bp_sites(&mut rng, scaled(120, 60));
        let shorts = short_intervals(&mut rng, scaled(60, 30));
        let piles = pile_clusters();
        let dup_a = dup_overlap(&piles, &mut rng);
        let dup_b = dup_overlap(&singles, &mut rng);
        vec![
            singles,
            shorts,
            piles,
            leaf_offset_sites(),
            gap_sites(),
            spread_sites(),
            dup_a,
            dup_b,
            wide_intervals(),
            mixed_regions(&mut rng, 8),
        ]
    }

    /// Site lists that stay small enough for `skip_empty = false`.
    const SITE_SMALL: [usize; 8] = [0, 1, 2, 3, 4, 5, 6, 7];

    fn random_cfg(rng: &mut TestRng, apis: &[MApi], n_rsets: usize) -> MCfg {
        let api = apis[rng.gen_range(apis.len())];
        let skip_empty = rng.gen_range(5) != 0;
        let small: &[usize] = if api.sites() {
            &SITE_SMALL
        } else {
            &WINDOW_SMALL
        };
        let rset = if !skip_empty {
            small[rng.gen_range(small.len())]
        } else if api.single() {
            1 + rng.gen_range(n_rsets - 1)
        } else {
            rng.gen_range(n_rsets)
        };
        MCfg {
            max_depth: DEPTHS[rng.gen_range(DEPTHS.len())],
            threads: THREADS[rng.gen_range(3)],
            chunk: CHUNKS[rng.gen_range(4)],
            max_win: if api.sites() {
                None
            } else {
                MAX_WINS[rng.gen_range(3)]
            },
            halo: if api.sites() {
                0
            } else {
                [0, 500][rng.gen_range(2)]
            },
            max_targets: if api.sites() {
                MAX_TARGETS[rng.gen_range(4)]
            } else {
                None
            },
            merge_gap: [None, None, Some(1 << 40)][rng.gen_range(3)],
            io: [IoMode::Pread, IoMode::Mmap][rng.gen_range(2)],
            rot: rng.gen_range(3),
            filters: std::array::from_fn(|_| rng.gen_range(2) as u8),
            api,
            rset,
            min_bq: [0, 0, 0, 20][rng.gen_range(4)],
            skip_empty,
        }
    }

    /// Anchors (every `max_depth` with every API) plus a random sample, or the full cartesian
    /// product of depth x threads x chunk x (window cap | targets per task) with the remaining
    /// dimensions rotated pseudo-randomly.
    fn matrix(apis: &[MApi], n_rsets: usize, sample: usize) -> Vec<MCfg> {
        let mut rng = TestRng::new(matrix_seed() ^ apis.len() as u64);
        let mut cfgs = Vec::new();
        for (i, &d) in DEPTHS.iter().enumerate() {
            let mut c = MCfg::base(d, apis[i % apis.len()]);
            c.rset = if apis[i % apis.len()].single() {
                1
            } else {
                (1 + i) % n_rsets.min(4)
            };
            c.rot = i % 3;
            cfgs.push(c);
        }
        if full_matrix() && !cfg!(debug_assertions) {
            let sites = apis[0].sites();
            let thirds: &[Option<usize>] = if sites { &MAX_TARGETS } else { &MAX_WINS };
            for &d in &DEPTHS {
                for &t in &THREADS {
                    for &chunk in &CHUNKS {
                        for &third in thirds {
                            let mut c = random_cfg(&mut rng, apis, n_rsets);
                            c.max_depth = d;
                            c.threads = t;
                            c.chunk = chunk;
                            if sites {
                                c.max_targets = third;
                            } else {
                                c.max_win = third;
                            }
                            cfgs.push(c);
                        }
                    }
                }
            }
        } else {
            let n = if full_matrix() { sample * 6 } else { sample };
            for _ in 0..n {
                cfgs.push(random_cfg(&mut rng, apis, n_rsets));
            }
        }
        cfgs
    }

    // ---------------------------------------------------------------------------------------
    // Tests
    // ---------------------------------------------------------------------------------------

    #[test]
    fn multi_windows_equal_per_sample_htslib_oracle() {
        let fix = fix();
        let rsets = window_rsets();
        let apis = [MApi::Windows, MApi::WindowsFold, MApi::ParPileup];
        for cfg in &matrix(&apis, rsets.len(), scaled(40, 4)) {
            run_and_check(&fix, &rsets, cfg);
        }
    }

    #[test]
    fn multi_sites_equal_per_sample_htslib_oracle() {
        let fix = fix();
        let rsets = site_rsets();
        let apis = [MApi::Sites, MApi::SitesFold];
        for cfg in &matrix(&apis, rsets.len(), scaled(40, 4)) {
            run_and_check(&fix, &rsets, cfg);
        }
    }

    /// 30x / 20x short-read samples never restart (leaf + 1024 snapped splits, sites away from
    /// leaf starts); restarts only happen in the deep / long-read samples, only in windows (sites
    /// never restart), and only for a finite `max_depth`.
    #[test]
    fn short_samples_never_restart_and_restarts_stay_in_deep_samples() {
        let fix = fix();
        let mut rng = TestRng::new(0xFA57_0001);
        let far = far_sites(&mut rng, scaled(150, 60));
        let sets = vec![whole_contigs(), far];
        let mut deep_restarts = 0;
        let depths: &[usize] = if cfg!(debug_assertions) {
            &[1, 5, usize::MAX]
        } else {
            &[1, 5, 50, 8000, usize::MAX]
        };
        for &d in depths {
            for (api, rset) in [(MApi::Windows, 0), (MApi::WindowsFold, 0), (MApi::Sites, 1)] {
                for (chunk, halo, rot) in [(256u64, 0usize, 0usize), (64 * 1024, 500, 1)] {
                    // Debug builds: the second variant (other chunk size, halo and index
                    // flavours) on sites only; whole-contig window runs are slow there.
                    if cfg!(debug_assertions) && !api.sites() && chunk != 256 {
                        continue;
                    }
                    let mut cfg = MCfg::base(d, api);
                    cfg.rset = rset;
                    cfg.chunk = chunk;
                    cfg.halo = if api.sites() { 0 } else { halo };
                    cfg.rot = rot;
                    cfg.threads = 3;
                    let run = run_and_check(&fix, &sets, &cfg);
                    assert_eq!(run.restarts[0], 0, "30x short sample restarted: {cfg:?}");
                    assert_eq!(run.restarts[3], 0, "20x short sample restarted: {cfg:?}");
                    if d == usize::MAX || api.sites() {
                        assert_eq!(
                            run.restarts,
                            vec![0; N],
                            "unlimited depth or sites restarted: {cfg:?}"
                        );
                    }
                    deep_restarts += run.restarts[1] + run.restarts[2];
                }
            }
        }
        assert!(deep_restarts > 0, "the deep / long samples never restarted");
    }

    /// One task with several targets, the deep sample covered by long reads that start before the
    /// leaves of the middle targets: no sample restarts (every target is a fetch of its own whose
    /// stream holds all of its reads) and every column is emitted exactly once, in target order.
    /// The planner keeps a site task within one index leaf, so the multi-leaf task is built by
    /// hand (the planned tasks joined) and run directly through the multi site runner.
    #[test]
    fn one_multi_site_task_with_a_deep_sample_is_exact_without_restarts() {
        let fix = fix();
        let sites = vec![
            site(0, 10_500),
            site(0, 17_000),
            Spec::new(0, 17_050, 17_060),
            site(0, 25_000),
            Spec::new(0, 40_000, 40_010),
            site(0, 66_040),
            site(0, 66_100),
        ];
        let sets = vec![sites.clone()];
        for rot in 0..3 {
            for d in [1usize, 5, 50] {
                let mut cfg = MCfg::base(d, MApi::Sites);
                cfg.chunk = 1 << 40;
                cfg.merge_gap = Some(1 << 40);
                cfg.threads = 2;
                cfg.rot = rot;
                let run = run_and_check(&fix, &sets, &cfg);
                assert_eq!(run.restarts, vec![0; N], "{cfg:?}");

                // One task with all targets, built by hand: the middle targets are in the middle
                // of it, and it spans several 16 kb index leaves.
                let progress: Vec<Arc<Progress>> = (0..N).map(|_| Progress::new()).collect();
                let multi = build_multi(&fix, &cfg, &progress, None).unwrap();
                let regions: Vec<Region> = sites.iter().map(Spec::region).collect();
                let planned = multi
                    .plan_sites_in_order(&regions, !cfg.skip_empty)
                    .unwrap();
                let task = MultiSiteTask::join_for_test(planned);
                assert_eq!(task.targets.len(), sites.len(), "{cfg:?}");
                let leaf = |p: usize| (p - 1) >> 14;
                let first = task.targets.first().unwrap();
                let last = task.targets.last().unwrap();
                assert!(
                    leaf(last.end) > leaf(first.start),
                    "the task must span several leaves: {cfg:?}"
                );

                let cols = multi
                    .run_one_site_task_for_test(
                        &task,
                        cfg.pileup_config(),
                        Vec::new,
                        |acc: &mut Vec<MCol>, col| {
                            acc.push(mcol_of(&col));
                            Ok(())
                        },
                    )
                    .unwrap();
                let restarts: Vec<u64> = progress.iter().map(|p| p.pileup_restarts()).collect();
                assert_eq!(restarts, vec![0; N], "{cfg:?}");

                let per: Vec<Vec<SCol>> = fix
                    .samples
                    .iter()
                    .enumerate()
                    .map(|(i, s)| {
                        s.expected_fetches(cfg.filters[i], cfg.max_depth, cfg.min_bq, &sites)
                    })
                    .collect();
                let exp = combine(&per, &sites, cfg.skip_empty);
                check(cols.clone(), &exp, MApi::Sites.ordered(), &|| {
                    format!("hand-built task, config {cfg:?}\nregions {sites:?}")
                });

                let first_middle_col = cols
                    .iter()
                    .position(|c| c.pos >= 17_000)
                    .expect("columns at the middle target");
                assert!(first_middle_col > 0, "columns before the middle: {cfg:?}");
            }
        }
    }

    /// `max_depth` windows planned for several readers split at `leaf start + 1024` of the
    /// coarsest leaf; `plan_windows_in_order` keeps splitting on the leaf start.
    #[test]
    fn multi_pileup_windows_split_at_leaf_plus_1024_public_plan_unchanged() {
        let fix = fix();
        let mut cfg = MCfg::base(8000, MApi::Windows);
        cfg.chunk = 256;
        let progress: Vec<Arc<Progress>> = (0..N).map(|_| Progress::new()).collect();
        let multi = build_multi(&fix, &cfg, &progress, None).unwrap();
        // Every reader (BAI or CSI) has a 2^14 leaf except the CSI12 one: the coarsest leaf rules.
        let leaf = 1usize << 14;
        let regions: Vec<Region> = whole_contigs().iter().map(Spec::region).collect();
        let plain = multi.plan_windows_in_order(Some(&regions)).unwrap();
        let parts = multi
            .par_pileup_windows(
                Some(&regions),
                cfg.pileup_config(),
                || None,
                |acc: &mut Option<(usize, usize)>, task, _col| {
                    *acc = Some(task.emit_range());
                    Ok(())
                },
            )
            .unwrap();
        assert_eq!(parts.len(), plain.len(), "same number of windows");
        let mut internal = 0;
        for (p, got) in plain.iter().zip(&parts) {
            let (ps, pe) = p.emit_range();
            if ps > 1 {
                assert_eq!((ps - 1) % leaf, 0, "public plan splits on leaf starts");
            }
            let Some((qs, qe)) = *got else { continue };
            if ps > 1 {
                assert_eq!((qs - 1) % leaf, 1024, "pileup plan splits at leaf + 1024");
                assert_eq!(qs - ps, 1024);
                internal += 1;
            } else {
                assert_eq!(qs, 1);
            }
            assert!(qe == pe || qe - pe == 1024, "{pe} -> {qe}");
        }
        assert!(internal >= 2, "{internal} internal splits");
    }

    /// A cancelled call returns promptly with a prefix, also while samples restart; a pre-cancelled
    /// reader does no work.
    #[test]
    fn multi_restarts_honour_cancellation() {
        let fix = fix();
        let mut cfg = MCfg::base(5, MApi::Windows);
        cfg.threads = 2;
        let progress: Vec<Arc<Progress>> = (0..N).map(|_| Progress::new()).collect();
        let token = CancelToken::new();
        let multi = build_multi(&fix, &cfg, &progress, Some(&token)).unwrap();
        let rsets = window_rsets();
        let regions: Vec<Region> = rsets[1].iter().map(Spec::region).collect();
        let seen = AtomicUsize::new(0);
        let parts = multi
            .par_pileup_windows(
                Some(&regions),
                cfg.pileup_config(),
                Vec::new,
                |acc: &mut Vec<u32>, _t, col| {
                    if seen.fetch_add(1, Ordering::Relaxed) == 0 {
                        token.cancel();
                    }
                    acc.push(col.pos() as u32);
                    Ok(())
                },
            )
            .unwrap();
        assert!(token.is_cancelled());
        let per: Vec<_> = fix
            .samples
            .iter()
            .enumerate()
            .map(|(i, s)| s.expected_fetches(cfg.filters[i], 5, 0, &rsets[1]))
            .collect();
        let full = combine(&per, &rsets[1], true).len();
        let got: usize = parts.iter().map(Vec::len).sum();
        assert!(
            got < full,
            "cancelled run must be partial ({got} of {full})"
        );
        let before: Vec<u64> = progress.iter().map(|p| p.pileup_restarts()).collect();
        let again = multi
            .par_pileup_windows(
                Some(&regions),
                cfg.pileup_config(),
                Vec::new,
                |acc: &mut Vec<u32>, _t, col| {
                    acc.push(col.pos() as u32);
                    Ok(())
                },
            )
            .unwrap();
        assert!(again.is_empty());
        let after: Vec<u64> = progress.iter().map(|p| p.pileup_restarts()).collect();
        assert_eq!(before, after);
        // A failing callback surfaces as the error (no hang in the restart loop).
        token.reset();
        let err = multi
            .par_pileup_windows(
                Some(&regions),
                cfg.pileup_config(),
                Vec::new,
                |_acc: &mut Vec<u32>, _t, _col| Err(io::Error::other("boom")),
            )
            .unwrap_err();
        assert_eq!(err.to_string(), "boom");
    }

    /// Worker-local sample state (admission, restarted streams) must not leak between tasks: many
    /// small tasks on few threads with finite depths, back to back on one reader.
    #[test]
    fn sample_state_does_not_leak_between_tasks() {
        let fix = fix();
        let rsets = window_rsets();
        let mut rng = TestRng::new(matrix_seed() ^ 0x1EA4);
        for _ in 0..scaled(12, 4) {
            let mut cfg = random_cfg(&mut rng, &[MApi::Windows, MApi::WindowsFold], rsets.len());
            if cfg.skip_empty {
                cfg.rset = 1 + cfg.rset % (rsets.len() - 1);
            }
            cfg.threads = 1;
            cfg.chunk = 256;
            cfg.max_win = Some(997);
            run_and_check(&fix, &rsets, &cfg);
        }
    }
}

/// Cycle 7, batch A: writer sealing on panic, cancel/reset races, bounded spill allocation,
/// index ranges past a truncated file, bounded pull-iterator slabs.
mod cycle7_batch_a {
    use super::*;
    use crate::{
        ordered::run_ordered_bounded_checked,
        writer::{BGZF_EOF, compress_bgzf_block, parse_compression_level},
    };
    use std::{
        io::Read,
        panic::{AssertUnwindSafe, catch_unwind},
        sync::Mutex,
        time::Duration,
    };

    /// Runs `f` on its own thread and fails (instead of hanging the suite) if it takes too long.
    fn watchdog<R: Send + 'static>(label: &str, f: impl FnOnce() -> R + Send + 'static) -> R {
        let (tx, rx) = std::sync::mpsc::channel();
        std::thread::spawn(move || {
            let _ = tx.send(catch_unwind(AssertUnwindSafe(f)));
        });
        match rx.recv_timeout(Duration::from_secs(60)) {
            Ok(Ok(v)) => v,
            Ok(Err(p)) => std::panic::resume_unwind(p),
            Err(_) => panic!("{label}: no completion within 60s (hang)"),
        }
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

    fn fresh_writer(
        reader: &ParallelReader,
    ) -> io::Result<(ParallelWriter<SharedSink>, SharedSink)> {
        let sink = SharedSink::default();
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .threads(2)
            .batch_blocks(2)
            .build(sink.clone())?;
        pw.write_header(reader.header())?;
        Ok((pw, sink))
    }

    fn inflate_all(bytes: &[u8]) -> io::Result<Vec<u8>> {
        let mut out = Vec::new();
        bgzf::io::Reader::new(Cursor::new(bytes)).read_to_end(&mut out)?;
        Ok(out)
    }

    /// Re-blocks `data` into BGZF blocks of at most `chunk` uncompressed bytes, plus an EOF block.
    fn bgzf_blocks(data: &[u8], chunk: usize) -> Vec<u8> {
        let mut comp = libdeflater::Compressor::new(parse_compression_level(1).unwrap());
        let mut out = Vec::new();
        let mut blk = Vec::new();
        for c in data.chunks(chunk) {
            let n = compress_bgzf_block(&mut comp, c, &mut blk).unwrap();
            out.extend_from_slice(&blk[..n]);
        }
        out.extend_from_slice(&BGZF_EOF);
        out
    }

    /// `(start, end)` byte span of every BGZF block in `bytes`.
    fn block_spans(bytes: &[u8]) -> Vec<(usize, usize)> {
        let mut v = Vec::new();
        let mut off = 0;
        while off < bytes.len() {
            let bsize = u16::from_le_bytes([bytes[off + 16], bytes[off + 17]]) as usize + 1;
            v.push((off, off + bsize));
            off += bsize;
        }
        v
    }

    /// One contig, `n` incompressible-ish records of `read_len` bases.
    fn random_fixture(n: usize, read_len: usize, seed: u64) -> (sam::Header, Vec<RecordBuf>) {
        let header = sam::Header::builder()
            .add_reference_sequence(
                "chr1",
                Map::<ReferenceSequence>::new(NonZero::new(200_000_000).unwrap()),
            )
            .build();
        let mut rng = TestRng::new(seed);
        let records = (0..n)
            .map(|i| {
                let seq: Vec<u8> = (0..read_len).map(|_| b"ACGT"[rng.gen_range(4)]).collect();
                let qual: Vec<u8> = (0..read_len)
                    .map(|_| (rng.gen_range(40) + 2) as u8)
                    .collect();
                RecordBuf::builder()
                    .set_name(format!("rnd_{i:06}"))
                    .set_flags(Flags::empty())
                    .set_reference_sequence_id(0)
                    .set_alignment_start(Position::try_from(i * 50 + 1).unwrap())
                    .set_mapping_quality(MappingQuality::new(60).unwrap())
                    .set_cigar([Op::new(Kind::Match, read_len)].into_iter().collect())
                    .set_sequence(Sequence::from(seq))
                    .set_quality_scores(QualityScores::from(qual))
                    .build()
            })
            .collect();
        (header, records)
    }

    fn stock_raw(path: &Path) -> io::Result<Vec<Vec<u8>>> {
        let mut reader = File::open(path).map(noodles_bam::io::Reader::new)?;
        let header = reader.read_header()?;
        let mut out = Vec::new();
        let mut rec = Record::default();
        while reader.read_record(&mut rec)? != 0 {
            out.push(RawRecord::from_alignment_record(&header, &rec)?.into_vec());
        }
        Ok(out)
    }

    // ----- A1: a panicking predicate must not leave a BAM that looks complete ---------------

    /// Runs one writer API with a predicate that panics; the caller catches the panic and keeps
    /// the writer. Returns `(panic reached the caller, try_finish failed, output ends with EOF)`.
    fn run_panicking_writer_call(bam: PathBuf, threads: usize, query: bool) -> (bool, bool, bool) {
        let reader = ParallelReader::builder(&bam)
            .threads(threads)
            .plan_config(PlanConfig::default().with_target_chunk_bytes(1))
            .build()
            .unwrap();
        let regions: Vec<Region> = vec![
            "chr1:1-200000".parse().unwrap(),
            "chr2:1-150000".parse().unwrap(),
        ];
        let (mut pw, sink) = fresh_writer(&reader).unwrap();
        let seen = AtomicUsize::new(0);
        let pred = |_: noodles_bam::RecordRef<'_>| {
            if seen.fetch_add(1, Ordering::SeqCst) == 300 {
                panic!("injected predicate panic");
            }
            Ok(true)
        };
        let res = catch_unwind(AssertUnwindSafe(|| {
            if query {
                reader.par_query_to_writer(&regions, &mut pw, pred)
            } else {
                reader.par_filter_to_writer(&mut pw, pred)
            }
        }));
        let finish_failed = pw.try_finish().is_err();
        drop(pw);
        (
            res.is_err(),
            finish_failed,
            sink.bytes().ends_with(&BGZF_EOF),
        )
    }

    #[test]
    fn a1_panicking_predicate_never_seals_truncated_output() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
        for threads in [1usize, 3] {
            for query in [false, true] {
                let ctx = format!("threads={threads} query={query}");
                let bam = fix.bam_path.clone();
                let (panicked, finish_failed, sealed) =
                    watchdog(&ctx, move || run_panicking_writer_call(bam, threads, query));
                assert!(panicked, "{ctx}: the predicate panic must reach the caller");
                assert!(
                    finish_failed,
                    "{ctx}: try_finish must fail after a panicked call"
                );
                assert!(!sealed, "{ctx}: truncated output sealed with an EOF marker");
            }
        }
        Ok(())
    }

    #[test]
    fn a1_writer_dropped_while_unwinding_is_not_sealed() {
        let sink = SharedSink::default();
        let s = sink.clone();
        let res = catch_unwind(AssertUnwindSafe(move || {
            let mut pw = ParallelWriter::builder()
                .compression_level(1)
                .threads(1)
                .build(s)
                .unwrap();
            pw.write_header(&make_coord_sorted_header()).unwrap();
            pw.flush().unwrap();
            panic!("user panic while holding the writer");
        }));
        assert!(res.is_err());
        assert!(
            !sink.bytes().ends_with(&BGZF_EOF),
            "a writer dropped by an unwinding panic must not be sealed"
        );

        // Control: a normal drop still seals the stream.
        let sink = SharedSink::default();
        let mut pw = ParallelWriter::builder()
            .compression_level(1)
            .threads(1)
            .build(sink.clone())
            .unwrap();
        pw.write_header(&make_coord_sorted_header()).unwrap();
        drop(pw);
        assert!(sink.bytes().ends_with(&BGZF_EOF));
    }

    // ----- A2: cancel + reset mid-run ----------------------------------------------------

    /// A cancellation that is gone again by the next poll must neither hang the caller (waiting
    /// for a task a job skipped) nor let the run continue with a hole.
    #[test]
    fn a2_ordered_executor_latches_cancellation_reset_before_recheck() {
        watchdog("a2 executor", || {
            for threads in [1usize, 2, 3] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(threads)
                    .build()
                    .unwrap();
                let tasks: Vec<usize> = (0..32).collect();
                let polls = AtomicUsize::new(0);
                let call_cancel = CancelToken::new();
                let mut got = Vec::new();
                let completed = run_ordered_bounded_checked(
                    Some(&pool),
                    &tasks,
                    4,
                    &call_cancel,
                    // True exactly once, on the first poll made by a producer job.
                    || polls.fetch_add(1, Ordering::SeqCst) == 1,
                    || Ok(()),
                    |_, &t| Ok(t),
                    |idx, v| {
                        got.push((idx, v));
                        Ok(())
                    },
                )
                .unwrap();
                assert!(
                    !completed,
                    "threads={threads}: cancelled run reported complete"
                );
                assert!(got.len() < tasks.len());
                for (i, &(idx, v)) in got.iter().enumerate() {
                    assert_eq!((idx, v), (i, i), "threads={threads}: not a gap-free prefix");
                }
            }
        });
    }

    /// A chunk cut short by a cancellation that is reset before the executor looks again must not
    /// be delivered as a complete chunk.
    #[test]
    fn a2_chunk_cut_short_by_cancel_then_reset_is_never_delivered() -> io::Result<()> {
        let (header, records) = random_fixture(6000, 200, 11);
        let fix = TempBamFixture::create(&header, &records, false)?;
        let path = fix.bam_path.clone();
        watchdog("a2 chunks", move || -> io::Result<()> {
            let token = CancelToken::new();
            let cfg = PlanConfig::default().with_target_chunk_bytes(150 * 1024);
            let reader = ParallelReader::builder(&path)
                .allow_unindexed(true)
                .threads(3)
                .plan_config(cfg)
                .cancel_token(token.clone())
                .build()?;
            let run = |trigger: Option<usize>| -> io::Result<Vec<Vec<Vec<u8>>>> {
                token.reset();
                let mut delivered = Vec::new();
                reader.par_chunks_ordered(
                    8,
                    || (),
                    |_, cs| {
                        let mut recs = Vec::new();
                        let mut cut = false;
                        let idx = cs.chunk().chunk_index;
                        cs.for_each_raw_record(|raw, _| {
                            if Some(idx) == trigger && recs.is_empty() {
                                // The stream sees this at the end of its current block.
                                token.cancel();
                                cut = true;
                            }
                            recs.push(raw.to_vec());
                            Ok(())
                        })?;
                        if cut {
                            // The cancellation is gone before the executor looks at the result.
                            token.reset();
                        }
                        Ok(recs)
                    },
                    |_, recs| {
                        delivered.push(recs);
                        Ok(())
                    },
                )?;
                Ok(delivered)
            };
            let full = run(None)?;
            assert!(full.len() >= 3, "fixture must plan several chunks");
            assert_eq!(full.concat().len(), records.len());
            let cut = run(Some(1))?;
            assert!(cut.len() < full.len(), "the cancellation had no effect");
            for (i, chunk) in cut.iter().enumerate() {
                assert!(
                    chunk == &full[i],
                    "chunk {i} was delivered incomplete or out of order"
                );
            }
            Ok(())
        })
    }

    // ----- A3: a corrupt block_size must not force a huge allocation ----------------------

    #[test]
    fn a3_corrupt_block_size_does_not_preallocate_the_claimed_record() -> io::Result<()> {
        let (header, records) = random_fixture(20, 100, 7);
        let fix = TempBamFixture::create(&header, &records, false)?;
        let mut data = inflate_all(&fs::read(&fix.bam_path)?)?;
        // A record claiming ~512 MiB whose first bytes sit in one block and continue in the next.
        data.extend_from_slice(&0x1FFF_FFFFu32.to_le_bytes());
        data.extend_from_slice(&[0u8; 1000]);
        let bytes = bgzf_blocks(&data, 700);
        let file_len = bytes.len() as u64;
        fs::write(&fix.bam_path, &bytes)?;

        let reader = ParallelReader::builder(&fix.bam_path)
            .allow_unindexed(true)
            .threads(1)
            .build()?;
        let mut stream = reader.make_worker_stream(None)?;
        let end = bgzf::VirtualPosition::new(file_len, 0).unwrap();
        let mut seen = 0usize;
        let err = stream
            .stream_range(reader.header_end(), end, |_| {
                seen += 1;
                Ok(())
            })
            .expect_err("the bogus record cannot be completed");
        assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "{err}");
        assert_eq!(seen, records.len());
        assert!(
            stream.spill_capacity() <= 1 << 20,
            "spill buffer grew to {} bytes for a ~1 KB file",
            stream.spill_capacity()
        );
        Ok(())
    }

    // ----- A4: index ranges past the end of a truncated file are errors -------------------

    #[test]
    fn a4_query_past_truncation_with_original_index_is_unexpected_eof() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
        let pristine = fs::read(&fix.bam_path)?;
        let spans = block_spans(&pristine);
        assert!(spans.len() >= 6, "fixture needs several BGZF blocks");
        let region_a: Region = "chr1:1-2000".parse().unwrap();
        let region_late: Region = "chr2:60000-88000".parse().unwrap();
        let region_mid: Region = "chr2:1-88000".parse().unwrap();

        let count = |reader: &ParallelReader, region: &Region| -> io::Result<usize> {
            let n = AtomicUsize::new(0);
            reader.par_query(region, |_| {
                n.fetch_add(1, Ordering::Relaxed);
                Ok(())
            })?;
            Ok(n.into_inner())
        };
        let full = ParallelReader::builder(&fix.bam_path).threads(2).build()?;
        let want_a = count(&full, &region_a)?;
        assert!(want_a > 0);

        // Truncated at a block boundary; the .bai is the original.
        // Cut where the late chr2 chunks begin: they start or end beyond the truncated file.
        let cut = spans[4].0;
        fs::write(&fix.bam_path, &pristine[..cut])?;
        for threads in [1usize, 3] {
            let reader = ParallelReader::builder(&fix.bam_path)
                .threads(threads)
                .build()?;
            assert_eq!(count(&reader, &region_a)?, want_a, "region before the cut");
            for region in [&region_late, &region_mid] {
                let err = count(&reader, region).expect_err("range past the end of the file");
                assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof, "{region}: {err}");
            }
        }

        // A file merely lacking the BGZF EOF marker is fine (htslib only warns): index ranges that
        // end exactly at the end of the file, and whole-file scans, stay valid.
        fs::write(&fix.bam_path, &pristine[..pristine.len() - BGZF_EOF.len()])?;
        let reader = ParallelReader::builder(&fix.bam_path).threads(2).build()?;
        assert_eq!(count(&reader, &region_a)?, want_a);
        assert_eq!(count(&reader, &region_mid)?, count(&full, &region_mid)?);
        let total = AtomicUsize::new(0);
        reader.par_for_each_record(|_| {
            total.fetch_add(1, Ordering::Relaxed);
            Ok(())
        })?;
        assert_eq!(total.into_inner(), make_synthetic_records(false).len());
        Ok(())
    }

    // ----- A6: pull iterators keep their slabs small on unindexed files ---------------------

    /// Pulls every record of `path` (unindexed) with the given piece size; returns the records and
    /// the largest slab (uncompressed bytes of one job).
    fn pull_with_piece(
        reader: &ParallelReader,
        piece: Option<u64>,
    ) -> io::Result<(Vec<Vec<u8>>, usize)> {
        let mut it = reader.raw_records()?;
        if let Some(p) = piece {
            it.set_piece_bytes(p);
        }
        let mut out = Vec::new();
        for rec in it.by_ref() {
            out.push(rec?.into_vec());
        }
        Ok((out, it.max_slab_len()))
    }

    #[test]
    fn a6_pull_iterator_splits_oversized_unindexed_chunks_lazily() -> io::Result<()> {
        // Thousands of small blocks: the planner's 512-chunk cap makes every planned chunk several
        // KiB, far above the 600-byte test piece size.
        let n = if cfg!(debug_assertions) {
            8_000
        } else {
            20_000
        };
        let (header, records) = random_fixture(n, 200, 5);
        let fix = TempBamFixture::create(&header, &records, false)?;
        let data = inflate_all(&fs::read(&fix.bam_path)?)?;
        let bytes = bgzf_blocks(&data, 400);
        fs::write(&fix.bam_path, &bytes)?;
        let want = stock_raw(&fix.bam_path)?;
        assert_eq!(want.len(), records.len());

        for threads in [1usize, 3] {
            let reader = ParallelReader::builder(&fix.bam_path)
                .allow_unindexed(true)
                .threads(threads)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(1))
                .build()?;
            let (unsplit, unsplit_max) = pull_with_piece(&reader, Some(u64::MAX))?;
            let (split, split_max) = pull_with_piece(&reader, Some(600))?;
            assert!(
                unsplit == want,
                "threads={threads}: unsplit run differs from stock"
            );
            assert!(
                split == want,
                "threads={threads}: split run differs from stock"
            );
            // One piece is ~600 compressed bytes plus the block and record alignment of its cut.
            assert!(
                split_max <= 4 * 1024,
                "threads={threads}: largest slab {split_max} B (unsplit: {unsplit_max} B)"
            );
            assert!(
                unsplit_max >= 2 * split_max,
                "threads={threads}: planned chunks are not larger than pieces \
                 ({unsplit_max} vs {split_max})"
            );
        }
        Ok(())
    }

    /// Long reads: records far larger than a piece, cuts must still land on record starts (or be
    /// skipped), whatever the piece size.
    #[test]
    fn a6_pull_iterator_split_long_reads_matches_stock() -> io::Result<()> {
        let n = if cfg!(debug_assertions) { 20 } else { 60 };
        let (header, records) = random_fixture(n, 30_000, 9);
        let fix = TempBamFixture::create(&header, &records, false)?;
        let want = stock_raw(&fix.bam_path)?;
        assert_eq!(want.len(), records.len());
        for piece in [1u64, 1_000, 40_000, 300_000] {
            let reader = ParallelReader::builder(&fix.bam_path)
                .allow_unindexed(true)
                .threads(3)
                .build()?;
            let (got, _) = pull_with_piece(&reader, Some(piece))?;
            assert!(got == want, "piece={piece}: records differ from stock");
        }
        Ok(())
    }

    // ----- A7a ---------------------------------------------------------------------------

    #[test]
    fn a7_par_query_to_writer_empty_regions_honours_cancellation() -> io::Result<()> {
        let header = make_coord_sorted_header();
        let fix = TempBamFixture::create(&header, &make_synthetic_records(false), true)?;
        let token = CancelToken::new();
        let reader = ParallelReader::builder(&fix.bam_path)
            .threads(2)
            .cancel_token(token.clone())
            .build()?;

        let (mut pw, _) = fresh_writer(&reader)?;
        assert_eq!(reader.par_query_to_writer(&[], &mut pw, |_| Ok(true))?, 0);
        pw.try_finish()?;

        token.cancel();
        let (mut pw, sink) = fresh_writer(&reader)?;
        let err = reader
            .par_query_to_writer(&[], &mut pw, |_| Ok(true))
            .expect_err("pre-cancelled empty query");
        assert_eq!(err.kind(), io::ErrorKind::Interrupted);
        assert!(pw.try_finish().is_err());
        drop(pw);
        assert!(!sink.bytes().ends_with(&BGZF_EOF));
        Ok(())
    }
}

mod admission_fetch_start;
mod audit_c8;
mod audit_pileup;
mod bgzf_defaults;
mod csi_loffset;
mod cut_tail;
mod cycle7_batch_b;
mod cycle7_batch_c;
mod cycle8_batch_a;
mod cycle8_bgzf;
mod cycle8_io;
mod cycle8_names;
mod cycle8_open_unindexed;
mod cycle8_par_records;
mod cycle8_query;
mod cycle8_stream_cancel;
mod depth_per_region;
mod malformed_records;
mod multi_sites_plan;
mod ordered_chunk_size;
mod reader_from_bgzf;
mod record_decoder;
mod record_sync;
mod sites_plan;
mod source_reads;
mod stream_defaults;
mod unindexed_jobs;
mod whole_file_plan;
mod writer_defaults;
