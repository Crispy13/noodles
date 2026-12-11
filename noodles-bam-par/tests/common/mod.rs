#![allow(dead_code)]

use std::{
    fs::{self, File},
    io::{self, Cursor},
    num::NonZero,
    path::PathBuf,
    sync::atomic::{AtomicUsize, Ordering},
};

use noodles_bam::{
    Record, bai,
    index::{Format as IndexFormat, Indexer as BamIndexer},
    io::Writer,
};
use noodles_csi::{self as csi, binning_index::index::reference_sequence::bin::Chunk};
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

static EXT_TEST_SEQ: AtomicUsize = AtomicUsize::new(0);

pub struct ExtFixture {
    pub dir: PathBuf,
    pub bam_path: PathBuf,
    pub index_path: PathBuf,
}

impl ExtFixture {
    pub fn create_bai(header: &sam::Header, records: &[RecordBuf]) -> io::Result<Self> {
        let id = EXT_TEST_SEQ.fetch_add(1, Ordering::Relaxed);
        let dir =
            std::env::temp_dir().join(format!("noodles_bam_par_ext_{}_{}", std::process::id(), id));
        fs::create_dir_all(&dir)?;
        let bam_path = dir.join("ext.bam");
        let index_path = dir.join("ext.bam.bai");

        let mut writer = Writer::new(Vec::new());
        writer.write_header(header)?;
        for rec in records {
            writer.write_alignment_record(header, rec)?;
        }
        let raw_bam = writer.into_inner().finish()?;
        fs::write(&bam_path, &raw_bam)?;

        let mut reader = noodles_bam::io::Reader::new(Cursor::new(&raw_bam));
        let hdr = reader.read_header()?;
        let mut indexer = BamIndexer::builder()
            .set_format(IndexFormat::Bai)
            .build()
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        let mut chunk_start = reader.get_ref().virtual_position();
        let mut record = Record::default();
        while reader.read_record(&mut record)? != 0 {
            let chunk_end = reader.get_ref().virtual_position();
            let ctx = match (
                record.reference_sequence_id().transpose()?,
                record.alignment_start().transpose()?,
                record.alignment_end().transpose()?,
            ) {
                (Some(id), Some(s), Some(e)) => Some((id, s, e, !record.flags().is_unmapped())),
                _ => None,
            };
            indexer
                .add_record(ctx, Chunk::new(chunk_start, chunk_end))
                .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
            chunk_start = chunk_end;
        }
        let noodles_bam::Index::Bai(index) = indexer.build(hdr.reference_sequences().len()) else {
            return Err(io::Error::other("expected BAI index"));
        };
        bai::fs::write(&index_path, &index)?;
        Ok(Self {
            dir,
            bam_path,
            index_path,
        })
    }

    pub fn create_csi(header: &sam::Header, records: &[RecordBuf]) -> io::Result<Self> {
        let id = EXT_TEST_SEQ.fetch_add(1, Ordering::Relaxed);
        let dir = std::env::temp_dir().join(format!(
            "noodles_bam_par_ext_csi_{}_{}",
            std::process::id(),
            id
        ));
        fs::create_dir_all(&dir)?;
        let bam_path = dir.join("ext.bam");
        let index_path = dir.join("ext.bam.csi");

        let mut writer = Writer::new(Vec::new());
        writer.write_header(header)?;
        for rec in records {
            writer.write_alignment_record(header, rec)?;
        }
        let raw_bam = writer.into_inner().finish()?;
        fs::write(&bam_path, &raw_bam)?;

        let mut reader = noodles_bam::io::Reader::new(Cursor::new(&raw_bam));
        let hdr = reader.read_header()?;
        let mut indexer = BamIndexer::builder()
            .set_format(IndexFormat::Csi)
            .build()
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        let mut chunk_start = reader.get_ref().virtual_position();
        let mut record = Record::default();
        while reader.read_record(&mut record)? != 0 {
            let chunk_end = reader.get_ref().virtual_position();
            let ctx = match (
                record.reference_sequence_id().transpose()?,
                record.alignment_start().transpose()?,
                record.alignment_end().transpose()?,
            ) {
                (Some(id), Some(s), Some(e)) => Some((id, s, e, !record.flags().is_unmapped())),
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
        csi::fs::write(&index_path, &csi_idx)?;
        Ok(Self {
            dir,
            bam_path,
            index_path,
        })
    }
}

impl Drop for ExtFixture {
    fn drop(&mut self) {
        let _ = fs::remove_dir_all(&self.dir);
    }
}

pub struct ExtRng(u64);

impl ExtRng {
    pub fn new(seed: u64) -> Self {
        Self(seed.max(1))
    }

    pub fn next_u64(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }

    pub fn gen_range(&mut self, bound: usize) -> usize {
        (self.next_u64() % (bound as u64)) as usize
    }
}

pub fn make_multi_contig_header() -> sam::Header {
    let mut hdr_map = Map::<SamHeaderRecord>::default();
    hdr_map
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());

    sam::Header::builder()
        .set_header(hdr_map)
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(const { NonZero::new(250_000).unwrap() }),
        )
        .add_reference_sequence(
            "chr2",
            Map::<ReferenceSequence>::new(const { NonZero::new(180_000).unwrap() }),
        )
        .add_reference_sequence(
            "chr3",
            Map::<ReferenceSequence>::new(const { NonZero::new(120_000).unwrap() }),
        )
        .build()
}

pub fn generate_rich_sorted_records(seed: u64, count: usize) -> Vec<RecordBuf> {
    let mut rng = ExtRng::new(seed);
    let bases = *b"ACGT";
    let mut recs = Vec::with_capacity(count + 20);

    for i in 0..count {
        let tid = i % 3;
        let cluster = rng.gen_range(8);
        let pos = 500 + cluster * 18_000 + rng.gen_range(900);
        let len = 80 + rng.gen_range(80);
        let cigar = match i % 5 {
            0 => vec![Op::new(Kind::SoftClip, 4), Op::new(Kind::Match, len - 4)],
            1 => vec![
                Op::new(Kind::Match, 25),
                Op::new(Kind::Insertion, 3),
                Op::new(Kind::Deletion, 2),
                Op::new(Kind::Match, len - 28),
            ],
            2 => vec![
                Op::new(Kind::Match, 30),
                Op::new(Kind::Skip, 15),
                Op::new(Kind::SequenceMatch, len - 35),
                Op::new(Kind::SequenceMismatch, 5),
            ],
            3 => vec![Op::new(Kind::HardClip, 2), Op::new(Kind::Match, len)],
            _ => vec![Op::new(Kind::Match, len)],
        };
        let seq: Vec<u8> = (0..len)
            .map(|j| bases[(j + rng.gen_range(4)) & 3])
            .collect();
        let qual: Vec<u8> = (0..len).map(|j| 8 + ((j + i) % 32) as u8).collect();
        let mut flags = Flags::SEGMENTED | Flags::PROPERLY_SEGMENTED;
        if i % 9 == 0 {
            flags |= Flags::SECONDARY;
        } else if i % 13 == 0 {
            flags |= Flags::DUPLICATE;
        } else if i % 17 == 0 {
            flags.remove(Flags::PROPERLY_SEGMENTED);
        }
        let mut data = Data::default();
        data.insert(Tag::from(*b"NM"), Value::from((i % 5) as i32));
        data.insert(
            Tag::from(*b"RG"),
            Value::from(if i % 2 == 0 { "gA" } else { "gB" }),
        );
        data.insert(
            Tag::from(*b"XF"),
            Value::from(0.25f32 * ((i % 4) as f32 + 1.0)),
        );

        recs.push(
            RecordBuf::builder()
                .set_name(format!("rec_{seed:x}_{i:05}"))
                .set_flags(flags)
                .set_reference_sequence_id(tid)
                .set_alignment_start(noodles_core::Position::try_from(pos).unwrap())
                .set_mapping_quality(MappingQuality::new((15 + (i % 46)) as u8).unwrap())
                .set_template_length(if i % 2 == 0 { 160 } else { -160 })
                .set_cigar(cigar.into_iter().collect())
                .set_sequence(Sequence::from(seq))
                .set_quality_scores(QualityScores::from(qual))
                .set_data(data)
                .build(),
        );
    }

    // Placed and unplaced unmapped records.
    for i in 0..8usize {
        recs.push(
            RecordBuf::builder()
                .set_name(format!("placed_unmap_{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_reference_sequence_id(0)
                .set_alignment_start(noodles_core::Position::try_from(520 + i * 18_000).unwrap())
                .build(),
        );
        recs.push(
            RecordBuf::builder()
                .set_name(format!("tail_unmap_{i}"))
                .set_flags(Flags::UNMAPPED)
                .set_sequence(Sequence::from(b"ACGTACGT".to_vec()))
                .set_quality_scores(QualityScores::from(vec![25u8; 8]))
                .build(),
        );
    }

    recs.sort_by_key(|r| {
        (
            r.reference_sequence_id().unwrap_or(usize::MAX),
            r.alignment_start().map(usize::from).unwrap_or(usize::MAX),
        )
    });
    recs
}

pub fn stock_read_all_count(path: &std::path::Path) -> io::Result<usize> {
    let mut reader = File::open(path).map(noodles_bam::io::Reader::new)?;
    let _ = reader.read_header()?;
    let mut rec = Record::default();
    let mut count = 0usize;
    while reader.read_record(&mut rec)? != 0 {
        count += 1;
    }
    Ok(count)
}

/// The BAM bytes of `header` and `records`, written with stock `noodles-bam`.
pub fn stock_bam_bytes(header: &sam::Header, records: &[RecordBuf]) -> io::Result<Vec<u8>> {
    let mut writer = Writer::new(Vec::new());
    writer.write_header(header)?;
    for rec in records {
        writer.write_alignment_record(header, rec)?;
    }
    writer.into_inner().finish()
}

/// A BAI or CSI of `raw_bam`, built with the indexer of this workspace.
pub fn stock_index_of(raw_bam: &[u8], format: IndexFormat) -> io::Result<noodles_bam::Index> {
    let mut reader = noodles_bam::io::Reader::new(Cursor::new(raw_bam));
    let hdr = reader.read_header()?;
    let mut indexer = BamIndexer::builder()
        .set_format(format)
        .build()
        .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut record = Record::default();
    while reader.read_record(&mut record)? != 0 {
        let chunk_end = reader.get_ref().virtual_position();
        let ctx = match (
            record.reference_sequence_id().transpose()?,
            record.alignment_start().transpose()?,
            record.alignment_end().transpose()?,
        ) {
            (Some(id), Some(s), Some(e)) => Some((id, s, e, !record.flags().is_unmapped())),
            _ => None,
        };
        indexer
            .add_record(ctx, Chunk::new(chunk_start, chunk_end))
            .map_err(|e| io::Error::new(io::ErrorKind::InvalidData, e))?;
        chunk_start = chunk_end;
    }
    Ok(indexer.build(hdr.reference_sequences().len()))
}
