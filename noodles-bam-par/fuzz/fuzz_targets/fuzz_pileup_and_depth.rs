#![no_main]

use std::{fs, io::Cursor, num::NonZero};

use libfuzzer_sys::fuzz_target;
use noodles_bam::{
    Record, bai,
    index::{Format as IndexFormat, Indexer as BamIndexer},
    io::Writer,
};
use noodles_bam_par::{
    IoMode, MultiBamReader, ParallelReader, PileupConfig, PlanConfig, RecordFilter,
};
use noodles_core::{Position, Region};
use noodles_sam::{
    self as sam,
    alignment::{
        Record as _, RecordBuf,
        io::Write as _,
        record::{
            Flags, MappingQuality,
            cigar::{Op, op::Kind},
        },
        record_buf::{QualityScores, Sequence},
    },
    header::record::value::{
        Map,
        map::{
            ReferenceSequence,
            header::{Header as SamHeaderRecord, sort_order::COORDINATE, tag::SORT_ORDER},
        },
    },
};

fn build_header() -> sam::Header {
    sam::Header::builder()
        .set_header(
            Map::<SamHeaderRecord>::builder()
                .insert(SORT_ORDER, COORDINATE)
                .build()
                .unwrap(),
        )
        .add_reference_sequence(
            "chr1",
            Map::<ReferenceSequence>::new(NonZero::new(20_000).unwrap()),
        )
        .build()
}

fn kind_from_byte(b: u8) -> Kind {
    match b % 8 {
        0 => Kind::Match,
        1 => Kind::Insertion,
        2 => Kind::Deletion,
        3 => Kind::Skip,
        4 => Kind::SoftClip,
        5 => Kind::HardClip,
        6 => Kind::SequenceMatch,
        _ => Kind::SequenceMismatch,
    }
}

fuzz_target!(|data: &[u8]| {
    if data.len() < 12 {
        return;
    }

    let io_mode = if (data[0] & 1) == 0 {
        IoMode::Pread
    } else {
        IoMode::Mmap
    };
    let threads = if (data[0] & 2) == 0 { 1 } else { 2 };
    let target_chunk_bytes = 256 + u64::from(data[1]) * 16;
    let q_start = 1usize + (usize::from(data[2]) % 1_000);
    let q_end = q_start + 50 + (usize::from(data[3]) % 1_500);

    let header = build_header();
    let mut records: Vec<(usize, RecordBuf)> = Vec::new();

    for (idx, rec_bytes) in data[4..].chunks_exact(8).take(48).enumerate() {
        let start = 1usize + ((u16::from_le_bytes([rec_bytes[0], rec_bytes[1]]) as usize) % 3_000);
        let n_ops = 1usize + usize::from(rec_bytes[2] % 4);
        let mut ops = Vec::with_capacity(n_ops + 1);
        let mut qlen = 0usize;
        let mut rspan = 0usize;
        for op_i in 0..n_ops {
            let b = rec_bytes[3 + (op_i % 4)];
            let kind = if op_i == 0 {
                // Anchor with a reference- and query-consuming op to keep alignments non-empty.
                Kind::Match
            } else {
                kind_from_byte(b)
            };
            let len = 1usize + usize::from((b >> 3) % 16);
            if start + rspan + len > 19_900 {
                break;
            }
            ops.push(Op::new(kind, len));
            if kind.consumes_read() {
                qlen += len;
            }
            if kind.consumes_reference() {
                rspan += len;
            }
        }
        if ops.is_empty() || qlen == 0 || rspan == 0 {
            continue;
        }
        let flag_bits = u16::from(rec_bytes[7] & 0x03);
        let flags = Flags::from_bits_retain(flag_bits);
        let rec = RecordBuf::builder()
            .set_name(format!("f_{idx:03}"))
            .set_flags(flags)
            .set_reference_sequence_id(0)
            .set_alignment_start(Position::try_from(start).unwrap())
            .set_mapping_quality(MappingQuality::new(30).unwrap())
            .set_cigar(ops.into_iter().collect())
            .set_sequence(Sequence::from(vec![b'A'; qlen]))
            .set_quality_scores(QualityScores::from(vec![30u8; qlen]))
            .build();
        records.push((start, rec));
    }

    records.sort_by_key(|(s, _)| *s);

    let mut writer = Writer::new(Vec::new());
    if writer.write_header(&header).is_err() {
        return;
    }
    for (_, rec) in &records {
        if writer.write_alignment_record(&header, rec).is_err() {
            return;
        }
    }
    let Ok(raw_bam) = writer.into_inner().finish() else {
        return;
    };

    let mut reader = noodles_bam::io::Reader::new(Cursor::new(&raw_bam));
    if reader.read_header().is_err() {
        return;
    }
    let Ok(mut indexer) = BamIndexer::builder().set_format(IndexFormat::Bai).build() else {
        return;
    };
    let mut chunk_start = reader.get_ref().virtual_position();
    let mut rec = Record::default();
    loop {
        match reader.read_record(&mut rec) {
            Ok(0) => break,
            Ok(_) => {
                let chunk_end = reader.get_ref().virtual_position();
                let ctx = match (
                    rec.reference_sequence_id().transpose(),
                    rec.alignment_start().transpose(),
                    rec.alignment_end().transpose(),
                ) {
                    (Ok(Some(id)), Ok(Some(s)), Ok(Some(e))) => {
                        Some((id, s, e, !rec.flags().is_unmapped()))
                    }
                    _ => None,
                };
                if indexer
                    .add_record(
                        ctx,
                        noodles_csi::binning_index::index::reference_sequence::bin::Chunk::new(
                            chunk_start,
                            chunk_end,
                        ),
                    )
                    .is_err()
                {
                    return;
                }
                chunk_start = chunk_end;
            }
            Err(_) => return,
        }
    }
    let noodles_bam::Index::Bai(index) = indexer.build(header.reference_sequences().len()) else {
        return;
    };

    let pid = std::process::id();
    let bam_path = std::env::temp_dir().join(format!("noodles_bam_par_fuzz_pd_{pid}.bam"));
    let bai_path = std::env::temp_dir().join(format!("noodles_bam_par_fuzz_pd_{pid}.bam.bai"));
    if fs::write(&bam_path, &raw_bam).is_err() || bai::fs::write(&bai_path, &index).is_err() {
        return;
    }

    let filter = RecordFilter::mapped_primary();
    let pcfg = PlanConfig::default().with_target_chunk_bytes(target_chunk_bytes);
    let Ok(par) = ParallelReader::builder(&bam_path)
        .io_mode(io_mode)
        .threads(threads)
        .filter(filter)
        .plan_config(pcfg)
        .build()
    else {
        return;
    };

    let region: Region = format!("chr1:{q_start}-{q_end}").parse().unwrap();
    let depths = par.par_depth(&region).unwrap();
    assert_eq!(depths.len(), q_end - q_start + 1);

    let win_depths: Vec<u32> = par
        .par_depth_windows(Some(std::slice::from_ref(&region)), |_, sl| {
            Ok(sl.to_vec())
        })
        .unwrap()
        .into_iter()
        .flatten()
        .collect();
    assert_eq!(depths, win_depths);

    let pileup_cfg = PileupConfig::default()
        .with_min_base_quality(0)
        .with_max_depth(usize::MAX)
        .with_skip_empty(false);
    let cols = par
        .pileup(&region)
        .config(pileup_cfg)
        .map(|col| Ok((col.pos(), col.aligned_depth())))
        .unwrap();
    assert_eq!(cols.len(), depths.len());
    for (pos, d) in &cols {
        assert_eq!(*d, depths[pos - q_start] as usize);
    }

    let step = ((q_end - q_start) / 6).max(1);
    let sites: Vec<Region> = (q_start..=q_end)
        .step_by(step)
        .map(|p| format!("chr1:{p}-{p}").parse().unwrap())
        .collect();
    let single_sites: Vec<(usize, usize)> = par
        .par_pileup_sites(&sites, pileup_cfg, Vec::new, |v, col| {
            v.push((col.pos(), col.aligned_depth()));
            Ok(())
        })
        .unwrap()
        .into_iter()
        .flatten()
        .collect();
    for &(p, d) in &single_sites {
        assert_eq!(d, depths[p - q_start] as usize);
    }

    if let Ok(par2) = ParallelReader::builder(&bam_path)
        .io_mode(IoMode::Pread)
        .threads(threads)
        .filter(filter)
        .plan_config(pcfg)
        .build()
        && let Ok(multi) = MultiBamReader::new(vec![par, par2])
    {
        let multi_sites: Vec<(usize, usize)> = multi
            .par_pileup_sites(&sites, pileup_cfg, Vec::new, |v, col| {
                assert_eq!(col.sample(0).aligned_depth(), col.sample(1).aligned_depth());
                v.push((col.pos(), col.sample(0).aligned_depth()));
                Ok(())
            })
            .unwrap()
            .into_iter()
            .flatten()
            .collect();
        assert_eq!(multi_sites, single_sites);
    }
});
