//! External public-API contract integration test.

mod common;

use std::{
    io,
    sync::{
        Arc,
        atomic::{AtomicUsize, Ordering},
    },
};

use noodles_bam_par::{
    AuxValueRef, CancelToken, IoMode, MultiBamReader, ParallelReader, ParallelWriter, PileupConfig,
    PlanConfig, PlanStats, Progress, RawRecord, ReadAt, RecordFilter, RecordRefExt, StreamReader,
    discover_associated_index, merge_bgzf_chunks, plan_regions, plan_regions_for_sites,
    plan_whole_file, plan_windows,
};
use noodles_core::Region;

#[test]
fn public_api_end_to_end_contract() -> io::Result<()> {
    let header = common::make_multi_contig_header();
    let records = common::generate_rich_sorted_records(0xA1B2_C3D4, 420);
    let fix = common::ExtFixture::create_bai(&header, &records)?;
    let stock_total = common::stock_read_all_count(&fix.bam_path)?;

    let pool = Arc::new(
        rayon::ThreadPoolBuilder::new()
            .num_threads(2)
            .build()
            .unwrap(),
    );
    let progress = Progress::new();
    let cancel = CancelToken::new();
    let filter = RecordFilter::mapped_primary().min_mapq(10).proper_pair();
    assert_eq!(
        RecordFilter::mapped_primary()
            .min_mapq(10)
            .require_flags(noodles_sam::alignment::record::Flags::PROPERLY_SEGMENTED),
        filter
    );

    let idx = Arc::new(discover_associated_index(&fix.bam_path)?.expect("associated .bai"));
    let reader = ParallelReader::builder(&fix.bam_path)
        .index(Arc::clone(&idx))
        .thread_pool(Arc::clone(&pool))
        .io_mode(IoMode::Pread)
        .filter(filter)
        .plan_config(
            PlanConfig::default()
                .with_target_chunk_bytes(16 * 1024)
                .with_merge_gap_bytes(4 * 1024)
                .with_halo_bp(5)
                .with_max_window_bp(50_000)
                .with_max_targets_per_task(32),
        )
        .pileup_config(PileupConfig::default().with_min_base_quality(10))
        .progress(progress.clone())
        .cancel_token(cancel.clone())
        .build()?;

    // Whole-file APIs + RecordRefExt aux helpers.
    let fold_sum: usize = reader
        .par_fold_records(
            || 0usize,
            |acc, rec| {
                let _ = rec.alignment_end_fast().transpose()?;
                let _ = rec.matches_filter(filter);
                if let Some(AuxValueRef::Int(_)) = rec.aux_raw(*b"NM")? {
                    let _ = rec.aux_int(*b"NM")?;
                    let _ = rec.aux_str(*b"RG")?;
                    let _ = rec.aux_float(*b"XF")?;
                }
                *acc += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    let reduced = reader.par_reduce_records(
        || 0usize,
        |acc, _| {
            *acc += 1;
            Ok(())
        },
        |a, b| a + b,
    )?;
    assert_eq!(fold_sum, reduced);

    let mapped_names = reader.par_filter_map_records(|rec| {
        Ok(rec
            .name()
            .map(|n| std::str::from_utf8(n.as_ref()).unwrap_or("").to_string()))
    })?;
    assert_eq!(mapped_names.len(), fold_sum);

    // Bounded ordered chunk streaming + plan inspection helpers.
    let mut ordered_chunks = 0usize;
    reader.par_chunks_ordered(
        4,
        || (),
        |_, cs| {
            let mut n = 0usize;
            cs.for_each_raw_record(|raw, _| {
                let rr = RawRecord::from_raw_bytes(raw)?;
                let _ = rr.as_record_ref();
                n += 1;
                Ok(())
            })?;
            Ok(n)
        },
        |_, n| {
            ordered_chunks += n;
            Ok(())
        },
    )?;
    assert_eq!(ordered_chunks, fold_sum);

    // Region, depth, pileup, site-jumping pileup, unmapped, and planning introspection.
    let reg: Region = "chr1:1-160000".parse().unwrap();
    let sites: Vec<Region> = (0..8)
        .map(|k| {
            format!("chr1:{}-{}", 540 + k * 18_000, 540 + k * 18_000)
                .parse()
                .unwrap()
        })
        .collect();

    let reg_hits = AtomicUsize::new(0);
    reader.par_query(&reg, |_| {
        reg_hits.fetch_add(1, Ordering::Relaxed);
        Ok(())
    })?;
    let reg_fold: usize = reader
        .par_query_fold(
            &reg,
            || 0usize,
            |acc, _| {
                *acc += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(reg_hits.load(Ordering::Relaxed), reg_fold);

    let depths = reader.par_depth(&reg)?;
    assert_eq!(depths.len(), 160_000);
    let win_depth_sum: u64 = reader
        .par_depth_windows(Some(std::slice::from_ref(&reg)), |_, sl| {
            Ok(sl.iter().map(|&d| u64::from(d)).sum::<u64>())
        })?
        .into_iter()
        .sum();
    assert_eq!(
        win_depth_sum,
        depths.iter().map(|&d| u64::from(d)).sum::<u64>()
    );

    let site_cols: usize = reader
        .par_pileup_sites(&sites, reader.pileup_config(), Vec::new, |v, col| {
            let mut seq_bytes = Vec::new();
            let mut seq_string = String::new();
            for seg in col.segments() {
                let raw_b = seg.raw_bytes();
                let owned_raw = seg.to_raw_record();
                let rec = seg.record();
                assert_eq!(raw_b, owned_raw.as_bytes());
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
                assert_eq!(
                    owned_raw.alignment_end_fast().transpose()?,
                    rec.alignment_end_fast().transpose()?
                );
                seg.decode_sequence_into(&mut seq_bytes);
                seg.decode_sequence_string_into(&mut seq_string);
                assert_eq!(seq_bytes, seq_string.as_bytes());
                let rec_name: &[u8] = rec.name().unwrap().as_ref();
                assert_eq!(seg.raw_name_bytes(), rec_name);
                assert_eq!(seg.quality_scores_bytes().len(), seq_bytes.len());
            }
            v.push((col.pos(), col.aligned_depth()));
            Ok(())
        })?
        .into_iter()
        .flatten()
        .count();
    let win_site_cols: usize = reader
        .pileup_regions(&sites)
        .config(reader.pileup_config())
        .map(|col| Ok((col.pos(), col.aligned_depth())))?
        .len();
    assert_eq!(site_cols, win_site_cols);

    let fold_site_cols: usize = reader
        .par_pileup_sites_fold(
            &sites,
            reader.pileup_config(),
            || 0usize,
            |cnt, _| {
                *cnt += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(fold_site_cols, site_cols);

    let fold_win_cols: usize = reader
        .par_pileup_windows_fold(
            Some(&sites),
            reader.pileup_config(),
            || 0usize,
            |cnt, _, _| {
                *cnt += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(fold_win_cols, win_site_cols);

    let fetch_reg_hits: usize = reader
        .par_fetch_regions(&sites, |_, rs| {
            let mut n = 0usize;
            rs.for_each_record(|_, _| {
                n += 1;
                Ok(())
            })?;
            Ok(n)
        })?
        .into_iter()
        .sum();
    let fetch_fold_hits: usize = reader
        .par_fetch_regions_fold(
            &sites,
            || 0usize,
            |n, _, rs| {
                rs.for_each_record(|_, _| {
                    *n += 1;
                    Ok(())
                })
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(fetch_fold_hits, fetch_reg_hits);

    let rtasks = reader.plan_regions(&sites)?;
    let stasks = reader.plan_sites(&sites)?;
    let wtasks = reader.plan_windows(Some(std::slice::from_ref(&reg)))?;
    assert_eq!(
        PlanStats::from_region_tasks(&rtasks).target_count,
        sites.len()
    );
    assert!(PlanStats::from_region_tasks(&stasks).max_targets_per_task <= 32);
    assert!(PlanStats::from_window_tasks(&wtasks).task_count > 0);

    // Direct standalone planner functions & chunk merging.
    let direct_r = plan_regions(
        reader.header(),
        reader.index().unwrap(),
        &sites,
        PlanConfig::default(),
    )?;
    let direct_s = plan_regions_for_sites(
        reader.header(),
        reader.index().unwrap(),
        &sites,
        PlanConfig::default(),
    )?;
    let direct_w = plan_windows(
        reader.header(),
        reader.index().unwrap(),
        Some(&sites),
        PlanConfig::default(),
    )?;
    let file_len = std::fs::metadata(&fix.bam_path)?.len();
    let direct_chunks = plan_whole_file(
        reader.header_end(),
        file_len,
        reader.index().unwrap(),
        PlanConfig::default(),
    );
    assert!(
        !direct_r.is_empty()
            && !direct_s.is_empty()
            && !direct_w.is_empty()
            && !direct_chunks.is_empty()
    );
    let _ = merge_bgzf_chunks(direct_r[0].bgzf_chunks.clone(), 0);

    // Ordered windowed streaming.
    let mut ord_wins = 0usize;
    reader.par_windows_ordered(
        Some(std::slice::from_ref(&reg)),
        4,
        || (),
        |_, _, ws| {
            let mut n = 0usize;
            ws.for_each_record(|_| {
                n += 1;
                Ok(())
            })?;
            Ok(n)
        },
        |_, n| {
            ord_wins += n;
            Ok(())
        },
    )?;
    assert!(ord_wins >= reg_fold);

    // Progress telemetry & MultiBamReader with Mmap reader.
    let mmap_r = ParallelReader::builder(&fix.bam_path)
        .io_mode(IoMode::Mmap)
        .filter(filter)
        .build()?;
    let multi = MultiBamReader::new(vec![reader, mmap_r])?;
    let multi_cols = multi.par_pileup_windows(
        Some(std::slice::from_ref(&reg)),
        PileupConfig::default().with_min_base_quality(10),
        || 0usize,
        |cnt, _, col| {
            assert_eq!(col.sample(0).aligned_depth(), col.sample(1).aligned_depth());
            *cnt += 1;
            Ok(())
        },
    )?;
    assert!(!multi_cols.is_empty());
    let multi_win_fold_sum: usize = multi
        .par_pileup_windows_fold(
            Some(std::slice::from_ref(&reg)),
            PileupConfig::default().with_min_base_quality(10),
            || 0usize,
            |cnt, _, col| {
                assert_eq!(col.sample(0).aligned_depth(), col.sample(1).aligned_depth());
                *cnt += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(multi_win_fold_sum, multi_cols.iter().sum::<usize>());

    let multi_site_cols: usize = multi
        .par_pileup_sites(
            &sites,
            PileupConfig::default().with_min_base_quality(10),
            || 0usize,
            |cnt, col| {
                assert_eq!(col.sample(0).aligned_depth(), col.sample(1).aligned_depth());
                *cnt += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(multi_site_cols, site_cols);
    let multi_site_fold_sum: usize = multi
        .par_pileup_sites_fold(
            &sites,
            PileupConfig::default().with_min_base_quality(10),
            || 0usize,
            |cnt, col| {
                assert_eq!(col.sample(0).aligned_depth(), col.sample(1).aligned_depth());
                *cnt += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(multi_site_fold_sum, site_cols);

    let unindexed = ParallelReader::from_path_unindexed(&fix.bam_path)?;
    let all_cnt: usize = unindexed
        .par_fold_records(
            || 0usize,
            |acc, _| {
                *acc += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(all_cnt, stock_total);

    let snap = progress.snapshot();
    assert!(snap.comp_bytes_done > 0);
    assert!(snap.uncomp_bytes_inflated > 0);
    assert!(snap.blocks_inflated > 0);
    assert!(snap.records_passed > 0);
    assert!(snap.records_filtered > 0);

    // Core BAM I/O additions: ParallelWriter, par_filter_to_writer, par_query_to_writer,
    // ReadAt, StreamReader, ordered region streaming, pull iterators, and RecordRefExt on bam::Record.
    let raw_bytes = Arc::new(std::fs::read(&fix.bam_path)?);
    let src_reader = ParallelReader::from_source(Arc::clone(&raw_bytes) as Arc<dyn ReadAt>, idx)?;

    let filtered_path = fix.dir.join("filtered_out.bam");
    let mut pw = ParallelWriter::builder()
        .compression_level(1)
        .thread_pool(Arc::clone(&pool))
        .build_from_path(&filtered_path)?;
    pw.write_header(src_reader.header())?;
    let written = src_reader.par_filter_to_writer(&mut pw, |rec| Ok(rec.matches_filter(filter)))?;
    pw.finish()?;
    assert_eq!(written, fold_sum as u64);

    let streamed_count = StreamReader::builder()
        .thread_pool(Arc::clone(&pool))
        .filter(filter)
        .build(std::fs::File::open(&filtered_path)?)?
        .records()
        .collect::<io::Result<Vec<_>>>()?;
    assert_eq!(streamed_count.len(), fold_sum);
    if let Some(first_bam_rec) = streamed_count.first() {
        let mut qbuf = Vec::new();
        first_bam_rec.decode_quality_ascii_into(&mut qbuf);
        let mut sbuf = String::new();
        first_bam_rec.decode_sequence_string_into(&mut sbuf);
        assert_eq!(sbuf.len(), first_bam_rec.sequence().len());
        let _ = first_bam_rec.query_alignment_span_fast()?;
    }

    let subset_buf = Vec::new();
    let mut pw_sub = ParallelWriter::new(subset_buf);
    pw_sub.write_header(src_reader.header())?;
    let sub_kept =
        src_reader.par_query_to_writer(std::slice::from_ref(&reg), &mut pw_sub, |_| Ok(true))?;
    let subset_bytes = pw_sub.finish()?;
    let subset_unindexed =
        ParallelReader::from_source_unindexed(Arc::new(subset_bytes) as Arc<dyn ReadAt>)?;
    let pulled_sub: usize = subset_unindexed.bam_records()?.count();
    assert_eq!(pulled_sub as u64, sub_kept);

    let mut ord_reg_cnt = 0usize;
    src_reader.par_query_ordered(
        &reg,
        4,
        || (),
        |_, _, rs| {
            let mut c = 0usize;
            rs.for_each_record(|_, _| {
                c += 1;
                Ok(())
            })?;
            Ok(c)
        },
        |_, c| {
            ord_reg_cnt += c;
            Ok(())
        },
    )?;
    assert!(ord_reg_cnt >= sub_kept as usize);

    Ok(())
}
