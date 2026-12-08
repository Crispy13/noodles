//! Panic-recovery and concurrent shared-reader stress integration tests.

mod common;

use std::{
    io,
    panic::{AssertUnwindSafe, catch_unwind},
    sync::Arc,
    thread,
};

use noodles_bam_par::{
    IoMode, MultiBamReader, ParallelReader, PileupConfig, PlanConfig, RecordFilter,
};
use noodles_core::Region;

#[test]
fn panic_in_callbacks_does_not_poison_pooled_streams_or_engines() -> io::Result<()> {
    let header = common::make_multi_contig_header();
    let records = common::generate_rich_sorted_records(0xDEAD_1234_BEEF_5678, 600);
    let fix = common::ExtFixture::create_bai(&header, &records)?;
    let pcfg = PlanConfig::default().with_target_chunk_bytes(1024);

    let reader = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(RecordFilter::mapped_primary())
        .plan_config(pcfg)
        .build()?;

    let reg: Region = "chr1:1-150000".parse().unwrap();
    let sites: Vec<Region> = (0..8)
        .flat_map(|cluster| {
            (0..8).map(move |off| {
                let p = 500 + cluster * 18_000 + 300 + off * 40;
                format!("chr1:{p}-{p}").parse().unwrap()
            })
        })
        .collect();

    // Baseline healthy results.
    let expected_fold: usize = reader
        .par_fold_records(
            || 0usize,
            |c, _| {
                *c += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    let expected_sites: usize = reader
        .par_pileup_sites(
            &sites,
            PileupConfig::default(),
            || 0usize,
            |c, _| {
                *c += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert!(expected_fold > 0);
    assert!(expected_sites > 0);

    // Deliberately panic inside every pooled execution entry point.
    let res1 = catch_unwind(AssertUnwindSafe(|| {
        let _ = reader.par_map_chunks(|idx, _| {
            if idx == 0 {
                panic!("intentional panic in par_map_chunks");
            }
            Ok(1usize)
        });
    }));
    assert!(res1.is_err());

    let res2 = catch_unwind(AssertUnwindSafe(|| {
        let _ = reader.par_fetch_regions(&sites, |task, _| {
            if task.task_index == 0 {
                panic!("intentional panic in par_fetch_regions");
            }
            Ok(1usize)
        });
    }));
    assert!(res2.is_err());

    let res3 = catch_unwind(AssertUnwindSafe(|| {
        let _ = reader.par_pileup_sites(
            &sites,
            PileupConfig::default(),
            || 0usize,
            |_, _| {
                panic!("intentional panic in par_pileup_sites");
            },
        );
    }));
    assert!(res3.is_err());

    let res4 = catch_unwind(AssertUnwindSafe(|| {
        let _ = reader.par_pileup_windows(
            Some(std::slice::from_ref(&reg)),
            PileupConfig::default(),
            || 0usize,
            |_, _, _| panic!("intentional panic in par_pileup_windows"),
        );
    }));
    assert!(res4.is_err());

    // Reader and all internal stream/engine pools must remain unpoisoned and exact.
    let after_fold: usize = reader
        .par_fold_records(
            || 0usize,
            |c, _| {
                *c += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    let after_sites: usize = reader
        .par_pileup_sites(
            &sites,
            PileupConfig::default(),
            || 0usize,
            |c, _| {
                *c += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(after_fold, expected_fold);
    assert_eq!(after_sites, expected_sites);

    // Same panic recovery test for `MultiBamReader::par_pileup_windows`.
    let r2 = ParallelReader::builder(&fix.bam_path)
        .threads(4)
        .filter(RecordFilter::mapped_primary())
        .plan_config(pcfg)
        .build()?;
    let multi = MultiBamReader::new(vec![reader, r2])?;
    let expected_multi: usize = multi
        .par_pileup_windows(
            Some(std::slice::from_ref(&reg)),
            PileupConfig::default(),
            || 0usize,
            |c, _, _| {
                *c += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();

    let res_multi = catch_unwind(AssertUnwindSafe(|| {
        let _ = multi.par_pileup_windows(
            Some(std::slice::from_ref(&reg)),
            PileupConfig::default(),
            || 0usize,
            |_, _, _| panic!("intentional panic in MultiBamReader::par_pileup_windows"),
        );
    }));
    assert!(res_multi.is_err());

    let after_multi: usize = multi
        .par_pileup_windows(
            Some(std::slice::from_ref(&reg)),
            PileupConfig::default(),
            || 0usize,
            |c, _, _| {
                *c += 1;
                Ok(())
            },
        )?
        .into_iter()
        .sum();
    assert_eq!(after_multi, expected_multi);

    Ok(())
}

#[test]
fn concurrent_shared_arc_reader_stress_pread_and_mmap() -> io::Result<()> {
    let header = common::make_multi_contig_header();
    let records = common::generate_rich_sorted_records(0xABCD_EF01_2345_6789, 700);
    let fix = common::ExtFixture::create_bai(&header, &records)?;
    let reg: Region = "chr1:1-180000".parse().unwrap();
    let sites: Vec<Region> = (0..24)
        .map(|k| {
            format!(
                "chr1:{}-{}",
                520 + (k % 8) * 18_000 + (k / 8) * 20,
                520 + (k % 8) * 18_000 + (k / 8) * 20
            )
            .parse()
            .unwrap()
        })
        .collect();

    for mode in [IoMode::Pread, IoMode::Mmap] {
        let reader = Arc::new(
            ParallelReader::builder(&fix.bam_path)
                .threads(4)
                .io_mode(mode)
                .filter(RecordFilter::mapped_primary())
                .plan_config(PlanConfig::default().with_target_chunk_bytes(2048))
                .build()?,
        );
        let exp_fold: usize = reader
            .par_fold_records(
                || 0usize,
                |c, _| {
                    *c += 1;
                    Ok(())
                },
            )?
            .into_iter()
            .sum();
        let exp_depths = reader.par_depth(&reg)?;
        let exp_sites: usize = reader
            .par_pileup_sites(
                &sites,
                PileupConfig::default(),
                || 0usize,
                |c, col| {
                    *c += col.aligned_depth();
                    Ok(())
                },
            )?
            .into_iter()
            .sum();

        let mut handles = Vec::new();
        for tid in 0..8usize {
            let r = Arc::clone(&reader);
            let reg_c = reg.clone();
            let sites_c = sites.clone();
            let exp_depths_c = exp_depths.clone();
            handles.push(thread::spawn(move || -> io::Result<()> {
                for rep in 0..4usize {
                    match (tid + rep) % 4 {
                        0 => {
                            let c: usize = r
                                .par_fold_records(
                                    || 0usize,
                                    |a, _| {
                                        *a += 1;
                                        Ok(())
                                    },
                                )?
                                .into_iter()
                                .sum();
                            assert_eq!(c, exp_fold);
                        }
                        1 => {
                            assert_eq!(r.par_depth(&reg_c)?, exp_depths_c);
                        }
                        2 => {
                            let s: usize = r
                                .par_pileup_sites(
                                    &sites_c,
                                    PileupConfig::default(),
                                    || 0usize,
                                    |a, col| {
                                        *a += col.aligned_depth();
                                        Ok(())
                                    },
                                )?
                                .into_iter()
                                .sum();
                            assert_eq!(s, exp_sites);
                        }
                        _ => {
                            let f: usize = r
                                .par_fetch_regions(&sites_c, |_, rs| {
                                    let mut n = 0usize;
                                    rs.for_each_record(|_, _| {
                                        n += 1;
                                        Ok(())
                                    })?;
                                    Ok(n)
                                })?
                                .into_iter()
                                .sum();
                            assert!(f > 0);
                        }
                    }
                }
                Ok(())
            }));
        }
        for h in handles {
            h.join().expect("worker thread panicked")?;
        }
    }

    Ok(())
}
