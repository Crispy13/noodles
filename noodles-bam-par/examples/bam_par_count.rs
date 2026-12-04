//! Benchmark and parity verifier: stock `MultithreadedReader` vs `ParallelReader`
//! across `Pread`, `Mmap`, unindexed sync, and 32-byte `RecordFilter` pushdown.

use std::{
    env,
    fs::{self, File},
    time::Instant,
};

use noodles_bam_par::{IoMode, ParallelReader, RecordFilter, bam};
use noodles_bgzf as bgzf;

#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
struct BamStats {
    total_reads: u64,
    mapped: u64,
    unmapped: u64,
    total_bases: u64,
    qual_sum: u64,
    gc_bases: u64,
}

impl BamStats {
    fn merge(&mut self, other: Self) {
        self.total_reads += other.total_reads;
        self.mapped += other.mapped;
        self.unmapped += other.unmapped;
        self.total_bases += other.total_bases;
        self.qual_sum += other.qual_sum;
        self.gc_bases += other.gc_bases;
    }
}

#[inline(always)]
fn count_gc_nibbles(raw: &[u8], len: usize) -> u64 {
    let pairs = len / 2;
    let mut gc = 0u64;
    for &byte in &raw[..pairs] {
        let hi = byte >> 4;
        let lo = byte & 0x0F;
        if hi == 2 || hi == 4 {
            gc += 1;
        }
        if lo == 2 || lo == 4 {
            gc += 1;
        }
    }
    if (len & 1) == 1 {
        let hi = raw[pairs] >> 4;
        if hi == 2 || hi == 4 {
            gc += 1;
        }
    }
    gc
}

fn peak_rss_mb() -> Option<f64> {
    let status = fs::read_to_string("/proc/self/status").ok()?;
    for line in status.lines() {
        if let Some(rest) = line.strip_prefix("VmHWM:") {
            let kb: f64 = rest.split_whitespace().next()?.parse().ok()?;
            return Some(kb / 1024.0);
        }
    }
    None
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let bam_path = args.next().expect(
        "usage: bam_par_count <bam_path> [--threads N] [--no-crc] [--skip-stock] [--mmap] [--unindexed] [--filter-mapped]",
    );

    let mut threads: Option<usize> = None;
    let mut verify_crc = true;
    let mut skip_stock = false;
    let mut io_mode = IoMode::Pread;
    let mut unindexed = false;
    let mut filter_mapped = false;

    while let Some(arg) = args.next() {
        match arg.as_str() {
            "--threads" => {
                threads = Some(args.next().expect("missing value for --threads").parse()?);
            }
            "--no-crc" => verify_crc = false,
            "--skip-stock" => skip_stock = true,
            "--mmap" => io_mode = IoMode::Mmap,
            "--unindexed" => unindexed = true,
            "--filter-mapped" => filter_mapped = true,
            other => return Err(format!("unknown flag: {other}").into()),
        }
    }

    let n_threads = threads.unwrap_or_else(rayon::current_num_threads);
    let filter = if filter_mapped {
        RecordFilter::mapped_primary()
    } else {
        RecordFilter::all()
    };

    let stock_stats = if !skip_stock {
        let t0 = Instant::now();
        let file = File::open(&bam_path)?;
        let workers = std::num::NonZeroUsize::new(n_threads).unwrap_or(std::num::NonZeroUsize::MIN);
        let bgzf_reader = bgzf::io::MultithreadedReader::with_worker_count(workers, file);
        let mut reader = bam::io::Reader::from(bgzf_reader);
        let _header = reader.read_header()?;
        let mut rec = bam::Record::default();
        let mut st = BamStats::default();
        while reader.read_record(&mut rec)? != 0 {
            if !filter.is_noop()
                && !filter.matches_fields(rec.flags(), rec.mapping_quality())
            {
                continue;
            }
            st.total_reads += 1;
            if rec.flags().is_unmapped() {
                st.unmapped += 1;
            } else {
                st.mapped += 1;
            }
            let seq = rec.sequence();
            let seq_len = seq.len();
            st.total_bases += seq_len as u64;
            st.gc_bases += count_gc_nibbles(seq.as_bytes(), seq_len);
            let mut qsum = 0u64;
            for &q in rec.quality_scores().as_bytes() {
                if q != 0xFF {
                    qsum += u64::from(q);
                }
            }
            st.qual_sum += qsum;
        }
        let elapsed_ms = t0.elapsed().as_secs_f64() * 1000.0;
        println!(
            "[stock noodles {n_threads}T filter_mapped={filter_mapped}] time={elapsed_ms:.1} ms | reads={} (mapped={}, unmapped={}) bases={} gc={} qual_sum={}",
            st.total_reads, st.mapped, st.unmapped, st.total_bases, st.gc_bases, st.qual_sum
        );
        Some(st)
    } else {
        None
    };

    let t0 = Instant::now();
    let par = ParallelReader::builder(&bam_path)
        .ignore_index(unindexed)
        .threads(n_threads)
        .verify_crc(verify_crc)
        .io_mode(io_mode)
        .filter(filter)
        .build()?;
    let open_ms = t0.elapsed().as_secs_f64() * 1000.0;

    let t1 = Instant::now();
    let chunk_stats = par.par_map_chunks(|_, stream| {
        let mut st = BamStats::default();
        stream.for_each_record(|rec| {
            st.total_reads += 1;
            if rec.flags().is_unmapped() {
                st.unmapped += 1;
            } else {
                st.mapped += 1;
            }
            let seq = rec.sequence();
            let seq_len = seq.len();
            st.total_bases += seq_len as u64;
            st.gc_bases += count_gc_nibbles(seq.as_bytes(), seq_len);
            let mut qsum = 0u64;
            for &q in rec.quality_scores().as_bytes() {
                qsum += u64::from(q);
            }
            st.qual_sum += qsum;
            Ok(())
        })?;
        Ok(st)
    })?;
    let par_scan_ms = t1.elapsed().as_secs_f64() * 1000.0;
    let par_total_ms = open_ms + par_scan_ms;

    let mut par_stats = BamStats::default();
    for st in chunk_stats {
        par_stats.merge(st);
    }

    let rss_str = peak_rss_mb()
        .map(|m| format!("{m:.1} MB"))
        .unwrap_or_else(|| "n/a".to_string());

    println!(
        "[parallel noodles-bam-par {n_threads}T mode={io_mode:?} unindexed={unindexed} crc={verify_crc} filter_mapped={filter_mapped}] open={open_ms:.1} ms scan={par_scan_ms:.1} ms total={par_total_ms:.1} ms | peak_rss={rss_str} | reads={} (mapped={}, unmapped={}) bases={} gc={} qual_sum={}",
        par_stats.total_reads,
        par_stats.mapped,
        par_stats.unmapped,
        par_stats.total_bases,
        par_stats.gc_bases,
        par_stats.qual_sum
    );

    if let Some(expected) = stock_stats {
        assert_eq!(
            par_stats, expected,
            "PARITY MISMATCH between stock noodles and ParallelReader!"
        );
        println!("[parity] EXACT MATCH across all {} reads.", expected.total_reads);
    }

    Ok(())
}
