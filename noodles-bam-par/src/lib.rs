//! **noodles-bam-par** provides a production-ready parallel BAM reader built alongside
//! [`noodles_bam`] with zero modifications to upstream `noodles-bam` source files.
//!
//! # Key Capabilities
//!
//! - **Whole-BAM parallelism**: Byte-weighted `.bai` / `.csi` scheduling as well as O(1)
//!   BGZF framing + deterministic 4-record structural synchronization for unindexed or
//!   unsorted BAM files ([`ParallelReader`], [`plan_unindexed_file`]).
//! - **L2-cache-resident I/O**: Adaptive chunk-aware `pread` (default [`IoMode::Pread`])
//!   and opt-in Unix `mmap` ([`IoMode::Mmap`]) keeping worker RSS around `7–9 MB`.
//! - **Integrity & validation parity**: Verifies hardware PCLMULQDQ BGZF CRC32 checksums
//!   (`verify_crc: true` by default) and enforces identical binary BAM record length checks
//!   as `noodles_bam::io::Reader`.
//! - **Zero-copy extensions**: `RecordRefExt` adds allocation-free `alignment_end_fast`,
//!   32-byte raw header `RecordFilter` pushdown, zero-copy raw BAM auxiliary tag scanning,
//!   and runtime-dispatched AVX2 nibble/Phred helpers (`count_gc_fast`, `qual_stats_fast`).
//! - **Coalesced BED & windowed pileup**: Deduplicates overlapping BGZF reads across arbitrary
//!   BED regions (`par_fetch_regions`) and balances exon/intron depth across genomic windows
//!   (`par_windows_with`, [`MultiBamReader`]).
//! - **Bounded ordered streaming & telemetry**: Deadlock-free `par_chunks_ordered` /
//!   `par_windows_ordered`, cooperative [`CancelToken`], and per-block [`Progress`] counters.
//!
//! # Examples
//!
//! ## Read a whole BAM file in parallel
//!
//! ```no_run
//! use std::collections::HashMap;
//! use noodles_bam_par::{ParallelReader, Progress, RecordFilter, RecordRefExt};
//!
//! let progress = Progress::new();
//! let filter = RecordFilter::mapped_primary()
//!     .min_mapq(20)
//!     .proper_pair()
//!     .abs_tlen_range(50, 1000);
//!
//! let reader = ParallelReader::builder("sample.bam")
//!     .allow_unindexed(true)
//!     .threads(12)
//!     .filter(filter)
//!     .progress(progress.clone())
//!     .build()?;
//!
//! let chunks = reader.par_map_chunks(|_, stream| {
//!     let mut reads = 0u64;
//!     let mut gc = 0u64;
//!     let mut q30 = 0u64;
//!     let mut by_rg: HashMap<Vec<u8>, u64> = HashMap::new();
//!
//!     stream.for_each_record(|rec| {
//!         reads += 1;
//!         gc += rec.count_gc_fast();
//!         q30 += rec.qual_stats_fast(30).1;
//!         let _nm = rec.aux_int(*b"NM")?;
//!         if let Some(rg) = rec.aux_str(*b"RG")? {
//!             *by_rg.entry(rg.to_vec()).or_insert(0) += 1;
//!         }
//!         Ok(())
//!     })?;
//!
//!     Ok((reads, gc, q30, by_rg.len()))
//! })?;
//! # let _ = (chunks, progress.snapshot());
//! # Ok::<_, std::io::Error>(())
//! ```
//!
//! ## Fetch regions with coalesced BGZF scheduling
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RawRecord, RecordFilter, RecordRefExt};
//! use noodles_core::Region;
//!
//! let regions: Vec<Region> = vec![
//!     "chr20:100000-101000".parse()?,
//!     "chr20:101500-102000".parse()?,
//! ];
//! let reader = ParallelReader::builder("sample.bam")
//!     .filter(RecordFilter::mapped_primary())
//!     .build()?;
//!
//! let hits = reader.par_fetch_regions(&regions, |_task, stream| {
//!     let mut local = Vec::new();
//!     stream.for_each_raw_record(|orig_idx, raw, rec| {
//!         let _end = rec.alignment_end_fast().transpose()?;
//!         local.push((orig_idx, RawRecord::from_raw_bytes(raw)?));
//!         Ok(())
//!     })?;
//!     Ok(local)
//! })?;
//! # let _ = hits;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! ## Byte-weighted windowed pileup with reusable scratch
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RecordFilter};
//! use noodles_core::Region;
//!
//! let region: Region = "chr20:1-1000000".parse()?;
//! let reader = ParallelReader::builder("sample.bam")
//!     .filter(RecordFilter::mapped_primary())
//!     .build()?;
//!
//! let window_counts = reader.par_windows_with(
//!     Some(std::slice::from_ref(&region)),
//!     Vec::new,
//!     |scratch: &mut Vec<u32>, task, stream| {
//!         let start = task.emit_interval.start().map(|p| p.get()).unwrap_or(1);
//!         let end = task.emit_interval.end().map(|p| p.get()).unwrap_or(start);
//!         scratch.clear();
//!         scratch.resize(end - start + 1, 0);
//!
//!         stream.for_each_record(|_rec| {
//!             // Update `scratch[..]` in-place without reallocating per window.
//!             Ok(())
//!         })?;
//!
//!         Ok(scratch.iter().map(|&c| u64::from(c)).sum::<u64>())
//!     },
//! )?;
//! # let _ = window_counts;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! ## Synchronized Tumor / Normal streaming
//!
//! ```no_run
//! use noodles_bam_par::{MultiBamReader, ParallelReader, RecordFilter};
//! use noodles_core::Region;
//!
//! let region: Region = "chr20:1-1000000".parse()?;
//! let filter = RecordFilter::mapped_primary();
//! let tumor = ParallelReader::builder("tumor.bam").filter(filter).build()?;
//! let normal = ParallelReader::builder("normal.bam").filter(filter).build()?;
//! let multi = MultiBamReader::new(vec![tumor, normal])?;
//!
//! multi.par_windows_with(
//!     Some(std::slice::from_ref(&region)),
//!     Vec::new,
//!     |_scratch: &mut Vec<u32>, _task, streams| {
//!         streams.for_each_record(0, |_tumor_rec| Ok(()))?;
//!         streams.for_each_record(1, |_normal_rec| Ok(()))?;
//!         Ok(())
//!     },
//! )?;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```

pub mod aux;
pub mod block_stream;
pub mod ext;
pub mod filter;
pub mod multi;
pub mod ordered;
pub mod planner;
pub mod progress;
pub mod raw_record;
pub mod reader;
pub mod simd;
pub mod sync;

#[cfg(test)]
mod tests;

pub use noodles_bam as bam;

pub use self::{
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    block_stream::{BlockStream, IoMode},
    ext::RecordRefExt,
    filter::RecordFilter,
    multi::{MultiBamReader, MultiWindowStreams, MultiWindowTask, PerBamWindow},
    planner::{
        ByteChunk, PlanConfig, RegionTask, TargetRegion, WindowTask, merge_bgzf_chunks,
        plan_regions, plan_whole_file, plan_windows,
    },
    progress::{CancelToken, Progress, ProgressSnapshot},
    raw_record::RawRecord,
    reader::{
        ChunkStream, ParallelReader, ParallelReaderBuilder, RegionRecordStream, WindowRecordStream,
        discover_associated_index,
    },
    simd::{count_gc_fast, qual_stats_fast, unpack_seq_ascii_into, unpack_seq_codes_into},
    sync::plan_unindexed_file,
};
