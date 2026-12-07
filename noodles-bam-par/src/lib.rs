//! **noodles-bam-par** is a high-throughput parallel BAM reader built alongside
//! [`noodles_bam`] with **0 modifications** to upstream `noodles-bam`.
//!
//! # Key Capabilities
//!
//! - **Whole-BAM & unindexed parallelism**: Byte-weighted `.bai`/`.csi` scheduling and O(1) BGZF + 4-record sync ([`ParallelReader`], [`plan_unindexed_file`]).
//! - **L2-resident I/O & integrity**: Chunk-aware `pread` (default [`IoMode::Pread`]) or [`IoMode::Mmap`] (`~7–9 MB` RSS), with `libdeflate` CRC32 on by default.
//! - **Zero-copy BAM extensions**: [`RecordRefExt`] adds allocation-free `alignment_end_fast`, 32B header [`RecordFilter`] pushdown, zero-copy `aux_*` lookups, and 1-copy [`RawRecord`].
//! - **Coalesced BED, balanced pileup & multi-BAM**: `par_fetch_regions`, byte-weighted `par_windows_with`, [`MultiBamReader`], bounded ordered streaming, [`CancelToken`], and [`Progress`].
//!
//! # Which API Should I Use?
//!
//! | Workload | Recommended API | Why |
//! |---|---|---|
//! | Whole-BAM scan / stats (indexed or unindexed) | [`ParallelReader::par_fold_records`] / [`ParallelReader::par_chunks_ordered`] | End-to-end per-core inflate + filter (`~7–9 MB` RSS) |
//! | One large region (`pysam`-style column pileup) | [`ParallelReader::pileup`] / [`ParallelReader::par_pileup`] | Byte-balanced windows, 16B `SegmentEntry` |
//! | One large region (coverage depth only) | [`ParallelReader::par_depth`] | Single dense `Vec<u32>`, no active-read buffering |
//! | Many BED intervals or batched VCF sites (counting bases/REF/ALT, skipping gaps) | [`ParallelReader::par_fetch_regions`] | Byte-coalesced BGZF sweep, zero-copy `RecordRef`, skips gap bases |
//! | Clustered VCF sites needing [`PileupColumn`] without manual batching | [`ParallelReader::par_pileup_sites`] | Auto-coalesces sites, skips non-hitting read copies, jumps gap bases |
//! | Many batched regions needing full [`PileupColumn`] | [`ParallelReader::pileup_regions`] / [`ParallelReader::par_pileup_windows`] | One parallel pass over all batches (never loop `par_pileup`) |
//! | Paired Tumor/Normal or cohort `mpileup` | [`MultiBamReader::par_pileup`] / [`MultiBamReader::par_pileup_windows`] | Joint compressed-byte window balance across BAMs |
//!
//! # Performance Checklist (Avoid Common Traps)
//!
//! 1. **Build [`ParallelReader`] once and reuse it** — `open`/`build` parses `.bai`/`.csi` from disk, and reusing the reader keeps worker [`BlockStream`] & `PileupEngine` pools warm across queries.
//! 2. **Never call `par_pileup(&batch)` or `par_query(&batch)` inside a loop** — small `<16 kb`
//!    batches get no intra-batch parallelism and waste scheduling overhead. Pass the entire
//!    `&[Region]` slice once to [`ParallelReader::par_fetch_regions`],
//!    [`ParallelReader::par_pileup_sites`], or [`ParallelReader::par_pileup_windows`].
//! 3. **Prefer [`ParallelReader::par_pileup_sites`] or [`ParallelReader::par_fetch_regions`]** when
//!    skipping non-target gap coordinates (`101`, `102`), and pre-batch clustered VCF sites
//!    (`2–10 kb`) for peak zero-copy throughput on `par_fetch_regions`.
//! 4. **Keep BGZF CRC32 enabled (`verify_crc(true)`, the default)** in production to preserve
//!    end-to-end decompression integrity checks.
//!
//! # Examples
//!
//! ## 1. Read a whole BAM in parallel
//!
//! [`ParallelReader::open`] (or [`ParallelReader::builder`] for custom threads/filters/unindexed mode) pairs with `par_fold_records` or `par_for_each_record` for simple parallel loops:
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RecordFilter, RecordRefExt};
//!
//! let reader = ParallelReader::builder("sample.bam")
//!     .allow_unindexed(true)
//!     .filter(RecordFilter::mapped_primary().min_mapq(20))
//!     .build()?;
//!
//! let totals = reader.par_fold_records(
//!     || (0u64, 0i64),
//!     |(reads, nm_sum), rec| {
//!         *reads += 1;
//!         if let Some(nm) = rec.aux_int(*b"NM")? {
//!             *nm_sum += nm;
//!         }
//!         Ok(())
//!     },
//! )?;
//! # let _ = totals;
//! # Ok::<_, std::io::Error>(())
//! ```
//!
//! ## 2. Query a region & fetch BED intervals
//!
//! [`ParallelReader::par_query`] queries a single region directly, while `par_fetch_regions` coalesces nearby BED intervals so shared BGZF blocks inflate once (`RawRecord::from_raw_bytes` clones kept slices):
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RawRecord, RecordFilter, RecordRefExt};
//! use noodles_core::Region;
//!
//! let reader = ParallelReader::open("sample.bam")?;
//! reader.par_query(&"chr20:100000-200000".parse()?, |_rec| Ok(()))?;
//!
//! let regions: Vec<Region> = vec!["chr20:100000-101000".parse()?, "chr20:101500-102000".parse()?];
//! let filtered = ParallelReader::builder("sample.bam").filter(RecordFilter::mapped_primary()).build()?;
//! let hits = filtered.par_fetch_regions(&regions, |_task, stream| {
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
//! ## 3. Parallel `pysam`-style column pileup & per-base depth
//!
//! [`ParallelReader::pileup`] builds a fluent [`PileupQuery`] yielding `pysam`-style per-base
//! columns (`pos`, `depth`, lazy base/qual, indels) across parallel byte-weighted windows, while
//! [`ParallelReader::par_depth`] computes `samtools depth`-style coverage (`M`/`=`/`X`, skipping
//! `D`/`N`):
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RecordFilter};
//! use noodles_core::Region;
//!
//! let region: Region = "chr20:1-1000000".parse()?;
//! let reader = ParallelReader::builder("sample.bam").filter(RecordFilter::mapped_primary()).build()?;
//!
//! let mut non_ref_sites = reader
//!     .pileup(&region)
//!     .min_base_quality(20)
//!     .skip_empty(true)
//!     .map(|col| {
//!         let high_q = col.segments().filter(|s| s.base().is_some()).count();
//!         Ok((col.pos(), high_q))
//!     })?;
//!
//! let depths = reader.par_depth(&region)?;
//! # let _ = (&mut non_ref_sites, depths);
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! ## 4. Batched VCF-site counting (`chr1:100`, `chr1:103`, ...)
//!
//! Group clustered variant coordinates into `2–10 kb` batch intervals once, then pass the whole
//! slice to [`ParallelReader::par_fetch_regions`] so shared BGZF blocks inflate at most once and
//! non-target gap coordinates (`101`, `102`) are never stepped:
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, PlanConfig, RecordFilter};
//! use noodles_core::Region;
//!
//! // Greedy 2–10 kb batches covering clustered sites (e.g. chr1:100 and chr1:103 -> chr1:100-103)
//! let batch_regions: Vec<Region> = vec!["chr1:100-103".parse()?, "chr1:5000-5120".parse()?];
//! let batch_sites: Vec<Vec<usize>> = vec![vec![100, 103], vec![5000, 5042, 5120]];
//!
//! // Build once (verify_crc = true default) and pass all batches in ONE parallel call:
//! let reader = ParallelReader::builder("sample.bam")
//!     .filter(RecordFilter::mapped_primary())
//!     .plan_config(PlanConfig::default().with_target_chunk_bytes(1024 * 1024))
//!     .build()?;
//!
//! let per_task_depths = reader.par_fetch_regions(&batch_regions, |_task, stream| {
//!     let mut local = Vec::new();
//!     stream.for_each_record(|orig_batch_idx, rec| {
//!         let _sites_in_batch = &batch_sites[orig_batch_idx];
//!         if let Some(start) = rec.alignment_start().transpose()? {
//!             local.push((orig_batch_idx, start.get()));
//!         }
//!         Ok(())
//!     })?;
//!     Ok(local)
//! })?;
//! # let _ = per_task_depths;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! ## 5. Synchronized Tumor / Normal streaming & `mpileup`
//!
//! [`MultiBamReader`] balances windows by joint compressed bytes (`tumor + normal`), provides
//! lockstep column pileup via [`MultiBamReader::par_pileup`] ([`MultiPileupColumn`]), and exposes
//! `task.emit_range()` / `task.emit_len()` on custom windowed passes:
//!
//! ```no_run
//! use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig, RecordFilter};
//! use noodles_core::Region;
//!
//! let region: Region = "chr20:1-1000000".parse()?;
//! let filter = RecordFilter::mapped_primary();
//! let tumor = ParallelReader::builder("tumor.bam").filter(filter).build()?;
//! let normal = ParallelReader::builder("normal.bam").filter(filter).build()?;
//! let multi = MultiBamReader::new(vec![tumor, normal])?; // index 0 = tumor, 1 = normal
//!
//! multi.par_pileup(&region, PileupConfig::default().with_min_base_quality(20), |col| {
//!     let _pos = col.pos();
//!     let _tumor_depth = col.sample(0).depth();
//!     let _normal_depth = col.sample(1).depth();
//!     Ok(())
//! })?;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! # Under the Hood: How It Makes BAM Loading Faster
//!
//! Stock queue-based BGZF readers only parallelize decompression while funnelling all records through **1 thread**. `noodles-bam-par` runs the entire pipeline per core in L2-resident 64 KiB blocks:
//!
//! ```text
//! Stock queue reader:  [BGZF Workers] ──► [Bounded Queue] ──► [1 Consumer: parse + filter + user code]  (1-core bottleneck)
//! noodles-bam-par:     [Worker 0..N: pread/mmap ─► inflate+CRC32 ─► 32B filter ─► zero-copy callback]   (scales linearly)
//! ```
//!
//! All **9 optimizations**, ranked by measured runtime reduction:
//!
//! 1. **End-to-end per-core pipeline (`−84%`, `6.22×` whole-BAM 12T scalar)**: Eliminates the serial consumer thread and cross-thread queue churn; I/O, `libdeflate` inflate+CRC32, validation, filtering, and callbacks run per core (`chrom20` 12T: `1,214.7 ms -> 195.3 ms`; `16.2 GB` WGS unindexed: `9.1 s` / `9.2 MB` RSS).
//! 2. **Compressed-byte-weighted windows + pooled workers + 16B column pileup (`2.53×` dense vs pre-opened 12T `rust-htslib`, `3.94×` batched hotspot VCF)**: Splits pileup and [`MultiBamReader`] cohorts by compressed bytes instead of fixed bp, pools warm worker streams & engines, jumps gap bases in [`ParallelReader::par_pileup_sites`], and packs `base`/`qual`/2-bit `indel_kind` inline in 16-byte `SegmentEntry` (`WES chr20:1-20M`: `159.3 ms` vs `403.6 ms` pre-opened 12T `rust-htslib`).
//! 3. **Parallel `.bai`/`.csi` planning, LPT scheduling & zero-gap BED coalescing (`−64%`, `2.81×` on 10k BEDs)**: Queries indices in parallel, schedules largest chunks first (LPT) to prevent tail stragglers, and merges nearby BED intervals into one BGZF sweep (`781 ms -> 277.7 ms`).
//! 4. **Adaptive `64–256 KiB` L2-resident `pread` vs `mmap` (`−62%` vs `mmap` on 16.2 GB WGS)**: Fits hot worker buffers inside L2 cache (`~8–9 MB` RSS vs `13.15 GB` mapped RSS), avoids multi-GB minor page-fault/dTLB shootdowns, and clamps read-ahead to region spans (`--tlen 90-150`: `104.1 ms`, `min 100.5 ms` = `2.97 GB/s`).
//! 5. **Zero-allocation raw CIGAR & O(1) raw `aux_*` scanning ([`RecordRefExt`], `−29%` on CIGAR-heavy loops)**: `alignment_end_fast()` reads packed 4-byte CIGAR words inline (1-op fast path + AVX2 8-op path; no `Box<dyn Cigar>` heap allocation; `1,216 ms -> 862 ms`) and `aux_*()` skips tags in O(1) pointer steps with SIMD NUL scan.
//! 6. **Zero-copy `RecordRef<'_>` over the sliding inflate buffer (+ 1-copy [`RawRecord`])**: Eliminates per-record `memcpy` into `bam::Record` (bundled in #1; only cross-block straddling records touch a reusable `spill_buf`).
//! 7. **32-byte header [`RecordFilter`] pushdown + branchless validation**: Rejects non-matching reads directly from the raw 32-byte BAM header inside [`BlockStream`] before full bounds validation or callback dispatch (`--tlen 90-150`: `195.3 ms -> 104.1 ms`, `min 100.5 ms` = `2.97 GB/s`).
//! 8. **O(1) BGZF framing + 4-record sync ([`plan_unindexed_file`], `−99.7%` open time)**: Skips `.bai` parsing (`16.2 GB` WGS open: `458 ms -> 1.1 ms`, `9.2 MB` RSS) and unlocks full multi-core scaling on unindexed or unsorted BAMs.
//! 9. **Per-block atomics & bounded sliding-window ordering (`~180×` fewer atomics)**: Updates [`Progress`] / checks [`CancelToken`] once per BGZF block (not per record) and preserves strict genomic order via `max_in_flight` backpressure (`6.9 MB` RSS).
//!
//! **Example — why byte-weighted windows beat fixed-bp splits and 1T `pileup()`:**
//!
//! ```text
//! Exon (1000x depth)     Intron (2x depth)               Exon (800x depth)
//! [w0][w1][w2][w3]       [             w4             ]  [w5][w6][w7]
//! └─── ~4 MiB compressed each; strictly disjoint emit_interval [start, end] ───┘
//! ```
//!
//! Unlike a single-threaded `pysam`/`rust-htslib` `pileup()` iterator, each worker owns a disjoint `task.emit_interval` (`[start, end]`) and reuses a thread-local `scratch[pos - start]` buffer across windows.

pub mod aux;
pub mod block_stream;
pub mod ext;
pub mod filter;
pub mod multi;
pub mod ordered;
pub mod pileup;
pub mod planner;
pub mod progress;
pub mod raw_record;
pub mod reader;
pub mod sync;

#[cfg(test)]
mod tests;

pub use noodles_bam as bam;

pub use self::{
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    block_stream::{BlockStream, IoMode},
    ext::RecordRefExt,
    filter::RecordFilter,
    multi::{MultiBamReader, MultiPileupColumn, MultiWindowStreams, MultiWindowTask, PerBamWindow},
    pileup::{Indel, PileupColumn, PileupConfig, PileupSegment, PileupSegments},
    planner::{
        ByteChunk, PlanConfig, RegionTask, TargetRegion, WindowTask, merge_bgzf_chunks,
        plan_regions, plan_whole_file, plan_windows,
    },
    progress::{CancelToken, Progress, ProgressSnapshot},
    raw_record::RawRecord,
    reader::{
        ChunkStream, ParallelReader, ParallelReaderBuilder, PileupQuery, RegionRecordStream,
        WindowRecordStream, discover_associated_index,
    },
    sync::plan_unindexed_file,
};
