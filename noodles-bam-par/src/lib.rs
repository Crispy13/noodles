//! **noodles-bam-par** is a high-throughput parallel BAM I/O extension built alongside
//! [`noodles_bam`] with **0 modifications** to upstream `noodles-bam`.
//!
//! # Key Capabilities
//!
//! - **Parallel BAM Reading & Writing**: End-to-end per-core `libdeflate` inflate + CRC32 + filter + deflate ([`ParallelReader`], [`ParallelWriter`]), supporting whole-file, `.bai`/`.csi` indexed, and unindexed/unsorted BAMs ([`plan_unindexed_file`]).
//! - **Streaming & Pluggable I/O**: Pipelined multi-threaded [`StreamReader`] (read-ahead batches overlap stream I/O, inflate and your callback) for unseekable `std::io::Read` streams (`stdin`, pipes, sockets), plus pluggable [`ReadAt`] byte sources (implemented for `Vec<u8>` and `Arc<[u8]>`; implement it yourself for object stores such as S3/HTTP range readers) alongside L2-resident adaptive `32–256 KiB` `pread` / `mmap` ([`IoMode`]).
//! - **Parallel BAM→BAM Filtering & Subsetting**: [`ParallelReader::par_filter_to_writer`] and [`ParallelReader::par_query_to_writer`] run inflate, 32-byte header filtering, overlap checks, and BGZF compression in parallel across cores with ordered block output and zero-decode raw-record passthrough (records are copied as raw bytes, never decoded or re-encoded).
//! - **Zero-Copy BAM Record Extensions**: [`RecordRefExt`] (implemented for [`noodles_bam::RecordRef`], [`noodles_bam::Record`], and [`RawRecord`]) provides allocation-free `alignment_end_fast`, `query_alignment_span_fast`, 32-byte [`RecordFilter`] pushdown, zero-copy `aux_*` lookups, and AVX2-accelerated (runtime-detected, scalar fallback) sequence + Phred+33 quality ASCII decoding.
//! - **Ergonomic Consumption Models & Analytics**: Pull-based bounded-memory [`ParallelRawRecords`] / [`ParallelBamRecords`] (and [`StreamRawRecords`] / [`StreamBamRecords`] on [`StreamReader`]) iterators, bounded-memory ordered chunk/region streaming ([`ParallelReader::par_chunks_ordered`], [`ParallelReader::par_fetch_regions_ordered`]), BED coalescing (`par_fetch_regions`), `O(N + L)` [`ParallelReader::par_depth`], and column/multi-BAM pileup ([`ParallelReader::par_pileup`], [`MultiBamReader`]).
//!
//! # Which API Should I Use?
//!
//! | Workload | Recommended API | Why |
//! |---|---|---|
//! | Whole-BAM parallel scan / stats / export | [`ParallelReader::par_fold_records`] / [`ParallelReader::par_chunks_ordered`] | End-to-end per-core inflate + filter (`~7–9 MB` RSS) |
//! | Parallel BAM filtering / region subsetting to BAM | [`ParallelReader::par_filter_to_writer`] / [`ParallelReader::par_query_to_writer`] + [`ParallelWriter`] | Parallel inflate + filter + `libdeflate` deflate (fully kept input blocks are copied, not re-deflated) with zero-decode raw passthrough |
//! | Writing BAM from scratch or decoded records | [`ParallelWriter`] / [`ParallelWriterBuilder`] | Parallel BGZF compression (`libdeflate`) + `sam::alignment::io::Write` + `write_raw_record` |
//! | Streaming from `stdin` / Unix pipes / sockets | [`StreamReader`] / [`StreamReaderBuilder`] | Sequential frame read + parallel batch `libdeflate` inflate + CRC32 + filtering |
//! | Reading from memory or custom storage (implement [`ReadAt`] for S3/GCS/HTTP ranges) | [`ParallelReader::from_source`] / [`ParallelReader::from_source_unindexed`] / [`ReadAt`] | Pluggable range reads sharing sliding read-ahead & 4-block TLS cache |
//! | Same names as `noodles-bam`, in parallel: `records()`, `query(&region)?.records()` | [`ParallelReader::records`] / [`ParallelReader::query`] / [`ParallelReader::query_unmapped`] | Bounded-memory parallel inflate and decode ahead of your loop; tiny queries run on your thread |
//! | Heavy work per record, a normal rayon iterator | [`ParallelReader::par_records`] / [`Query::par_records`] | `collect` keeps file order, `any` and errors stop early; the closures below stay the fastest for light work |
//! | Pull-based drop-in iteration (`for rec in ...`) | [`ParallelReader::raw_records`] / [`ParallelReader::records`] | Bounded-memory parallel batch decode; safe early drop |
//! | Many BED intervals or batched VCF sites | [`ParallelReader::par_fetch_regions`] / [`ParallelReader::par_fetch_regions_fold`] / [`ParallelReader::par_fetch_regions_ordered`] | Byte-coalesced BGZF sweep, zero-copy `RecordRef`, skips gap bases |
//! | Coverage depth or `pysam`-style / Tumor-Normal pileup | [`ParallelReader::par_depth`] / [`ParallelReader::pileup`] / [`MultiBamReader`] | `O(N + L)` depth diff array & 64B `ActiveCursor` slab pileup |
//!
//! # Performance Checklist (Avoid Common Traps)
//!
//! 1. **Build [`ParallelReader`] once and share ONE pool across multi-BAM jobs** — `open`/`build` parses `.bai`/`.csi` from disk, and reusing the reader keeps worker [`BlockStream`] & engine pools warm. For many concurrent BAMs, omit `.threads(N)` or share a single [`ParallelReaderBuilder::thread_pool`].
//! 2. **Use `write_raw_record` or `par_filter_to_writer` / `par_query_to_writer` when transforming BAMs** — avoids decoding CIGAR/sequence/aux tags only to re-encode them identically.
//! 3. **Never call `par_query` or `par_pileup` inside a tight loop over thousands of small BED/VCF intervals** — pass the entire `&[Region]` slice once to [`ParallelReader::par_fetch_regions`], [`ParallelReader::par_query_to_writer`], or [`ParallelReader::par_pileup_sites`] to coalesce shared BGZF blocks.
//! 4. **Keep BGZF CRC32 enabled (`verify_crc(true)`, the default)** in production across both [`ParallelReader`] and [`StreamReader`] to preserve end-to-end decompression integrity checks.
//!
//! # Cancellation
//!
//! A [`CancelToken`] (see [`ParallelReaderBuilder::cancel_token`]) stops a run at the next BGZF
//! block. The ordered APIs ([`ParallelReader::par_chunks_ordered`], ...) deliver a strict prefix
//! and latch the cancellation; the writer APIs and pull iterators return
//! [`std::io::ErrorKind::Interrupted`] (so does a cancelled [`StreamReader`], from `read_record`,
//! `read_raw_record` and every `for_each_*`, with nothing lost after
//! [`reset`](CancelToken::reset)). The unordered `par_*` APIs (`par_map_chunks`,
//! `par_fold_records`, `par_windows*`, `par_unmapped*`, ...) only stop early and may return `Ok`
//! with an incomplete result, so check [`CancelToken::is_cancelled`] afterwards. Do not
//! [`reset`](CancelToken::reset) a token while a call using it is running.
//!
//! # Examples
//!
//! ## 1. Parallel BAM filter & subset to BAM ([`ParallelWriter`])
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, ParallelWriter, RecordFilter};
//! use noodles_core::Region;
//!
//! let reader = ParallelReader::builder("input.bam")
//!     .filter(RecordFilter::mapped_primary().min_mapq(20))
//!     .build()?;
//!
//! let mut writer = ParallelWriter::from_path("filtered.bam")?;
//! writer.write_header(reader.header())?;
//! let kept = reader.par_filter_to_writer(&mut writer, |_rec| Ok(true))?;
//! writer.finish()?;
//!
//! let mut chr20_writer = ParallelWriter::from_path("chr20.bam")?;
//! chr20_writer.write_header(reader.header())?;
//! let regions: Vec<Region> = vec!["chr20:1-1000000".parse()?];
//! reader.par_query_to_writer(&regions, &mut chr20_writer, |_rec| Ok(true))?;
//! chr20_writer.finish()?;
//! # let _ = kept;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! ## 2. Pipelined streaming from `stdin`/pipes ([`StreamReader`]) & pull iteration
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RecordRefExt, StreamReader};
//!
//! // Pipelined parallel BGZF inflate from any std::io::Read (e.g. stdin / pipe):
//! let mut stream = StreamReader::new(std::io::stdin().lock())?;
//! let (mut seq, mut qual) = (Vec::new(), Vec::new());
//! stream.for_each_record(|rec| {
//!     rec.decode_sequence_into(&mut seq);
//!     rec.decode_quality_ascii_into(&mut qual);
//!     Ok(())
//! })?;
//!
//! // Or pull owned records in strict file order with bounded-memory parallel batching:
//! let reader = ParallelReader::from_path_unindexed("sample.bam")?;
//! let first_ten = reader.raw_records()?.take(10).collect::<std::io::Result<Vec<_>>>()?;
//! # let _ = first_ten;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! ## 3. Read a whole BAM in parallel
//!
//! [`ParallelReader::open`] (or [`ParallelReader::builder`] for custom threads/filters/unindexed/[`ReadAt`] mode) pairs with `par_fold_records` and `par_fetch_regions`:
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RecordFilter, RecordRefExt};
//!
//! let reader = ParallelReader::builder("sample.bam")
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
//! ## 4. Query a region & fetch BED intervals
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
//! A region that starts beyond the end of its contig selects nothing (as with stock `noodles-bam`
//! `query` and `htslib` `fetch`) and is skipped by every region API (the other regions of the
//! call are processed, [`TargetRegion::original_index`] still indexes the input slice;
//! [`ParallelReader::par_depth`] returns an empty `Vec`). An end past the contig is clamped. An
//! unknown contig name and a reversed interval (start > end) are `InvalidInput` errors.
//!
//! ## 5. Parallel `pysam`-style column pileup & per-base depth
//!
//! [`ParallelReader::pileup`] builds a fluent [`PileupQuery`] yielding `pysam`-style per-base
//! columns (`pos`, `depth`, inline base/qual, indels) across parallel byte-weighted windows, while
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
//! ## 6. VCF-site counting & site-jumping pileup (`chr1:100`, `chr1:103`, ...)
//!
//! Pass raw 1-bp VCF coordinates directly to [`ParallelReader::par_pileup_sites`] (auto-coalesces
//! same-16kb-bin queries and jumps gap coordinates), or pre-batch clustered sites into `2–10 kb`
//! intervals with [`ParallelReader::par_fetch_regions`] for peak zero-copy throughput:
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, PileupConfig, PlanConfig, RecordFilter};
//! use noodles_core::Region;
//!
//! let reader = ParallelReader::builder("sample.bam")
//!     .filter(RecordFilter::mapped_primary())
//!     .plan_config(PlanConfig::default().with_target_chunk_bytes(1024 * 1024))
//!     .build()?;
//!
//! // Option A: unbatched 1-bp VCF sites -> site-jumping PileupColumn (CRC32 ON):
//! let sites: Vec<Region> = vec!["chr1:100-100".parse()?, "chr1:103-103".parse()?];
//! let site_depths = reader.par_pileup_sites(
//!     &sites,
//!     PileupConfig::default().with_min_base_quality(20),
//!     Vec::new,
//!     |local, col| {
//!         local.push((col.pos(), col.aligned_depth()));
//!         Ok(())
//!     },
//! )?;
//!
//! // Option B: greedy 2–10 kb batches -> zero-copy par_fetch_regions:
//! let batch_regions: Vec<Region> = vec!["chr1:100-103".parse()?, "chr1:5000-5120".parse()?];
//! let batch_sites: Vec<Vec<usize>> = vec![vec![100, 103], vec![5000, 5042, 5120]];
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
//! # let _ = (site_depths, per_task_depths);
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! ## 7. Synchronized Tumor / Normal streaming & `mpileup`
//!
//! [`MultiBamReader`] balances windows by joint compressed bytes (`tumor + normal`), provides
//! `O(depth)` lockstep column pileup over regions ([`MultiBamReader::par_pileup`],
//! [`MultiBamReader::par_pileup_windows`]) and clustered VCF sites
//! ([`MultiBamReader::par_pileup_sites`]) yielding [`MultiPileupColumn`] over pooled worker
//! streams/engines without whole-window buffering, and exposes `task.emit_range()` /
//! `task.emit_len()` on custom windowed passes:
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
//! 2. **Compressed-byte-weighted windows + pooled workers + 64B `ActiveCursor` slab & 16B `SegmentEntry` (`2.53×` dense vs pre-opened 12T `rust-htslib`, `4.05×` batched hotspot VCF)**: Splits pileup and [`MultiBamReader`] cohorts by compressed bytes instead of fixed bp, pools warm worker streams & engines with a 4-block decompressed LRU cache, streams `MultiBamReader::par_pileup_windows` in `O(depth)` memory, jumps gap bases in [`ParallelReader::par_pileup_sites`], uses a 2-branch interior match fast path, and packs `base`/`qual`/2-bit `indel_kind` inline in 16-byte `SegmentEntry` (`WES chr20:1-20M`: `142.0 ms` vs `360.0 ms` pre-opened 12T `rust-htslib`).
//! 3. **`O(depth)` `.bai`/`.csi` query + `[min_off, max_off]` clamping + same-bin dedup & LPT scheduling (`−64%`, `2.81×` on 10k BEDs)**: Looks up candidate bins in `O(depth)`, trims trailing parent-bin chunks via `max_off`, deduplicates same-16kb-bin queries (`48.7k` 1-bp `par_pileup_sites`: `107.1 -> 46.8 ms` / `1.05×` vs batched `rust-htslib`; `20k` 1-bp `par_fetch_regions`: `75.6 -> 27.2 ms` / `3.94×`), schedules heavy tasks via hybrid LPT, and merges nearby BED intervals into one BGZF sweep (`781 ms -> 277.7 ms`).
//! 4. **Adaptive `32–256 KiB` gap-aware `pread` + 4-block LRU cache (`−62%` vs `mmap` on 16.2 GB WGS)**: Fits hot worker buffers inside L2 cache (`~8–9 MB` RSS vs `13.15 GB` mapped RSS), avoids multi-GB minor page-fault/dTLB shootdowns, and clamps read-ahead across chunk gaps (`--tlen 90-150`: `104.1 ms`, `min 100.5 ms` = `2.97 GB/s`).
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

#![warn(missing_debug_implementations)]

mod admission;
// `aux.rs` is a reserved file name on Windows, so the file is `aux_tags.rs`; the path of the module
// stays `noodles_bam_par::aux`.
#[path = "aux_tags.rs"]
pub mod aux;
pub mod bgzf;
pub mod block_stream;
pub mod ext;
pub mod filter;
pub mod io;
pub mod multi;
pub mod ordered;
pub mod par_records;
mod passthrough;
pub mod pileup;
pub mod planner;
pub mod progress;
pub mod query;
pub mod raw_record;
pub mod reader;
pub mod stream_reader;
pub mod sync;
pub mod writer;

#[cfg(test)]
mod tests;

pub use noodles_bam as bam;
/// The `rayon` that the parallel iterators and the pool arguments of this crate use (the `par_*`
/// iterators implement its `ParallelIterator`), so that the version never has to be matched.
pub use rayon;
// What `use noodles_bam_par as bam;` needs next to `io`: the types and modules of `noodles_bam`.
pub use noodles_bam::{Index, Record, RecordRef, bai, fs, index, record};

pub use self::{
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    block_stream::{BlockStream, IoMode, ReadAt},
    ext::RecordRefExt,
    filter::RecordFilter,
    multi::{MultiBamReader, MultiPileupColumn, MultiWindowStreams, MultiWindowTask, PerBamWindow},
    par_records::ParRecords,
    pileup::{Indel, PileupColumn, PileupConfig, PileupSegment, PileupSegments},
    planner::{
        ByteChunk, PlanConfig, PlanStats, RegionTask, TargetRegion, WindowTask, merge_bgzf_chunks,
        plan_regions, plan_regions_for_sites, plan_whole_file, plan_windows,
    },
    progress::{CancelToken, Progress, ProgressSnapshot},
    query::Query,
    raw_record::RawRecord,
    reader::{
        ChunkStream, ParallelBamRecords, ParallelRawRecords, ParallelReader, ParallelReaderBuilder,
        PileupQuery, RegionRecordStream, WindowRecordStream, discover_associated_index,
    },
    stream_reader::{StreamBamRecords, StreamRawRecords, StreamReader, StreamReaderBuilder},
    sync::plan_unindexed_file,
    writer::{ParallelWriter, ParallelWriterBuilder},
};
