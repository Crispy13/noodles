# Changelog

## 0.1.0 - Unreleased

### Added

  * bam-par: Add standalone parallel BAM reader crate (`ParallelReader`) with zero
    upstream changes to `noodles-bam`.

  * bam-par/block_stream: Add L2-cache-resident per-worker `BlockStream` with
    adaptive chunk-aware `IoMode::Pread`, opt-in Unix `IoMode::Mmap`, hardware
    BGZF CRC32 verification (`verify_crc: true` default), and multi-block record
    spill handling.

  * bam-par/sync: Add O(1) BGZF member framing and deterministic 4-record
    structural synchronization for unindexed and unsorted BAMs
    (`plan_unindexed_file`).

  * bam-par/planner: Support unified `.bai` and `.csi` indices, compressed
    byte-weighted whole-file partitioning, parallel coalesced BED scheduling
    (`plan_regions`), byte-balanced genomic windows (`plan_windows`), and
    unplaced unmapped tail scanning (`par_unmapped`).

  * bam-par/multi: Add synchronized multi-BAM windowed reader (`MultiBamReader`)
    for paired Tumor/Normal and multi-sample cohort streaming.

  * bam-par/ordered: Add deadlock-free bounded-memory ordered chunk/window
    streaming (`par_chunks_ordered`, `par_windows_ordered`).

  * bam-par/filter: Add 32-byte raw BAM header filter pushdown (`RecordFilter`)
    covering flags, MAPQ, read length bounds, absolute template length, and
    reference sequence ID.

  * bam-par/pileup, reader: Add streaming `pysam`-style per-base column
    pileup engine (`PileupConfig`, `PileupColumn`, `PileupSegment`, `Indel`,
    `ParallelReaderBuilder::pileup_config`, `ParallelReader::{par_pileup,
    par_pileup_with, par_pileup_map, par_pileup_filter_map, par_pileup_reduce,
    par_pileup_windows}`) with reusable `RawRecord` pools and
    `max_depth`/`min_base_quality`/`skip_empty`.

  * bam-par/reader, planner, multi: Add high-level `ParallelReader` helpers
    (`open`, `par_for_each_record`, `par_fold_records`, `par_query`,
    `par_query_fold`, `par_depth`, `par_depth_windows`) and
    `WindowTask`/`MultiWindowTask` interval helpers (`emit_range`, `emit_len`,
    `fetch_range`).

  * bam-par/ext, aux: Add `RecordRefExt` with zero-allocation CIGAR
    span/end (`alignment_end_fast`) and zero-copy raw BAM auxiliary tag scanning
    (`aux_raw`, `aux_int`, `aux_str`, `aux_float`).

  * bam-par/raw_record, progress: Add 1-copy owned `RawRecord` (implementing
    `sam::alignment::Record` and `to_bam_record()`), cooperative `CancelToken`,
    and lock-free per-block `Progress` telemetry.
