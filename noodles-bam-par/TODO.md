# TODO

## I/O and planning

- **Whole-file planning cost on large WGS `.bai`, and file-order chunk scheduling**: planning walks the whole index before the first chunk starts, and chunks are handed out in file order. Both add start-up latency and a tail on 100 GB-class inputs.
- **`raw_records()` on unindexed long-read BAMs**: about 190 ms of planning with 512 KiB targets (0.78x vs stock). Use a larger chunk target when records are long.

## Index (upstream)

- **`noodles-csi` `BinnedIndex` sets each bin's `loffset` from the bin's own subtree**, not from the first record overlapping the bin's first window (CSI spec, htslib). Its own `query` is still affected: it can miss long reads that sit in higher bins (confirmed with real htslib: 78 of 400 random windows lost). This crate works around it: `query_index_fast` ignores the `loffset`s of a CSI that shows no spec-style `loffset` in the leaves near the query or among the first leaf bins of the contig (`csi_offsets_cover_overlaps`) and reads the chunks of the ancestor bins from their start. That costs extra blocks on deep data; a spec-style (htslib) CSI or a BAI avoids it. Still report upstream.

## Pileup

- **`par_fetch_regions` over 1-bp sites** still groups sites by compressed bytes and reads the file between them (0.55-0.98x rust-htslib on the sparse workloads). The one-leaf rule of `par_pileup_sites` (`coalesce_raw_tiles`, `task_leaf_bp`) would apply; the region planner was left unchanged on purpose.
- **`MultiBamReader::par_pileup_sites`** plans sites in `multi.rs` (`plan_sites_in_order`), not through `coalesce_raw_tiles`; check whether it has the same over-grouping.
- **Checkpoint cache for deep regions**: a task that cannot decide admission restarts from further back and replays; with deep piles this is O(D^2 / W). Caching admission state at leaf boundaries would make restarts O(D).
- **Adaptive initial look-back for long-read windows**: the look-back starts at a fixed size and grows 4x per attempt, so 20-60 kb reads can need several restarts. Start from the read-length scale seen in the index or the first chunk.
- **`MultiBamReader` could take the union of the contigs of all samples**, not those of sample 0: windows and sites are planned with the header of the first reader, so with `regions = None` only its contigs are visited and a region on a contig that only a later sample has is `InvalidInput` (documented at `MultiBamReader::new`).

## Verification

- **TSan has not been run**: needs `rustup component add rust-src --toolchain nightly`, then `scripts/verify_strict.sh --sanitizers`.

- **Flaky `cycle8_query::the_parts_of_a_job_together_are_no_larger_than_its_one_buffer`**: it asserts more than 8 parts, but how many parts are sent depends on how fast the consumer drains them; 1 of 20 release runs of the whole suite got exactly 8 (2026-12-13, under load). Assert on something timing-independent, or force the slow-consumer case.

## Before release

- **`#[non_exhaustive]` on the public config structs and enums**, so that adding a field or a variant is not a breaking change: `PlanConfig`, `PileupConfig`, `RecordFilter`, `PlanStats`, `ProgressSnapshot`, `IoMode`, `Indel`, `AuxValueRef` (check each one against the builder or `Default` it is made with; `ByteChunk`, `TargetRegion`, `RegionTask` and `WindowTask` carry plan data that callers read, so decide for each).
- **Pin the dependency versions.** `rayon = "1.12.0"` and `libc = "0.2"` accept every later minor version, and `rayon` is re-exported (`noodles_bam_par::rayon`), so its version is part of this crate's API. The `noodles-*` path dependencies need a `version` to publish.
- **Remove the deprecated names in the next breaking release**: `ParallelReader::bam_records`, `ParallelBamRecords::next_into`, `ParallelRawRecords::next_into`, `StreamReader::next_bam_record` and `StreamReader::next_raw_record_into` (use `records`, `read_record` and `read_raw_record`).
- **Run TSan** (see Verification above) and fix what it reports before the first release.
