# TODO

## I/O and planning

- **Whole-file planning cost on large WGS `.bai`, and file-order chunk scheduling**: planning walks the whole index before the first chunk starts, and chunks are handed out in file order. Both add start-up latency and a tail on 100 GB-class inputs.
- **Sequential readers are slower than stock after upstream's `MultithreadedReader` rewrite** (merge `2a8298d79`): on the whole file with light work, stock `records()` takes 268.7-287.0 ms against 317.1-337.9 ms for `ParallelReader::records()` and 375.7-385.4 ms for `io::Reader`; stock `read_record()` 172.3-178.9 against 267.0-275.6 ms for `io::Reader`; `StreamReader` 264.6-278.2 against 206.5-207.6 ms on a file (`BENCHMARKS.md`, Upstream merge and Current state). Unindexed long reads: `par_fold_records` 113.7-115.5 against 96.8-102.2 ms. Before the merge this crate was ahead on all of these, and its own rows did not move. The cause is not measured. One suspicion: `bgzf::Reader` reads the frames on the calling thread, where stock now reads them in batches on a thread of its own. Profile against stock first. `par_records()` and the `par_fold_*` calls are still 1.82-2.65x faster (`fast_api_bench` ratios).
- **Writing alone is not faster than stock**: after the upstream merge (`2a8298d79`), stock's `MultithreadedWriter` takes 677.6-688.6 ms on the raw level-1 write against 897.4-911.8 ms for `write_raw_record`, and 1430.8-1479.7 against 1686.0-1800.1 ms at level 6; `write_record` / `write_alignment_record` match stock or trail it by a few percent (`BENCHMARKS.md`, Current state, Writing). Read + write together is still faster. Not investigated.
- **Site planning before the first task on sparse sites**: on a real WES BAM (`WES_IL_N_1`, about 7x at the sites, 1 run), `par_pileup_sites` was 14.5 ms against 13.4 ms for rust-htslib's best batch on 10,000 sparse sites (`depth_cap_bench` workload A), and 44.6 against 45.1 ms on 50,000 (C). `sites_probe` puts `plan_sites` at 1.97 ms (A) and 4.50 ms (C), against 1.14 and 1.92 ms for `plan_windows`, and it runs before any task starts. Which planning step costs it is not measured; `query_index_ref::collect_clamped_bins` is the largest planner symbol in the profile, with its inclusive share unknown.
- **`raw_records()` on unindexed long-read BAMs**: 185.1-188.0 ms of planning with 512 KiB targets; `raw_records().next_into` takes 293.7-305.8 ms in all, against 96.8-102.2 ms for stock after the upstream merge (`BENCHMARKS.md`, Reading records). Use a larger chunk target when records are long.

## Index (upstream)

- **`noodles-csi` `BinnedIndex` sets each bin's `loffset` from the bin's own subtree**, not from the first record overlapping the bin's first window (CSI spec, htslib). Its own `query` is still affected: it can miss long reads that sit in higher bins (confirmed with real htslib: 78 of 400 random windows lost). This crate works around it: `query_index_fast` ignores the `loffset`s of a CSI that shows no spec-style `loffset` in the leaves near the query or among the first leaf bins of the contig (`csi_offsets_cover_overlaps`) and reads the chunks of the ancestor bins from their start. That costs extra blocks on deep data; a spec-style (htslib) CSI or a BAI avoids it. Still report upstream.

## Pileup

- **The depth cap still slows `par_pileup_sites` on dense deep sites**: on the 8,120-site set of `BENCHMARKS.md` (Current state, Deep sites), it takes 344.8-375.6 ms with `max_depth` 8000 against 312.8-344.3 ms without a cap (4 rounds), although it admits fewer reads. The end heap of each site's admission is gone (`BENCHMARKS.md`, Fetch admission skips the end heap before a region's first base). In the profile from before that change (`tmp/deep_sites/perf_par_{capped,uncapped}.data`, the `par_pileup_sites` phase sliced by time), what remains is the per-site loop of `FetchAdmission::admit` (each read goes through the admission of every site it covers, 10-15 on this set) and the drop-list stepping (`PileupEngine::step_pos_dropping`). Still more than 3x faster than rust-htslib's best batch.
- **Checkpoint cache for deep regions**: a task that cannot decide admission restarts from further back and replays; with deep piles this is O(D^2 / W). Caching admission state at leaf boundaries would make restarts O(D).
- **Adaptive initial look-back for long-read windows**: the look-back starts at a fixed size and grows 4x per attempt, so 20-60 kb reads can need several restarts. Start from the read-length scale seen in the index or the first chunk.
- **`MultiBamReader` could take the union of the contigs of all samples**, not those of sample 0: windows and sites are planned with the header of the first reader, so with `regions = None` only its contigs are visited and a region on a contig that only a later sample has is `InvalidInput` (documented at `MultiBamReader::new`).

## Verification

- **TSan has not been run**: needs `rustup component add rust-src --toolchain nightly`, then `scripts/verify_strict.sh --sanitizers`.

- **Dense no-cap `par_pileup_windows` (pre-opened chr20) read 2-9% slower in some runs after `d23c7c19a`**: instruction counts are flat (-0.2% for the whole `batched_pileup_bench`, -1.2% for the whole-region probe), so it looks like noise or code layout; if it shows up again, compare instruction counts first.

## Before release

- **`#[non_exhaustive]` on the public config structs and enums**, so that adding a field or a variant is not a breaking change: `PlanConfig`, `PileupConfig`, `RecordFilter`, `PlanStats`, `ProgressSnapshot`, `IoMode`, `Indel`, `AuxValueRef` (check each one against the builder or `Default` it is made with; `ByteChunk`, `TargetRegion`, `RegionTask` and `WindowTask` carry plan data that callers read, so decide for each).
- **Pin the dependency versions.** `rayon = "1.12.0"` and `libc = "0.2"` accept every later minor version, and `rayon` is re-exported (`noodles_bam_par::rayon`), so its version is part of this crate's API. The `noodles-*` path dependencies need a `version` to publish.
- **Remove the deprecated names in the next breaking release**: `ParallelReader::bam_records`, `ParallelBamRecords::next_into`, `ParallelRawRecords::next_into`, `StreamReader::next_bam_record` and `StreamReader::next_raw_record_into` (use `records`, `read_record` and `read_raw_record`).
- **Run TSan** (see Verification above) and fix what it reports before the first release.
