# Benchmarks

All numbers on this page were measured on one machine: AMD Ryzen 7 5800X, 12 logical CPUs, CRC32
verification on. "12 threads vs 12 threads" means both sides use 12 threads. Each section says
where its numbers come from. Numbers are copied from the output files, not rounded or computed
again, except that ratios in prose are the ratio of two numbers in the table next to them.

- [Cycle 8](#cycle-8): the noodles API and the fast API (`records`, `query`, `par_records`) against
  stock `noodles-bam`, the `io` writer, and the new chunk target for mid-size regions.
- [Before Cycle 8](#before-cycle-8): the tables, the pileup numbers and the list of optimisations
  that were in the README. They were not measured again.

## Cycle 8

### The fast API against stock `noodles-bam`, 12 threads vs 12 threads

Source: `tmp/c8c1f/fast_1.txt` and `tmp/c8c1f/fast_2.txt` (two runs of
`tmp/fair_12t_bench/src/bin/fast_api_bench`, 12 threads, 7 iterations, input
`tmp/bench_data/chr20_slice.bam`, 297.8 MiB). Each cell is the median in ms of the 7 iterations:
`run 1 / run 2`. The files also hold the min and max of each row and a check that every row
returns equal results.

The regions are random with a fixed seed. Light work per record is the flags (a count and a flag
sum); heavy work also reads the bases (GC count), the qualities (sum) and the CIGAR (a hash). The
same function runs on every row. Stock `noodles-bam` reads with `MultithreadedReader` on 12
threads. `ParallelReader` and the `io` readers use the global pool set to 12 threads.

**Light work** (median ms, `run 1 / run 2`)

| Method | Whole file | 300 x 1 kbp | 100 x 100 kbp | 10 x 5 Mbp | 1 x 64 Mbp |
|---|---:|---:|---:|---:|---:|
| stock `noodles-bam`, 12-thread `MultithreadedReader`, `records()` | 599.4 / 594.5 | 2692.6 / 2686.3 | 1053.8 / 1061.7 | 468.4 / 442.0 | 733.8 / 696.7 |
| `io::Reader` / `io::IndexedReader` `records()` | 394.1 / 392.3 | 177.5 / 169.0 | 193.6 / 190.8 | 369.3 / 359.3 | 674.7 / 641.6 |
| `ParallelReader::records()` / `query(..).records()` | 354.3 / 335.5 | 97.4 / 93.2 | 178.8 / 178.7 | 226.4 / 218.0 | 339.1 / 328.6 |
| `read_record` (whole file: `bam_records().next_into()`, which forwards to `read_record`) | 243.7 / 246.0 | 98.0 / 91.8 | 167.7 / 164.0 | 169.8 / 160.9 | 257.6 / 249.3 |
| `par_records()` / `query(..).par_records()` | 158.8 / 152.2 | 81.7 / 80.1 | 168.3 / 164.3 | 105.9 / 103.5 | 154.7 / 149.8 |
| `par_fold_records` / `par_query_fold` (zero-copy closure) | 113.0 / 111.0 | 79.3 / 78.4 | 142.8 / 141.1 | 73.7 / 73.0 | 117.9 / 114.7 |

**Heavy work** (median ms, `run 1 / run 2`)

| Method | Whole file | 300 x 1 kbp | 100 x 100 kbp | 10 x 5 Mbp | 1 x 64 Mbp |
|---|---:|---:|---:|---:|---:|
| stock `noodles-bam`, 12-thread `MultithreadedReader`, `records()` | 2978.1 / 2984.9 | 2691.1 / 2696.5 | 1530.3 / 1519.1 | 1806.1 / 1731.5 | 3192.6 / 3179.2 |
| `io::Reader` / `io::IndexedReader` `records()` | 2778.5 / 2788.9 | 183.8 / 183.6 | 657.3 / 634.5 | 1673.2 / 1590.1 | 3095.7 / 3035.1 |
| `ParallelReader::records()` / `query(..).records()` | 2667.6 / 2710.6 | 103.9 / 104.2 | 577.2 / 549.7 | 1439.4 / 1421.8 | 2708.5 / 2682.4 |
| `read_record` (whole file: `bam_records().next_into()`, which forwards to `read_record`) | 2613.5 / 2598.0 | 102.3 / 104.0 | 532.6 / 519.9 | 1360.8 / 1342.5 | 2532.8 / 2520.9 |
| `par_records()` / `query(..).par_records()` | 443.0 / 441.9 | 92.4 / 93.9 | 411.3 / 386.2 | 303.0 / 285.6 | 448.1 / 436.8 |
| `par_fold_records` / `par_query_fold` (zero-copy closure) | 402.0 / 404.6 | 89.8 / 90.8 | 447.5 / 398.3 | 271.7 / 250.8 | 418.5 / 404.9 |

What the tables show:

- With light work, `records()` is faster than stock (whole file 354.3 / 335.5 ms against
  599.4 / 594.5 ms). With heavy work the loop on one thread dominates, so `records()` gains little
  (2667.6 / 2710.6 ms against 2978.1 / 2984.9 ms). `par_records()` (443.0 / 441.9 ms) and the
  closures (402.0 / 404.6 ms) use all cores for the work.
- Stock with 12 threads is slow on 300 regions of 1 kbp (2692.6 / 2686.3 ms). Stock with 1 thread
  takes 349.3 ms on the same regions (`tmp/c8c1f/io_new.txt`, below).
- The closures are not the fastest in every cell: for 100 x 100 kbp with heavy work,
  `par_records()` (411.3 / 386.2 ms) and `par_query_fold` (447.5 / 398.3 ms) are close.

### The `io` API against stock `noodles-bam`

Source: `tmp/c8c1f/io_new.txt` (one run of `tmp/fair_12t_bench/src/bin/io_api_bench`, 12 threads,
7 iterations, same input, light work). Median ms and `[min-max]`.

| Workload | stock, 1 thread | stock, 12 threads | `io::Reader` | `io::IndexedReader` |
|---|---:|---:|---:|---:|
| Whole file, `records()` | 1269.5 [1265.7-1277.3] | 590.0 [577.5-605.1] | 381.3 [376.4-383.0] | 379.9 [370.3-397.1] |
| Whole file, `read_record()` | 1140.4 [1138.1-1153.2] | 517.8 [486.5-530.3] | 277.4 [274.7-284.4] | not measured |
| 300 x 1 kbp, `query().records()` | 349.3 [347.5-355.6] | 2691.5 [2658.8-2704.5] | 351.5 [346.6-355.1] | 170.9 [168.9-172.4] |
| 100 x 100 kbp, `query().records()` | 379.5 [377.1-389.9] | 1064.6 [1045.4-1069.6] | 255.0 [250.8-257.8] | 182.9 [179.5-187.4] |
| 10 x 5 Mbp, `query().records()` | 784.7 [778.2-787.1] | 446.5 [443.0-453.0] | 358.4 [351.5-365.7] | 341.5 [337.3-350.6] |
| 1 x 64 Mbp, `query().records()` | 1487.9 [1485.3-1508.6] | 704.0 [690.5-708.7] | 656.7 [653.3-672.6] | 640.9 [626.5-658.3] |

`io::IndexedReader::query().read_record()` took 171.1, 161.7, 290.7 and 535.0 ms on the four region
rows (300 x 1 kbp, 100 x 100 kbp, 10 x 5 Mbp, 1 x 64 Mbp).

Writing the first 500,000 records of the input to `/dev/shm` at level 6 (each run writes,
finishes, then inflates and checksums the file; both outputs are 23.4 MiB):

| Writer | Median ms [min-max] |
|---|---:|
| stock `MultithreadedWriter`, 12 threads | 621.9 [599.3-709.7] |
| `io::Writer` | 214.7 [206.4-244.2] |

### Chunk target for mid-size regions (batch A)

Source: `tmp/c8a_final/onembp4_new_1.txt`, `onembp4_new_2.txt` (this code) and `onembp4_old_1.txt`,
`onembp4_old_2.txt` (the code before batch A). Program: `one_mbp_bench`, input `chr20_slice.bam`.
This one used **4 threads**, not 12. 30 regions of 1 Mbp, median of 5, ms for all 30 regions.
"Explicit 4 MiB+1" is the old fixed chunk target. "Default" is what a reader without an explicit
target does: before batch A the same as the explicit one, now adaptive (7 parts per region
instead of 3). Records, depth and pileup sums are checked equal in the files.

| Call | Before, default | Now, explicit 4 MiB+1 | Now, default |
|---|---:|---:|---:|
| `par_depth` | 349.3 / 390.8 | 361.7 / 358.0 | 162.2 / 162.0 |
| `pileup` | 952.8 / 973.4 | 962.7 / 945.1 | 424.1 / 422.0 |
| `par_query_fold` | 337.6 / 328.8 | 335.7 / 334.5 | 141.7 / 140.6 |
| `par_query_to_writer`, 10 regions | 461.6 / 450.6 | 475.5 / 463.9 | 237.8 / 236.7 |

(`run 1 / run 2`.) The output of `par_query_to_writer` is 35999183 bytes with the old plan and
36003976 bytes with the default plan, with 614015 records in both.

### Batch C2

No output of a C2 run was available when this page was written (`tmp/c8c2/` held only the check
logs). Add its numbers here from its output files.

## Before Cycle 8

Everything below is copied unchanged from the README as it was at commit `5fe581b32`. The raw
output files of these measurements are not in the repository, and they were not repeated in
Cycle 8, so treat them as the numbers of the earlier cycles. The headings and wording of the
tables are the old README's.

### Read, write, filter and stream benchmarks

**Benchmarks** (297.84 MiB chr20 slice of a real WES BAM, 6,337,700 records, 12 threads on both sides, CRC32 ON, filter `mapped_primary` + `MAPQ >= 20` keeping 3,548,664 records, release build, 5 iterations per run; ranges span repeated runs):

| Workload | Baseline | `noodles-bam-par` | Speedup |
|---|---:|---:|---|
| BAM -> BAM filter + write | `~1,630-1,670 ms` stock `noodles` `MultithreadedReader` + `MultithreadedWriter` (12 workers each) · `~1,470-1,570 ms` `rust-htslib` (12 + 12 threads) | **`~1,000-1,150 ms`** | **`1.4-1.7×`** vs `noodles` · **`1.4-1.5×`** vs `rust-htslib` |
| BAM subset by 1,000 regions (3,154,163 records, level 6, `par_query_to_writer`) | `~1,730-1,800 ms` `rust-htslib` `fetch` + write (12 + 12 threads) | **`~390-500 ms`** | **`3.5-4.4×`**, mostly from copying unchanged BGZF blocks while `rust-htslib` re-deflates everything |
| Streaming read from a `File` + filter | `514-545 ms` stock `noodles_bgzf::io::MultithreadedReader` + `noodles_bam::io::Reader::read_record` | **`250-261 ms`** (`StreamReader`) | **`1.9-2.2×`** |
| Streaming read from a pipe (`cat file \|`) + filter | `~770-850 ms` stock (same as above) | **`~330-380 ms`** (`StreamReader`) | **`2.2-2.4×`** |
| Pull iteration, whole file, `ParallelReader::raw_records()` (owned `RawRecord` / `read_raw_record` reused buffer) | `~550-570 ms` stock `MultithreadedReader` + `read_record` | **`~150-170 ms`** | **`3.4-3.8×`** |
| Pull iteration, whole file, `ParallelReader::records()` (owned `bam::Record` / `read_record` reused record) | `~550-570 ms` (same) | **`~160-200 ms`** | **`2.8×`** owned · **`3.2-3.5×`** `read_record` |
| Sequence + quality ASCII decoding (FASTQ-style), inside `par_fold_records` | `237.1 ms` `Sequence::iter` + `QualityScores::iter` | **`123.3 ms`** (`RecordRefExt` AVX2 `decode_sequence_into` + `decode_quality_ascii_into`) | **`1.92×`** |

The decoding row measures decoding only: both sides run inside the same `ParallelReader::par_fold_records`, so it isolates the record-decoding cost, not I/O.

### Fair release benchmarks

**Fair Release Benchmarks (12T vs 12T on AMD Ryzen 7 5800X, CRC32 ON, Exact Parity Verified)**

Every head-to-head comparison below runs **both engines on 12 threads** with reusable buffers (`bam::Record`, worker scratch), libdeflate BGZF decoding, and exact bit-for-bit parity verified:

| Workload | Baseline (12T) | `noodles-bam-par` (12T `Pread`) | 12T Speedup / Notes |
|---|---:|---:|---|
| `NA12878.chrom20` (298 MiB, 3.24M reads) — Whole-BAM scan (scalar) | `1,214.7 ms` (Stock `noodles` 12T) | **`195.3 ms`** | **`6.22×`** · `--unindexed`: `193.6 ms` |
| `NA12878.chrom20` — `--tlen 90-150` header pushdown (4,710 kept) | — | **`104.1 ms`** (`min 100.5 ms`) | **`2.86–2.97 GB/s`** comp |
| `NA12878.mapped` (16.2 GB WGS, 172.7M reads, `--unindexed`) | — | **`9,164.3 ms` med** (`min 9,101.6 ms`) | `open: 1.1 ms` · **`9.2 MB` RSS** |
| `WES_IL_N_1` (`chr20:1-20M`, depth=100.5M, read-centric `par_windows_with`) | `105.5 ms` equal-bp / `116.7 ms` byte-win (Stock `noodles` 12T Rayon) | **`95.0 ms`** (69 wins) | **`1.11×`–`1.23×`** · exact 0-mismatch |
| `WES_IL_N_1` (`chr20:1-20M`, `par_pileup` base+qual+indel) | `360.0 ms` pre-opened 12T `rust-htslib` Rayon (`2,748.8 ms` `set_threads(12)`) | **`142.0 ms`** | **`2.53×`** vs pre-opened 12T `htslib` · **`19.36×`** vs `set_threads(12)` · exact parity (`5.41M` cols) |
| `WES_IL_N_1` (10,000 BEDs, depth=11.66M) | `780.6 ms` (Stock `noodles` 12T naive Rayon) | **`277.7 ms`** (7,886 coalesced tasks) | **`2.81×`** · exact parity |
| Paired Tumor/Normal (`WES_IL_T_1` + `WES_IL_N_1`, 26.6 GB, `chr20:1-20M`, `par_windows_with`) | `202.7 ms` (Stock `noodles` 12T paired Rayon, 61 tiles) | **`189.3 ms`** (`MultiBamReader`, 61 wins) | **`1.07×`** · `1,029.7 MB` RSS · exact match |
| Paired Tumor/Normal `mpileup` (`MultiBamReader::par_pileup`, `chr20:1-20M`) | `1,260.2 ms` byte-win / `1,333.2 ms` equal-bp (12T `rust-htslib` Rayon) | **`367.6 ms`** (`301.0 ms` / `299.4 MB` RSS standalone) | **`3.43×`–`3.63×`** vs 12T `htslib` · `9.17M` cols · exact parity |
| `WES_IL_N_1` (`--unmapped`, 0.7 MiB tail, 14,244 reads) | — *(upstream `query_unmapped` is 1T only: `23.9 ms`)* | **`19.6 ms`** (`scan=5.8 ms`) | exact parity |
| VCF variant REF/ALT count (`chrom20`, 1k / 10k / 50k sites) | `114.2` / `1,080.3` / `5,277.9 ms` (Stock `noodles` 12T Rayon) | **`10.2` / `107.7` / `109.2 ms`** | **`11.2×` / `10.0×` / `48.4×`** vs 12T |
| VCF variant REF/ALT count (`WES_IL_N_1`, 50,000 sites) | `3,198.7 ms` (Stock `noodles` 12T Rayon) | **`3,045.5 ms`** (`par_fetch_regions`, 12T) | **`1.05×`** · **`148.7 MB` RSS** · exact parity |
| VCF site-pileup (`WES_IL_N_1`: 9.7k `7.1x` / 20k `38x` / 48.7k `7.7x`, pre-opened 12T) | `13.7 ms` / `107.2 ms` / `49.2 ms` (best `rust-htslib` pre-opened 12T batched `fetch+pileup`) | **`13.4`** / **`26.5`** / **`33.2 ms`** (`par_fetch_regions` batched) · **`15.3`** / **`74.2`** / **`41.8 ms`** (`par_pileup_windows`) · `17.2` / **`54.3`** / **`46.8 ms`** (1-bp `par_pileup_sites`) | **`1.02×`** / **`4.05×`** / **`1.48×`** (`par_fetch_regions`) · **`1.98×`** / **`1.05×`** unbatched `par_pileup_sites` (B, C) · **`3.94×`** / **`1.32×`** unbatched `par_fetch` (B, C) · CRC32 ON · exact parity |

How the site rows batch (`batched_pileup_bench`): rust-htslib gets the sites grouped into
500, 2,000 and 10,000 bp batches by the same `build_batches` function the `par_pileup_windows`
and batched `par_fetch_regions` rows use, runs `fetch` + `pileup` per batch on 12 pre-opened
readers, and the fastest of the three batch sizes is the baseline of every row. Both sides run
with unlimited `max_depth`. `par_pileup_sites` and the 1-bp `par_fetch_regions` rows get the raw
1-bp sites and group them themselves.

A separate comparison at the default cap (`max_depth` 8000 on both sides, so `par_pileup_sites`
follows `rust-htslib`'s `fetch` + `pileup` per site) is in the tmp tooling `depth_cap_bench`.
`chr20_slice.bam`, 12 threads, `rust-htslib` at its best batch size, 2 rounds, ms. "Whole contig"
is the earlier rule that ran the admission over the whole contig:

| Sites | `par_pileup_sites`, whole contig | `par_pileup_sites`, per site | `rust-htslib` |
|---|---:|---:|---:|
| 10k sparse | 22.2 / 22.8 | **12.2 / 11.5** | 19-20 |
| deep (19.6k) | 41.5 / 41.8 | **21.8 / 23.0** | ~88 |
| 50k | 42.3 / 40.1 | **20.9 / 22.7** | ~50 |

The same sites as 500 bp windows (`par_pileup_windows`): 22.6 / 23.0 -> 11.2 / 11.0, deep
81.1 / 82.3 -> 61.7 / 62.9, 50k 44.2 / 43.0 -> 25.0 / 25.0. Site restarts on the three sets:
304 / 199 / 446 -> 0.

### Pileup numbers

These were the bullets under "Choosing the right pileup API" in the README.

Measured on `WES_IL_N_1 chr20:1-20M`, **12T pre-opened vs 12T pre-opened**, CRC32 ON):
- **`pileup(...)` / `par_pileup*`** (**`142.0 ms`**): fluent `pysam`-style per-base columns (`base`, `qual`, `indel`, `RecordRef`) with 16-byte packed `SegmentEntry` and 64B `ActiveCursor` slab; **`2.53×`** faster than **12T pre-opened Rayon-sharded `rust-htslib`** (`360.0 ms`) and **`19.36×`** faster than **`rust-htslib set_threads(12)`** (`2,748.8 ms`).
- **`par_pileup_sites`**: site-jumping `PileupColumn` over discrete/clustered sites (deduplicates same-16kb-bin queries, skips gap bases and non-hitting read copies; **`54.3 ms`** vs `107.2 ms` best batched `rust-htslib` [`1.98×`] on 20k `38x` hotspot sites, and **`46.8 ms`** vs `49.2 ms` [`1.05×`] on 48.7k `7.7x` shallow sites without manual batching).
- **`par_depth` / `par_depth_windows`** (`1 line`): zero-copy `samtools depth` coverage via `O(N_reads + L)` in-place difference arrays + 1-op CIGAR fast path without per-column active-read buffering.
- **`par_windows_with`** (**`95.0 ms`**): zero-copy custom read-centric loops (**`1.11×`–`1.23×`** faster than **12T Rayon-sharded stock `noodles-bam`**: `105.5 ms` equal-bp / `116.7 ms` byte-win).
- **`MultiBamReader::par_pileup` / `par_pileup_sites`** (**`367.6 ms`** head-to-head; `301.0 ms` standalone): `O(depth)` streaming lockstep multi-sample `mpileup` over joint byte-balanced windows (**`3.43×`–`3.63×`** faster than 12T Rayon `rust-htslib`) and site-jumping cohort pileup (`par_pileup_sites`).

### Under the Hood: How It Makes BAM Loading Faster

Stock queue-based BGZF readers only parallelize decompression while funnelling all records through **1 consumer thread**. `noodles-bam-par` runs the entire pipeline end-to-end on each core in L2-resident 64 KiB blocks:

```text
Stock queue reader:  [BGZF Workers] ──► [Bounded Queue] ──► [1 Consumer: parse + filter + user code]  (1-core bottleneck)
noodles-bam-par:     [Worker 0..N: pread/mmap ─► inflate+CRC32 ─► 32B filter ─► zero-copy callback]   (scales linearly)
```

All **9 optimizations**, ranked by measured runtime reduction:

1. **End-to-end per-core pipeline (`−84%`, `6.22×` whole-BAM 12T scalar)**: Eliminates the serial consumer thread and cross-thread queue churn; I/O, `libdeflate` inflate+CRC32, validation, filtering, and callbacks run per core (`chrom20` 12T: `1,214.7 ms -> 195.3 ms`; `16.2 GB` WGS unindexed: `9.1 s` / `9.2 MB` RSS).
2. **Compressed-byte-weighted windows + pooled workers + 64B `ActiveCursor` slab & 16B `SegmentEntry` (`2.53×` dense vs pre-opened 12T `rust-htslib`, `4.05×` batched hotspot VCF)**: Splits pileup and `MultiBamReader` cohorts by compressed bytes, pools warm `BlockStream` & `PileupEngine` allocations across queries with 4-block decompressed LRU cache + 32 KiB sparse seek read-ahead, jumps gap bases in `par_pileup_sites`, keeps a `64 B` `Copy` cursor slab with 2-branch interior match fast path, and packs `base`/`qual`/2-bit `indel_kind` inline in 16-byte `SegmentEntry` (`WES chr20:1-20M`: `142.0 ms` vs `360.0 ms` pre-opened 12T `rust-htslib`).
3. **`O(depth)` `.bai`/`.csi` query + `[min_off, max_off]` clamping + same-bin dedup & LPT scheduling (`−64%`, `2.81×` on 10k BEDs; `2.29×` on 48.7k 1-bp `par_pileup_sites`)**: Direct bin lookup + `htslib`-exact `[min_off, max_off]` chunk clamping trims trailing parent-bin chunks, same-16kb-bin query dedup avoids redundant index lookups, and hybrid LPT + genomic scheduling eliminates tail stragglers.
4. **Adaptive `64–256 KiB` L2-resident `pread` vs `mmap` (`−62%` vs `mmap` on 16.2 GB WGS)**: Fits hot worker buffers inside L2 cache (`~8–9 MB` RSS vs `13.15 GB` mapped RSS), avoids multi-GB minor page-fault/dTLB shootdowns, and clamps read-ahead to region spans (`--tlen 90-150`: `104.1 ms`, `min 100.5 ms` = `2.97 GB/s`).
5. **Zero-allocation raw CIGAR & O(1) raw `aux_*` scanning (`RecordRefExt`, `−29%` on CIGAR-heavy loops)**: `alignment_end_fast()` reads packed 4-byte CIGAR words inline (1-op fast path + AVX2 8-op path; no `Box<dyn Cigar>` heap allocation; `1,216 ms -> 862 ms`) and `aux_*()` skips tags in O(1) pointer steps with SIMD NUL scan.
6. **Zero-copy `RecordRef<'_>` over the sliding inflate buffer (+ 1-copy `RawRecord`)**: Eliminates per-record `memcpy` into `bam::Record` (bundled in #1; only cross-block straddling records touch a reusable `spill_buf`).
7. **32-byte header `RecordFilter` pushdown + branchless validation**: Rejects non-matching reads directly from the raw 32-byte BAM header inside `BlockStream` before full bounds validation or callback dispatch (`--tlen 90-150`: `195.3 ms -> 104.1 ms`, `min 100.5 ms` = `2.97 GB/s`).
8. **O(1) BGZF framing + 4-record sync (`plan_unindexed_file`, `−99.7%` open time)**: Skips `.bai` parsing (`16.2 GB` WGS open: `458 ms -> 1.1 ms`, `9.2 MB` RSS) and unlocks full multi-core scaling on unindexed or unsorted BAMs.
9. **Per-block atomics & bounded sliding-window ordering (`~180×` fewer atomics)**: Updates `Progress` / checks `CancelToken` once per BGZF block (not per record) and preserves strict genomic order via `max_in_flight` backpressure (`6.9 MB` RSS).

**Example — why byte-weighted windows beat fixed-bp splits and 1T `pileup()`:**

```text
Exon (1000x depth)     Intron (2x depth)               Exon (800x depth)
[w0][w1][w2][w3]       [             w4             ]  [w5][w6][w7]
└─── ~4 MiB compressed each; strictly disjoint emit_interval [start, end] ───┘
```

Unlike single-threaded `pysam`/`rust-htslib` `pileup()` iterators, each worker owns a disjoint `task.emit_interval` (`[start, end]`) and reuses a thread-local `scratch[pos - start]` buffer across windows.
