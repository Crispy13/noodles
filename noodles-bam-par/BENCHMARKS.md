# Benchmarks

All numbers on this page were measured on one machine: AMD Ryzen 7 5800X, 12 logical CPUs, CRC32
verification on. "12 threads vs 12 threads" means both sides use 12 threads. Each section says
where its numbers come from. Numbers are copied from the output files, not rounded or computed
again, except that ratios in prose are the ratio of two numbers in the table next to them.
Older numbers had no output files to check them against and are no longer listed; the README of
commit `5fe581b32` has them.

## Contents

- [Against stock noodles-bam](#against-stock-noodles-bam)
  - [The fast API against stock `noodles-bam`, 12 threads vs 12 threads](#the-fast-api-against-stock-noodles-bam-12-threads-vs-12-threads)
  - [The `io` API against stock `noodles-bam`](#the-io-api-against-stock-noodles-bam)
  - [Chunk target for mid-size regions (`7cc71fdcd`)](#chunk-target-for-mid-size-regions-7cc71fdcd)
  - [Noodles names, opening without an index, cancellation (`e1dedbb8a`)](#noodles-names-opening-without-an-index-cancellation-e1dedbb8a)
- [Pileup and planner changes](#pileup-and-planner-changes)
  - [Current state](#current-state)
  - [Setup](#setup)
  - [Site tasks stay in one index leaf (`af10821e1`)](#site-tasks-stay-in-one-index-leaf-af10821e1)
  - [The depth cap counts per region (`d23c7c19a`)](#the-depth-cap-counts-per-region-d23c7c19a)
  - [Region tasks stop streaming between distant short regions (`db5946748`)](#region-tasks-stop-streaming-between-distant-short-regions-db5946748)
  - [Multi-BAM site tasks stay in one index leaf (`db5946748`)](#multi-bam-site-tasks-stay-in-one-index-leaf-db5946748)
  - [Multi-BAM site tasks run in the single reader's order (`7b9c5adfb`)](#multi-bam-site-tasks-run-in-the-single-readers-order-7b9c5adfb)

## Against stock noodles-bam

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

### Chunk target for mid-size regions (`7cc71fdcd`)

Source: `tmp/c8a_final/onembp4_new_1.txt`, `onembp4_new_2.txt` (this code) and `onembp4_old_1.txt`,
`onembp4_old_2.txt` (the code before this change). Program: `one_mbp_bench`, input
`chr20_slice.bam`. This one used **4 threads**, not 12. 30 regions of 1 Mbp, median of 5, ms for all 30 regions.
"Explicit 4 MiB+1" is the old fixed chunk target. "Default" is what a reader without an explicit
target does: before this change the same as the explicit one, now adaptive (7 parts per region
instead of 3). Records, depth and pileup sums are checked equal in the files.

| Call | Before, default | Now, explicit 4 MiB+1 | Now, default |
|---|---:|---:|---:|
| `par_depth` | 349.3 / 390.8 | 361.7 / 358.0 | 162.2 / 162.0 |
| `pileup` | 952.8 / 973.4 | 962.7 / 945.1 | 424.1 / 422.0 |
| `par_query_fold` | 337.6 / 328.8 | 335.7 / 334.5 | 141.7 / 140.6 |
| `par_query_to_writer`, 10 regions | 461.6 / 450.6 | 475.5 / 463.9 | 237.8 / 236.7 |

(`run 1 / run 2`.) The output of `par_query_to_writer` is 35999183 bytes with the old plan and
36003976 bytes with the default plan, with 614015 records in both.

### Noodles names, opening without an index, cancellation (`e1dedbb8a`)

This change did not aim at speed. Source: `tmp/c8c2/b/` (every benchmark, 2 alternating rounds,
against `tmp/bins_B`, the code before `5fe581b32`) and `tmp/c8c2/re/` (`write_bench` and
`stream_bench` again, 4 rounds). In the 2-round run no timing row of this crate was more than 5%
slower. The `ergo_bench` rows of this crate that moved were faster (for example
`query().read_record` over the whole file, 426.25 / 381.69 -> 316.96 / 448.58 ms); the one slower
row was rust-htslib's own (`fetch + read`, 830.04 / 796.23 -> 866.38 / 937.46 ms). In the 4-round
reruns no timing row moved more than 5%.

## Pileup and planner changes

### Current state

The code after the last entry below, `chr20_slice.bam`, 12 threads on both sides, CRC32 on, the
site sets A, B and C described below. Median ms, rounds 1 to 4. Source:
`tmp/sc/rr/batched_new_{1..4}.txt` (`batched_pileup_bench`) and
`tmp/round_sched/probe_new_{1,2}.txt` (`sites_probe multi`, 2 rounds).

| Sites | best rust-htslib batch | `par_pileup_sites` | `par_fetch_regions`, 2,000 bp regions | `MultiBamReader::par_pileup_sites`, 2 BAMs |
|---|---:|---:|---:|---:|
| A | 21.2 / 20.5 / 19.9 / 19.0 | 12.5 / 13.4 / 13.7 / 12.1 | 11.4 / 12.0 / 11.2 / 11.0 | 21.4 / 20.8 |
| B | 90.6 / 96.2 / 95.8 / 87.5 | 21.3 / 22.3 / 22.6 / 20.5 | 18.4 / 20.2 / 19.6 / 19.8 | 38.2 / 37.2 |
| C | 50.1 / 51.2 / 51.5 / 52.6 | 22.1 / 22.2 / 22.7 / 22.5 | 17.2 / 18.7 / 17.5 / 16.9 | 34.4 / 35.4 |

`par_fetch_regions` returns records, the other three pileup columns. The multi column reads both
BAMs; one `par_pileup_sites` run over one of them is in the third column.

### Setup

All rows here use `tmp/bench_data/chr20_slice.bam`, 12 threads on both sides, CRC32 on. Each
change is measured against the code just before it, old and new alternating. Three sets of 1-bp
sites recur:

- **A**: 10,000 sparse sites in clusters of 5.
- **B**: 19,600 sites on deep hotspot exons.
- **C**: 50,000 sites in clusters of 10.

How the site rows batch (`batched_pileup_bench`): rust-htslib gets the sites grouped into
500, 2,000 and 10,000 bp batches by the same `build_batches` function the `par_pileup_windows`
and batched `par_fetch_regions` rows use, runs `fetch` + `pileup` per batch on 12 pre-opened
readers, and the fastest of the three batch sizes is the baseline of every row. Both sides run
with unlimited `max_depth`. `par_pileup_sites` and the 1-bp `par_fetch_regions` rows get the raw
1-bp sites and group them themselves.

### Site tasks stay in one index leaf (`af10821e1`)

`par_pileup_sites` used to join sites that were close in compressed bytes, so a task could stream
every block between two distant sites. Now only sites of one index leaf (16 kb for a BAI) share a
task. Source: `tmp/c8st/b/batched_{old,new}_{1,2}.txt` (old is `859837978`). Median ms,
`run 1 / run 2`:

| Sites | `par_pileup_sites` before | `par_pileup_sites` after | best rust-htslib batch (before runs / after runs) |
|---|---:|---:|---:|
| A | 32.1 / 32.2 | **11.7 / 12.4** | 18.5 / 18.3, 18.4 / 18.7 |
| B | 39.1 / 35.6 | **20.1 / 20.0** | 84.7 / 87.3, 89.6 / 86.0 |
| C | 51.7 / 50.3 | **21.0 / 24.4** | 49.2 / 47.4, 48.0 / 44.4 |

The other benchmarks were run (`tmp/c8st/b/`, rerun 4 rounds in `tmp/c8st/re/`) and did not move
beyond noise; the whole-file `ergo_bench` rows that read 5-8% slower ran the same instructions in a
control build with the rule switched off (`tmp/c8st/ctl/`).

### The depth cap counts per region (`d23c7c19a`)

At the default cap (`max_depth` 8000 on both sides), `par_pileup_sites` now follows rust-htslib's
`fetch` + `pileup` per site. "Whole contig" is the earlier rule that ran the admission over the
whole contig. Source: `tmp/depth_rule/cmp2/dc_{old,new}_{1,2}.txt` (tmp tooling
`depth_cap_bench`, rust-htslib at its best batch size). Median ms, `run 1 / run 2`:

| Sites | `par_pileup_sites`, whole contig | `par_pileup_sites`, per region | rust-htslib (whole-contig runs / per-region runs) |
|---|---:|---:|---:|
| A | 22.2 / 22.8 | **12.2 / 11.5** | 18.8 / 19.0, 18.8 / 18.9 |
| B | 41.5 / 41.8 | **21.8 / 23.0** | 87.3 / 86.8, 86.4 / 89.3 |
| C | 42.3 / 40.1 | **20.9 / 22.7** | 51.9 / 48.4, 48.1 / 50.4 |

The same sites as 500 bp windows (`par_pileup_windows`): A 22.6 / 23.0 -> 11.2 / 11.0, B
81.1 / 82.3 -> 61.7 / 62.9, C 44.2 / 43.0 -> 25.0 / 25.0. Site restarts on A, B and C:
304 / 199 / 446 -> 0.

The other benchmarks were run (`tmp/dr/b/`, rerun 4 rounds in `tmp/dr/re/`) and did not move
beyond noise, except that the dense no-cap `par_pileup_windows` rows of `batched_pileup_bench`
read 2-9% slower in some runs with equal instruction counts (noted in `TODO.md`).

### Region tasks stop streaming between distant short regions (`db5946748`)

`par_fetch_regions` and `par_query*` over several regions take a region shorter than an index leaf
into a task only if it starts in a leaf the task already reaches or touches the task's last
region. Source: `tmp/r1/rr/batched_{old,new}_{1..4}.txt` (4 rounds; old is `d23c7c19a`). Rows:
`par_fetch_regions` over the sites grouped into 2,000 bp regions, 64 KiB merge gap. Median ms,
rounds 1 to 4:

| Sites | `par_fetch_regions` before | `par_fetch_regions` after | best rust-htslib batch (after runs) |
|---|---:|---:|---:|
| A | 27.4 / 26.7 / 26.5 / 26.4 | **11.2 / 11.0 / 10.9 / 11.0** | 19.2 / 19.2 / 19.4 / 19.0 |
| B | 20.7 / 21.1 / 21.3 / 20.9 | **18.8 / 19.8 / 18.6 / 18.5** | 89.0 / 87.7 / 90.9 / 89.4 |
| C | 38.3 / 40.4 / 38.5 / 38.7 | **17.8 / 17.3 / 17.4 / 18.2** | 51.7 / 50.1 / 50.0 / 53.1 |

- `region_bench`, `par_fetch_regions` over 3000 regions of 5 kb
  (`tmp/r1/b/region_{old,new}_{1,2}.txt`, 2 rounds): 74.6 / 75.9 -> 64.0 / 63.9 ms.
- Regions of at least a leaf are still grouped by bytes. A first version of the rule cut every
  region into its own task, and `write_bench`'s `par_query_to_writer` over 1000 regions of 16-48 kb
  (level 1, pass-through) went from 169.5 / 167.3 to 212.5 / 216.6 ms (`tmp/nx/b/write_*`). With
  the final rule (`tmp/r1/rr/write_*`, 4 rounds) it is 178.5 / 195.3 / 176.5 / 200.7 before and
  176.4 / 184.8 / 179.4 / 200.5 after; with `recompress(true)` 386.1 / 379.7 / 389.3 / 386.2
  before and 387.8 / 381.4 / 402.7 / 387.1 after.

The other benchmarks were run (`tmp/r1/b/`, rerun 4 rounds in `tmp/r1/rr/`) and did not move
beyond noise.

### Multi-BAM site tasks stay in one index leaf (`db5946748`)

`MultiBamReader::par_pileup_sites` now groups sites like `ParallelReader::par_pileup_sites` above.
No benchmark program covered it, so this is the tmp tooling `sites_probe` in `multi` mode: two
readers of the same BAM, median of 7 runs. "Two single runs" is twice what one
`ParallelReader::par_pileup_sites` run inflates on the same sites. The columns and depths of every
run equal those of the single readers. Source: `tmp/round_multi/multi_probe_before.txt` (one run)
and `tmp/round_multi/multi_probe_final_{1,2}.txt`.

| Sites | blocks inflated before | after | two single runs | multi ms before | after |
|---|---:|---:|---:|---:|---:|
| A | 11,486 | **4,252 / 4,252** | 3,266 | 54.1 | **28.7 / 30.2** |
| B | 8,794 | **7,634 / 7,634** | 7,634 | 41.3 | **36.3 / 36.5** |
| C | 16,860 | **6,864 / 6,864** | 5,732 | 75.2 | **43.2 / 43.4** |

The other benchmarks were run (`tmp/mu/b/`, rerun 4 rounds in `tmp/mu/rr/`) and did not move
beyond noise; the whole-file `ergo_bench` query rows that read 8-14% slower on medians ran the same
number of instructions (`tmp/round_multi/perf_{r1,mu}.txt`).

### Multi-BAM site tasks run in the single reader's order (`7b9c5adfb`)

`MultiBamReader::par_pileup_sites` sorted every task largest first and handed them out one at a
time, so neighbouring small tasks went to different workers and a block they shared was inflated
by both. It now uses the single reader's order (heavy tasks first, the rest in file order, four at
a time). Source: `tmp/round_sched/probe_{old,new}_{1,2}.txt` (`sites_probe multi`, old is
`db5946748`, 2 alternating rounds):

| Sites | blocks inflated before | after | two single runs | multi ms before | after |
|---|---:|---:|---:|---:|---:|
| A | 4,252 / 4,252 | **3,264 / 3,264** | 3,266 | 28.9 / 28.0 | **21.4 / 20.8** |
| B | 7,634 / 7,634 | 7,634 / 7,634 | 7,634 | 36.6 / 36.7 | 38.2 / 37.2 |
| C | 6,864 / 6,864 | **5,718 / 5,718** | 5,732 | 42.5 / 42.7 | **34.4 / 35.4** |

The other benchmarks were run (`tmp/sc/b/`, rerun 4 rounds in `tmp/sc/rr/`) and did not move
beyond noise; the rows that read 5-8% slower are on single-reader paths this change does not touch,
and `write_bench` ran the same number of instructions on both builds
(`tmp/round_sched/perf_w_{mu,sc}.txt`).
