# Benchmarks

All numbers on this page were measured on one machine: AMD Ryzen 7 5800X, 12 logical CPUs, CRC32
verification on. "12 threads vs 12 threads" means both sides use 12 threads. Each section says
where its numbers come from. Numbers are copied from the output files, not rounded or computed
again, except that ratios in prose are the ratio of two numbers in the table next to them.
Older numbers had no output files to check them against and are no longer listed; the README of
commit `5fe581b32` has them.

## Contents

- [Current state](#current-state)
  - [Where this crate is not faster](#where-this-crate-is-not-faster)
  - [Site pileup, summary](#site-pileup-summary)
  - [Site pileup and fetch: every row](#site-pileup-and-fetch-every-row)
  - [Pileup with the default depth cap](#pileup-with-the-default-depth-cap)
  - [Deep sites, about 8000x](#deep-sites-about-8000x)
  - [Many BAMs](#many-bams)
  - [Reading records](#reading-records)
  - [Region queries](#region-queries)
  - [Writing](#writing)
  - [Chunk target sweep](#chunk-target-sweep)
- [Against stock noodles-bam](#against-stock-noodles-bam)
  - [The fast API against stock `noodles-bam`, 12 threads vs 12 threads](#the-fast-api-against-stock-noodles-bam-12-threads-vs-12-threads)
  - [The `io` API against stock `noodles-bam`](#the-io-api-against-stock-noodles-bam)
  - [Chunk target for mid-size regions (`7cc71fdcd`)](#chunk-target-for-mid-size-regions-7cc71fdcd)
  - [Noodles names, opening without an index, cancellation (`e1dedbb8a`)](#noodles-names-opening-without-an-index-cancellation-e1dedbb8a)
- [Pileup and planner changes](#pileup-and-planner-changes)
  - [Setup](#setup)
  - [Site tasks stay in one index leaf (`af10821e1`)](#site-tasks-stay-in-one-index-leaf-af10821e1)
  - [The depth cap counts per region (`d23c7c19a`)](#the-depth-cap-counts-per-region-d23c7c19a)
  - [Region tasks stop streaming between distant short regions (`db5946748`)](#region-tasks-stop-streaming-between-distant-short-regions-db5946748)
  - [Multi-BAM site tasks stay in one index leaf (`db5946748`)](#multi-bam-site-tasks-stay-in-one-index-leaf-db5946748)
  - [Multi-BAM site tasks run in the single reader's order (`7b9c5adfb`)](#multi-bam-site-tasks-run-in-the-single-readers-order-7b9c5adfb)
  - [Fetch admission skips the end heap before a region's first base](#fetch-admission-skips-the-end-heap-before-a-regions-first-base)

## Current state

Every benchmark of the full run (`tmp/c8_bench_all.sh`) on the code of `7b9c5adfb`. Unless a
table says otherwise: input `tmp/bench_data/chr20_slice.bam` (297.8 MiB), 12 threads on both
sides, CRC32 on. A cell is `round 1 / round 2 / ...`: 2 rounds from `tmp/sc/b/`, or 4 where the
program was run again (`tmp/sc/rr/`). Each table names its program and files.

### Where this crate is not faster

- **One window per 1-bp site** in `par_pileup_windows` is slower than rust-htslib on 500 bp
  batches (A 25.6-28.1 against 19.2-21.3 ms, B 234.1-254.9 against 98.0-110.8 ms). Pass sites
  to `par_pileup_sites` (A 12.1-13.7 ms) or group them into windows first.
- **`bam_records().par_bridge()`** takes 2917.98-3048.20 ms on the whole file, against
  573.34-647.18 ms for stock noodles: rayon's bridge pulls one record at a time through a lock.
  Use `par_records()` or a `par_fold_*` call.
- **Heavy work in a pull loop** runs on the caller's thread: `bam_records()` 1538.66-1680.86 ms
  against stock 1721.01-1820.65 ms. The same work on the workers takes 271.58-329.72 ms.
- **`raw_records()` on an unindexed long-read BAM**: 305.3-310.0 ms against stock 239.6-244.2 ms,
  of which 190.2-193.8 ms is planning before the first record (noted in `TODO.md`).
  `par_fold_records` on the same file takes 116.0-116.5 ms.
- **A CSI written by noodles** is slower on small regions than a BAI or an htslib CSI (300 x 1 kb:
  263.2-265.9 against 110.3-111.7 and 166.7-168.3 ms). Probably the cost of a workaround: the
  `loffset`s of that CSI are not usable, so this crate reads the ancestor bins' chunks from
  their start (`TODO.md`; the share of this cost was not measured).
- **Writing**: `write_raw_record` at level 1 (900.2-1051.1 ms) is not faster than stock
  (862.7-1011.5) or rust-htslib (855.5-965.2); `write_record` and `write_alignment_record` are
  at most as fast as stock (level 1: 70.3-79.5 against 65.5-70.1 ms). The gains are in reading
  and writing together (pipe, subset), below.
- **`MultiBamReader::par_pileup`** (`multi_mid_bench`) has no other library to compare with.

### Site pileup, summary

The site sets A, B and C are described under [Setup](#setup). Median ms, rounds 1 to 4. Source:
`tmp/sc/rr/batched_new_{1..4}.txt` (`batched_pileup_bench`) and
`tmp/round_sched/probe_new_{1,2}.txt` (`sites_probe multi`, 2 rounds).

| Sites | best rust-htslib batch | `par_pileup_sites` | `par_fetch_regions`, 2,000 bp regions | `MultiBamReader::par_pileup_sites`, 2 BAMs |
|---|---:|---:|---:|---:|
| A | 21.2 / 20.5 / 19.9 / 19.0 | 12.5 / 13.4 / 13.7 / 12.1 | 11.4 / 12.0 / 11.2 / 11.0 | 21.4 / 20.8 |
| B | 90.6 / 96.2 / 95.8 / 87.5 | 21.3 / 22.3 / 22.6 / 20.5 | 18.4 / 20.2 / 19.6 / 19.8 | 38.2 / 37.2 |
| C | 50.1 / 51.2 / 51.5 / 52.6 | 22.1 / 22.2 / 22.7 / 22.5 | 17.2 / 18.7 / 17.5 / 16.9 | 34.4 / 35.4 |

`par_fetch_regions` returns records, the other three pileup columns. The multi column reads both
BAMs; one `par_pileup_sites` run over one of them is in the third column.

### Site pileup and fetch: every row

All rows of `batched_pileup_bench` for the site sets A, B and C
(`tmp/sc/rr/batched_new_{1..4}.txt`, 4 rounds, median ms of 3). The rust-htslib rows run
`fetch` + `pileup` per batch on 12 pre-opened readers; the windows and the batched
`par_fetch_regions` rows get the same batches. "1-bp" rows get the raw sites, one region each.

| Row | A | B | C |
|---|---:|---:|---:|
| rust-htslib, 500 bp batches | 21.2 / 21.3 / 20.0 / 19.2 | 109.5 / 110.8 / 103.3 / 98.0 | 61.5 / 66.6 / 63.4 / 58.7 |
| rust-htslib, 2,000 bp batches | 21.7 / 20.5 / 19.9 / 19.0 | 101.2 / 102.7 / 100.7 / 92.4 | 50.1 / 51.2 / 57.3 / 52.6 |
| rust-htslib, 10,000 bp batches | 21.8 / 21.6 / 20.4 / 19.6 | 90.6 / 96.2 / 95.8 / 87.5 | 50.9 / 51.9 / 51.5 / 56.7 |
| `par_pileup_sites`, 1-bp sites | 12.5 / 13.4 / 13.7 / 12.1 | 21.3 / 22.3 / 22.6 / 20.5 | 22.1 / 22.2 / 22.7 / 22.5 |
| `par_pileup_windows`, 1-bp sites | 28.1 / 27.6 / 27.1 / 25.6 | 244.0 / 254.9 / 246.8 / 234.1 | 113.7 / 119.9 / 107.9 / 108.4 |
| `par_pileup_windows`, 500 bp | 11.8 / 12.0 / 11.1 / 10.7 | 64.0 / 67.0 / 64.5 / 61.3 | 30.0 / 27.6 / 25.3 / 24.2 |
| `par_pileup_windows`, 2,000 bp | 12.0 / 11.1 / 11.5 / 10.8 | 56.7 / 59.6 / 59.4 / 53.8 | 25.4 / 26.8 / 25.4 / 24.2 |
| `par_pileup_windows`, 10,000 bp | 12.3 / 12.0 / 12.0 / 11.1 | 50.6 / 52.9 / 51.9 / 47.1 | 25.4 / 26.5 / 25.7 / 25.4 |
| `par_fetch_regions`, 1-bp sites, 64 KiB gap | 12.4 / 12.9 / 12.2 / 11.4 | 19.9 / 20.6 / 20.6 / 19.4 | 20.6 / 21.8 / 21.5 / 22.6 |
| `par_fetch_regions`, 1-bp sites, 256 KiB gap | 12.1 / 13.3 / 11.6 / 12.1 | 20.5 / 21.0 / 21.2 / 20.7 | 18.2 / 20.9 / 20.2 / 20.8 |
| `par_fetch_regions`, 1-bp sites, 512 KiB gap | 12.0 / 13.1 / 11.8 / 10.9 | 20.8 / 22.3 / 22.3 / 20.7 | 20.2 / 21.1 / 21.5 / 19.9 |
| `par_fetch_regions`, 2,000 bp, 64 KiB gap | 11.4 / 12.0 / 11.2 / 11.0 | 18.4 / 20.2 / 19.6 / 19.8 | 17.2 / 18.7 / 17.5 / 16.9 |
| `par_fetch_regions`, 2,000 bp, 256 KiB gap | 11.2 / 10.9 / 11.0 / 10.7 | 18.7 / 20.8 / 19.8 / 17.9 | 18.8 / 17.7 / 17.3 / 17.0 |
| `par_fetch_regions`, 10,000 bp, 64 KiB gap | 11.2 / 11.5 / 11.2 / 10.4 | 18.2 / 19.3 / 19.6 / 17.9 | 17.2 / 18.0 / 17.4 / 16.5 |
| `par_fetch_regions`, 10,000 bp, 256 KiB gap | 11.4 / 11.3 / 10.9 / 11.5 | 18.5 / 20.0 / 19.0 / 18.2 | 17.2 / 17.4 / 17.5 / 16.7 |

### Pileup with the default depth cap

`depth_cap_bench`, `max_depth` 8000 on both sides (`tmp/sc/rr/depthcap_new_{1..4}.txt`, 4 rounds,
median ms of 5). "Tiles" are 64,275 touching 1 kb tiles over `chr20:60001-64334115`; "whole" is
that one region, which rust-htslib reads in 12 equal fetched chunks.

| Sites | rust-htslib, best batch | rust-htslib, one fetch per site | `par_pileup_sites` | `par_pileup_windows`, 500 bp |
|---|---:|---:|---:|---:|
| A | 19.5 / 21.4 / 19.7 / 19.0 | 91.1 / 94.8 / 93.6 / 86.4 | 11.4 / 12.5 / 12.0 / 11.4 | 11.0 / 12.4 / 11.4 / 10.9 |
| B | 90.9 / 96.5 / 90.0 / 87.3 | 437.9 / 472.0 / 443.6 / 431.2 | 21.8 / 22.8 / 22.7 / 20.7 | 61.7 / 69.3 / 64.3 / 61.9 |
| C | 50.1 / 52.3 / 51.6 / 50.5 | 459.0 / 533.5 / 468.0 / 455.5 | 22.4 / 25.7 / 23.3 / 23.4 | 24.2 / 27.3 / 26.4 / 25.0 |

| Run | rust-htslib | `pileup_regions(&tiles)` / `pileup(&region)` | `par_pileup_windows(&tiles)` |
|---|---:|---:|---:|
| Tiles | 2501.6 / 2825.0 / 2571.0 / 2496.7 | 357.4 / 397.0 / 376.1 / 357.7 | 353.6 / 417.5 / 372.9 / 354.5 |
| Whole | 1628.8 / 1758.6 / 1643.3 / 1623.5 | 356.0 / 448.7 / 362.6 / 349.2 | - |

Dense pileup over `chr20:1-20000000` in 54 byte-balanced windows (`batched_pileup_bench` workload D,
same files): rust-htslib 302.1 / 314.5 / 296.9 / 282.5 ms, `par_pileup_windows` 103.1 / 94.7 / 91.3
/ 88.9 ms.

### Deep sites, about 8000x

`depth_cap_bench <bam> 5 --sites <tsv> --uncapped` on a generated BAM
(`tmp/fair_12t_bench/src/bin/gen_deep_sites.rs`, seed 20261215, `tmp/bench_data/deep_sites.bam`,
509.4 MB, 5,025,333 reads). It has one 50 Mbp contig with 400 targets of 150-250 bp about 100 kb
apart, at 2,000x, 8,000x or 12,000x (113, 157 and 130 targets). Reads are 150 bp, with 1%
mismatches, a 1-3 bp indel in 2% of them and 3% flagged duplicates. "Sparse" has 3 sites per
target plus 120 sites between targets (1,320 sites); "dense" has 20 per target plus the same 120
(8,120 sites). Files `tmp/ea/deep/{sparse,dense}_new_{1..4}.txt`, 4 rounds, median ms of 5 (one
fetch per site: median of 3).

| Sites | Cap | rust-htslib, best batch | rust-htslib, one fetch per site | `par_pileup_sites` | `par_pileup_windows`, 500 bp |
|---|---|---:|---:|---:|---:|
| Sparse | 8000 | 927.2 / 888.2 / 875.0 / 893.4 | 1551.3 / 1514.9 / 1510.8 / 1552.2 | 180.0 / 179.8 / 179.8 / 183.1 | 311.7 / 309.3 / 306.2 / 314.2 |
| Sparse | none | 1379.7 / 1350.6 / 1330.3 / 1332.1 | 2260.8 / 2202.5 / 2150.9 / 2230.4 | 190.9 / 184.9 / 184.2 / 186.4 | 416.3 / 410.8 / 398.8 / 399.8 |
| Dense | 8000 | 1378.7 / 1274.5 / 1289.1 / 1293.5 | 11239.7 / 10668.7 / 10641.6 / 10740.4 | 375.6 / 349.8 / 344.8 / 348.4 | 504.0 / 477.3 / 472.8 / 478.2 |
| Dense | none | 2117.3 / 1986.1 / 2047.4 / 2002.2 | 18482.0 / 15009.6 / 15257.5 / 15482.6 | 344.3 / 320.0 / 312.8 / 321.2 | 713.1 / 675.5 / 671.6 / 674.7 |

Without a cap, every depth is the same on both sides. With the cap, the bench's reader leaves out
duplicates before the cap is applied, while rust-htslib counts them toward the cap and skips them
when it tallies, so the capped depths differ. With `--same-filter` both sides count duplicates
toward the cap: then `par_pileup_sites` gives the same counts as one rust-htslib fetch per site,
and `par_pileup_windows` the same as rust-htslib's 500 bp batches, at every site of both sets
(`tmp/deep_sites/parity_{sparse,dense}.txt`, 1 round). No row restarted a window.

On the dense set, `par_pileup_sites` is still slower with the cap than without it, although it
admits fewer reads, but by less than before
([Fetch admission skips the end heap before a region's first base](#fetch-admission-skips-the-end-heap-before-a-regions-first-base);
`TODO.md`, Pileup).

### Many BAMs

`multi_bam_panel_bench` (`tmp/sc/b/panel_new_{1,2}.txt`, 2 rounds, best of 3): 28 generated panel
BAMs (370.3 MiB), 6,135 sites on 23 contigs, full read materialisation, results checked equal.
rust-htslib runs batched `fetch` + `pileup` tasks over all BAMs on 12 threads.

| Run | ms |
|---|---:|
| rust-htslib, batched | 3714.7 / 3782.2 |
| one BAM after another, 12 threads each (`.threads(12)`, `par_pileup_sites`) | 2419.1 / 2485.4 |
| one shared pool, `readers.par_iter()` + `par_pileup_sites` | 2293.5 / 2300.3 |
| one shared pool, `readers.par_iter()` + `par_pileup_sites_fold` and `decode_*_into` | 766.3 / 776.6 |

`multi_mid_bench` (`tmp/sc/b/mid_new_{1,2}.txt`, 2 rounds): `MultiBamReader::par_pileup` over 10
regions: `chr20_slice.bam` opened 2, 8 or 28 times on one shared pool of 12 threads. Median ms of 5
for all 10 regions. No other library is measured here.

| BAMs | 50 kb | 100 kb | 300 kb | 1 Mbp |
|---|---:|---:|---:|---:|
| 2 | 49.3 / 52.9 | 84.6 / 88.2 | 217.3 / 211.1 | 299.8 / 310.7 |
| 8 | 175.7 / 178.4 | 322.2 / 327.7 | 855.2 / 839.6 | 1201.7 / 1209.2 |
| 28 | 654.6 / 693.8 | 1215.3 / 1220.9 | 3578.4 / 3581.3 | 6628.4 / 6779.2 |

### Reading records

`pull_bench` (`tmp/sc/b/pull_new_{1,2}.txt`, 2 rounds, median ms of 5): the whole file through
a `mapped_primary` + MAPQ >= 20 filter (3,548,664 records kept), one loop on the caller's thread.

| Loop | ms |
|---|---:|
| stock `MultithreadedReader` + `read_record` | 530.7 / 539.2 |
| `raw_records()`, owned `RawRecord` | 161.1 / 172.4 |
| `raw_records()`, reused buffer (`next_into`) | 157.9 / 161.5 |
| `bam_records()`, owned `bam::Record` | 205.4 / 214.4 |
| `bam_records()`, reused `Record` (`next_into`) | 165.6 / 175.7 |

`ergo_bench` whole file (`tmp/sc/rr/ergo_new_{1..4}.txt`, 4 rounds, median ms of 5), no filter,
6,337,700 records. Light work reads the flags; heavy work also counts GC, sums qualities and
hashes the CIGAR. The two "workers" rows are a stand-in for `par_records()` written in the bench
with `par_map_chunks`.

| Loop | light | heavy |
|---|---:|---:|
| stock `MultithreadedReader` `records()` | 647.18 / 573.34 / 588.09 / 591.65 | 1742.21 / 1820.65 / 1766.74 / 1721.01 |
| `bam_records()` `for` loop | 391.53 / 387.27 / 369.18 / 327.86 | 1607.13 / 1680.86 / 1651.56 / 1538.66 |
| `bam_records().next_into()` | 232.93 / 261.77 / 259.40 / 228.80 | 1454.95 / 1530.50 / 1487.91 / 1396.83 |
| `bam_records().par_bridge()` (rayon) | 2997.21 / 3048.20 / 2983.95 / 2917.98 | 3331.84 / 3357.38 / 3288.30 / 3128.60 |
| owned `bam::Record` on the workers | 159.54 / 154.17 / 149.63 / 149.14 | 329.72 / 329.37 / 312.78 / 301.50 |
| reused `bam::Record` on the workers | 135.92 / 138.93 / 130.69 / 130.45 | 305.33 / 299.89 / 279.97 / 271.58 |

Streaming from a `Read` with `StreamReader` (`stream_bench`, `tmp/sc/b/stream_new_{1,2}.txt`,
2 rounds, median ms of 5, same filter as `pull_bench`):

| Input | stock `MultithreadedReader` | `StreamReader` |
|---|---:|---:|
| File | 544.2 / 542.9 | 287.2 / 280.7 |
| Pipe | 838.7 / 856.5 | 351.4 / 372.9 |

Long reads without an index (`longread_bench`, `tmp/bench_data/longread.bam`, 300.9 MiB, 1,128
records made by `gen_longread`; `tmp/sc/b/long_new_{1,2}.txt`, 2 rounds, median ms of 5):

| Run | ms |
|---|---:|
| stock `MultithreadedReader` + `read_record` | 239.6 / 244.2 |
| `par_fold_records` | 116.5 / 116.0 |
| `raw_records()` creation alone (planning the unindexed file) | 190.2 / 193.8 |
| `raw_records().next_into`, creation included | 310.0 / 305.3 |

### Region queries

`ergo_bench` regions (`tmp/sc/rr/ergo_new_{1..4}.txt`, 4 rounds, median ms of 5), random regions
with a fixed seed, light work. The two `query()` rows are a stand-in written in the bench with
`par_query_ordered` (workers fill a buffer per task, the caller decodes in order); the shipped
`ParallelReader::query` is measured in [the fast API
table](#the-fast-api-against-stock-noodles-bam-12-threads-vs-12-threads).

| Reader | 300 x 1 kb | 100 x 100 kb | 10 x 5 Mbp | 1 x 64 Mbp |
|---|---:|---:|---:|---:|
| noodles `query().records()`, 1 thread | 343.07 / 361.54 / 344.92 / 332.58 | 339.29 / 352.70 / 350.36 / 339.85 | 806.47 / 823.47 / 841.80 / 798.15 | 1493.46 / 1519.25 / 1492.84 / 1451.17 |
| noodles `MultithreadedReader` `query().records()` | 2558.00 / 2727.88 / 2728.10 / 2552.36 | 1012.85 / 1033.25 / 1023.48 / 984.44 | 453.43 / 456.44 / 468.16 / 458.45 | 639.52 / 688.61 / 679.80 / 691.61 |
| rust-htslib `fetch` + `read` | 195.97 / 201.00 / 204.82 / 194.27 | 219.66 / 221.80 / 218.55 / 213.70 | 512.66 / 513.30 / 512.14 / 505.29 | 856.50 / 802.93 / 841.63 / 875.40 |
| `par_query_fold` | 117.17 / 121.70 / 123.02 / 118.03 | 136.85 / 140.66 / 141.12 / 138.00 | 78.30 / 77.09 / 130.71 / 73.55 | 116.17 / 115.91 / 110.18 / 112.42 |
| stand-in `query().records()`, owned `bam::Record` | 123.25 / 127.50 / 128.31 / 138.44 | 224.68 / 244.13 / 252.33 / 229.73 | 351.95 / 293.21 / 331.69 / 279.68 | 478.79 / 503.00 / 499.92 / 456.84 |
| stand-in `query().read_record` | 120.97 / 125.82 / 125.19 / 122.60 | 214.70 / 233.65 / 223.54 / 203.71 | 289.95 / 232.83 / 259.07 / 300.98 | 371.26 / 424.24 / 443.09 / 387.92 |

`region_bench` (`tmp/sc/b/region_new_{1,2}.txt`, 2 rounds, median ms of 7), `chr20:60001-64334007`:

| Run | ms |
|---|---:|
| `par_fetch_regions`, 3,000 regions of 5 kb | 66.9 / 67.7 |
| 300 `par_query_fold` calls one after another, 5 kb each | 147.7 / 150.0 |
| `par_fold_records` over the whole indexed file | 105.6 / 111.0 |

BAI against CSI (`csi_bench`, `tmp/sc/b/csi_new_{1,2}.txt`, 2 rounds, median ms of 5):
`par_query_fold` counting records, with the BAI, a CSI written by htslib and a CSI written by
noodles (min_shift 14, depth 5), all three for the same BAM.

| Regions | BAI | CSI (htslib) | CSI (noodles) |
|---|---:|---:|---:|
| 300 x 1 bp | 107.2 / 108.6 | 163.3 / 164.3 | 262.5 / 258.6 |
| 300 x 1 kb | 110.3 / 111.7 | 166.7 / 168.3 | 265.9 / 263.2 |
| 100 x 100 kb | 129.7 / 128.0 | 149.6 / 149.3 | 186.5 / 185.2 |
| 30 x 1 Mbp | 84.7 / 83.7 | 101.3 / 101.6 | 113.8 / 117.0 |
| 1 x 60 Mbp | 94.1 / 95.0 | 96.9 / 95.5 | 99.2 / 98.0 |

### Writing

`bam_io_bench` (`tmp/sc/rr/bamio_new_{1..4}.txt`, 4 rounds, median ms of 3), `mapped_primary` +
MAPQ >= 20 filter:

| Run | stock noodles | rust-htslib | `noodles-bam-par` |
|---|---:|---:|---:|
| BAM -> BAM, filter + write | 1789.3 / 1797.3 / 1809.4 / 1679.2 | 1801.0 / 1937.5 / 1705.0 / 1453.8 | 1065.0 / 1101.2 / 1024.5 / 982.5 |
| Streaming read (`StreamReader`) | 547.8 / 562.4 / 562.2 / 511.4 | - | 313.9 / 343.7 / 325.2 / 293.7 |
| Sequence + quality to ASCII (FASTQ-style), `RecordRefExt` `decode_*_into` | 247.6 / 254.8 / 258.1 / 234.1 | - | 128.5 / 135.4 / 122.3 / 121.8 |

`write_bench` (`tmp/sc/rr/write_new_{1..4}.txt`, 4 rounds, median ms of 5), output to `/dev/shm`.
"Raw" writes 6,337,700 pre-loaded records; "record" writes 300,000; "pipe" reads and writes the
whole file; "subset" copies BGZF blocks it does not need to change (pass-through) unless
`recompress(true)` is set.

| Run | stock noodles | rust-htslib | `noodles-bam-par` |
|---|---:|---:|---:|
| raw, level 1 | 1002.9 / 1011.5 / 895.0 / 862.7 | 895.9 / 965.2 / 864.9 / 855.5 | 1017.0 / 1051.1 / 960.4 / 900.2 (`write_raw_record`) |
| record (`bam::Record`), level 1 | 67.7 / 70.1 / 65.8 / 65.5 | - | 74.0 / 79.5 / 71.6 / 70.3 |
| record (`RecordBuf`), level 1 | 109.8 / 120.2 / 105.0 / 105.3 | - | 113.6 / 131.3 / 110.7 / 112.3 |
| pipe, level 1 | 2011.1 / 2167.1 / 1905.5 / 1903.9 | 1494.1 / 1690.1 / 1420.3 / 1415.5 | 1485.9 / 1729.6 / 1397.3 / 1370.7 (`raw_records` -> `write_raw_record`) |
| raw, level 6 | 1849.5 / 2150.6 / 1799.8 / 1725.2 | 2395.5 / 2555.2 / 2154.5 / 2115.2 | 1883.9 / 2297.7 / 1883.9 / 1785.9 (`write_raw_record`) |
| record (`bam::Record`), level 6 | 104.8 / 107.7 / 95.9 / 93.3 | - | 111.1 / 111.3 / 100.0 / 93.7 |
| record (`RecordBuf`), level 6 | 131.3 / 134.5 / 112.5 / 116.3 | - | 132.3 / 146.3 / 124.4 / 121.3 |
| pipe, level 6 | 2599.4 / 2777.6 / 2475.1 / 2464.3 | 2735.3 / 3150.9 / 2331.1 / 2302.8 | 2269.1 / 2388.7 / 2065.0 / 2053.9 (`raw_records` -> `write_raw_record`) |

| Subset | rust-htslib | pass-through | `recompress(true)` |
|---|---:|---:|---:|
| whole contig, level 1 | 1563.4 / 1656.1 / 1566.6 / 1488.9 | 295.3 / 316.6 / 276.9 / 274.7 | 722.6 / 994.5 / 680.6 / 679.2 |
| keep-all filter, level 1 | 1517.8 / 1658.5 / 1504.7 / 1397.3 | 281.6 / 303.4 / 269.9 / 263.0 | 751.9 / 812.8 / 721.1 / 672.0 |
| 1000 regions, level 1 | 1446.4 / 1480.5 / 1436.9 / 1385.1 | 185.8 / 190.5 / 179.9 / 170.9 | 403.2 / 423.3 / 387.4 / 373.4 |
| whole contig, level 6 | 2767.2 / 2934.2 / 2569.3 / 2303.9 | 295.9 / 332.2 / 311.4 / 277.6 | 1674.2 / 1717.9 / 1616.8 / 1536.5 |
| keep-all filter, level 6 | 2811.6 / 2894.3 / 2533.2 / 2292.4 | 271.4 / 293.4 / 285.2 / 261.4 | 1642.5 / 1662.2 / 1606.0 / 1533.0 |
| 1000 regions, level 6 | 1830.3 / 1857.1 / 1766.3 / 1603.5 | 203.2 / 217.2 / 215.9 / 195.9 | 849.8 / 858.7 / 834.5 / 800.0 |

### Chunk target sweep

`chunk_sweep` (`tmp/sc/b/chunk_new_{1,2}.txt`, 2 rounds, median ms): the same calls with an explicit
chunk target in KiB. Tuning data: the default target is adaptive and is not one of these rows.

| Regions | target KiB | `par_depth` | `pileup().for_each` | `par_query_fold` |
|---|---:|---:|---:|---:|
| 30 x 1 Mbp | 4096 | 119.0 / 115.8 | 334.4 / 327.4 | 101.8 / 101.9 |
| 30 x 1 Mbp | 1024 | 164.6 / 163.4 | 435.2 / 435.8 | 150.3 / 149.4 |
| 30 x 1 Mbp | 512 | 136.4 / 133.7 | 378.1 / 376.3 | 115.1 / 123.0 |
| 30 x 1 Mbp | 256 | 109.8 / 111.9 | 311.5 / 327.5 | 95.9 / 101.4 |
| 30 x 1 Mbp | 128 | 101.5 / 107.6 | 292.8 / 301.2 | 93.1 / 95.4 |
| 10 x 5 Mbp | 4096 | 114.6 / 115.3 | 381.4 / 387.1 | 94.2 / 96.8 |
| 10 x 5 Mbp | 1024 | 114.8 / 119.2 | 386.4 / 400.6 | 97.0 / 101.1 |
| 10 x 5 Mbp | 512 | 109.6 / 114.8 | 377.4 / 377.8 | 91.9 / 92.3 |
| 10 x 5 Mbp | 256 | 108.4 / 109.1 | 382.0 / 375.7 | 94.3 / 90.4 |
| 10 x 5 Mbp | 128 | 108.3 / 108.9 | 382.4 / 385.7 | 88.1 / 87.9 |
| 1 x 64 Mbp | 4096 | 161.9 / 163.3 | 449.6 / 434.1 | 116.1 / 109.6 |
| 1 x 64 Mbp | 1024 | 156.8 / 163.4 | 443.1 / 460.3 | 102.4 / 107.6 |
| 1 x 64 Mbp | 512 | 154.0 / 162.8 | 447.4 / 459.7 | 104.3 / 106.0 |
| 1 x 64 Mbp | 256 | 156.2 / 162.6 | 471.1 / 478.4 | 107.5 / 108.4 |
| 1 x 64 Mbp | 128 | 162.3 / 182.8 | 530.2 / 513.1 | 115.9 / 114.2 |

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
`chr20_slice.bam`. This one used **4 threads**, not 12. 30 regions of 1 Mbp, median of 5, ms for all
30 regions. "Explicit 4 MiB+1" is the old fixed chunk target. "Default" is what a reader without an
explicit target does: before this change the same as the explicit one, now adaptive (7 parts per
region instead of 3). Records, depth and pileup sums are checked equal in the files.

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

### Fetch admission skips the end heap before a region's first base

With a depth cap, each site or region of `par_pileup_sites` and `par_pileup_windows` runs its own
admission, which keeps the ends of the reads it kept. Above 1,024 kept reads these ends went into a
heap. A read that starts at or before the region's first base still covers it, so none of these
ends can expire; they now go into a plain vector, and the heap is built only once a read starts
past the first base. For a 1-bp site that never happens. The verdicts do not change. Source:
`depth_cap_bench <bam> 5 --sites <tsv> --uncapped` on `tmp/bench_data/deep_sites.bam` (see
[Deep sites, about 8000x](#deep-sites-about-8000x)), 12 threads on both sides, files
`tmp/ea/deep/{sparse,dense}_{old,new}_{1..4}.txt` (old is `80dbde7c8`, 4 alternating rounds).
Median ms of 5, rounds 1 to 4:

| Sites | Cap | `par_pileup_sites` before | `par_pileup_sites` after | `par_pileup_windows`, 500 bp, before | after |
|---|---|---:|---:|---:|---:|
| Sparse | 8000 | 186.2 / 186.8 / 184.7 / 183.6 | 180.0 / 179.8 / 179.8 / 183.1 | 311.0 / 316.7 / 311.2 / 306.9 | 311.7 / 309.3 / 306.2 / 314.2 |
| Sparse | none | 186.2 / 187.5 / 185.0 / 186.2 | 190.9 / 184.9 / 184.2 / 186.4 | 403.6 / 405.9 / 401.1 / 405.0 | 416.3 / 410.8 / 398.8 / 399.8 |
| Dense | 8000 | 400.9 / 385.1 / 386.9 / 384.2 | **375.6 / 349.8 / 344.8 / 348.4** | 487.1 / 471.3 / 470.1 / 472.3 | 504.0 / 477.3 / 472.8 / 478.2 |
| Dense | none | 330.3 / 322.9 / 315.8 / 395.6 | 344.3 / 320.0 / 312.8 / 321.2 | 710.3 / 678.9 / 664.5 / 676.8 | 713.1 / 675.5 / 671.6 / 674.7 |

Every depth and restart count is the same before and after. With the cap, the dense set is still
slower than without it: the per-site loop and the drop lists remain (`TODO.md`, Pileup).

The other benchmarks were run (`tmp/ea/full/`, 2 rounds; rerun 4 rounds in `tmp/ea/rerun/`) and did
not move beyond noise. The `batched_pileup_bench` site rows that read 5-9% slower run without a cap,
where the changed code is not reached. The capped run on the same 50,000 sites
(`depth_cap_bench` C, `par_pileup_sites`) read 21.9 / 23.0 / 22.6 / 21.7 before and
22.6 / 20.1 / 22.9 / 22.4 after. `htslib_admission_diff all` against real htslib found 0
mismatches before and after, with the same column counts (`tmp/ea/hdiff_{before,after}.txt`).
