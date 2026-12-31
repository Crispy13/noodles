# Benchmarks

All numbers on this page were measured on one machine: AMD Ryzen 7 5800X, 12 logical CPUs, CRC32
verification on. "12 threads vs 12 threads" means both sides use 12 threads. Each section says
where its numbers come from. Numbers are copied from the output files, not rounded or computed
again, except that ratios in prose are the ratio of two numbers in the table next to them.
Older numbers had no output files to check them against and are no longer listed; the README of
commit `5fe581b32` has them.

## Contents

- [How benchmarks are run and compared](#how-benchmarks-are-run-and-compared)
  - [Validation of the method](#validation-of-the-method)
- [Current state](#current-state)
  - [Where this crate is not faster](#where-this-crate-is-not-faster)
  - [Site pileup, summary](#site-pileup-summary)
  - [Site pileup and fetch: every row](#site-pileup-and-fetch-every-row)
  - [Pileup with the default depth cap](#pileup-with-the-default-depth-cap)
  - [Deep sites, about 8000x](#deep-sites-about-8000x)
  - [Many BAMs](#many-bams)
  - [Reading records](#reading-records)
  - [Files without an index](#files-without-an-index)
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
  - [Upstream merge (`2a8298d79`): stock noodles-bgzf readers and writers](#upstream-merge-2a8298d79-stock-noodles-bgzf-readers-and-writers)
  - [The record decoder reads the payload in place](#the-record-decoder-reads-the-payload-in-place)
  - [Each BGZF batch is inflated on one pool thread](#each-bgzf-batch-is-inflated-on-one-pool-thread)
  - [`StreamReader` keeps a batch per pool thread in flight](#streamreader-keeps-a-batch-per-pool-thread-in-flight)
  - [Whole-file planning syncs its oversized chunks in one pass](#whole-file-planning-syncs-its-oversized-chunks-in-one-pass)
  - [Record sync checks each record of a waiting chain once](#record-sync-checks-each-record-of-a-waiting-chain-once)
  - [Record sync skips offsets whose block size cannot be in range](#record-sync-skips-offsets-whose-block-size-cannot-be-in-range)
  - [`ParallelWriter` compresses each batch on one pool thread](#parallelwriter-compresses-each-batch-on-one-pool-thread)
  - [`bgzf::Reader` keeps about 256 KiB in flight per pool thread](#bgzfreader-keeps-about-256-kib-in-flight-per-pool-thread)
  - [A query that starts in the loaded block stops at its own end](#a-query-that-starts-in-the-loaded-block-stops-at-its-own-end)
  - [Queries of nearby regions use blocks again](#queries-of-nearby-regions-use-blocks-again)
  - [Merge of noodles 0.122.0 (`beb1c9640`): no confirmed effect](#merge-of-noodles-01220-beb1c9640-no-confirmed-effect)
  - [Region scans fail at a contig number that is not in the header: no confirmed effect](#region-scans-fail-at-a-contig-number-that-is-not-in-the-header-no-confirmed-effect)
  - [A chunk of a whole-file read must end where the next one starts: no confirmed effect](#a-chunk-of-a-whole-file-read-must-end-where-the-next-one-starts-no-confirmed-effect)
  - [A job of an unindexed read finds its own first record](#a-job-of-an-unindexed-read-finds-its-own-first-record)
  - [`StreamReader` reads its source in pieces of 64 KiB](#streamreader-reads-its-source-in-pieces-of-64-kib)
  - [The jobs of an unindexed read follow the size of the records](#the-jobs-of-an-unindexed-read-follow-the-size-of-the-records)
  - [The chunks of the ordered calls don't grow with the file](#the-chunks-of-the-ordered-calls-dont-grow-with-the-file)

## How benchmarks are run and compared

From this section's commit on, every change is measured with the programs in `benchmarks/` and
two scripts there. `benchmarks/` is a Cargo package with its own workspace, like `fuzz/`, so
rust-htslib (a git dependency that needs libclang) stays out of the root lock file and out of
this crate's tests. Run the commands from the repository root, with the build environment of
`tmp/env.sh` (conda's libclang):

```sh
benchmarks=noodles-bam-par/benchmarks
$benchmarks/bench_cycle.sh build <old commit>        # prints the build id
$benchmarks/bench_cycle.sh build .                   # the working tree
$benchmarks/bench_cycle.sh run <old id> <new id> <round>
$benchmarks/bench_compare.py compare tmp/bench/runs/<round>
# rows marked `rerun` (compare prints this command with the rows filled in):
$benchmarks/bench_cycle.sh rerun <old id> <new id> <round>-rerun --rows <name>:<regex> ...
$benchmarks/bench_compare.py compare tmp/bench/runs/<round> --with tmp/bench/runs/<round>-rerun
$benchmarks/bench_compare.py record tmp/bench/runs/<round> --round <id>
```

- **Builds.** Both sides are built in one git worktree, `tmp/bench/src`, checked out at the
  side's commit; for `.`, HEAD plus the working tree's uncommitted changes to `noodles-bam-par`
  (with a hash of them in the id; the build stops if files outside `noodles-bam-par` have
  uncommitted changes). Release, `RUSTFLAGS="-C llvm-args=-align-all-functions=6"`, into
  `tmp/bench/bins/<id>/`. `build.txt` there records the commit, the source directory, the diff
  hash, the toolchain, the flags and the hash of `benchmarks/Cargo.lock` (committed, so
  rust-htslib and hts-sys are pinned). One directory for every build matters: `benchmarks/` is
  its own workspace and its path dependencies lie outside it, so cargo hashes their absolute
  paths into every crate's metadata, and two builds from different directories differ in every
  symbol, codegen unit and function order, also where their code is the same. Until round 9 the
  old side was built in `target/bench_worktrees/<id>` and the new side in the repository root:
  the same code (`590622c92`) built both ways gave different binaries, and `io_api_bench` rows
  run alone (7 passes, 4 runs each) read up to 5% apart (`io::IndexedReader` 10 x 5 Mbp query
  268.4-273.1 against 278.9-292.3 ms; `io::Reader` 10 x 5 Mbp 267.0-272.3 against 272.7-287.8,
  1 x 64 Mbp 479.4-486.5 against 489.1-524.2). Since then the same code builds to the same
  binaries: `build 590622c92`, `build 7b54ed770` (other code, so the crate is compiled again),
  then `build .` at `cc1f0bfb9` (the same crate code as `590622c92`) gave 21 byte-identical
  binaries for the first and the last build, all three with one `noodles_bam` symbol hash. A
  build directory made the old way is rebuilt when its id is built again. This removes only the
  difference that the directory made; a change still moves the code placed after it, which the
  layouts below average out.
- **Layouts.** A code change also moves every function placed after it, so one build is one
  random draw of the code layout, and the layout alone moves a row by up to 11%. The same code
  (`cc1f0bfb9`), `io_api_bench`'s 17 rows of the whole-file, 10 x 5 Mbp and 1 x 64 Mbp light
  sections, 5 link orders (the plain link and 4 seeds), 2 runs each in the order
  U s1 s2 s3 s4 s4 s3 s2 s1 U (`tmp/r6/r10_spread.txt`):

  | Row | Means of the 5 layouts (ms) | Across layouts | Within one |
  |---|---|---:|---:|
  | `io::IndexedReader` 1 x 64 Mbp `query().records()` | 466.1 493.0 488.0 482.6 522.0 | 11.4% | 2.7% |
  | stock 12 threads 10 x 5 Mbp `query().records()` | 354.0 343.9 371.1 348.0 347.0 | 7.7% | 2.1% |
  | `io::IndexedReader` 10 x 5 Mbp `query().records()` | 264.4 280.5 271.8 272.3 284.1 | 7.2% | 2.7% |
  | `io::IndexedReader` whole file `records()` | 298.2 303.0 308.1 316.0 310.8 | 5.8% | 1.0% |

  Over all 17 rows: 0.7-11.4% across layouts, 0.9-4.0% within one (range of the layout means,
  and the mean difference of a layout's two runs). A band made from runs of one layout leaves this
  spread out, so the same code in two layouts can pass as moved. So every build also links its
  17 timed programs in 12 other function orders (`layout<k>/`, lld
  `--shuffle-sections=.text*=<k>`, the same objects relinked by `cargo rustc` with only that
  link argument; about 4 min and 1.1 GB per build), and every timed run uses its own (setup
  randomization: Mytkowicz et al., "Producing wrong data without doing anything obviously
  wrong", ASPLOS 2009; Stabilizer, Curtsinger and Berger, ASPLOS 2013). The plain link in
  `<id>/` stays for the warm-up runs, `bench_cycle.sh instr` (instruction counts do not depend on
  the layout) and profiling. Heap, stack and data-section placement are not randomized (ASLR
  already moves heap and stack from run to run).
- **Runs.** The 18 program runs of the earlier full runs (17 programs; `depth_cap_bench` runs on
  chr20 and on the deep sites) and two more of `longread_bench` (reads of 10-30 kb since round 29,
  short reads since round 35), with the same inputs and arguments, 12 threads on both sides
  (`one_mbp_bench` 4), CRC32 on. The thread count is one setting for the whole suite,
  `BENCH_THREADS` (default 12; round 18 measured 8 and kept 12, see Thread count below);
  `meta.json` and `history.csv` record it, and `bench_cycle.sh` refuses another count for a build
  whose own `bench_cycle.sh` predates the setting (its programs run only at 12). Each program
  runs once as a discarded warm-up (as hyperfine's `--warmup`), then old, new, new, old (ABBA,
  two rounds) before the next program starts. Round r runs the old
  build's layout 2r-1 and the new build's layout 2r; a rerun continues with the next seeds
  (`--layout-offset 2`, which `compare` prints), so the two sides never share a link order, also
  in an A/A run of one build. The runs compared sit
  within minutes of each other, so a steady drift of the machine cancels out, and the warm-up
  takes the slow first run after another program (see the validation below). Each timed run
  is one process, and nothing counts in it (until round 30 it ran under `perf stat`, see
  Instructions below). From round 28 on there is one warm-up of each
  build (new, then old), which also counts instructions (below) and the clock, cycles per CPU
  time (`clock` in `compare`, old/new). The clock falls when something outside
  WSL takes CPU time. An interrupted round resumes with the first unfinished program, from its
  warm-up: runs from before and after a break can come from two states of the machine. Until
  round 28 it resumed at the next run, which put 9 rows of `depth_cap_bench` past the moved test
  in round 27 (1 without the break). The earlier runs of that program go to `interrupted/`.
- **Samples.** After its warm-up, a row takes at least its program's own iteration count and
  keeps sampling until 1.5 s have passed, up to 50 samples (Google Benchmark's `min_time`,
  Criterion's `measurement_time`). A row whose own count already takes longer keeps that count.
  The unit of the statistics is the median of one process run: samples of different runs are
  never pooled, because runs differ from each other more than samples within a run do (code
  layout, page placement, clocks).
- **Hard errors.** A failed or partial run, NaN, a row missing from some runs, a different
  check value (each row's record count, depth sum or output size) or a different non-timing
  word or integer in the human output stops the round until it is explained. Only values chosen
  by timing are masked: rust-htslib's best batch size and the panel's `blocks=` and
  `cache_hits=` (`benchmarks/controls.json`).
- **Noise band.** Each row gets its own band, from the spread of its run medians within one
  build (1.4826 times the median absolute deviation of the log medians), pooled over the round
  and the earlier rounds in `benchmarks/history.csv`, and shrunk towards the typical spread of
  the program's rows. The runs of one build are of different layouts, so the band includes the
  layout spread; only history rounds with layouts (`history.csv` column `layout`, the run's seed)
  are pooled into it, as runs of one layout spread less, and only rounds at the round's thread
  count (column `threads`; empty in rounds before round 18, which ran at 12). This is the
  approach of rustc-perf, whose significance threshold comes from each benchmark's own history,
  rather than one threshold for all rows.
- **The round's own noise** (from round 28). A row's spread comes mostly from earlier rounds, but one
  round can be several times noisier than another. So `compare` measures, per program, how much
  more the round's runs of one build differ than the spread predicts, and multiplies the
  program's bands by that factor (`bands x` in the output). It is never below 1. A rerun gets its
  own factors. The difference between the builds is not used, so a real change does not widen its
  own band. The rows of one run share its drift, so the evidence is counted by independent runs and
  rows (Kish's design effect), and a program with little of it is pulled towards the factor of the
  whole round. A factor that chance explains (a variance ratio within one standard error of 1, the
  Birge test of consistency) is not applied. See the validation below.
- **Paired control.** The stock noodles and rust-htslib rows of the same section and run are the
  control: the row is also compared after dividing by them. A control is used only for rows
  where it lowers the noise.
- **Outcome.** Bands are `max(2%, k f sigma sqrt(1/n_old + 1/n_new))`, `f` being the factor of the
  round's own noise. A row within its 2-sigma
  band is noise, also when only the control moved. Every other row gets a rerun: 4 more rounds
  of only the flagged rows and their sections' control rows. No row is called moved from the
  first two rounds alone: at 3 sigma about one row in 370 passes by chance, and the second A/A run
  (below) had one (LNT's `--rerun` and Mozilla's retriggers confirm the same way). With the rerun
  pooled in:

  | Outcome | When |
  |---|---|
  | moved | the pooled change is beyond the 3-sigma band, the change relative to the control agrees where a control is used, and the rerun alone shows the change beyond its 2-sigma band, in the same direction |
  | noise | the pooled change is within the 2-sigma band |
  | unresolved | otherwise; listed in the round's entry |

  The last condition of moved is there because the two `new` runs of a program are adjacent: a
  disturbance of a few minutes can hit both, and pooling would only dilute it.

- **Instructions.** The warm-up of each build counts the instructions of every sample (user mode, all
  threads, one `perf_event_open` counter opened before any thread starts; 3 samples per row).
  `history.csv` has the median count of a sample. `compare` shows both builds' counts for every row
  that is not noise, and lists every row whose count changed by more than 1%, also when its time is
  noise. The count hardly depends on what else the machine does, which is why rustc-perf uses it
  as its main metric, but the same instructions can still take longer, so the time decides the
  outcome. Checked against `perf stat` (a run with the row minus one without it, divided by the
  count of a sample): 8.001 for `fast_api_bench` 10 x 5 Mbp light `query().records()`, 8.000 for
  the stock 12-thread row of that section in `io_api_bench` (7 samples and a warm-up call each) and
  7.000 for `region_bench` whole file (7 samples). Builds from before round 28 have no counts; for
  them `bench_cycle.sh instr <old> <new> <name>:<regex>` does that subtraction.

  **Timed runs run without any counter** (from round 31). Until round 30 they ran under `perf stat -e
  instructions:u`, which puts a hardware counter into every thread and every child process. Under WSL2
  each switch between threads then takes longer. The same build timed with and without it, 3 runs
  each in turns, 12 threads (build `ac4661426a22-d90be709e`, `tmp/r6/r31/perf_or_not.tsv`):

  | Program | Rows | Effect of `perf stat`, median | Range | Spread between runs, without / with |
  |---|---:|---:|---:|---:|
  | `stream_bench` | 4 | +7.9% | -1.6% to +43.6% | 0.9% / 1.9% |
  | `region_bench` | 3 | -0.3% | -0.4% to +3.3% | 1.8% / 0.3% |
  | `pull_bench` | 5 | +0.6% | -0.3% to +2.4% | 0.7% / 0.6% |
  | `longread_bench`, 280-300 kb | 5 | +0.1% | -10.7% to +0.5% | 0.6% / 2.2% |
  | `longread_bench`, 10-30 kb | 5 | +1.1% | +0.6% to +5.0% | 3.2% / 1.7% |
  | `csi_bench` | 15 | +2.4% | -0.8% to +4.2% | 2.4% / 2.8% |
  | `batched_pileup_bench` | 47 | +0.7% | -4.3% to +7.2% | 1.3% / 1.6% |
  | `trait_route` | 28 | +0.1% | -2.0% to +4.1% | 1.6% / 1.5% |
  | `multi_bam_panel_bench` | 4 | +0.3% | +0.1% to +0.8% | 0.8% / 1.1% |
  | `depth_cap_bench` | 23 | +0.7% | -2.0% to +2.3% | 1.4% / 0.6% |
  | `io_api_bench`, light rows | 17 | +0.6% | -2.5% to +4.3% | 2.2% / 2.1% |
  | all | 156 | +0.7% | -10.7% to +43.6% | 1.5% / 1.3% |

  The rows that change most are the two that read from a pipe: `StreamReader` 225.1-229.4 ms without
  and 322.4-328.1 ms with it (+43.6%), stock 333.2-337.7 and 381.3-387.9 ms (+14.8%). The other rows are
  within about 7%, but for one of 4 ms (`raw_records()` to the first record, -10.7%). What
  slows the pipe is the counter in the other threads and in `cat` (`StreamReader` on a pipe, 2 runs
  each, `tmp/r6/r31/pipe_cause.txt`):

  | Counting | median ms | system time | voluntary / involuntary switches |
  |---|---:|---:|---:|
  | nothing | 207.8 / 214.2 | 5.3-5.5 s | 103,000-105,000 / 109,000-111,000 |
  | instructions, main thread only (`perf stat -i`) | 223.4 / 219.0 | 5.3-5.7 s | 108,000-109,000 / 105,000-111,000 |
  | CPU time (no hardware counter), every thread and `cat` | 228.3 / 225.4 | 5.8 s | 111,000-112,000 / 105,000-111,000 |
  | instructions, every thread and `cat` | 308.6 / 303.8 | 7.9-8.1 s | 145,000-148,000 / 39,000-42,000 |

  The effect depends on the code under test: with the code before round 30 `perf stat` made the same
  row about 10% faster. So it turned round 30's gain on a pipe into a loss
  ([`StreamReader` reads its source in pieces of 64 KiB](#streamreader-reads-its-source-in-pieces-of-64-kib)).
  What that means for the older numbers:

  - Every number in this file from a `bench_cycle.sh` round before 31 was timed under `perf stat`,
    unless it says otherwise. Only `stream_bench` reads from an operating system pipe. The other
    programs above are off by the few percent of the table;
    `fast_api_bench`, `ergo_bench`, `chunk_sweep`, `multi_mid_bench`, `write_bench`, `bam_io_bench`,
    `one_mbp_bench` and the deep sites were not measured. Later reruns replace the numbers.
  - The pipe rows of `StreamReader` were measured again for round 30's change and for the settings
    chosen in round 11 ([Round 30's streaming rows, timed without `perf stat`](#round-30s-streaming-rows-timed-without-perf-stat)).
    Those of other rounds were not, so their changes on a pipe are uncertain.
  - The noise bands use the spread within one build, not the level of a row, and the spread is about the
    same both ways. So the rounds of both kinds share `history.csv`. Those timed under `perf stat` are the
    ones with `#perf` rows.
  - Runs of the two kinds are never compared with each other: `meta.json` says how a round was timed,
    `bench_cycle.sh` refuses to resume a round of the other kind, and `compare --with` to pool one.
- **New rows.** A row or an output line that only the new build has is a hard error, unless
  `--allow-rows <regex on section/label>` names the row. Then the added lines are listed, and every
  line of the old output must still be there, in order.
- **History.** `benchmarks/history.csv` keeps the run medians of every recorded round; the raw
  outputs stay in `tmp/bench/runs/`. Until 2026-12-22 builds and raw outputs were kept in
  `target/bench_bins/` and `target/bench_runs/`, which were then deleted. The entries below, `TODO.md`
  and `CHANGELOG.md` still name those paths, to say which run a number is from. `history.csv` has
  the medians of the recorded full rounds. The numbers of reruns and sweeps are only in the tables
  here and in the comparison files in `tmp/r6/`.

Numbers in the sections below this one were measured before: same programs, but from the
gitignored `tmp/fair_12t_bench`, with fixed iteration counts, and compared by one 5% threshold on
the best median, then a 4-round rerun. They stay as they were.

### Validation of the method

All on build `cf25e02b3958-df10f49b1` against itself (A/A), so every flagged row is a false one.
Runs in `target/bench_runs/{aa1,aa2,aa2-rerun,aa2-carry}/`; the second A/A run is the first
round of `history.csv` (`aa-2026-12-16`). The first is not recorded: its spread includes the
drift below and would widen later bands.

| Run | Order | First pass: rerun (past the moved test) / 382 rows | After the rerun |
|---|---|---|---|
| First A/A | ABBA over whole sets of programs | 6 (0) | not rerun |
| Second A/A | ABBA per program, no warm-up | 15 (1: `stream_bench` stock `MultithreadedReader`, File, +3.8% against a 2.4% band) | 0 moved, 13 noise, 2 unresolved: an `ergo_bench` row whose runs fall at about 300 or 400 ms in either build, and `write_bench` rust-htslib `Writer` at -2.4% |

- **Drift.** In the first A/A run (1 h 45 min) the machine got faster through the run: per
  program, the median row of the first set was 2-6% slower than that of the last. With whole sets
  in ABBA order this widened the 3-sigma bands of `io_api_bench` to 15%, `stream_bench` to 26%
  and `batched_pileup_bench` to 13%. ABBA per program brought them to 3%, 2.5% and 3.5%.
- **Carry-over.** `bam_io_bench` runs right after `write_bench`, and its first run there was
  6% slower in both A/A runs (all rows; a direct test gave 5-12%, and one run in between
  removed it). Its band stayed at 18%. With the warm-up run (`aa2-carry`, `write_bench` and
  `bam_io_bench` only, 2 rounds) its first run was +0.4% and its band 5.4-6.0%.

**Planted changes.** Each row of the second A/A run, with its `new` runs scaled by 3%, 5% or 10%
(`bench_compare.py planted`): the rows that go to the rerun. `bam_io_bench` with the warm-up
(`aa2-carry`): 2, 5 and 7 of 7.

| Program | Rows | 3-sigma band (median; rows under 30 ms / under 300 ms / longer, where present) | +3% | +5% | +10% |
|---|---:|---|---:|---:|---:|
| `bam_io_bench` (no warm-up) | 7 | 18.0% / 18.5% | 0 | 0 | 0 |
| `batched_pileup_bench` | 47 | 3.7% / 3.1% | 21 | 37 | 46 |
| `chunk_sweep` | 45 | 6.5% / 7.4% | 17 | 24 | 41 |
| `csi_bench` | 15 | 2.0% | 15 | 15 | 15 |
| `depth_cap_bench` | 23 | 7.7% / 8.2% / 8.7% | 5 | 9 | 19 |
| `depth_cap_bench`, deep sites | 12 | 11.8% / 10.3% | 1 | 4 | 12 |
| `ergo_bench` | 36 | 9.2% / 8.5% | 4 | 10 | 28 |
| `fast_api_bench` | 62 | 5.1% / 5.4% | 19 | 47 | 62 |
| `io_api_bench` | 29 | 3.0% / 2.9% | 26 | 27 | 29 |
| `longread_bench` | 4 | 6.2% | 1 | 3 | 4 |
| `multi_bam_panel_bench` | 4 | 4.7% | 1 | 3 | 4 |
| `multi_mid_bench` | 12 | 7.5% / 6.7% | 3 | 5 | 12 |
| `one_mbp_bench` | 8 | 2.0% / 2.2% | 8 | 8 | 8 |
| `pull_bench` | 5 | 2.4% | 4 | 5 | 5 |
| `region_bench` | 3 | 2.0% | 3 | 3 | 3 |
| `stream_bench` | 4 | 2.3% / 2.8% | 4 | 4 | 4 |
| `trait_route` | 28 | 7.0% / 7.9% | 3 | 12 | 24 |
| `write_bench` | 38 | 5.5% / 5.0% | 6 | 23 | 36 |
| All | 382 | | 141 (37%) | 239 (63%) | 352 (92%) |

**Past rounds.** The outputs of three earlier rounds, read by `--legacy` (old run style: whole
sets alternating, no warm-up, bands from the round alone). The legacy reruns took every row of
their programs, not only the flagged ones.

| Round | Known change | First pass: rerun (past the moved test) | After the rerun |
|---|---|---|---|
| The record decoder reads the payload in place (`tmp/sq/full`, rerun `tmp/sq/rr`) | the crate's record rows 5-13% faster | 18 (9) | 16 moved. Faster: `fast_api_bench` whole-file `records()` -13% and `bam_records()` -11%, the `query()` rows -5 to -12%, `ergo_bench`'s `for` loop, `next_into()` and both `par_bridge()` rows -6 to -10%, a `depth_cap_bench` site row -8%. Slower: 2 control rows (+4.6%, +4.9%), the 2 `io_api_bench` `query().records()` rows (+6.9%, +6.1%) and a `batched_pileup_bench` window row (+4.7%). 33 unresolved |
| Fetch admission, deep sites (`tmp/ea/deep`, 4 rounds) | dense, cap 8000, `par_pileup_sites` -8.9% | 3 (1: that row) | no separate rerun |
| Fetch admission, the other programs (`tmp/ea/full`, rerun `tmp/ea/rerun`) | none | 18 (3) | 5 moved: 2 control rows, which run unchanged code, and 3 `ergo_bench` rows that the change does not reach (-6.5%, -4.3%, +5.1%); 11 unresolved |
| Upstream merge (`tmp/mg/full`, rerun `tmp/mg/rr`) | the stock readers and writers | 30 (22) | 24 moved, most of them stock rows (-15 to -60%) |

So the method finds the known changes. On the old run style it still calls a few rows moved that
the change cannot reach; the A/A runs of the new driver had none.

**A/A with layouts (round 10).** Build `4ebe7d9986ac` against itself, every run in its own link
order: old seeds 1 and 3, new 2 and 4, the rerun 5-12 (`--layout-offset 2`). Runs in
`target/bench_runs/{aa-layouts,aa-layouts-rerun}/`; recorded as `aa-layouts-2026-12-17`, the
first round of `history.csv` with layouts (it had none to pool, so its bands come from the
round itself).

| | One layout per side (second A/A run) | With layouts |
|---|---|---|
| First pass: rerun (past the moved test) / 382 rows | 15 (1) | 11 (3) |
| After the rerun | 0 moved, 13 noise, 2 unresolved | 1 moved, 8 noise, 2 unresolved |
| Planted +3% / +5% / +10%: rows flagged | 141 (37%) / 239 (63%) / 352 (92%) | 108 (28%) / 216 (56%) / 338 (88%) |

- Moved, falsely: `fast_api_bench` 10 x 5 Mbp light, stock 12-thread `query().records()` (a
  control row), -2.4% against a 3-sigma band of 2.3% (the rerun alone -2.2% against 2.0%): old
  357.6 360.6 357.4 358.4 343.2 360.4, new 348.5 348.5 345.4 347.2 353.1 342.5 ms. The band's
  sigma is a median absolute deviation, which leaves out the run at 343.2 ms, while the change
  is a mean, which counts it. With layouts such a run is one of the layouts, not a disturbance,
  so for a mean the band can be too narrow (`TODO.md`, Benchmarks).
- Unresolved: `chunk_sweep` 30 x 1 Mbp, 1024 KiB `par_depth` (+2.2%, band 2.6%) and
  `stream_bench` stock `MultithreadedReader`, File (-2.0%, band 2.6%).
- The bands widened most for `trait_route` (median 3-sigma band 19%, from 7-8%), whose rows
  spread most across layouts.

**The round's own noise (round 28).** From round 23 on many rows ended as moved or unresolved with
no change that could reach them, stock and htslib rows among them. Those rounds were noisier than
the history that the bands came from. Replay of the saved runs of rounds 23 to 27, each with the
history before it, by the comparison of round 27 and by the one with the factor
(`tmp/r6/r28/replay.py`, `replay_old.txt`, `replay_new.txt`; the outcomes count the rows that the
same comparison's first pass flags):

| Rounds 23-27 together | Before | With the factor |
|---|---:|---:|
| Flagged in the first pass, of 1,935 rows | 491 | 133 |
| - stock and htslib rows, of 520 (4.6% expected beyond 2 sigma) | 111 (21.3%) | 33 (6.3%) |
| Moved after the rerun | 76 | 13 |
| - stock and htslib rows | 18 | 2 |
| Unresolved after the rerun | 105 | 27 |

- The 5 rows that round 24 recorded as faster (blocks used again by nearby queries, -6.6% to -76%)
  are still moved.
- Median factor of the 18 programs: 1.00 in rounds 11, 13, 14, 16, 17 and the A/A round with
  layouts, 1.5 in round 15, 1.4 in 23, 2.4 in 24, 1.7 in 25, 2.0 in 26, 1.9 in 27.
- The cost: a noisy round shows less. With +5% planted in every row (`planted`), the first pass
  flags 137 of 387 rows of round 26 instead of 282, and 244 instead of 277 of the calmer round 23.
- The outcomes recorded for those rounds below stay as they were.

**Thread count (round 18).** The machine has 12 vCPUs (WSL2 on the 8-core, 16-thread 5800X), and
at 12 threads every row keeps more than 12 threads busy: this crate 13 (12 pool threads and the
caller), stock `MultithreadedReader` 14 (12 workers, its reader thread and the caller),
rust-htslib up to 12 + 12. Would 8 threads, which leave room for those and for the OS, give
narrower bands? Build `9a53b3aa26d1-d60af71b2` (this round's benchmark sources) against itself,
one round per half, in the order 12, 8, 8, 12 so that a drift over the hours hits both counts
alike: `r18-aa12a` (seeds 1, 2), `r18-aa8a` (1, 2), `r18-aa8b` (3, 4), `r18-aa12b` (3, 4) in
`target/bench_runs/`, recorded as `history.csv` rounds of the same names (`-2026-12-20`,
`-2026-12-21`). `r18-aa8a` was stopped for a restart of the machine after 16 of its 18 programs;
`write_bench` and `bam_io_bench` ran after the restart, each after its own warm-up. Per row and
count, sigma is the spread of the log run medians within each half (its two runs, minutes
apart), pooled over the two halves. The rule was fixed before the runs: switch to 8 if the median
over the rows of sigma(8) / sigma(12) is below 1 and its 95% bootstrap interval (10,000
resamples of the rows, seed 18) lies below 1 (`tmp/r6/r18_noise.py`, `tmp/r6/r18_noise.txt`).

| Rows | Median sigma(8) / sigma(12) | 95% interval |
|---|---:|---|
| All 382 (159 lower at 8) | 1.242 | 1.071-1.455 |
| Without `write_bench` and `bam_io_bench` (run after the restart in `r18-aa8a`) | 1.140 | 1.001-1.374 |
| Rows with a thread count to change (no single-thread rows, no `one_mbp_bench`) | 1.304 | 1.093-1.523 |

So the suite stays at 12. As a check of the conditions, the rows whose thread count is the same
in both had about the same spread in both: the 18 single-thread rows 1.02, `one_mbp_bench`
(4 threads in both) 0.71. Per program, with the 3-sigma band a 2-round run would get from this
sigma alone (not pooled with history or shrunk, as `compare` does):

| Program | Rows | Median sigma, 12 / 8 | Median 3-sigma band, 12 / 8 | Rows with a band under 5%, 12 / 8 |
|---|---:|---|---|---|
| `bam_io_bench` | 7 | 2.0% / 6.0% | 6.2% / 19.3% | 3 / 0 |
| `batched_pileup_bench` | 47 | 0.8% / 1.2% | 2.4% / 3.5% | 40 / 30 |
| `chunk_sweep` | 45 | 0.9% / 1.0% | 2.8% / 3.2% | 31 / 34 |
| `csi_bench` | 15 | 0.8% / 1.5% | 2.6% / 4.5% | 15 / 8 |
| `depth_cap_bench` | 23 | 0.9% / 1.5% | 2.7% / 4.5% | 17 / 13 |
| `depth_cap_bench`, deep sites | 12 | 1.8% / 4.6% | 5.4% / 14.6% | 6 / 1 |
| `ergo_bench` | 36 | 1.6% / 1.5% | 4.8% / 4.7% | 19 / 19 |
| `fast_api_bench` | 62 | 2.1% / 2.6% | 6.3% / 8.0% | 27 / 18 |
| `io_api_bench` | 29 | 1.6% / 1.2% | 4.8% / 3.7% | 16 / 15 |
| `longread_bench` | 4 | 1.0% / 1.1% | 3.1% / 3.2% | 3 / 3 |
| `multi_bam_panel_bench` | 4 | 0.5% / 0.5% | 2.0% / 2.0% | 4 / 4 |
| `multi_mid_bench` | 12 | 1.5% / 1.7% | 4.7% / 5.1% | 6 / 6 |
| `one_mbp_bench` (4 threads in both) | 8 | 1.4% / 1.0% | 4.3% / 3.0% | 4 / 7 |
| `pull_bench` | 5 | 1.7% / 3.2% | 5.1% / 10.0% | 2 / 0 |
| `region_bench` | 3 | 0.6% / 1.9% | 2.0% / 5.9% | 2 / 1 |
| `stream_bench` | 4 | 0.6% / 3.8% | 2.0% / 12.0% | 3 / 0 |
| `trait_route` | 28 | 4.3% / 1.8% | 13.3% / 5.5% | 3 / 10 |
| `write_bench` | 38 | 1.7% / 2.8% | 5.1% / 8.6% | 18 / 7 |
| All | 382 | | | 219 / 176 |

Only `trait_route`, `io_api_bench` and `chunk_sweep` were quieter at 8. At 12 the new benchmark
build prints the same rows, check values and non-timing output as round 17's build
(`tmp/r6/r18_continuity.py`: `r18-aa12a` against `r17`'s new runs, 18 programs, 72 runs), so the
history keys of the 12-thread rows are unchanged; at 8 the labels that name the count read 8T.

**Against the oldest build (round 18).** `AGENTS.md`: every 5 rounds. Round 17's build
`c45f39fbbc0d-d3ce14441` (the same crate and benchmark sources as `9a53b3aa2`) against
`f80e3f4bd973`, every program, 2 rounds, 12 threads, with round 17's `bench_cycle.sh`:
`target/bench_runs/r18-oldest`, `tmp/r6/r18_oldest_compare.txt`, `history.csv` round
`r18-oldest-2026-12-20`. 101 rows were flagged, 66 past the moved test. Most faster ones are the
changes recorded since: `StreamReader` -29% to -52%, `io::Reader` and `io::IndexedReader` -4% to
-36%, the long-read rows -10% to -48%, the writer rows -3% to -46%, the fast API -3% to -28%,
`pull_bench` -2% to -4%; also faster, in rows no round had found moved: 7 `chunk_sweep` rows
-2.0% to -5.8%, 4 `batched_pileup_bench` rows -2.2% to -3.6%, 2 `ergo_bench` rows and 1
`trait_route` row -4% to -6% (not rerun). Four rows of this crate's code were slower past the
moved test; they got a 4-round rerun with their sections' control rows
(`target/bench_runs/r18-oldest-rerun`, `tmp/r6/r18_oldest_rerun_compare.txt`):

| Row | First pass | The rerun alone | Outcome |
|---|---:|---:|---|
| `depth_cap_bench` deep V `par-windows-500` | +8.2% (new 325.8, 411.5 ms) | -2.6% | noise |
| `ergo_bench` 300 x 1 kbp light, prototype `query().records()` | +4.4% | +0.5% | noise |
| `one_mbp_bench` `pileup` | +2.1% | -0.9% | noise |
| `depth_cap_bench` deep V-uncapped `par-sites` | +6.3% (new 214.1, 190.2 ms) | +0.9% | unresolved (pooled +2.6%, band 3.4%) |

Seven more rows of this crate's code were slower but inside the moved test. Round 19 gave them
a second 4-round rerun with their sections' control rows (`target/bench_runs/r18-oldest-rerun2`,
the same seeds 5-12, with the other rows):

| Row | First pass | The second rerun alone | Pooled | Outcome |
|---|---:|---:|---:|---|
| `depth_cap_bench` deep V-uncapped `par-windows-500` | +9.2% | +6.1% | +7.1% (band 6.9%; against the rust-htslib controls +3.3%, band 6.6%) | unresolved |
| `trait_route` 1 x 64 Mbp `same, read_record()` | +7.2% | -6.0% | -1.8% | noise |
| `trait_route` 300 x 1 kbp `noodles Reader, 1 thread + our index only` | +3.2% | -1.9% | -0.2% | noise |
| `ergo_bench` 300 x 1 kbp light `par_query_fold (closure)` | +3.2% | +0.5% | +1.4% | noise |
| `ergo_bench` 300 x 1 kbp light prototype `read_record()` | +2.9% | -0.2% | +0.8% | noise |
| `multi_mid_bench` 2 BAMs 50 kbp | +3.1% | +0.7% | +1.5% | noise |
| `chunk_sweep` 30 x 1 Mbp 1024 KiB `par_depth` | +2.6% | -0.7% | +0.4% | noise |

With both reruns pooled (`compare r18-oldest --with r18-oldest-rerun --with r18-oldest-rerun2`,
`tmp/r6/r19_rerun2_compare.txt`, bands from the history after round 18), no row of this crate's
code is moved. Unresolved: the two deep V-uncapped rows above (`par-sites` +2.6%,
`par-windows-500` +7.1%), and the rust-htslib rows deep V `hts-persite` -3.6% and V-uncapped
`hts-batch-2000` -2.4%. Moved, all in rows that run none of this crate's code: deep V
`hts-batch-10000` +5.4% and V-uncapped `hts-persite` +4.7% (rust-htslib), and `trait_route`'s
stock one-thread noodles `Reader` 1 x 64 Mbp `query().records()` -3.3%, whose code is the same in
both builds (the upstream merge precedes `f80e3f4bd973`): the build alone moves it (see Builds
above). In the first compare `ergo_bench`'s stock `MultithreadedReader` 300 x 1 kbp
`query().records()` was moved (+3.1%); with the second rerun pooled it is noise.

**Against the oldest build (round 23).** Round 23's build `52c5692ad914-d3e5d36ae` against
`f80e3f4bd973`, every program, 2 rounds, 12 threads: `tmp/bench/runs/r23-oldest`,
`tmp/r6/r23_oldest_compare.txt`, `history.csv` round `r23-oldest-2026-12-22`. The oldest build does
not have the new section of `io_api_bench` (300 x 200 bp every 2 kbp), which `compare` reports as a
hard error of the text output, also with `--allow-rows`. Without the section's 9 lines both outputs
are equal except for the timings, so the round was compared with `--ignore-errors`. 92 rows were
flagged, 54 past the moved test: 45 faster rows of this crate, 4 faster stock rows and 5 slower rows.
The faster ones were not rerun; most are the changes recorded since: `StreamReader` -29% to -50%
(`stream_bench`, `bam_io_bench`), `io::Reader` and `io::IndexedReader` -7% to -35%, the long-read
rows -10% to -46%, 7 `write_bench` rows -11% to -46%, `pull_bench` -5% to -7%, 3 rows of the fast API
-5% to -6% and 2 `chunk_sweep` rows -3%.

All 16 slower rows of this crate's code, past the moved test or not, got a 4-round rerun with their
sections' control rows (`tmp/bench/runs/r23-oldest-rerun`, `tmp/r6/r23_oldest_compare2.txt`). None is
moved: 13 are noise and 3 unresolved.

| Row | First pass | The rerun alone | Pooled | Outcome |
|---|---:|---:|---:|---|
| `one_mbp_bench` explicit 4 MiB+1 `par_query_fold` | +5.9% | +0.5% | +2.3% (band 2.0%) | unresolved |
| `one_mbp_bench` default `par_query_to_writer` 10 regions | +2.8% | +1.7% | +2.1% (band 2.0%) | unresolved |
| `depth_cap_bench` deep V `par-windows-500` | +3.6% | +1.3% | +2.1% (band 2.6%; against the rust-htslib controls +4.9%, band 4.6%) | unresolved |
| `one_mbp_bench` default `par_query_fold` | +3.9% | +0.2% | +1.4% | noise |
| `one_mbp_bench` explicit 4 MiB+1 `pileup` | +2.8% | +0.9% | +1.5% | noise |
| `chunk_sweep` 1 x 64 Mbp 128 KiB `par_depth` | +3.1% | +0.3% | +1.2% | noise |

All six `one_mbp_bench` rows that were rerun (4 threads) read 0.6% to 2.3% slower, each too little to
tell from noise; the next comparison should look at them first. Moved, in a row that runs none of
this crate's code: deep V `hts-batch-2000` -3.5% (rust-htslib).

**Against the oldest build (round 28).** Round 28's build `0e150829011e-d77530036` (the crate code of
`0e1508290`, with this round's benchmark sources) against `f80e3f4bd973`, every program, 2 rounds,
12 threads: `tmp/bench/runs/r28-oldest`, `tmp/r6/r28/oldest_compare.txt`, `history.csv` round
`r28-oldest-2026-12-24`. The new section of `io_api_bench` is allowed by `--allow-rows`, and there
is no hard error. `bam_io_bench` ran four days after the others, right after a restart of the
machine (the round was halted in its last run), and is the only program noisier than its history
(bands x3.3; the other 17 x1.0).

55 of 382 rows were flagged, 43 past the moved test: 49 faster and 2 slower rows of this crate, and
4 stock or htslib rows. The faster ones were not rerun, so none of them is called moved here; most
are the changes recorded since: `StreamReader` -30% to -53% (`stream_bench`, `bam_io_bench`),
`io::Reader` and `io::IndexedReader` -4% to -28%, the long-read rows -9% to -46%, 8 `write_bench`
rows -7% to -45%, `io::Writer` -6%, `pull_bench` -3% to -4%. The others are single rows of -2.5% to
-4.7% in `fast_api_bench` (`par_records()`), `batched_pileup_bench` (2), `chunk_sweep`,
`depth_cap_bench` and `multi_mid_bench`; only the first is past the moved test.

Both slower rows, neither past the moved test, and the six `one_mbp_bench` rows that round 23 left
open (one of them is one of the two) got a 4-round rerun, with the control rows of their sections
(`tmp/bench/runs/r28-oldest-rerun`, `tmp/r6/r28/oldest_compare2.txt`, the rerun alone from
`tmp/r6/r28/rows.py`). All seven are noise, so no row of this crate is slower than in the oldest
build beyond noise:

| Row | First pass | The rerun alone | Pooled | Outcome |
|---|---:|---:|---:|---|
| `trait_route` whole file, light, stock `Reader` on our BGZF layer, `records()` | +6.0% | +0.9% | +2.6% (band 6.4%) | noise |
| `one_mbp_bench` explicit 4 MiB+1 `par_query_fold` | +2.1% | -0.3% | +0.5% (band 2.6%) | noise |
| `one_mbp_bench` explicit 4 MiB+1 `pileup` | +0.0% | -2.0% | -1.3% (band 3.0%) | noise |
| `one_mbp_bench` explicit 4 MiB+1 `par_query_to_writer` 10 regions | +1.1% | -0.8% | -0.2% (band 2.4%) | noise |
| `one_mbp_bench` default `par_depth` | +0.6% | -0.9% | -0.4% (band 3.5%) | noise |
| `one_mbp_bench` default `par_query_fold` | +0.8% | +0.0% | +0.3% (band 3.3%) | noise |
| `one_mbp_bench` default `par_query_to_writer` 10 regions | +1.1% | +0.6% | +0.8% (band 3.3%) | noise |

The whole `one_mbp_bench` program also runs the same instructions in both builds (-0.05%). The 4
stock or htslib rows were not rerun either: `write_bench` level 1 stock raw writer -4.7%, and three
past the moved test because of one slow run each, `bam_io_bench` stock `MultithreadedReader` -22.3%,
`write_bench` level 1 stock `write_alignment_record` -10.9% and rust-htslib +10.0%.

**Against the oldest build (round 33).** Round 32's build `c0657a63957c-d587962e0` (the crate code of
`9eae18390`; round 33 changed none) against `f80e3f4bd973`, every program, 2 rounds, 12 threads, for
the first time without `perf stat`: `tmp/bench/runs/r33-oldest`, `tmp/r6/r33/oldest_compare1.txt`,
`history.csv` round `r33-oldest-2026-12-30`. The rows that round 29 added to or renamed in
`longread_bench`, and the newer section of `io_api_bench`, are allowed by `--allow-rows`
(`tmp/r6/r33/compare.sh` has the command). The one hard error left, in both long-read programs, is
the text line of the renamed row, so the comparison ran with `--ignore-errors`.

58 of 384 rows were flagged, 36 past the moved test: 46 faster and 8 slower rows of this crate, and 4
stock or htslib rows. The faster ones were not rerun, so none of them is called moved here; most are
the changes recorded since: `StreamReader` -38% to -59% (`stream_bench`, `bam_io_bench`),
`io::Reader` and `io::IndexedReader` with light work -9% to -34%, the long-read rows -8% to -48%, 7
`write_bench` rows -9% to -48%, `io::Writer` -5%, `pull_bench` -6% to -9%.

The 8 slower rows, one of them past the moved test, and the one slower stock row got a 4-round rerun
with the control rows of their sections (`tmp/bench/runs/r33-oldest-rerun`,
`tmp/r6/r33/oldest_compare2.txt`). All are noise, so no row of this crate is slower than in the oldest
build beyond noise:

| Row | First pass | The rerun alone | Pooled | Outcome |
|---|---:|---:|---:|---|
| `chunk_sweep` 30 x 1 Mbp, 512 KiB, `pileup().for_each` | +4.3% | -0.1% | +1.3% | noise |
| `chunk_sweep` 1 x 64 Mbp, 128 KiB, `pileup().for_each` | +2.5% | +0.1% | +0.9% | noise |
| `fast_api_bench` whole file, heavy, `bam_records()` | +5.6% | -0.9% | +1.2% | noise |
| `fast_api_bench` 100 x 100 kbp, heavy, `query().par_records()` | +5.7% | -2.5% | +0.2% | noise |
| `fast_api_bench` 1 x 64 Mbp, heavy, `query().records()` | +4.8% | -3.4% | -0.8% | noise |
| `one_mbp_bench` explicit 4 MiB+1 `par_depth` | +7.6% | +0.5% | +2.7% | noise |
| `trait_route` 10 x 5 Mbp, stock `Reader` on our BGZF layer, `query().records()` | +9.7% | -1.6% | +1.8% | noise |
| `trait_route` 1 x 64 Mbp, stock `Reader` on our BGZF layer, `query().records()` | +10.1% | -1.3% | +2.3% | noise |
| `trait_route` 100 x 100 kbp, stock `Reader`, 1 thread, `query().records()` (stock) | +4.2% | -0.8% | +0.8% | noise |

## Current state

Every benchmark of the full run (`tmp/c8_bench_all.sh`), input `tmp/bench_data/chr20_slice.bam`
(297.8 MiB) unless a table says otherwise, 12 threads on both sides, CRC32 on. A cell is
`round 1 / round 2 / ...`. Each table names its program and files.

The fast API tables and the `ergo_bench` tables are from the code with the one-copy record
decoder: 4 rounds in `tmp/sq/rr/`
([The record decoder reads the payload in place](#the-record-decoder-reads-the-payload-in-place)).
The other tables with a stock noodles column, and the pull and stream tables, are from
the merged code `2a8298d79` (upstream `noodles` with its rewritten `MultithreadedReader` and
`MultithreadedWriter`): 4 rounds in `tmp/mg/rr/`; the decoder change did not move them beyond
noise. The other tables are from the code of `7b9c5adfb` or later (each names its files). The full
run on the merged code (`tmp/mg/full/`, 2 rounds, rerun 4 rounds in `tmp/mg/rr/`) moved none of
this crate's rows beyond noise, except one `ergo_bench` row
([Upstream merge](#upstream-merge-2a8298d79-stock-noodles-bgzf-readers-and-writers)).
The `io::Reader` / `io::IndexedReader` rows of the fast API tables and the `io` API table are from
the code that inflates each BGZF batch on one pool thread: 4 rounds in `target/bench_runs/r7-rerun/`
([Each BGZF batch is inflated on one pool thread](#each-bgzf-batch-is-inflated-on-one-pool-thread)),
except the whole-file and 1 x 64 Mbp light cells of the fast API table, which are from the code that
keeps about 256 KiB in flight per pool thread: 4 rounds in `target/bench_runs/r17-rerun/`
([`bgzf::Reader` keeps about 256 KiB in flight per pool thread](#bgzfreader-keeps-about-256-kib-in-flight-per-pool-thread)),
and the whole-file rows of the `io` API table, which are from the code that reads straight into the
batches: 4 rounds in `tmp/bench/runs/r32-rerun/`, timed without `perf stat`
([`bgzf::Reader` reads straight into its batches](#bgzfreader-reads-straight-into-its-batches)).
The stream table and the streaming row of `bam_io_bench` are from the code that reads the source of
a `StreamReader` in pieces of 64 KiB: 4 rounds without `perf stat` in
`tmp/bench/runs/r31-stream-rerun/` (stream table) and 4 rounds in `tmp/bench/runs/r30-rerun/`
([`StreamReader` reads its source in pieces of 64 KiB](#streamreader-reads-its-source-in-pieces-of-64-kib)).
The `pull_bench` table is from the code that syncs the whole-file planner's oversized chunks in one
pass: 2 rounds in `target/bench_runs/r13/`
([Whole-file planning syncs its oversized chunks in one pass](#whole-file-planning-syncs-its-oversized-chunks-in-one-pass)).
The tables of files without an index are from the code whose unindexed jobs follow the size of the
records, 4 rounds in `tmp/bench/runs/r35-rerun/`
([The jobs of an unindexed read follow the size of the records](#the-jobs-of-an-unindexed-read-follow-the-size-of-the-records)),
and for the files of 5 GB from the code whose ordered calls use chunks of at most 8 MiB, 4 rounds in
`tmp/bench/runs/r36-rerun/`
([The chunks of the ordered calls don't grow with the file](#the-chunks-of-the-ordered-calls-dont-grow-with-the-file)).
The `write_bench` table and the writing rows of the `io` API table are from the code that
compresses each `ParallelWriter` batch on one pool thread: 4 rounds in `target/bench_runs/r16-rerun/`
([`ParallelWriter` compresses each batch on one pool thread](#parallelwriter-compresses-each-batch-on-one-pool-thread)).

### Where this crate is not faster

- **One loop over the whole file on the caller's thread, with light work.** In `fast_api_bench`,
  stock `records()` takes 272.4-282.3 ms in three rounds (352.3 ms in the fourth) and
  `ParallelReader::records()` 305.7-321.0 ms
  ([the fast API table](#the-fast-api-against-stock-noodles-bam-12-threads-vs-12-threads)). In
  `ergo_bench` the rounds overlap: stock 267.59-335.14 ms, `bam_records()` 291.59-360.29 ms,
  `bam_records().next_into()` 211.70-268.46 ms. `io::Reader::records()` takes 278.2-286.8 ms
  against 261.6-277.2 ms for stock, and `read_record()` 183.3-187.6 against 170.7-180.5 ms
  (`io_api_bench`, `r32-rerun`). With heavy work the two are about equal (stock
  2573.0-2677.3 ms, `records()` 2583.2-2658.1 ms). The same work on the workers
  (`par_records()`, `par_fold_records`) takes 107.6-155.4 ms light and 387.0-462.9 ms heavy.
  Noted in `TODO.md`.
- **`bam_records().par_bridge()`** takes 2563.79-2705.99 ms on the whole file: rayon's bridge pulls
  one record at a time through a lock. Use `par_records()` or a `par_fold_*` call.
- **Files without an index**: `raw_records()` is 19% slower than stock with reads of 280-300 kb
  (130.3-134.4 against 107.3-114.4 ms), and up to 7% slower with shorter reads and on files of 5 GB.
  `par_fold_records` and `par_records()` are about equal to stock with these reads and faster with
  shorter ones ([Files without an index](#files-without-an-index), `TODO.md`).
- **`io::IndexedReader` on large regions**: 1 x 64 Mbp with light work takes 475.9-506.0 ms
  against 478.8-513.3 ms for stock in the same runs (`fast_api_bench`, `r17-rerun`), about equal;
  `ParallelReader::query(..).records()` takes 301.8-329.7 ms there.
- **One window per 1-bp site** in `par_pileup_windows` is slower than rust-htslib on 500 bp
  batches (A 25.6-28.1 against 19.2-21.3 ms, B 234.1-254.9 against 98.0-110.8 ms). Pass sites
  to `par_pileup_sites` (A 12.1-13.7 ms) or group them into windows first.
- **A CSI written by noodles** is slower on small regions than a BAI or an htslib CSI (300 x 1 kb:
  263.2-265.9 against 110.3-111.7 and 166.7-168.3 ms). Probably the cost of a workaround: the
  `loffset`s of that CSI are not usable, so this crate reads the ancestor bins' chunks from
  their start (`TODO.md`; the share of this cost was not measured).
- **Writing raw records at level 1** is about equal to stock: `write_raw_record` takes
  687.3-715.5 ms against 692.9-716.7 ms (`write_bench`, `r16-rerun`). Probably because the calling
  thread still encodes, stages and writes to the sink itself, where stock writes from a thread of
  its own (not measured; `TODO.md`). At level 6 (1437.2-1454.8 against 1572.0-1625.6 ms), with
  `write_record` at both levels and `write_alignment_record` at level 1 (level 6 was not rerun),
  and for read + write, filter + write (`bam_io_bench`) and subsets (below), this crate is faster.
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

`pull_bench` (`target/bench_runs/r13/pull_new_{1,2}.tsv`, 2 rounds, median ms of 7-10): the whole
file through a `mapped_primary` + MAPQ >= 20 filter (3,548,664 records kept), one loop on the
caller's thread.

| Loop | ms |
|---|---:|
| stock `MultithreadedReader` + `read_record` | 224.7 / 221.5 |
| `raw_records()`, owned `RawRecord` | 161.1 / 161.9 |
| `raw_records()`, reused buffer (`next_into`) | 152.8 / 153.5 |
| `bam_records()`, owned `bam::Record` | 191.7 / 190.2 |
| `bam_records()`, reused `Record` (`next_into`) | 159.8 / 159.7 |

`ergo_bench` whole file (`tmp/sq/rr/ergo_new_{1..4}.txt`, 4 rounds, median ms of 5, built on
the code with the one-copy record decoder), no filter,
6,337,700 records. Light work reads the flags; heavy work also counts GC, sums qualities and
hashes the CIGAR. The two "workers" rows are a stand-in for `par_records()` written in the bench
with `par_map_chunks`.

| Loop | light | heavy |
|---|---:|---:|
| stock `MultithreadedReader` `records()` | 300.72 / 273.71 / 335.14 / 267.59 | 1507.99 / 1497.37 / 1608.95 / 1478.92 |
| `bam_records()` `for` loop | 291.59 / 308.76 / 360.29 / 308.92 | 1533.48 / 1474.03 / 1671.61 / 1564.36 |
| `bam_records().next_into()` | 211.70 / 229.04 / 268.46 / 223.70 | 1422.72 / 1411.73 / 1557.66 / 1472.78 |
| `bam_records().par_bridge()` (rayon) | 2563.79 / 2673.57 / 2705.99 / 2626.33 | 2927.14 / 2878.86 / 3021.43 / 3007.94 |
| owned `bam::Record` on the workers | 142.82 / 149.15 / 148.18 / 143.79 | 284.39 / 292.40 / 296.38 / 291.99 |
| reused `bam::Record` on the workers | 123.26 / 125.82 / 130.53 / 124.48 | 269.28 / 271.58 / 276.69 / 273.12 |

Streaming from a `Read` with `StreamReader` (`stream_bench`, 4 runs, median ms of 5, same filter as
`pull_bench`; `tmp/bench/runs/r31-stream-rerun/stream_new_{1..4}.tsv`, timed without `perf stat`):

| Input | stock `MultithreadedReader` | `StreamReader` |
|---|---:|---:|
| File | 208.3 / 206.9 / 204.9 / 203.2 | 125.9 / 124.6 / 120.5 / 122.9 |
| Pipe | 323.1 / 324.4 / 317.2 / 319.7 | 219.9 / 230.8 / 220.8 / 224.3 |

### Files without an index

`longread_bench` (`tmp/bench/runs/r35-rerun/{short,long30,long}_new_{1..4}.tsv`, 4 rounds, median ms).
The short reads are `chr20_slice.bam` with its index ignored. The long reads are made by
`gen_longread`, 300.9 MiB each: `tmp/bench_data/longread30.bam` has 15,258 reads of 10-30 kb,
`longread.bam` 1,128 reads of 280-300 kb. The whole file:

| Run | short reads | 10-30 kb | 280-300 kb |
|---|---:|---:|---:|
| stock `MultithreadedReader` + `read_record` | 200.2 / 195.1 / 208.8 / 207.6 | 115.9 / 114.6 / 114.6 / 114.1 | 112.7 / 110.6 / 107.3 / 114.4 |
| `par_fold_records` | 114.6 / 112.7 / 112.7 / 118.7 | 103.4 / 103.7 / 103.6 / 102.1 | 108.2 / 106.4 / 108.3 / 105.5 |
| `par_records()` | 145.2 / 150.1 / 142.5 / 144.4 | 100.5 / 108.1 / 98.3 / 97.7 | 116.4 / 112.3 / 110.4 / 112.7 |
| `raw_records().next_into` | 208.5 / 235.1 / 209.5 / 213.1 | 117.1 / 133.7 / 117.3 / 121.7 | 131.9 / 134.0 / 134.4 / 130.3 |
| `raw_records()` to the first record | 4.3 / 4.2 / 4.5 / 4.0 | 2.4 / 2.4 / 2.3 / 2.3 | 3.2 / 3.0 / 3.3 / 2.7 |

A file of 5.0-5.3 GB, which repeats the records of the same input (the program makes it up while reading,
so it needs no space). The output of `par_filter_to_writer` is discarded.
`tmp/bench/runs/r36-rerun/{short,long30,long}_new_{1..4}.tsv`:

| Run | short reads | 10-30 kb | 280-300 kb |
|---|---:|---:|---:|
| stock `MultithreadedReader` + `read_record`, first 1.3 GB | 693.7 / 657.0 / 638.2 / 699.1 | 402.6 / 399.6 / 389.2 / 388.7 | 388.4 / 385.5 / 387.7 / 394.5 |
| `raw_records().next_into`, first 1.3 GB | 656.9 / 625.6 / 656.1 / 650.2 | 392.3 / 382.3 / 383.4 / 389.7 | 410.7 / 408.8 / 418.4 / 418.4 |
| `raw_records()` to the first record | 3.0 / 2.7 / 2.9 / 3.0 | 2.2 / 2.2 / 2.2 / 2.1 | 3.2 / 2.9 / 3.1 / 2.9 |
| `par_chunks_ordered`, the whole file, counting | 1678.1 / 1662.2 / 1664.0 / 1661.7 | 1377.0 / 1314.2 / 1277.7 / 1372.4 | 1397.3 / 1396.0 / 1390.8 / 1402.3 |
| `par_filter_to_writer`, the whole file, keeping all records | 2049.6 / 2005.1 / 2011.5 / 1991.4 | 1522.7 / 1469.7 / 1426.5 / 1597.2 | 1559.0 / 1534.9 / 1545.7 / 1554.0 |

### Region queries

`ergo_bench` regions (`tmp/sq/rr/ergo_new_{1..4}.txt`, 4 rounds, median ms of 5), random regions
with a fixed seed, light work. The two stand-in rows are written in the bench with
`par_query_ordered` (workers fill a buffer per task, the caller decodes in order); the shipped
`ParallelReader::query` is measured in [the fast API
table](#the-fast-api-against-stock-noodles-bam-12-threads-vs-12-threads).

| Reader | 300 x 1 kb | 100 x 100 kb | 10 x 5 Mbp | 1 x 64 Mbp |
|---|---:|---:|---:|---:|
| noodles `query().records()`, 1 thread | 336.36 / 326.66 / 343.52 / 336.13 | 326.76 / 329.53 / 359.93 / 338.73 | 777.30 / 758.74 / 797.80 / 778.86 | 1460.15 / 1377.12 / 1508.69 / 1460.83 |
| noodles `MultithreadedReader` `query().records()` | 3577.32 / 3423.37 / 3731.81 / 3433.54 | 1269.76 / 1263.06 / 1359.51 / 1252.40 | 383.26 / 365.14 / 412.86 / 387.33 | 497.54 / 459.37 / 573.07 / 533.08 |
| rust-htslib `fetch` + `read` | 198.75 / 207.79 / 199.69 / 204.09 | 215.16 / 216.11 / 214.76 / 204.67 | 494.31 / 495.78 / 476.35 / 475.90 | 829.93 / 787.56 / 863.53 / 810.02 |
| `par_query_fold` | 115.08 / 121.12 / 114.91 / 120.42 | 137.75 / 134.88 / 136.46 / 135.71 | 77.18 / 73.94 / 77.38 / 75.01 | 111.09 / 115.08 / 115.39 / 113.37 |
| stand-in `query().records()`, owned `bam::Record` | 123.76 / 122.03 / 121.12 / 127.19 | 224.98 / 221.76 / 250.53 / 216.30 | 395.60 / 257.39 / 290.61 / 251.77 | 491.07 / 451.13 / 575.25 / 448.45 |
| stand-in `query().read_record` | 120.75 / 113.24 / 120.08 / 124.99 | 225.44 / 193.95 / 246.58 / 209.07 | 280.42 / 215.84 / 389.54 / 200.72 | 490.30 / 391.98 / 525.25 / 359.44 |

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

`bam_io_bench` (`tmp/mg/rr/bamio_new_{1..4}.txt`, 4 rounds, median ms of 3), `mapped_primary` +
MAPQ >= 20 filter:

| Run | stock noodles | rust-htslib | `noodles-bam-par` |
|---|---:|---:|---:|
| BAM -> BAM, filter + write | 1401.8 / 1436.0 / 1498.8 / 1468.4 | 1522.9 / 1485.3 / 1423.7 / 1474.4 | 950.1 / 949.7 / 958.4 / 990.5 |
| Streaming read (`StreamReader`), from `tmp/bench/runs/r30-rerun/bamio_new_{1..4}.tsv` | 244.3 / 248.6 / 235.1 / 237.1 | - | 125.6 / 125.1 / 120.4 / 110.2 |
| Sequence + quality to ASCII (FASTQ-style), `RecordRefExt` `decode_*_into` | 231.7 / 231.5 / 226.5 / 233.4 | - | 119.7 / 125.8 / 118.8 / 118.8 |

`write_bench` (`target/bench_runs/r16-rerun/write_new_{1..4}.tsv`, 4 rounds, median ms of 5), output
to `/dev/shm`, from the code that compresses each `ParallelWriter` batch on one pool thread
([`ParallelWriter` compresses each batch on one pool thread](#parallelwriter-compresses-each-batch-on-one-pool-thread)).
"Raw" writes 6,337,700 pre-loaded records; "record" writes 300,000; "pipe" reads and writes the
whole file. The `noodles-bam-par` cell of record (`RecordBuf`), level 6, was not rerun; it has
the 2 rounds of the full run (`target/bench_runs/r16/write_new_{1,2}.tsv`), the first with its
stock control at 158.9 ms.

| Run | stock noodles | rust-htslib | `noodles-bam-par` |
|---|---:|---:|---:|
| raw, level 1 | 704.3 / 716.7 / 701.0 / 692.9 | 802.2 / 816.2 / 827.7 / 833.1 | 687.3 / 692.5 / 693.4 / 715.5 (`write_raw_record`) |
| record (`bam::Record`), level 1 | 66.9 / 67.4 / 69.9 / 69.2 | - | 60.7 / 60.4 / 63.0 / 64.0 |
| record (`RecordBuf`), level 1 | 104.8 / 107.5 / 106.6 / 113.8 | - | 99.5 / 101.8 / 101.9 / 103.8 |
| pipe, level 1 | 1616.4 / 1564.7 / 1584.7 / 1586.8 | 1177.0 / 1180.0 / 1190.7 / 1210.0 | 782.8 / 774.2 / 798.7 / 795.9 (`raw_records` -> `write_raw_record`) |
| raw, level 6 | 1573.0 / 1625.6 / 1572.0 / 1574.8 | 2246.2 / 2275.7 / 2268.5 / 2250.6 | 1454.8 / 1440.8 / 1453.5 / 1437.2 (`write_raw_record`) |
| record (`bam::Record`), level 6 | 95.7 / 96.6 / 96.5 / 97.5 | - | 89.9 / 92.9 / 92.0 / 90.0 |
| record (`RecordBuf`), level 6 | 117.9 / 121.5 / 119.7 / 123.0 | - | 152.1 / 113.5 (full run) |
| pipe, level 6 | 2208.0 / 2237.7 / 2247.7 / 2263.9 | 2440.6 / 2456.0 / 2446.0 / 2548.0 | 1561.6 / 1573.4 / 1556.7 / 1575.5 (`raw_records` -> `write_raw_record`) |

"Subset" copies BGZF blocks it does not need to change (pass-through) unless `recompress(true)`
is set. No stock column; from the code of `7b9c5adfb` (`tmp/sc/rr/write_new_{1..4}.txt`, 4 rounds,
median ms of 5), since the merged-build binaries were built without the bench's `new_api` feature
that runs `recompress(true)`.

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

Source: `tmp/sq/rr/fast_new_{1..4}.txt` (4 rounds of `tmp/fair_12t_bench/src/bin/fast_api_bench`,
12 threads, 7 iterations, input `tmp/bench_data/chr20_slice.bam`, 297.8 MiB), built on the code
with the one-copy record decoder, on top of the merge `2a8298d79`, so stock is upstream `noodles`
with its rewritten `MultithreadedReader`. Each cell
is the median in ms of the 7 iterations, rounds 1 to 4. The files also hold the min and max of each
row and a check that every row returns equal results. The same runs on the upstream before the merge
are in `tmp/mg/stock/fast_old_{1..4}.txt` ([Upstream merge](#upstream-merge-2a8298d79-stock-noodles-bgzf-readers-and-writers)).
The `io::Reader` / `io::IndexedReader` rows are from the later code of
[Each BGZF batch is inflated on one pool thread](#each-bgzf-batch-is-inflated-on-one-pool-thread):
`target/bench_runs/r7-rerun/fast_new_{1..4}.txt` (4 rounds, `benchmarks/src/bin/fast_api_bench`),
the heavy 10 x 5 Mbp cell from `target/bench_runs/r7/fast_new_{1,2}.txt` (2 rounds), and the light
whole-file and 1 x 64 Mbp cells from the code of
[`bgzf::Reader` keeps about 256 KiB in flight per pool thread](#bgzfreader-keeps-about-256-kib-in-flight-per-pool-thread):
`target/bench_runs/r17-rerun/fast_new_{1..4}.tsv` (4 rounds).

The regions are random with a fixed seed. Light work per record is the flags (a count and a flag
sum); heavy work also reads the bases (GC count), the qualities (sum) and the CIGAR (a hash). The
same function runs on every row. Stock `noodles-bam` reads with `MultithreadedReader` on 12
threads. `ParallelReader` and the `io` readers use the global pool set to 12 threads.

**Light work** (median ms, rounds 1 to 4)

| Method | Whole file | 300 x 1 kbp | 100 x 100 kbp | 10 x 5 Mbp | 1 x 64 Mbp |
|---|---:|---:|---:|---:|---:|
| stock `noodles-bam`, 12-thread `MultithreadedReader`, `records()` | 279.5 / 282.3 / 352.3 / 272.4 | 3462.4 / 3414.2 / 3624.1 / 3502.3 | 1302.1 / 1292.2 / 1390.8 / 1335.6 | 363.5 / 355.7 / 354.1 / 370.7 | 492.3 / 492.7 / 472.0 / 473.8 |
| `io::Reader` / `io::IndexedReader` `records()` | 296.1 / 294.6 / 298.9 / 292.0 | 141.4 / 143.4 / 145.1 / 143.1 | 158.6 / 155.5 / 162.3 / 158.6 | 267.3 / 265.1 / 269.6 / 268.7 | 506.0 / 484.4 / 475.9 / 476.9 |
| `ParallelReader::records()` / `query(..).records()` | 305.7 / 306.4 / 321.0 / 319.0 | 89.9 / 90.4 / 94.8 / 90.5 | 170.8 / 168.7 / 169.5 / 170.2 | 197.5 / 208.0 / 201.1 / 203.8 | 301.8 / 304.1 / 306.6 / 329.7 |
| `read_record` (whole file: `bam_records().next_into()`, which forwards to `read_record`) | 231.2 / 220.8 / 256.2 / 225.9 | 89.6 / 90.3 / 92.5 / 91.8 | 159.4 / 155.2 / 155.9 / 160.8 | 151.3 / 166.0 / 159.1 / 151.1 | 222.8 / 231.6 / 230.9 / 232.2 |
| `par_records()` / `query(..).par_records()` | 150.6 / 149.0 / 155.4 / 150.9 | 76.2 / 77.3 / 84.4 / 78.6 | 160.2 / 156.7 / 154.6 / 157.8 | 99.9 / 102.9 / 99.7 / 102.2 | 145.3 / 142.2 / 143.4 / 144.0 |
| `par_fold_records` / `par_query_fold` (zero-copy closure) | 109.3 / 108.6 / 107.6 / 107.9 | 74.0 / 76.2 / 77.8 / 78.5 | 138.6 / 135.4 / 136.3 / 139.3 | 70.5 / 71.7 / 71.0 / 72.0 | 112.3 / 112.0 / 111.6 / 110.4 |

**Heavy work** (median ms, rounds 1 to 4)

| Method | Whole file | 300 x 1 kbp | 100 x 100 kbp | 10 x 5 Mbp | 1 x 64 Mbp |
|---|---:|---:|---:|---:|---:|
| stock `noodles-bam`, 12-thread `MultithreadedReader`, `records()` | 2643.6 / 2677.3 / 2660.1 / 2573.0 | 3465.4 / 3435.8 / 3563.8 / 3750.7 | 1752.9 / 1772.5 / 1755.6 / 1796.2 | 1581.2 / 1608.8 / 1565.3 / 1600.0 | 2811.2 / 2920.1 / 2778.2 / 2956.6 |
| `io::Reader` / `io::IndexedReader` `records()` | 2532.2 / 2515.4 / 2520.7 / 2522.8 | 156.0 / 157.6 / 156.1 / 156.7 | 603.6 / 568.9 / 572.0 / 570.0 | 1414.9 / 1447.9 | 2763.7 / 2734.8 / 2742.7 / 2739.4 |
| `ParallelReader::records()` / `query(..).records()` | 2637.3 / 2601.0 / 2583.2 / 2658.1 | 101.5 / 100.9 / 101.3 / 101.1 | 530.6 / 538.1 / 521.3 / 541.9 | 1356.5 / 1368.7 / 1353.2 / 1406.3 | 2536.1 / 2691.5 / 2562.4 / 2572.7 |
| `read_record` (whole file: `bam_records().next_into()`, which forwards to `read_record`) | 2494.9 / 2490.8 / 2565.3 / 2630.3 | 101.7 / 101.3 / 101.2 / 100.1 | 506.5 / 500.6 / 508.0 / 525.0 | 1293.7 / 1264.0 / 1304.0 / 1362.5 | 2437.6 / 2454.9 / 2460.2 / 2475.5 |
| `par_records()` / `query(..).par_records()` | 416.8 / 418.2 / 462.9 / 462.5 | 92.1 / 90.3 / 90.5 / 92.3 | 373.2 / 375.0 / 369.7 / 382.3 | 281.1 / 282.0 / 275.9 / 286.9 | 424.3 / 441.0 / 457.4 / 433.8 |
| `par_fold_records` / `par_query_fold` (zero-copy closure) | 387.0 / 390.4 / 405.3 / 398.7 | 89.3 / 87.7 / 87.1 / 92.1 | 391.4 / 388.8 / 390.9 / 398.6 | 245.0 / 245.4 / 240.2 / 247.5 | 396.9 / 416.5 / 406.1 / 396.1 |

What the tables show:

- **One loop over the whole file: stock is faster with light work, about equal with heavy work.**
  With light work, stock takes 272.4-282.3 ms in three rounds and 352.3 ms in the fourth,
  `ParallelReader::records()` 305.7-321.0 ms and `io::Reader` 292.0-298.9 ms (stock 296.9-326.1
  ms in the runs of that row); with heavy work
  stock takes 2573.0-2677.3 ms and `records()` 2583.2-2658.1 ms.
- **Work on the workers is faster than stock**: on the whole file `par_records()` takes
  149.0-155.4 ms and `par_fold_records` 107.6-109.3 ms with light work, 416.8-462.9 and
  387.0-405.3 ms with heavy work.
- **Region queries are faster than stock in every cell** except the `io::IndexedReader` row on 1 x
  64 Mbp with light work, which is about equal (475.9-506.0 against 478.8-513.3 ms for stock in the
  same runs); with heavy work it is faster (2734.8-2763.7 against 2823.0-2871.6 ms). Stock with 12
  threads is slow on 300 regions of 1 kbp (3414.2-3624.1 ms); stock with 1 thread takes 335.2-341.6
  ms on them (the `io` table below).

### The `io` API against stock `noodles-bam`

Source: `target/bench_runs/r7-rerun/io_new_{1..4}.txt` (4 rounds of
`benchmarks/src/bin/io_api_bench`, 12 threads, 7 iterations, same input, the build of
[Each BGZF batch is inflated on one pool thread](#each-bgzf-batch-is-inflated-on-one-pool-thread), light work).
Median ms, rounds 1 to 4. The stock 12-thread query rows read 4-7% higher in this binary than in
the one before it, with the same instruction count (see that entry). The two whole-file rows are
from `tmp/bench/runs/r32-rerun/io_new_{1..4}.tsv` (4 rounds without `perf stat`, the build of
[`bgzf::Reader` reads straight into its batches](#bgzfreader-reads-straight-into-its-batches),
every column).

| Workload | stock, 1 thread | stock, 12 threads | `io::Reader` | `io::IndexedReader` |
|---|---:|---:|---:|---:|
| Whole file, `records()` | 1151.3 / 1182.7 / 1151.6 / 1168.8 | 261.8 / 264.7 / 261.6 / 277.2 | 286.8 / 285.0 / 283.1 / 278.2 | 276.0 / 269.3 / 283.7 / 262.2 |
| Whole file, `read_record()` | 1031.0 / 1050.3 / 1041.4 / 1097.1 | 170.7 / 180.5 / 172.7 / 172.6 | 187.6 / 183.6 / 183.8 / 183.3 | not measured |
| 300 x 1 kbp, `query().records()` | 331.6 / 330.9 / 328.5 / 331.1 | 3471.5 / 3465.9 / 3464.3 / 3462.1 | 275.3 / 273.4 / 272.6 / 276.4 | 143.3 / 143.9 / 143.2 / 144.5 |
| 100 x 100 kbp, `query().records()` | 348.1 / 355.7 / 349.7 / 347.4 | 1313.6 / 1310.9 / 1309.7 / 1308.5 | 195.1 / 194.1 / 196.6 / 200.8 | 155.0 / 158.8 / 156.8 / 156.7 |
| 10 x 5 Mbp, `query().records()` | 707.8 / 722.7 / 709.7 / 707.9 | 361.0 / 361.1 / 360.1 / 360.1 | 268.2 / 275.3 / 268.5 / 269.1 | 269.8 / 272.2 / 267.4 / 269.4 |
| 1 x 64 Mbp, `query().records()` | 1343.4 / 1341.3 / 1337.9 / 1340.7 | 491.2 / 489.0 / 487.8 / 487.6 | 472.2 / 470.2 / 477.5 / 474.5 | 487.6 / 493.4 / 482.6 / 483.8 |
| 300 x 200 bp, one every 2 kbp, `query().records()` | 312.5 / 326.1 / 307.9 / 307.0 | 3832.1 / 3824.4 / 3822.0 / 3801.3 | 69.5 / 70.6 / 66.5 / 69.2 | 56.7 / 60.3 / 55.9 / 56.1 |

The stock cells of the last row are from `tmp/bench/runs/r23-rerun` (4 rounds). Its other cells, and
the `io::Reader` cells of 300 x 1 kbp and 100 x 100 kbp, are from `tmp/bench/runs/r24-rerun`
(4 rounds), the build of
[Queries of nearby regions use blocks again](#queries-of-nearby-regions-use-blocks-again).

`io::IndexedReader::query().read_record()` took 142.5 / 142.7 / 142.8 / 141.9,
133.3 / 133.3 / 133.1 / 132.5, 212.2 / 211.4 / 211.7 / 210.9 and 375.2 / 373.3 / 374.2 / 372.9 ms on
the four region rows (300 x 1 kbp, 100 x 100 kbp, 10 x 5 Mbp, 1 x 64 Mbp).

Writing (from `target/bench_runs/r16-rerun/io_new_{1..4}.tsv`, the code that compresses each
`ParallelWriter` batch on one pool thread,
[`ParallelWriter` compresses each batch on one pool thread](#parallelwriter-compresses-each-batch-on-one-pool-thread)):
the first 500,000 records of the input to `/dev/shm` at level 6 (each run writes, finishes, then
inflates and checksums the file; both outputs are 23.4 MiB), median ms, rounds 1 to 4: stock
`MultithreadedWriter` on 12 threads 159.1 / 158.9 / 166.8 / 158.9, `io::Writer`
157.1 / 151.5 / 158.2 / 151.9. Before that change they were equal (158.3 / 155.6 / 161.5 / 153.5
against 158.1 / 154.9 / 155.0 / 151.8, `tmp/mg/stock/io_new_{1..4}.txt`).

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

### Upstream merge (`2a8298d79`): stock noodles-bgzf readers and writers

The merge brought upstream `noodles` into this branch. `noodles-bgzf`'s `MultithreadedReader` now
reads frames in batches on its own thread and inflates them on dedicated worker threads,
`MultithreadedWriter` uses worker threads too, and `io::Reader` reads frames through a buffer. This
crate's code did not change. "Before" is the bench binaries built on the upstream before the merge
(`tmp/bins_ea1`, the code of `ba6ed0661`), "after" the same benches built on the merged code
(`tmp/bins_mg1`), old and new alternating, 12 threads on both sides, input
`tmp/bench_data/chr20_slice.bam` (long reads: `tmp/bench_data/longread.bam`). Sources:
`tmp/mg/stock/{fast,io}_{old,new}_{1..4}.txt` (`fast_api_bench`, `io_api_bench`, median of 7) and
`tmp/mg/rr/<bench>_{old,new}_{1..4}.txt` (the others, median of 5, `bam_io_bench` of 3). Stock rows,
median ms, rounds 1 to 4:

| Stock row | before | after |
|---|---:|---:|
| `fast_api_bench`, whole file, `records()`, light | 591.1 / 565.0 / 591.2 / 597.9 | 275.8 / 287.0 / 268.7 / 273.9 |
| `fast_api_bench`, whole file, `records()`, heavy | 2943.3 / 2955.6 / 2888.1 / 2884.4 | 2561.0 / 2651.5 / 2580.0 / 2579.8 |
| `io_api_bench`, whole file, `read_record()` | 497.4 / 489.7 / 485.5 / 461.6 | 172.3 / 175.3 / 178.1 / 178.9 |
| `fast_api_bench`, 300 x 1 kbp, `query().records()`, light | 2614.2 / 2611.3 / 2597.6 / 2595.1 | 3437.2 / 3434.2 / 3357.1 / 3388.6 |
| `fast_api_bench`, 100 x 100 kbp, `query().records()`, light | 1070.9 / 1011.0 / 1028.8 / 1034.1 | 1285.4 / 1296.2 / 1305.9 / 1277.9 |
| `fast_api_bench`, 10 x 5 Mbp, `query().records()`, light | 442.5 / 436.1 / 440.6 / 433.9 | 352.3 / 353.9 / 385.5 / 350.6 |
| `fast_api_bench`, 1 x 64 Mbp, `query().records()`, light | 706.1 / 678.4 / 686.5 / 671.1 | 482.5 / 474.6 / 546.0 / 469.2 |
| `pull_bench`, `read_record` with a filter | 553.2 / 547.2 / 540.4 / 543.5 | 227.5 / 219.1 / 210.4 / 212.4 |
| `stream_bench`, file | 527.2 / 537.2 / 538.8 / 531.0 | 207.3 / 206.5 / 207.5 / 207.6 |
| `stream_bench`, pipe | 825.1 / 823.8 / 817.1 / 817.5 | 316.1 / 321.4 / 320.9 / 322.1 |
| `longread_bench`, `read_record` | 221.9 / 220.1 / 215.0 / 221.2 | 102.2 / 100.1 / 100.6 / 96.8 |
| `bam_io_bench`, filter + write | 1670.1 / 1749.4 / 1699.2 / 1692.7 | 1401.8 / 1436.0 / 1498.8 / 1468.4 |
| `write_bench`, raw, level 1 | 846.9 / 847.1 / 844.3 / 880.9 | 677.6 / 688.6 / 684.7 / 688.0 |
| `write_bench`, raw, level 6 | 1703.5 / 1714.4 / 1693.3 / 1696.2 | 1479.7 / 1430.8 / 1452.0 / 1437.7 |
| `write_bench`, pipe, level 1 | 1893.0 / 1879.4 / 1892.7 / 1874.5 | 1537.1 / 1540.0 / 1526.3 / 1536.0 |
| `write_bench`, pipe, level 6 | 2458.3 / 2457.5 / 2458.7 / 2488.8 | 2109.2 / 2131.9 / 2123.6 / 2115.5 |
| `io_api_bench`, 500,000 records, level 6 | 155.3 / 155.5 / 155.6 / 155.5 | 158.3 / 155.6 / 161.5 / 153.5 |

Stock is now faster than this crate's single-thread loops over the whole file and than
`StreamReader` ([Where this crate is not faster](#where-this-crate-is-not-faster)), slower than
before on small regions, and its writer is faster than `write_raw_record`. The `io_api_bench`
writer row did not move: the README's earlier 621.9 ms for it came from an older run
(`tmp/c8c1f/io_new.txt`), and the code before the merge already gave 155.3-155.6 ms
(`io::Writer` 153.3-154.8 ms).

The other benchmarks were run (`tmp/mg/full/`, 2 rounds; rerun 4 rounds in `tmp/mg/rr/` for every
program with a row beyond 5%), and this crate's rows did not move beyond noise, except one
`ergo_bench` row. The same loop in `fast_api_bench` did not move; the cause was not looked into:

| This crate's row | before | after |
|---|---:|---:|
| `ergo_bench`, `bam_records()` `for` loop, light | 318.70 / 305.38 / 329.39 / 316.96 | 339.21 / 338.75 / 342.08 / 357.26 |
| `fast_api_bench`, `ParallelReader::bam_records()`, light | 332.8 / 332.0 / 330.2 / 336.9 | 338.4 / 342.3 / 339.1 / 324.7 |

### The record decoder reads the payload in place

`BamRecordDecoder` turns a record's bytes into a `bam::Record` by running stock `read_record`
over them, so the record is validated exactly as stock validates it. It used to copy each
record's bytes into a buffer of its own first, and stock then copied them again into the record.
Its reader now reads straight from the caller's slice, so each record is copied once. It is used
by `ParallelReader::records()`, `bam_records()`, `read_record` / `next_into`, the `query(..)`
record loops, `StreamReader` and `par_records()`. Results are unchanged: the decoder tests
compare every record, and 9 malformed payloads, with stock.

Before is `tmp/bins_mg1` (the code of `d3e9653f0`), after is `tmp/bins_dc1` (this change), both
built with `RUSTFLAGS="-C llvm-args=-align-all-functions=6"`, old and new alternating, 12 threads
on both sides, input `tmp/bench_data/chr20_slice.bam`. Sources: `tmp/sq/rr/<bench>_{old,new}_{1..4}.txt`
(`fast_api_bench` median of 7, `ergo_bench` and `pull_bench` median of 5, `trait_route` median of 7).
The control rows run stock code in the same process; they show how much the machine moved between
the rounds. Median ms, rounds 1 to 4:

| Row | before | after |
|---|---:|---:|
| `fast_api_bench`, whole file, light: stock `records()` (control) | 283.7 / 336.1 / 326.8 / 299.4 | 279.5 / 282.3 / 352.3 / 272.4 |
| `fast_api_bench`, whole file, light: `ParallelReader::records()` | 326.6 / 338.4 / 439.9 / 348.7 | 305.7 / 306.4 / 321.0 / 319.0 |
| `fast_api_bench`, whole file, light: `bam_records()` | 331.4 / 341.4 / 379.2 / 336.9 | 310.7 / 299.1 / 324.9 / 298.6 |
| `fast_api_bench`, whole file, light: `bam_records().next_into()` | 244.9 / 255.5 / 328.0 / 268.4 | 231.2 / 220.8 / 256.2 / 225.9 |
| `fast_api_bench`, 10 x 5 Mbp, light: stock `query().records()` (control) | 361.7 / 355.0 / 391.9 / 381.5 | 363.5 / 355.7 / 354.1 / 370.7 |
| `fast_api_bench`, 10 x 5 Mbp, light: `query(..).records()` | 222.1 / 219.6 / 249.7 / 229.7 | 197.5 / 208.0 / 201.1 / 203.8 |
| `fast_api_bench`, 10 x 5 Mbp, light: `query(..).read_record` | 169.7 / 167.1 / 183.0 / 174.1 | 151.3 / 166.0 / 159.1 / 151.1 |
| `fast_api_bench`, 1 x 64 Mbp, light: stock `query().records()` (control) | 478.4 / 479.8 / 543.4 / 564.8 | 492.3 / 492.7 / 472.0 / 473.8 |
| `fast_api_bench`, 1 x 64 Mbp, light: `query(..).records()` | 318.2 / 324.0 / 353.3 / 344.5 | 301.8 / 304.1 / 306.6 / 329.7 |
| `fast_api_bench`, 1 x 64 Mbp, light: `query(..).read_record` | 237.6 / 232.6 / 254.2 / 280.0 | 222.8 / 231.6 / 230.9 / 232.2 |
| `ergo_bench`, whole file, light: stock `records()` (control) | 266.64 / 265.94 / 294.65 / 275.43 | 300.72 / 273.71 / 335.14 / 267.59 |
| `ergo_bench`, whole file, light: `bam_records()` `for` loop | 323.08 / 310.02 / 379.39 / 346.42 | 291.59 / 308.76 / 360.29 / 308.92 |
| `ergo_bench`, whole file, light: `bam_records().next_into()` | 233.75 / 233.24 / 252.40 / 283.19 | 211.70 / 229.04 / 268.46 / 223.70 |
| `ergo_bench`, whole file, light: `bam_records().par_bridge()` | 2855.10 / 2859.43 / 3026.43 / 2981.79 | 2563.79 / 2673.57 / 2705.99 / 2626.33 |
| `ergo_bench`, whole file, heavy: `bam_records().par_bridge()` | 3117.45 / 3191.19 / 3122.09 / 3205.25 | 2927.14 / 2878.86 / 3021.43 / 3007.94 |
| `trait_route`, whole file, light: noodles `read_record` over inflated memory (control) | 104.5 / 108.0 / 102.7 / 102.4 | 112.4 / 109.6 / 119.7 / 102.8 |
| `trait_route`, whole file, light: stock `MultithreadedReader` + `read_record` (control) | 188.1 / 217.6 / 187.0 / 183.6 | 210.7 / 182.3 / 230.4 / 174.2 |
| `trait_route`, whole file, light: `bam_records()` | 346.3 / 386.7 / 343.1 / 325.6 | 295.4 / 313.7 / 339.4 / 290.5 |
| `trait_route`, whole file, light: `next_into()` | 238.5 / 284.2 / 240.0 / 237.9 | 220.0 / 244.9 / 270.1 / 217.7 |

In `fast_api_bench`, every round after is below every round before for `records()`,
`bam_records()`, both 10 x 5 Mbp rows and the 1 x 64 Mbp `read_record` row; the other rows are
lower in each round but overlap across rounds. Both `par_bridge()` rows are lower in every round.
`ergo_bench`'s `for` loop and `trait_route`'s `bam_records()` are lower in each of the 4 rounds,
the `next_into()` rows of both in 3 of 4. The `trait_route` ceiling, which runs only stock code,
read higher after (102.8-119.7 against 102.4-108.0 ms).

Did not move: the `pull_bench` loops (`bam_records()` 225.8 / 211.7 / 204.0 / 207.7 before,
190.4 / 207.4 / 206.4 / 198.7 after; its stock control 221.2 / 254.2 / 220.2 / 240.2 and
222.2 / 251.0 / 256.1 / 218.3), `StreamReader` (`stream_bench`, `tmp/sq/full/`, 2 rounds, file
284.4 / 283.0 before, 282.0 / 283.1 after), the heavy-work loops, and `par_records()`. With heavy
work the record loop is a small part of the time. In `ergo_bench`, heavy `next_into()` read
higher in every round (1367.00 / 1347.66 / 1361.67 / 1424.27 before, 1422.72 / 1411.73 /
1557.66 / 1472.78 after), and so did its stock control (1427.68 / 1388.20 / 1441.86 / 1455.99
before, 1507.99 / 1497.37 / 1608.95 / 1478.92 after).

Unresolved: three `io_api_bench` rows read 6-8% higher after, and `io::Reader` and
`io::IndexedReader` do not run the decoder (they read through stock `bam::io::Reader` over this
crate's `bgzf::Reader`). The same `io::IndexedReader` loop in `fast_api_bench` did not move, and
`trait_route`'s rows over the same reader read lower after. The cause was not found:

| Row | before | after |
|---|---:|---:|
| `io_api_bench`, 10 x 5 Mbp: stock 12 threads `query().records()` (control) | 353.3 / 368.8 / 359.0 / 363.7 | 366.5 / 375.7 / 391.9 / 367.7 |
| `io_api_bench`, 10 x 5 Mbp: `io::Reader` `query().records()` | 332.6 / 327.9 / 334.3 / 332.1 | 365.1 / 337.6 / 359.8 / 357.2 |
| `io_api_bench`, 10 x 5 Mbp: `io::IndexedReader` `query().records()` | 334.0 / 324.8 / 332.4 / 330.9 | 349.0 / 329.1 / 371.1 / 355.1 |
| `io_api_bench`, 1 x 64 Mbp: stock 12 threads `query().records()` (control) | 477.1 / 508.5 / 476.8 / 543.6 | 506.2 / 484.5 / 594.1 / 482.8 |
| `io_api_bench`, 1 x 64 Mbp: `io::IndexedReader` `query().records()` | 600.7 / 585.4 / 598.9 / 655.6 | 642.9 / 654.6 / 711.1 / 640.0 |
| `fast_api_bench`, 10 x 5 Mbp: `io::IndexedReader` `query().records()` | 330.5 / 321.5 / 355.2 / 370.1 | 332.1 / 338.7 / 330.6 / 344.2 |
| `fast_api_bench`, 1 x 64 Mbp: `io::IndexedReader` `query().records()` | 609.2 / 596.0 / 660.7 / 645.9 | 595.1 / 634.6 / 595.7 / 637.6 |

The other benchmarks were run (`tmp/sq/full/`, 2 rounds, and `trait_route`, `fast_api_bench`,
`io_api_bench` in `tmp/sq/b/`, 2 rounds; rerun 4 rounds in `tmp/sq/rr/` for every program with a
row beyond 5%: `fast_api_bench`, `io_api_bench`, `ergo_bench`, `pull_bench`,
`batched_pileup_bench`, `depth_cap_bench`, `csi_bench`, `longread_bench`, `write_bench`,
`trait_route`) and did not move beyond noise. The `write_bench` `recompress(true)` rows were not
measured: the bench binaries were built without the bench's `new_api` feature, so they print NaN
before and after.

### Each BGZF batch is inflated on one pool thread

`bgzf::Reader`, behind `io::Reader` and `io::IndexedReader`, reads the compressed blocks on the
calling thread and hands them to the pool in batches. Each batch job used to split its blocks
again across the pool (`inflate_batch`, a parallel iterator over the blocks), so every batch woke
most of the 12 workers, which then went back to sleep: about 600 batches and 17,000 sleeps per
pass of the whole file. A job now inflates the blocks of its batch one after another, as stock's
`MultithreadedReader` does with its batches; the batches in flight (up to threads + 2) keep the
pool busy. `StreamReader` keeps the split, since its few large batches need it. The bytes,
virtual positions and errors are unchanged (the `bgzf` suites compare them with stock).

Profile of `io_api_bench`, whole file, light work, `io::Reader` `read_record()`, 12 threads, 7
passes (`perf stat` and `/proc/<pid>/task/*`; "after" is build `7b54ed770983-d72f4a4c7`, the code
of this change but for one doc comment):

| | before | after |
|---|---:|---:|
| median ms | 293.4 | 233.0 |
| user / system time of the process | 12.53 / 5.44 s | 9.57 / 1.53 s |
| pool threads: voluntary / involuntary context switches | 124,143 / 56,743 | 13,516 / 300 |
| pool threads: system time | 4.56 s | 0.76 s |
| calling thread: voluntary context switches (waits for a batch) | 384 | 83 |
| page faults | 118,571 | 157,696 |
| peak RSS | 129-130 MiB | 109-114 MiB |

Before is build `f80e3f4bd973` (the code of `f80e3f4bd`), after is `7b54ed770983-d41554fb4`
(this change on `7b54ed770`), both built by `benchmarks/bench_cycle.sh build` with
`RUSTFLAGS="-C llvm-args=-align-all-functions=6"` and rustc 1.100.1 (records in
`target/bench_bins/<id>/build.txt`), 12 threads, input `tmp/bench_data/chr20_slice.bam`. Full run:
`target/bench_runs/r7` (every program, a warm-up, then old, new, new, old; `history.csv` round
`r7-2026-12-17`; a system restart fell between the third and fourth `trait_route` run). Rerun of
the flagged rows: `target/bench_runs/r7-rerun` (4 rounds); outcomes in `tmp/r6/r7_confirm.txt`.
Median ms of 7, rounds 1 to 4 of the rerun. Every row below moved:

| Row | before | after |
|---|---:|---:|
| `fast_api_bench`, whole file, light: `io::Reader` `records()` | 384.7 / 383.3 / 384.0 / 386.2 | 311.7 / 301.8 / 310.7 / 310.0 |
| `fast_api_bench`, whole file, heavy: `io::Reader` `records()` | 2688.0 / 2674.9 / 2672.2 / 2690.7 | 2532.2 / 2515.4 / 2520.7 / 2522.8 |
| `fast_api_bench`, 300 x 1 kbp, light: `io::IndexedReader` `query().records()` | 161.2 / 157.8 / 157.6 / 157.6 | 141.4 / 143.4 / 145.1 / 143.1 |
| `fast_api_bench`, 300 x 1 kbp, heavy: `io::IndexedReader` `query().records()` | 176.4 / 172.9 / 171.7 / 172.7 | 156.0 / 157.6 / 156.1 / 156.7 |
| `fast_api_bench`, 100 x 100 kbp, light: `io::IndexedReader` `query().records()` | 179.6 / 177.4 / 175.3 / 198.1 | 158.6 / 155.5 / 162.3 / 158.6 |
| `fast_api_bench`, 100 x 100 kbp, heavy: `io::IndexedReader` `query().records()` | 628.8 / 626.2 / 624.7 / 632.4 | 603.6 / 568.9 / 572.0 / 570.0 |
| `fast_api_bench`, 10 x 5 Mbp, light: `io::IndexedReader` `query().records()` | 337.2 / 332.0 / 334.0 / 337.0 | 267.3 / 265.1 / 269.6 / 268.7 |
| `fast_api_bench`, 1 x 64 Mbp, light: `io::IndexedReader` `query().records()` | 627.2 / 605.6 / 617.9 / 614.1 | 486.5 / 480.6 / 494.3 / 481.3 |
| `fast_api_bench`, 1 x 64 Mbp, heavy: `io::IndexedReader` `query().records()` | 3046.6 / 3040.2 / 3041.2 / 3034.2 | 2763.7 / 2734.8 / 2742.7 / 2739.4 |
| `io_api_bench`, whole file, light: `io::Reader` `records()` | 370.8 / 373.1 / 377.5 / 370.4 | 303.9 / 307.1 / 325.9 / 308.2 |
| `io_api_bench`, whole file, light: `io::Reader` `read_record()` | 272.7 / 274.0 / 271.7 / 271.4 | 223.7 / 222.5 / 224.9 / 224.3 |
| `io_api_bench`, whole file, light: `io::IndexedReader` `records()` | 371.0 / 360.1 / 366.5 / 360.7 | 309.3 / 309.4 / 301.9 / 312.8 |
| `io_api_bench`, 300 x 1 kbp, light: `io::Reader` `query().records()` | 322.7 / 321.8 / 341.3 / 322.6 | 304.5 / 301.3 / 301.8 / 308.9 |
| `io_api_bench`, 300 x 1 kbp, light: `io::IndexedReader` `query().records()` | 159.8 / 156.8 / 158.9 / 158.3 | 143.3 / 143.9 / 143.2 / 144.5 |
| `io_api_bench`, 300 x 1 kbp, light: `io::IndexedReader` `query().read_record()` | 156.7 / 155.9 / 164.8 / 156.4 | 142.5 / 142.7 / 142.8 / 141.9 |
| `io_api_bench`, 100 x 100 kbp, light: `io::Reader` `query().records()` | 228.8 / 231.8 / 229.5 / 230.0 | 205.2 / 206.2 / 206.4 / 207.6 |
| `io_api_bench`, 100 x 100 kbp, light: `io::IndexedReader` `query().records()` | 174.2 / 173.4 / 177.6 / 174.9 | 155.0 / 158.8 / 156.8 / 156.7 |
| `io_api_bench`, 100 x 100 kbp, light: `io::IndexedReader` `query().read_record()` | 150.9 / 149.9 / 156.9 / 149.5 | 133.3 / 133.3 / 133.1 / 132.5 |
| `io_api_bench`, 10 x 5 Mbp, light: `io::Reader` `query().records()` | 329.4 / 325.7 / 317.6 / 328.8 | 268.2 / 275.3 / 268.5 / 269.1 |
| `io_api_bench`, 10 x 5 Mbp, light: `io::IndexedReader` `query().records()` | 325.0 / 320.9 / 316.6 / 330.4 | 269.8 / 272.2 / 267.4 / 269.4 |
| `io_api_bench`, 10 x 5 Mbp, light: `io::IndexedReader` `query().read_record()` | 266.7 / 262.8 / 267.3 / 270.2 | 212.2 / 211.4 / 211.7 / 210.9 |
| `io_api_bench`, 1 x 64 Mbp, light: `io::Reader` `query().records()` | 588.1 / 598.9 / 613.1 / 592.5 | 472.2 / 470.2 / 477.5 / 474.5 |
| `io_api_bench`, 1 x 64 Mbp, light: `io::IndexedReader` `query().records()` | 588.6 / 593.1 / 585.6 / 596.6 | 487.6 / 493.4 / 482.6 / 483.8 |
| `io_api_bench`, 1 x 64 Mbp, light: `io::IndexedReader` `query().read_record()` | 478.5 / 483.0 / 472.3 / 473.5 | 375.2 / 373.3 / 374.2 / 372.9 |

Moved, but not by this change: in `io_api_bench` the stock 12-thread `query().records()` rows read
higher (10 x 5 Mbp 338.7-346.4 to 360.1-361.1 ms, 1 x 64 Mbp 461.7-466.3 to 487.6-491.2 ms). Their
code is the same in both builds, the instruction count of the 1 x 64 Mbp row is the same
(1.368e+11 against 1.367e+11, `bench_cycle.sh instr`, `target/bench_runs/instr_20261217_102009`),
and they read higher in the new binary also when they run alone in the process (466.4-471.1 against
499.4-502.6 ms): a difference of the binary's layout, not of the code. (The old side was built in a
git worktree and the new side in the repository root, which alone places every crate's code
differently; round 9 found this and builds both sides in one directory since, see Builds.) `multi_mid_bench`, 28 BAMs
(6008.4-6105.3 to 5873.8-5934.3 ms), and `write_bench`'s stock reader + writer pipe at level 1
(1502.0-1557.7 to 1479.0-1624.2 ms) do not read through `bgzf::Reader` either.

The other benchmarks were run and did not move. Unresolved (none of them reads through
`bgzf::Reader`; `StreamReader` runs the unchanged `inflate_batch`): `chunk_sweep` 10 x 5 Mbp, 128
KiB `par_depth` +2.8% and `par_query_fold` +3.0%; `depth_cap_bench` on the deep sites, V-uncapped
`par-windows-500` -6.4%; `depth_cap_bench` B `hts-batch-2000` +2.2%, C `par-sites` +2.0%, C
`par-windows-500` +3.5%; `ergo_bench` 300 x 1 kb rust-htslib +2.3%, whole file heavy `next_into()`
-3.0%; `fast_api_bench` whole file light stock `records()` -4.0%, heavy `par_fold_records` -2.6%;
`pull_bench` stock `read_record` -3.0%, `bam_records()` +2.2%, `next_into` +3.4%; `stream_bench`
`StreamReader` on a file +2.1%. Not rerun (inside the band in the first pass, past it only after the
rerun data was pooled): `batched_pileup_bench` A `par_fetch_regions` (1 bp, gap 256K) -4.6% and (10
kb, gap 256K) +4.0%, C (10 kb, gap 256K) -3.4%; `depth_cap_bench` on the deep sites, V `hts-persite`
+7.7%; `depth_cap_bench` A `par-windows-500` +6.7%; `multi_mid_bench` 8 BAMs -3.7%.

### `StreamReader` keeps a batch per pool thread in flight

`StreamReader` reads the compressed blocks on the calling thread and hands them to the pool in
batches. It kept 3 batches of `max(4 x threads, 16)` blocks in flight (48 blocks at 12 threads),
and each batch job split its blocks again across the pool (`inflate_batch`), so every batch woke
most of the workers, which then went back to sleep: the pool threads slept 85,000-114,000 times
in 7 passes of the file, and the process spent 5-6 s in the kernel. It now keeps
`2 x threads` batches of 4 blocks in flight (at most 256 batches) and inflates each batch on one
pool thread, as `bgzf::Reader` does since round 7; with fewer batches in flight than pool threads
(an explicit `read_ahead_batches` below the pool size) a batch is still split. Records, order and
errors are unchanged.

Three variants were swept first, each against build `4ebe7d9986ac` (`stream_bench` File and Pipe,
`bam_io_bench` streaming, 2 rounds; `target/bench_runs/sweep11-{S2,S4,N2}`, builds
`4ace47c21a28-{dc914adc7,dae6450e6,d1b95f820}`; CPU and RSS from `perf stat` and
`/usr/bin/time` on the File row, 7 passes, `tmp/r6/r11_cpu.txt`). All three made every
`StreamReader` row faster beyond its band and no row slower; S4 was taken because it is within
1.2% of the fastest on the File row with less CPU time, and the fastest on a pipe (under `perf stat`;
round 31 repeated the choice without it, with the same result:
[Round 30's streaming rows, timed without `perf stat`](#round-30s-streaming-rows-timed-without-perf-stat)):

| Variant | File, new runs | Pipe | `bam_io_bench` | user + system, 7 passes | peak RSS |
|---|---:|---:|---:|---:|---:|
| before (3 x 48 blocks, split) | 277.1-287.2 ms | 388.3-397.5 ms | 273.3-282.4 ms | 14.7-14.9 s | 36.8-45.9 MiB |
| S2: 4 x threads batches of 2 blocks, one thread each | 152.8-156.0 | 275.8-279.8 | 140.6-145.6 | 12.5-12.6 s | 15.5-15.6 MiB |
| S4: 2 x threads batches of 4 blocks, one thread each | 150.8-151.5 | 272.6-276.1 | 137.9-143.9 | 12.1-12.2 s | 15.8-16.7 MiB |
| N2: 4 x threads batches of 2 blocks, split kept | 148.2-150.4 | 284.2-293.4 | 143.3-144.1 | 12.6-12.9 s | 16.9-17.0 MiB |

Profile of `stream_bench`, File, `StreamReader`, 12 threads, 7 passes, two runs per build (`perf
stat`, `/usr/bin/time` and `/proc/<pid>/task/*`, `tmp/r6/r11_profile.txt`; plain link of each
build):

| | before | after |
|---|---:|---:|
| median ms | 317.4-319.5 | 162.8-164.9 |
| user / system time of the process | 9.52-9.63 / 5.40-5.57 s | 8.79-8.86 / 2.65-2.72 s |
| pool threads: voluntary / involuntary context switches | 85,138-87,027 / 8,243-8,421 | 25,163-25,208 / 11,181-11,922 |
| calling thread: voluntary context switches (waits for a batch) | 937-951 | 453-468 |
| peak RSS | 36.8-36.9 MiB | 16.5-17.2 MiB |

Before is build `4ebe7d9986ac` (the code of `4ebe7d998`), after is `4ace47c21a28-d1415b7ff` (this
change on `4ace47c21`), both built by `benchmarks/bench_cycle.sh build` in `target/bench_src` with
12 layouts, `RUSTFLAGS="-C llvm-args=-align-all-functions=6"` and rustc 1.100.1 (records in
`target/bench_bins/<id>/build.txt`), 12 threads, input `tmp/bench_data/chr20_slice.bam`. Full run:
`target/bench_runs/r11` (every program, a warm-up, then 2 rounds in ABBA order, each run in its own
layout; `history.csv` round `r11-2026-12-17`). Rerun of the flagged rows:
`target/bench_runs/r11-rerun` (4 rounds; a system restart fell between `io_api_bench` and
`ergo_bench`); outcomes in `tmp/r6/r11_confirm.txt`. Median ms, rounds 1 to 4 of the rerun. Every
row below moved:

| Row | before | after |
|---|---:|---:|
| `stream_bench`, File: `StreamReader` | 280.6 / 287.5 / 292.7 / 288.1 | 148.1 / 154.8 / 156.4 / 153.3 |
| `stream_bench`, Pipe: `StreamReader` | 382.2 / 380.9 / 389.2 / 382.2 | 263.0 / 268.7 / 266.6 / 263.6 |
| `bam_io_bench`, streaming read: `StreamReader` | 290.5 / 279.7 / 288.4 / 278.9 | 142.0 / 143.3 / 143.9 / 143.4 |

Moved, but not by this change (none of them runs `StreamReader`, and the change touches no
function they call): `batched_pileup_bench` WORKLOAD C `par_pileup_windows` (10 kbp) 24.2-25.2 to
24.4-27.6 ms (+6.1%) and `par_fetch_regions` (1 bp, gap 64K) 18.3-18.8 to 18.8-20.4 ms (+4.7%),
with the same instruction counts in both builds (2.078e+10 and 1.562e+10, `bench_cycle.sh
instr`, `target/bench_runs/instr_20261218_0721{09,14}`, `tmp/r6/r11_instr_batched.txt`), so the
same work runs at another speed; `io_api_bench` whole file light `io::Reader` `read_record()`
-6.9%; `depth_cap_bench` deep sites V `hts-batch-10000` (rust-htslib) -5.7%; `multi_mid_bench` 28
BAMs, 1 Mbp regions -3.2%.

The other benchmarks were run and did not move. Unresolved: `batched_pileup_bench` C rust-htslib
fetch+pileup (500 bp) +2.4%; `depth_cap_bench` B `par-sites` +3.0%; `ergo_bench` 100 x 100 kbp
prototype `read_record()` +3.5%, whole file light stock `records()` +4.2%; `fast_api_bench` whole
file heavy `records()` -2.4%; `io_api_bench` whole file stock 1-thread `read_record()` -2.8%, 300 x
1 kbp `io::IndexedReader` `query().read_record()` -3.3%, 100 x 100 kbp stock 1-thread
`query().records()` -2.7%; `one_mbp_bench` 30 x 1 Mbp `par_query_to_writer` -3.2%; `pull_bench`
`raw_records()` +2.5%, `raw_records().next_into` +3.3%. Not rerun (inside the band in the first
pass, past it only after the rerun data was pooled): `batched_pileup_bench` A rust-htslib
fetch+pileup (500 bp) +5.6%; `ergo_bench` whole file heavy `par_bridge()` -4.7%.

### Whole-file planning syncs its oversized chunks in one pass

The whole-file pull iterators (`records()`, `raw_records()`, `bam_records()`, `par_records()`)
plan the file in 512 KiB chunks from the index and split every index chunk over twice that size
at record starts found by speculative record sync. The planner synced one oversized chunk at a
time, each in its own small parallel pass of 2-3 cut guesses, so on `chr20_slice.bam` (32 index
chunks over 1 MiB, 70 guesses) every iterator began with 32 pool round trips one after another:
about 10 ms in which the pool was mostly idle and the calling thread blocked 35-39 times
(`perf record` of `fast_api_bench`, `tmp/r6/r12_ours_script.txt`). It now syncs the guesses of
all oversized chunks in one parallel pass. The plan, records, order and errors are unchanged
(`src/tests/whole_file_plan.rs` compares the plan with the one built one chunk at a time).

Calling thread of `fast_api_bench`, whole file, light work, `records()`, 7 passes, 3 runs per
build (`/proc/<pid>/task/<pid>/status` polled, `tmp/r6/r13_poll.txt`; stock blocked 29-65 times
in round 12):

| | before | after |
|---|---:|---:|
| voluntary context switches (blocks) per process | 348-388 | 111-123 |
| burst at each pass start | 35-39 blocks within 9.1-13.0 ms | 4-9 blocks within 2.0-9.3 ms |

Before is build `4ace47c21a28-d1415b7ff` (the code of `bb86aa086`), after is
`e1ca2352c820-d75b57204` (this change on `e1ca2352c`), both built by
`benchmarks/bench_cycle.sh build` in `target/bench_src` with 12 layouts,
`RUSTFLAGS="-C llvm-args=-align-all-functions=6"` and rustc 1.100.1, 12 threads, input
`tmp/bench_data/chr20_slice.bam`. Full run: `target/bench_runs/r13` (every program, a warm-up,
then 2 rounds in ABBA order, each run in its own layout; `history.csv` round `r13-2026-12-18`).
Rerun of the flagged rows: `target/bench_runs/r13-rerun` (4 rounds); outcomes in
`tmp/r6/r13_confirm.txt`. Median ms, the 2 rounds of the full run, then the 4 of the rerun. This
row moved:

| Row | before | after |
|---|---:|---:|
| `pull_bench`: `raw_records().next_into` (reused buffer) | 159.2 / 157.1 / 162.9 / 162.0 / 162.0 / 161.3 | 152.8 / 153.5 / 154.7 / 158.9 / 154.7 / 155.8 |

The other benchmarks were run and did not move. The other whole-file pull rows changed by less
than their bands (full run, `pull_bench` -2.3% to -3.5%, `fast_api_bench` light `par_records()`
-4.0%, `trait_route` light `bam_records()` -4.6%); `fast_api_bench` light `records()` read 306.5 /
312.6 against 316.0 / 307.4 ms: the planning was about 10 ms of a 310 ms pass. Unresolved:
`deep` V-uncapped `par-windows-500` -3.6%; `write_bench` level 1 stock MT writer -3.3%,
rust-htslib Writer -3.4%, `par write_record(bam::Record)` +2.3%, whole contig
`par_query_to_writer` -3.1%, keep-all `par_filter_to_writer` (recompress) -3.3%, level 6 keep-all
`par_filter_to_writer` (pass-through) -3.6%. Not rerun (inside its band in the first pass): level 1
keep-all `par_filter_to_writer` (pass-through) +2.8%. The flagged `write_bench` rows came from one
disturbed round of the old build (level 1 stock MT writer 822.4 and 836.4 ms in the full run,
688.5-699.1 ms in the rerun).

Against the oldest build (`AGENTS.md`: every 5 rounds): this build against `f80e3f4bd973` (the
code of round 5's commit, rebuilt with 12 layouts; the oldest build in `history.csv`,
`cf25e02b3958-df10f49b1`, was made from a working tree and cannot be rebuilt), every program, 2
rounds, no rerun: `target/bench_runs/r13-oldest`, `tmp/r6/r13_oldest_compare.txt`, `history.csv`
round `r13-oldest-2026-12-18`. 44 rows were flagged. The faster ones are the changes recorded since
(`StreamReader` -29% to -46%; `io::Reader` and `io::IndexedReader` -8% to -21%; `pull_bench`
`raw_records()` -2.9%). One row is slower past the moved test: `depth_cap_bench` B
`hts-batch-10000` +6.4%, a rust-htslib row that runs none of this crate's code. The other slower
rows are inside their bands (at most `ergo_bench` light prototype `par_records()` +5.3%, band
+7.8%).

### Record sync checks each record of a waiting chain once

Record sync finds record starts in unindexed BAMs (`raw_records()`, `records()`, `par_records()`
and the `par_fold_*` calls without an index) and in the oversized chunks of an indexed plan. From a
cut guess it inflates the next BGZF blocks and tries every byte offset as a record start; a start
is accepted when it begins a chain of plausible records (4 records, or 2 covering 256 KiB). A
candidate whose chain runs past the inflated data waits for the next block. It was then checked
again from its start, so every complete record of the chain was checked again after every block:
with 300 kbp reads, which span about 7 inflated blocks, the first record of a chain once per block
of the second. A candidate now keeps how far its chain has been checked and resumes there; each
complete record is checked once. The cuts are unchanged (`src/tests/record_sync.rs` compares the
resumed check with a check from the start on growing prefixes, and every cut with the first record
start that stock `noodles-bam` finds after the guessed block).

The same round fixed the block search of record sync (`CHANGELOG.md`, Fixed): a block was accepted
only if the whole block after it was inside the 128 KiB window read from the guess, so some cut
guesses found no block and their cuts were dropped. Both changes are in the after build.

`perf record` of the planning row (`raw_records()` creation, 5 passes, `cycles:u` at 2 kHz,
`tmp/r6/r14_prof_*.txt`): samples on the `QUAL` check loop of `is_plausible_bam_record` fell from
5,511 to 2,410, and all samples from 24,669 to 22,394. What is left of planning is mostly inflating
about two records per cut guess (10,725 and 10,830 samples in `libdeflate`) and trying every byte
offset of the inflated blocks as a record start (`TODO.md`).

Before is build `e1ca2352c820-d75b57204` (the code of `7444d8679`), after is
`7444d867990e-d7feccad1` (this change on `7444d8679`), both built by `benchmarks/bench_cycle.sh
build` in `target/bench_src` with 12 layouts, `RUSTFLAGS="-C llvm-args=-align-all-functions=6"`
and rustc 1.100.1, 12 threads. Input `tmp/bench_data/longread.bam` (`longread_bench`, 300.9 MiB,
1,128 records made by `gen_longread`). Full run: `target/bench_runs/r14` (every program, a
warm-up, then 2 rounds in ABBA order, each run in its own layout; `history.csv` round
`r14-2026-12-18`). Rerun of the flagged rows: `target/bench_runs/r14-rerun` (4 rounds); outcomes
in `tmp/r6/r14_compare_with.txt`. Median ms of 5, the 2 rounds of the full run, then the 4 of the
rerun. These rows moved:

| Row | before | after |
|---|---:|---:|
| `raw_records()` creation alone (planning) | 187.1 / 189.2 / 187.2 / 194.5 / 193.4 / 193.9 | 178.3 / 176.8 / 179.9 / 181.5 / 182.1 / 185.8 |
| `raw_records().next_into`, creation included | 304.9 / 301.3 / 300.3 / 313.7 / 307.2 / 310.5 | 293.6 / 289.5 / 295.9 / 291.5 / 298.4 / 296.3 |

The other benchmarks were run and did not move. Unresolved (median change over the 6 rounds):
`longread_bench` `par_fold_records` -2.3% (115.8 / 116.2 / 115.7 / 116.4 / 115.2 / 116.8 against
112.2 / 112.5 / 113.9 / 113.3 / 114.2 / 113.9 ms; -1.9% in the rerun alone, band -2.0%);
`fast_api_bench` light `io::Reader` `records()` -2.5%; `io_api_bench` `io::IndexedReader`
`query().read_record()` 300 x 1 kb +2.3%, 10 x 5 Mbp +4.1%, 1 x 64 Mbp +3.0%; `write_bench`
level 6 `par_query_to_writer` (recompress) -2.1%; and the stock and rust-htslib controls
`io_api_bench` noodles 1T `query().records()` 300 x 1 kb +2.1% and 100 x 100 kb +2.7%,
`ergo_bench` noodles `MultithreadedReader` `query().records()` +3.1%, `write_bench` level 1
rust-htslib Writer +2.9%. `write_bench` level 1 `par_query_to_writer` (pass-through) passed the
moved test, +3.9% over the 6 rounds and +2.2% in the rerun alone (band +2.0%; 171.2-172.5 against
174.1-177.6 ms), but is left unresolved: it plans from the index and never runs record sync, and
`bench_cycle.sh instr` counts the same instructions in both builds (6.243e10, 3 runs each,
`tmp/r6/r14_instr_write.txt`).

### Record sync skips offsets whose block size cannot be in range

Record sync tried every byte offset of the inflated blocks after a cut guess as a record start,
with a call of the chain check per offset; for long reads almost every offset is inside a record
payload and fails the first test, `32 <= block_size <= 16 MiB`. A `block_size` of at most 16 MiB
has 0 or 1 as its fourth byte, so the scan now searches the fourth bytes for 0 or 1 with
`memchr2` (`bstr`'s `find_byteset`) and runs the chain check only there. The `QUAL` check of a
complete record compares the maximum of each 4 KiB chunk with 93, a loop LLVM vectorizes
(`pmaxub` in the build), where `all(|&q| q <= 93)` went one byte at a time. The cuts are
unchanged (`src/tests/record_sync.rs` checks every skipped offset against the chain check, the
chunked `QUAL` check against the byte loop, and every cut against stock `noodles-bam`). One sync
inside a long record of the test fixture runs the chain check 8,061 times instead of 327,486 for
the 310,659 bytes up to its cut.

`perf record` of the planning row (`raw_records()` creation, 5 passes, `cycles:u` at 2 kHz,
`tmp/r6/r15_prof_*.txt`): all samples 23,262 before and 13,304 after; `chain_status_from` 7,735
and 290, `sync_bam_record_at` 3,344 and 5, `memchr2` 34 after; `libdeflate` 10,797 and 11,385,
now most of what is left (`TODO.md`).

Before is build `7444d867990e-d7feccad1` (the code of `856e038fb`), after is
`856e038fb917-db9ab08b7` (this change on `856e038fb`), both built by `benchmarks/bench_cycle.sh
build` in `target/bench_src` with 12 layouts, `RUSTFLAGS="-C llvm-args=-align-all-functions=6"`
and rustc 1.100.1, 12 threads. Input `tmp/bench_data/longread.bam` (`longread_bench`, 300.9 MiB,
1,128 records made by `gen_longread`). Full run: `target/bench_runs/r15` (every program, a
warm-up, then 2 rounds in ABBA order, each run in its own layout; `history.csv` round
`r15-2026-12-18`). Rerun of the flagged rows: `target/bench_runs/r15-rerun` (4 rounds); outcomes
in `tmp/r6/r15_compare_with.txt`. Median ms of 5, the 2 rounds of the full run, then the 4 of the
rerun. These rows moved:

| Row | before | after |
|---|---:|---:|
| `raw_records()` creation alone (planning) | 181.1 / 181.1 / 177.3 / 174.7 / 177.9 / 177.0 | 102.0 / 102.6 / 100.9 / 101.9 / 107.3 / 100.8 |
| `raw_records().next_into`, creation included | 288.7 / 298.3 / 289.4 / 296.1 / 298.6 / 292.5 | 216.1 / 216.5 / 215.6 / 216.8 / 220.1 / 223.6 |
| `par_fold_records` | 112.5 / 112.9 / 112.5 / 114.0 / 114.5 / 112.5 | 105.8 / 105.9 / 106.0 / 106.4 / 109.6 / 106.2 |

The other benchmarks were run and did not move. The full run was noisy (62 rows flagged, the stock
and rust-htslib controls among them). Unresolved (median change over the 6 rounds):
`chunk_sweep` 1 x 64 Mbp 512 KiB `par_query_fold` -3.3% and 256 KiB `par_depth` -3.3%;
`ergo_bench` 10 x 5 Mbp prototype `query().read_record` -15.3% (old 310.7 and 278.3 ms in the full
run, 180.6-194.2 in the rerun); `fast_api_bench` heavy `fast.records()` +2.4% (+1.8% in the rerun
alone, band +2.0%) and 10 x 5 Mbp light `fast.query().par_records()` -2.1%; `io_api_bench`
`io::IndexedReader` 1 x 64 Mbp -6.1% and `io::Writer` level 6 -2.5%; `stream_bench` File
`StreamReader` -4.6%; and the controls `batched_pileup_bench` B rust-htslib N=10000 +2.5%,
`deep` V `hts-batch-2000` -2.2%, `hts-persite` +2.1%, V-uncapped `hts-batch-10000` -2.5%,
`write_bench` level 6 stock MT writer -3.3%. Two rows of this crate passed the moved test but are
left unresolved: they never run record sync and `bench_cycle.sh instr` counts the same instructions
in both builds (3 runs each). `write_bench` level 6 `write_raw_record` +4.2% (+3.1% in the rerun
alone, band +3.1%; 5.425e11 instructions in both, `tmp/r6/r15_instr_write.txt`), while its control
rust-htslib Writer moved +9.1% (+17.3% in the rerun alone); `fast_api_bench` 100 x 100 kb heavy
`par_query_fold` -4.4% (7.197e10 against 7.198e10, `tmp/r6/r15_instr_fast.txt`). The control
`fast_api_bench` 300 x 1 kb noodles 12T `query().records()` also passed the moved test, +2.2%.

### `ParallelWriter` compresses each batch on one pool thread

`ParallelWriter` encodes and stages records into blocks of 65,280 bytes on the calling thread and
hands them to the pool in batches. It kept 4 batches of `max(2 x threads, 16)` blocks in flight
(96 blocks at 12 threads), and each batch job split its blocks again across the pool
(`compress_batch`), so every batch woke most of the workers, which then went back to sleep. It
now keeps the same number of blocks in flight, `max(8 x pool threads, 64)`, as batches of 4 blocks
(24 batches at 12 threads; at least 4 batches for a large explicit `batch_blocks`), and compresses
each batch on one pool thread with one compressor, as stock's `MultithreadedWriter` and htslib
compress each block on one thread. With fewer batches in flight than pool threads (an explicit
`batch_blocks` large enough) a batch is still split across the pool. The free lists keep buffers
for the whole window instead of one batch. Block boundaries, output bytes and errors are
unchanged: `src/tests/writer_defaults.rs` checks the documented shape, and the byte-identity and
fault-injection tests of `src/tests/cycle7_batch_c.rs` run on both paths.

On the old build, a profile of the raw level-1 row (`perf record`, `cycles:u` and
`instructions:u`, 12 threads; the files were not kept) showed `deflate_compress_fastest` with the
same instructions as in stock's writer (87,986 against 87,845 samples) but 14.5% more cycles
(29,322 against 25,598), and at 6 threads the row took 1,091 against 893 ms for stock.

Three defaults of `batch_blocks` were swept first, each against the old build (`write_bench` raw,
record and pipe rows at levels 1 and 6, `bam_io_bench` filter + write, 2 rounds;
`target/bench_runs/sweep16-{B4,B2,B1}`, builds `90e9152559bb-{d9ba83f7a,d8169e740,d6cce000b}`,
`tmp/r6/r16_sweep_table.txt`). Range of the 2 runs of each variant, median ms, and of the old
build's 6 runs over the three sweeps. B4 was taken: it is faster than the old build on every
`ParallelWriter` row and faster than B2 on every `record` row; B1 is slower than the old build on
level 6 `RecordBuf`. B4's widest range, raw level 1, comes from one run (829.5 ms) in which the
stock row also read high:

| Row | before | B4 (taken) | B2 | B1 |
|---|---:|---:|---:|---:|
| raw, level 1, `write_raw_record` | 909.5-1117.8 | 660.2-829.5 | 687.8-711.3 | 662.8-685.6 |
| raw, level 6, `write_raw_record` | 1802.6-2104.1 | 1469.2-1610.7 | 1525.2-1545.4 | 1553.1-1555.5 |
| record (`bam::Record`), level 1 | 74.1-81.8 | 60.7-62.4 | 65.4-65.7 | 75.3-75.6 |
| record (`RecordBuf`), level 1 | 111.0-131.9 | 101.6-102.5 | 106.5-106.6 | 100.5-101.2 |
| record (`bam::Record`), level 6 | 95.4-108.1 | 91.4-92.6 | 93.7-95.6 | 89.1-89.5 |
| record (`RecordBuf`), level 6 | 125.6-131.4 | 115.6-115.9 | 118.8-120.5 | 136.1-139.0 |
| pipe, level 1 | 1400.4-1557.8 | 800.7-803.8 | 800.3-815.3 | 824.7-861.8 |
| pipe, level 6 | 2136.8-2227.0 | 1613.4-1711.8 | 1662.5-1667.0 | 1671.3-1678.3 |
| `bam_io_bench` filter + write (does not compress through batches) | 970.7-1001.5 | 1023.6-1067.0 | 957.3-980.3 | 976.4-984.1 |

The stock rows of the same runs moved by up to 10% between sweeps (raw level 1: 695.5-726.5 ms
with the old build, 745.5-852.5, 717.6-719.6 and 686.2-694.3 in the B4, B2 and B1 runs).

Profile of the raw level-1 row, 12 threads, 5 passes, two runs per build in the order old, new,
new, old (`/usr/bin/time` and `/proc/<pid>/task/*`, plain link of each build,
`tmp/r6/r16_cpu.sh`, `tmp/r6/r16_cpu.txt`). The per-thread split is from the first run of each
build; in the other two the last snapshot missed threads that had already exited:

| | before | after |
|---|---:|---:|
| median ms | 1001.1 / 1004.5 | 735.8 / 730.8 |
| user / system time of the process | 30.03-31.64 / 9.35-10.17 s | 29.46-29.74 / 3.39-3.84 s |
| voluntary / involuntary context switches of the process | 162,586-165,755 / 42,338-45,035 | 28,747-29,950 / 8,768-9,372 |
| pool threads: system time, voluntary context switches | 6.36 s, 161,093 | 0.91 s, 25,453 |
| calling thread: system time, voluntary context switches (waits for a batch) | 3.53 s, 1,459 | 2.82 s, 4,464 |
| peak RSS (mostly the 6.3 M preloaded records) | 1,817,660-1,817,800 KiB | 1,817,400-1,817,660 KiB |

The calling thread now waits more often, for a smaller batch each time. Most of the old pool
system time was rayon's `sched_yield` rounds before each sleep (`rayon-core` 1.13,
`sleep/mod.rs`).

Before is build `856e038fb917-db9ab08b7` (the code of `90e915255`), after is
`90e9152559bb-d9ba83f7a` (this change on `90e915255`), both built by `benchmarks/bench_cycle.sh
build` in `target/bench_src` with 12 layouts, `RUSTFLAGS="-C llvm-args=-align-all-functions=6"`
and rustc 1.100.1 (records in `target/bench_bins/<id>/build.txt`), 12 threads, input
`tmp/bench_data/chr20_slice.bam`, output to `/dev/shm`. Full run: `target/bench_runs/r16` (every
program, a warm-up, then 2 rounds in ABBA order, each run in its own layout; `history.csv` round
`r16-2026-12-19`). Rerun of the flagged rows: `target/bench_runs/r16-rerun` (4 rounds); outcomes
in `tmp/r6/r16_compare_with.txt`, rows in `tmp/r6/r16_moved_rows.txt`. Median ms (of 5 in
`write_bench`, of 7 in `io_api_bench`), the 2 rounds of the full run, then the 4 of the rerun,
with the change over the 6 rounds. These rows moved:

| Row | before | after | change |
|---|---:|---:|---:|
| `write_bench` raw, level 1, `write_raw_record` | 981.0 / 939.4 / 920.3 / 953.1 / 939.0 / 950.4 | 710.2 / 691.7 / 687.3 / 692.5 / 693.4 / 715.5 | -26.3% |
| `write_bench` raw, level 6, `write_raw_record` | 1797.7 / 1784.1 / 1806.6 / 1779.7 / 1794.4 / 1784.4 | 1478.1 / 1446.6 / 1454.8 / 1440.8 / 1453.5 / 1437.2 | -18.9% |
| `write_bench` record, level 1, `write_record(bam::Record)` | 74.7 / 74.2 / 74.1 / 74.4 / 74.6 / 75.2 | 61.6 / 59.8 / 60.7 / 60.4 / 63.0 / 64.0 | -17.4% |
| `write_bench` record, level 1, `write_alignment_record(RecordBuf)` | 116.0 / 112.7 / 112.4 / 113.8 / 112.5 / 114.5 | 101.9 / 102.1 / 99.5 / 101.8 / 101.9 / 103.8 | -10.4% |
| `write_bench` record, level 6, `write_record(bam::Record)` | 96.7 / 96.7 / 96.9 / 99.0 / 97.4 / 97.3 | 93.3 / 90.2 / 89.9 / 92.9 / 92.0 / 90.0 | -6.1% |
| `write_bench` pipe, level 1, `raw_records` -> `write_raw_record` | 1440.2 / 1420.4 / 1414.7 / 1452.4 / 1379.3 / 1444.1 | 800.1 / 785.2 / 782.8 / 774.2 / 798.7 / 795.9 | -44.6% |
| `write_bench` pipe, level 6, `raw_records` -> `write_raw_record` | 2133.2 / 2142.5 / 2134.7 / 2145.4 / 2127.3 / 2156.9 | 1583.8 / 1548.1 / 1561.6 / 1573.4 / 1556.7 / 1575.5 | -26.8% |
| `io_api_bench` writing records, level 6, `io::Writer` | 158.4 / 160.8 / 158.2 / 163.8 / 159.3 / 157.6 | 150.0 / 149.4 / 157.1 / 151.5 / 158.2 / 151.9 | -4.2% |

Stock in the same runs, after: raw level 1 692.9-757.3 ms, raw level 6 1502.8-1625.6, record
level 1 `bam::Record` 66.2-69.9, `RecordBuf` 104.8-113.8, record level 6 `bam::Record` 95.4-98.0,
pipe level 1 1564.7-1616.4 and level 6 2197.9-2263.9, `io` writing 158.9-166.8. The record row at
level 6 with `RecordBuf` read 131.7 / 128.6 before and 152.1 / 113.5 ms after in the full run, the
first after run with its stock control at 158.9 ms; it was inside its band and not rerun.

Moved, but not by this change: `write_bench` subset, level 1, 1000 regions,
`par_query_to_writer` (pass-through), 181.8 / 176.9 / 174.0 / 178.2 / 178.3 / 178.6 to
176.6 / 197.8 / 179.6 / 180.4 / 182.6 / 187.3 ms (+3.3%, the rerun alone +2.9% against a band of
2.6%). It uses `ParallelWriter` only for the header (one small batch), a flush, its packer's
already compressed bytes and the EOF block; the packer, which does all of its compression, is
unchanged. `bench_cycle.sh instr` counts the same instructions in both builds (6.243e+10, 3 runs
each, `tmp/r6/r16_instr_subset.txt`), so it is left unresolved, as the rows of rounds 14 and 15
that never ran the changed code.

The other benchmarks were run and did not move. Unresolved (change over the 6 rounds):
`chunk_sweep` 1 x 64 Mbp 4096 KiB `par_depth` +2.1%; `io_api_bench` 10 x 5 Mbp light
`io::IndexedReader` `query().read_record()` -2.5%; and the controls `batched_pileup_bench` C
rust-htslib fetch+pileup (2000 bp) +2.7%, `trait_route` whole file light stock
`MultithreadedReader` `read_record()` +4.0%, `write_bench` level 6 stock MT writer (raw) +2.0%
and stock `write_alignment_record(RecordBuf)` +3.8%.

### `bgzf::Reader` keeps about 256 KiB in flight per pool thread

`bgzf::Reader`, which `io::Reader` and `io::IndexedReader` read through, reads the compressed
frames on the calling thread and inflates them in batches, each on one pool thread. A read without
a known end grew to `threads + 2` batches (at most 16) of up to 512 KiB: about 7 MiB of compressed
data, about 28 MB inflated, in flight at 12 threads, next to a 32 MB L3. A region query started at
that depth. Stock `MultithreadedReader` keeps `2 x workers` batches of 128 KiB
(`noodles-bgzf/src/io/multithreaded_reader.rs`): 3 MiB. The default is now the same budget,
256 KiB of compressed data per pool thread, as batches of up to 512 KiB: `threads / 2` batches,
at least 2 and at most 256 (6 at 12 threads), on both paths. The batch size, the ramp after
opening and after a seek, the rule that splits a known range into `2 x batches` batches of 32 KiB
to 512 KiB, an explicit `read_ahead_batches`, the bytes, virtual positions and errors are
unchanged.
`src/tests/bgzf_defaults.rs` checks the documented shape, including `Reader::new`, which
`io::Reader::new` and `io::IndexedReader` use, and a peak of compressed bytes in flight at
12 threads (8,256,276 bytes before, against a bound of 3,538,944).

Before the change, on the whole-file light `read_record()` row of `io_api_bench` (build
`90e9152559bb-d9ba83f7a`, plain link, 12 threads, 7 passes), the row was bound by the calling
thread: its CPU time per pass was about the pass's wall time, 0.23 s, while the process used less
CPU than stock (9.56 against 12.46-12.57 s of user time). Most of that thread's time was the
record copy: `memmove` took 2,265 of its 3,651 samples (`perf record` at 2 kHz), 78% of them in
stock `read_record`; stock's calling thread had 1,284 there over 9 passes, for the same code and
bytes. That thread read its data from DRAM (`perf record`, 1 sample per 5,000 L1 fills):

| Calling thread | this crate, 7 passes | stock 12T, 9 passes |
|---|---:|---:|
| fills from DRAM (`ls_any_fills_from_sys.mem_io_local`) | 8,007 | 927 |
| fills from L3 (`ls_any_fills_from_sys.int_cache`) | 1,174 | 2,410 |

The 1 x 64 Mbp `io::IndexedReader` query showed the same, 2,262 against 351 fills from DRAM over
7 passes each. Peak RSS was 112 MiB against 34-35 MiB for stock.

Three ways to split the budget were swept against the old build (every `io_api_bench` row, the
`fast_api_bench` `io::` rows with their stock controls, 2 rounds;
`target/bench_runs/sweep17b-{S,Y,X}`, builds `c45f39fbbc0d-d{dbdc0ffa,83c3dcb2,6f216596}`,
`tmp/r6/r17b_sweep_{S,Y,X}_compare.txt`): S, stock's shape, 2 batches of 128 KiB per pool thread;
Y, 1 batch of 256 KiB per thread; X, 1 batch of 512 KiB per 2 threads. Mean of the 2 medians, ms,
whole file, light work (before: the old build's 6 runs over the three sweeps):

| Row | before | S | Y | X (taken) |
|---|---:|---:|---:|---:|
| `io::Reader` `read_record()` | 230 | 212 | 187 | 199 |
| `io::Reader` `records()` | 323 | 312 | 296 | 283 |
| `io::IndexedReader` `records()` | 322 | 307 | 292 | 283 |
| `fast_api_bench` `io::Reader` `records()` | 329 | 323 | 297 | 290 |
| stock 12T `read_record()` / `records()` (controls) | 179 / 270 | 183 / 268 | 179 / 277 | 176 / 267 |

No `io::` row of any variant was slower beyond its band. Y and X were a tie (Y ahead on
`read_record()`, X on the three `records()` rows), and X uses less CPU (below), so X was taken.
A first sweep (`target/bench_runs/sweep17-{S,Y,X}`) is not valid: `Reader::new` still used the old
depth, so its `io::` rows all ran 14 batches, and X was the old build.

Profile of the two whole-file light rows, 12 threads, 7 passes, two runs per build in the order
before, Y, X, X, Y, before (`/usr/bin/time` and `perf record` of the same command, plain link of
each build, `tmp/r6/r17_cpu.sh`, `tmp/r6/r17_cpu.txt`; fills of the calling thread, 1 sample per
5,000):

| | before | Y | X (taken) |
|---|---:|---:|---:|
| `read_record()` median ms | 254.3 / 269.3 | 196.5 / 196.8 | 204.9 / 202.4 |
| user + system time of the process, s | 11.12 / 11.59 | 12.58 / 12.42 | 11.72 / 11.60 |
| voluntary context switches | 14,260 / 14,291 | 30,529 / 30,486 | 16,678 / 16,752 |
| peak RSS, KiB | 108,956 / 114,568 | 51,832 / 51,496 | 62,260 / 66,648 |
| calling thread, fills from DRAM / L3 | 9,262 / 1,420; 9,258 / 1,341 | 2,827 / 2,989; 2,308 / 2,970 | 2,386 / 2,814; 2,390 / 2,737 |
| `records()` median ms | 330.9 / 326.7 | 294.1 / 314.2 | 287.6 / 294.5 |
| user + system time of the process, s | 11.85 / 11.76 | 11.82 / 12.10 | 11.09 / 11.25 |
| calling thread, fills from DRAM / L3 | 3,369 / 1,665; 3,280 / 1,707 | 1,356 / 2,982; 1,585 / 2,851 | 1,285 / 2,482; 975 / 2,484 |

Before is build `90e9152559bb-d9ba83f7a` (the code of `c45f39fbb`), after is
`c45f39fbbc0d-d3ce14441` (this change on `c45f39fbb`), both built by `benchmarks/bench_cycle.sh
build` in `target/bench_src` with 12 layouts, `RUSTFLAGS="-C llvm-args=-align-all-functions=6"`
and rustc 1.100.1 (records in `target/bench_bins/<id>/build.txt`), 12 threads, input
`tmp/bench_data/chr20_slice.bam`. Full run: `target/bench_runs/r17` (every program, a warm-up,
then 2 rounds in ABBA order, each run in its own layout; `history.csv` round `r17-2026-12-20`).
Rerun of the flagged rows: `target/bench_runs/r17-rerun` (4 rounds); outcomes in
`tmp/r6/r17_compare_with.txt`, rows in `tmp/r6/r17_moved_rows.txt`. Median ms of 7 iterations,
the 2 rounds of the full run, then the 4 of the rerun, with the change over the 6 rounds. These
rows moved:

| Row | before | after | change |
|---|---:|---:|---:|
| `io_api_bench` whole file, light, `io::Reader` `read_record()` | 230.9 / 226.7 / 242.8 / 245.2 / 245.6 / 250.6 | 195.5 / 198.6 / 192.7 / 198.7 / 199.0 / 198.5 | -17.9% |
| `io_api_bench` whole file, light, `io::Reader` `records()` | 323.4 / 325.8 / 332.6 / 335.6 / 332.0 / 341.6 | 290.6 / 295.0 / 286.4 / 283.5 / 302.0 / 291.3 | -12.2% |
| `io_api_bench` whole file, light, `io::IndexedReader` `records()` | 325.7 / 324.0 / 330.9 / 333.7 / 333.1 / 347.2 | 300.6 / 286.8 / 285.5 / 289.4 / 286.6 / 282.1 | -13.2% |
| `fast_api_bench` whole file, light, `io::Reader` `records()` | 335.4 / 328.9 / 330.9 / 331.1 / 331.1 / 328.3 | 288.0 / 285.8 / 296.1 / 294.6 / 298.9 / 292.0 | -11.6% |
| `fast_api_bench` 1 x 64 Mbp, light, `io::IndexedReader` `query().records()` | 517.7 / 505.9 / 536.2 / 516.9 / 495.5 / 526.7 | 492.1 / 479.1 / 506.0 / 484.4 / 475.9 / 476.9 | -5.9% |

Stock in the 4 rerun rounds, after: `io_api_bench` 12 threads `records()` 268.0-275.6 ms and
`read_record()` 172.6-182.5 ms; `fast_api_bench` 12 threads `records()` 296.9-326.1 ms and 1 x 64
Mbp light 478.8-513.3 ms. The other region rows of `io::Reader` and `io::IndexedReader` did not
move (two are unresolved, below).

Moved, but not by this change: `batched_pileup_bench` WORKLOAD C `par_pileup_windows` (1-bp
sites), 106.8 / 108.6 / 108.4 / 121.1 / 122.1 / 118.0 to 108.4 / 124.3 / 121.7 / 120.0 / 123.3 /
119.1 ms (+4.7%, the rerun alone +3.2% against a band of 3.1%). Pileup does not read through
`bgzf::Reader` (only `io::Reader` and `io::IndexedReader` do), both builds read either about 108
or about 120 ms, and `bench_cycle.sh instr` counts about the same instructions (4.381e+10 against
4.392e+10, 3 runs each, ranges overlapping; `tmp/r6/r17_instr_pileup.txt`), so it is left
unresolved, as the rows of rounds 14 to 16 that never ran the changed code.

The other benchmarks were run and did not move. Unresolved (change over the 6 rounds):
`batched_pileup_bench` B `par_fetch_regions` (N=2000bp, gap=64K) -3.1% and C `par_pileup_windows`
(N=500 bp) +5.6% (one run at 36.0 ms; the rerun alone -0.5%); `fast_api_bench` 100 x 100 kbp light
`io::IndexedReader` `query().records()` -2.2% and 1 x 64 Mbp heavy -2.4%; `write_bench` subset,
level 6, 1000 regions, `par_query_to_writer` (pass-through) +3.0%; and the controls `ergo_bench`
whole file light stock `MultithreadedReader` `records()` -2.5%, `fast_api_bench` 300 x 1 kbp light
stock 12 threads -2.2% and 1 x 64 Mbp heavy stock 12 threads -2.0%, `write_bench` level 1
rust-htslib writer +8.9%.

### A query that starts in the loaded block stops at its own end

A region query tells `bgzf::Reader` where each of its chunks ends, and the reader reads ahead only
that far. `seek` looked the end up only when it had to load a block. For a target in the block that
was already loaded it kept the limit of the query before, or none, and read past the region.
Queries of sorted, nearby regions often start in the block that the last one ended in. `seek` now
takes the new end there too, from the next compressed block on; it still reads nothing itself. The
records are the same.

The suite had only random regions, which can't show this: on 300 x 1 kbp the trial of round 22
(below) left the 54.3 MiB that `io::IndexedReader` reads unchanged. So `io_api_bench` has a new
section: 300 regions of 200 bp, one every 2 kbp. Both sides have it: before is `52c5692ad` plus only
that section (build `52c5692ad914-db27d28e9`), after adds the change (build
`52c5692ad914-d3e5d36ae`), both built by `benchmarks/bench_cycle.sh build` in `tmp/bench/src` with
12 layouts, `RUSTFLAGS="-C llvm-args=-align-all-functions=6"` and rustc 1.100.1, 12 threads, input
`tmp/bench_data/chr20_slice.bam`. The committed code differs from the second build only in comments,
docs and tests: the `.text` of all 21 programs is the same. Full run: `tmp/bench/runs/r23` (every
program, a warm-up, then 2 rounds in ABBA order, each run in its own layout; `history.csv` round
`r23-2026-12-22`). Rerun of the flagged rows: `tmp/bench/runs/r23-rerun` (4 rounds); outcomes in
`tmp/r6/r23_compare2.txt`. Median ms, the 2 rounds of the full run, then the 4 of the rerun, with
the change over the 6 rounds. These rows moved:

| Row (`io_api_bench`, 300 x 200 bp every 2 kbp) | before | after | change |
|---|---:|---:|---:|
| `io::IndexedReader` `query().records()` | 152.0 / 151.3 / 159.2 / 160.3 / 156.7 / 159.1 | 144.2 / 144.5 / 146.4 / 146.5 / 141.8 / 141.3 | -7.8% |
| `io::IndexedReader` `query().read_record()` | 152.3 / 150.9 / 158.8 / 154.5 / 156.4 / 159.5 | 143.4 / 143.7 / 148.4 / 144.2 / 141.1 / 143.8 | -7.3% |

In the same section `io::Reader` did not move (284.8 / 281.1 to 282.0 / 281.5 ms). Its chunks come
from the stock planner; a trial of this change in round 22 saved it under 1% of the bytes read on
such regions, against 10% for `io::IndexedReader` (3,000 x 200 bp every 2 kbp, 472.8 to 426.1 MiB,
one run, `tmp/r6/r22_near_{now,fix}.txt`). No other `io::Reader` or `io::IndexedReader` row moved.

Past the moved test, but not by this change, as only `io::Reader` and `io::IndexedReader` read
through `bgzf::Reader`:

- `depth_cap_bench` WORKLOAD C `par-windows-500`, 24.9 / 24.2 / 24.2 / 24.0 / 25.5 / 23.5 to 25.4 /
  24.9 / 26.1 / 25.0 / 24.3 / 24.5 ms (+2.7%, the rerun alone +2.8% against a band of 2.0%). The
  program contains no function of the `bgzf` module. `bench_cycle.sh instr` counts the same
  instructions (1.836e+10 in both, 3 runs each). 13 of its 4,591 functions differ, in the offsets
  of thread-local variables, in registers and in one symbol name. Left unresolved, as the rows of
  earlier rounds that never ran the changed code.
- `batched_pileup_bench` B `par_fetch_regions` (N=10000bp, gap=64K) -2.8% and `fast_api_bench` 1 x
  64 Mbp light `par_query_fold` -3.1%.
- The controls `batched_pileup_bench` C rust-htslib (N=500 bp) -2.8%, `depth_cap_bench` C
  `hts-batch-2000` -3.3% and `pull_bench` stock `MultithreadedReader` + `read_record` -3.5%.

The other benchmarks were run and did not move. Unresolved (change over the 6 rounds):
`batched_pileup_bench` B `par_fetch_regions` (N=2000bp, gap=256K) -2.3% and (N=10000bp, gap=256K)
-3.4%; `chunk_sweep` 1 x 64 Mbp 4096 KiB `par_query_fold` -2.1%; `depth_cap_bench`
`TILED-par-pileup-regions` -3.0%; `fast_api_bench` 1 x 64 Mbp, light `query().read_record()` -3.8%
and `par_records()` -2.1%, heavy `io::IndexedReader` -2.2% and `query().records()` -3.1%;
`write_bench` level 1 `write_record(bam::Record)` -2.8%; and the controls `ergo_bench` 1 x 64 Mbp
light stock `MultithreadedReader` +3.4% and rust-htslib `fetch` + `read` +2.1%, and
`fast_api_bench` whole file heavy stock 12 threads -2.3%.

### Queries of nearby regions use blocks again

An index bin covers at least 16 kb, so queries of nearby regions get the same chunk. Each of them
read and inflated all of it again: `bgzf::Reader::seek` used only the one loaded block again. The
reader now keeps up to 4 MiB of the blocks (compressed and inflated) of the latest region query. A
seek to one of them uses it, and the next query releases those it does not need. Only short ranges
are kept, up to 64 KiB of compressed data per read-ahead batch: 384 KiB on 12 threads. The records
are the same.

Before is `f2de728a8` (build `f2de728a8a6b`), after adds the change (build `f2de728a8a6b-dff284271`),
both built by `benchmarks/bench_cycle.sh build` with 12 layouts, 12 threads, input
`tmp/bench_data/chr20_slice.bam`. The source is the committed one; only Markdown files and
`history.csv` changed after the build. Full run: `tmp/bench/runs/r24` (every program, 2 rounds in
ABBA order; `history.csv` round `r24-2026-12-23`). Rerun of the 119 flagged rows:
`tmp/bench/runs/r24-rerun` (4 rounds, stopped for a system restart and resumed the next day);
outcomes in `tmp/r6/r24_compare2.txt`. Median ms, the 2 rounds of the full run, then the 4 of the
rerun, with the change over the 6 rounds. These rows moved:

| Row (`io_api_bench`, light work) | before | after | change |
|---|---:|---:|---:|
| 300 x 200 bp every 2 kbp, `io::Reader` `records()` | 281.2 / 292.0 / 292.6 / 294.1 / 279.3 / 273.8 | 67.4 / 67.3 / 69.5 / 70.6 / 66.5 / 69.2 | -76.0% |
| 300 x 200 bp every 2 kbp, `io::IndexedReader` `records()` | 143.8 / 148.5 / 146.7 / 156.3 / 142.7 / 139.9 | 57.7 / 57.2 / 56.7 / 60.3 / 55.9 / 56.1 | -60.8% |
| 300 x 200 bp every 2 kbp, `io::IndexedReader` `read_record()` | 143.8 / 143.9 / 145.5 / 155.7 / 143.1 / 140.2 | 56.0 / 56.5 / 56.3 / 59.6 / 55.5 / 56.5 | -60.9% |
| 300 x 1 kbp random, `io::Reader` `records()` | 305.7 / 307.2 / 305.3 / 320.4 / 303.1 / 301.4 | 275.6 / 276.5 / 275.3 / 273.4 / 272.6 / 276.4 | -10.5% |
| 100 x 100 kbp random, `io::Reader` `records()` | 212.1 / 214.6 / 211.3 / 217.3 / 212.3 / 205.8 | 199.1 / 204.1 / 195.1 / 194.1 / 196.6 / 200.8 | -6.6% |

No `io::Reader` or `io::IndexedReader` row is confirmed slower. A quick check before the full run had
`io::IndexedReader` `records()` 1.3% slower on 300 x 1 kbp random (144.5 to 146.4 ms, 9 pairs,
`tmp/r6/r24_quick5.txt`); the full run has it at noise. Peak RSS of `io_api_bench` in that check, by
section: 16.1 to 26.0 MiB (300 x 200 bp), 26.9 to 31.9 (300 x 1 kbp), 41.0 to 41.1 (100 x 100 kbp)
and 59.7 to 62.2 (10 x 5 Mbp).

Past the moved test, but slower without running the changed code. All are left unresolved: old and
new execute the same instructions (within 0.12%, 3 runs each, `tmp/r6/r24_instr.txt`), and of the 6
programs only `fast_api_bench` contains functions of the `bgzf` module, which these rows don't call.

| Row | change |
|---|---:|
| `stream_bench` Pipe `StreamReader` (one of 6 runs at 558.3 ms, the others 295.9-341.6) | +10.0% |
| `ergo_bench` whole file, heavy `bam_records().next_into()` | +4.3% |
| `depth_cap_bench` B `par-sites` | +4.0% |
| `multi_mid_bench` 2 BAMs, 50 kbp regions | +3.9% |
| `fast_api_bench` 10 x 5 Mbp heavy `query().read_record()` | +3.7% |
| `chunk_sweep` 10 x 5 Mbp, 128 KiB `pileup().for_each` | +3.3% |
| `fast_api_bench` 100 x 100 kbp heavy `query().read_record()` | +3.2% |

The pass was noisy. Also past the moved test, and not by this change: `batched_pileup_bench` A
`par_pileup_windows` (N=500 bp) -3.0%, `chunk_sweep` 30 x 1 Mbp 128 KiB `par_depth` -3.4% and
`pileup().for_each` -2.6%, the `csi_bench` rows 300 x 1 bp BAI -3.2% and noodles CSI -3.2% and 30 x
1 Mbp noodles CSI -3.2%, `depth_cap_bench` deep V-uncapped `par-windows-500` -7.2%,
`multi_mid_bench` 8 BAMs, 1 Mbp -3.2%, `write_bench` pipe level 1 `write_raw_record` -2.9%; and the
controls `depth_cap_bench` `hts-batch-500` A +7.9% and B +3.7%, C `hts-persite` +2.5%,
`stream_bench` stock File -4.8% and Pipe +5.1%, `write_bench` pipe level 1 rust-htslib +3.5%. The
other rows did not move; `tmp/r6/r24_compare2.txt` lists the 22 unresolved ones.

### Merge of noodles 0.122.0 (`beb1c9640`): no confirmed effect

The merge brought noodles 0.122.0 (`noodles-bam` 0.101.0, `noodles-bgzf` 0.55.0) into this branch.
This crate's compiled code did not change. Of the upstream changes two are in code that the
benchmarks run: the reader of the BAM header, and the worker threads of `noodles-bgzf`, which now
keep one encoder per compression level (stock's `MultithreadedWriter`).

Before is `7a08817c2` (build `7a08817c2035`), after the merged code (build
`beb1c964001e-d262d52e5`), both built by `benchmarks/bench_cycle.sh build` with 12 layouts, 12
threads, input `tmp/bench_data/chr20_slice.bam`. After the build only Markdown files and
`history.csv` changed. Full run: `tmp/bench/runs/r25` (every program, 2 rounds in ABBA order;
`history.csv` round `r25-2026-12-23`). Rerun of the 82 flagged rows: `tmp/bench/runs/r25-rerun` (4
rounds); outcomes in `tmp/r6/r25_compare2.txt`.

12 of the 387 rows are past the moved test after the rerun, 7 faster and 5 slower. For the 10 that
are not htslib, `bench_cycle.sh instr` counts the same instructions in both builds, within 0.05% (3
runs each, `tmp/r6/r25_instr.txt` and `tmp/r6/r25_instr2.txt`). So none is counted as an effect of
the merge, faster or slower: all are left unresolved, and the current-state tables stay as they
are. The cause of the differences was not looked into. Median ms, the 2 rounds of the full run,
then the 4 of the rerun, with the change over the 6 rounds:

| Row | before | after | change |
|---|---:|---:|---:|
| `write_bench` pipe level 6 `write_raw_record` | 1490.6 / 1447.2 / 1504.3 / 1401.7 / 1443.4 / 1444.9 | 1543.9 / 1494.1 / 1448.8 / 1420.6 / 1487.9 / 1689.3 | +3.9% |
| `ergo_bench` whole file, heavy, prototype `par_records()` (only in the benchmark) | 271.1 / 283.6 / 285.1 / 280.9 / 276.7 / 281.2 | 313.0 / 289.0 / 330.7 / 279.6 / 281.6 / 286.5 | +5.9% |
| `io_api_bench` whole file, light, `io::Reader` `read_record()` | 186.4 / 210.6 / 185.8 / 191.8 / 190.8 / 187.8 | 185.1 / 196.3 / 185.0 / 176.5 / 183.1 / 180.1 | -4.0% |
| `io_api_bench` whole file, light, `io::IndexedReader` `records()` | 265.6 / 296.4 / 268.2 / 285.2 / 265.8 / 298.1 | 267.2 / 263.8 / 267.4 / 253.0 / 263.2 / 265.3 | -5.8% |
| `io_api_bench` 300 x 200 bp every 2 kbp, light, `io::IndexedReader` `read_record()` | 58.5 / 55.2 / 61.3 / 56.9 / 55.3 / 55.7 | 55.1 / 55.8 / 54.1 / 55.4 / 56.9 / 52.8 | -3.7% |
| `fast_api_bench` 100 x 100 kbp, light, `query().par_records()` | 158.1 / 154.0 / 154.7 / 153.3 / 165.7 / 151.6 | 153.9 / 150.9 / 152.3 / 152.5 / 153.5 / 152.7 | -2.3% |
| `csi_bench` 300 x 1 bp, noodles CSI | 270.8 / 247.1 / 254.3 / 254.7 / 257.6 / 277.4 | 254.5 / 250.2 / 254.3 / 251.6 / 257.4 / 246.8 | -3.0% |
| stock: `ergo_bench` whole file, light, `MultithreadedReader` `records()` | 286.0 / 264.8 / 263.3 / 255.4 / 254.9 / 257.2 | 252.1 / 252.6 / 324.6 / 344.1 / 259.0 / 264.1 | +6.5% |
| stock: `pull_bench` `MultithreadedReader` + `read_record` | 215.3 / 209.8 / 212.8 / 210.2 / 210.2 / 217.1 | 213.5 / 206.1 / 217.4 / 210.9 / 248.2 / 242.7 | +4.7% |
| stock: `write_bench` level 6 `write_alignment_record(RecordBuf)` | 121.3 / 118.7 / 120.9 / 130.8 / 118.9 / 113.5 | 113.7 / 115.7 / 123.7 / 145.6 / 140.0 / 120.1 | +4.4% |
| htslib: `depth_cap_bench` B `hts-batch-500` | 96.1 / 96.9 / 103.5 / 96.3 / 99.3 / 100.4 | 95.1 / 95.2 / 97.2 / 97.2 / 95.4 / 96.7 | -2.6% |
| htslib: `depth_cap_bench` B `hts-batch-10000` | 87.9 / 85.3 / 85.3 / 85.4 / 87.2 / 91.2 | 84.3 / 84.9 / 85.2 / 85.3 / 84.6 / 85.2 | -2.4% |

The other rows of stock's writer are at noise. Also unresolved by the compare itself:
`batched_pileup_bench` A `par_pileup_sites` (1-bp sites) -3.9% and B `par_fetch_regions` (1bp,
gap=64K) +2.3%; `csi_bench` 300 x 1 kbp noodles CSI +3.4%, 100 x 100 kbp BAI +2.4% and noodles CSI
+2.3%, and 1 x 60 Mbp BAI -2.2%; `ergo_bench` whole file, light `bam_records()` `for` loop -6.9%;
`fast_api_bench` 100 x 100 kbp light `query().read_record()` -2.0% and heavy `query().records()`
-2.2%; `io_api_bench` 300 x 1 kbp `io::Reader` `records()` -2.6% and `io::IndexedReader`
`read_record()` -2.5%; `stream_bench` `StreamReader` File -2.6% and Pipe -2.3%; and the controls
`bam_io_bench` stock FASTQ decode -2.0%, `batched_pileup_bench` B rust-htslib (N=10000 bp) +2.6%,
`io_api_bench` stock 10 x 5 Mbp with 12 threads +2.4% and 1 x 64 Mbp with 1 thread -2.4%, and
`stream_bench` stock File -2.4% and Pipe -2.5%. The rest did not move.

### Region scans fail at a contig number that is not in the header: no confirmed effect

A region scan ends at the first record that sorts after its contig. It now checks there that the
header has that record's contig, and fails if not (`check_later_contig`). The check runs once per
scan at most, not once per record.

Before is `693407099` (build `69340709944a`), after the changed code (build
`69340709944a-dc86e4e21`), both built by `benchmarks/bench_cycle.sh build` with 12 layouts, 12
threads, input `tmp/bench_data/chr20_slice.bam`. After the build only Markdown files and
`history.csv` changed. Full run: `tmp/bench/runs/r26` (every program, 2 rounds in ABBA order;
`history.csv` round `r26-2026-12-23`). Rerun of the 89 flagged rows: `tmp/bench/runs/r26-rerun` (4
rounds); outcomes in `tmp/r6/r26_compare2.txt`.

10 of the 387 rows are past the moved test after the rerun, 4 faster and 6 slower. Of this crate's 4,
one is slower: pileup over tiled regions, +3.9%. `bench_cycle.sh instr` counts the same instructions
for it in both builds (-0.03%), and for the other 3 no more than before (-0.18% to 0.00%; 3 runs
each, `tmp/r6/r26_instr.txt`). The 4 stock rows are within 0.02%, except the level 1 writer row
(+0.31%, where the runs of one build differ by 0.4%; `tmp/r6/r26_instr2.txt`). So none is counted as
an effect of the change, faster or slower: all are left unresolved, and the current-state tables stay
as they are. The cause of the differences was not looked into. Median ms, the 2 rounds of the full
run, then the 4 of the rerun, with the change over the 6 rounds:

| Row | before | after | change |
|---|---:|---:|---:|
| `depth_cap_bench` TILED `par-pileup-regions` | 325.7 / 335.5 / 326.2 / 325.9 / 369.4 / 342.0 | 368.0 / 341.9 / 341.6 / 350.4 / 343.1 / 357.2 | +3.9% |
| `depth_cap_bench` C `par-windows-500` | 24.2 / 24.4 / 25.4 / 24.2 / 22.5 / 22.7 | 22.7 / 22.9 / 22.7 / 22.7 / 23.6 / 23.3 | -3.8% |
| `chunk_sweep` 10 x 5 Mbp, 1024 KiB, `par_depth` | 112.8 / 121.7 / 111.2 / 111.2 / 117.9 / 114.7 | 115.1 / 107.5 / 110.9 / 110.5 / 110.8 / 109.3 | -3.7% |
| `write_bench` pipe level 6 `write_raw_record` | 1557.8 / 1542.9 / 1484.1 / 1401.9 / 1550.6 / 1458.8 | 1459.0 / 1448.9 / 1460.3 / 1413.4 / 1424.7 / 1420.1 | -4.1% |
| stock: `fast_api_bench` 300 x 1 kbp, light, 12 threads, `query().records()` | 3379.2 / 3405.0 / 3332.1 / 3276.1 / 3297.9 / 3392.8 | 3402.5 / 3427.7 / 3479.4 / 3405.1 / 3399.0 / 3401.2 | +2.2% |
| stock: `io_api_bench` whole file, light, 1 thread, `records()` | 1137.9 / 1115.0 / 1111.9 / 1111.5 / 1083.2 / 1066.4 | 1131.1 / 1124.3 / 1147.7 / 1120.0 / 1119.5 / 1117.3 | +2.0% |
| stock: `write_bench` level 1 `write_alignment_record(RecordBuf)` | 101.0 / 101.1 / 101.8 / 96.4 / 97.3 / 99.4 | 101.8 / 100.7 / 101.0 / 104.2 / 109.9 / 100.8 | +3.6% |
| stock: `write_bench` level 6 `write_record(bam::Record)` | 95.0 / 96.2 / 88.0 / 91.6 / 88.5 / 88.1 | 99.3 / 89.2 / 89.6 / 95.5 / 100.8 / 91.5 | +3.3% |
| htslib: `depth_cap_bench` C `hts-batch-500` | 56.4 / 55.3 / 57.8 / 54.7 / 55.4 / 57.7 | 55.4 / 60.9 / 54.6 / 61.8 / 60.4 / 54.6 | +3.0% |
| htslib: `write_bench` subset level 6 keep-all, read + write | 2331.0 / 2424.6 / 2320.1 / 2290.5 / 2451.7 / 2299.2 | 2311.2 / 2256.6 / 2274.4 / 2291.1 / 2244.2 / 2239.6 | -3.5% |

Also unresolved by the compare itself: `chunk_sweep` 30 x 1 Mbp, 1024 KiB `par_depth` +2.4%,
`pileup().for_each` +2.8% and `par_query_fold` +2.6%, and 128 KiB `par_query_fold` -2.3%; 10 x 5 Mbp,
4096 KiB `par_depth` -4.2%, `pileup().for_each` -3.0% and `par_query_fold` -2.5%, and 1024 KiB
`pileup().for_each` -2.3%; 1 x 64 Mbp, 4096 KiB `par_query_fold` -2.5%, 1024 KiB `par_depth` -2.2%,
512 KiB `par_query_fold` +2.4% and 256 KiB `pileup().for_each` +2.4%; `depth_cap_bench` B `par-sites`
+2.1%, TILED `par-windows` +3.1% (-0.03% instructions) and WHOLE `par-pileup` -2.5%; `ergo_bench` 10 x
5 Mbp prototype `query().read_record()` -10.8% (269-278 ms in the full run and 180-204 ms in the rerun
for the same old build) and whole file, light `bam_records().par_bridge()` -2.4%; `fast_api_bench` 300
x 1 kbp light `query().records()` +2.1%; `multi_mid_bench` 28 BAMs with 100 kbp regions +2.2%;
`one_mbp_bench` `par_query_to_writer` with 10 regions +5.4% (explicit 4 MiB + 1) and +4.6%
(adaptive), each from one slow run of the 6; `write_bench` subset level 6 whole contig
`par_query_to_writer` (`recompress(true)`) -2.0%; and the controls `batched_pileup_bench` C
rust-htslib (N=500 bp) -2.0%, `depth_cap_bench` on the deep sites, uncapped, `hts-batch-2000` +4.8% and B
`hts-batch-2000` +3.2%, `hts-batch-10000` +2.8% and `hts-persite` +2.2%, `fast_api_bench` stock whole
file with 12 threads -3.7%, `stream_bench` stock Pipe +2.1%, `write_bench` stock level 1
`write_record(bam::Record)` +4.4% and rust-htslib subset level 1 keep-all -2.2%. The rest did not move.

### A chunk of a whole-file read must end where the next one starts: no confirmed effect

The calls that read the whole file or the unmapped reads now check after each chunk that its last
record did not run past the start of the next chunk (`BlockStream::check_chunk_end`). The check runs
once per chunk, not once per record.

Before is `53d248e3a` (build `53d248e3a014`), after the changed code (build
`53d248e3a014-df6ab1888`), both built by `benchmarks/bench_cycle.sh build` with 12 layouts, 12
threads, input `tmp/bench_data/chr20_slice.bam`. After the build only Markdown files and
`history.csv` changed. Full run: `tmp/bench/runs/r27` (every program, 2 rounds in ABBA order;
`history.csv` round `r27-2026-12-23`). Rerun of the 136 flagged rows: `tmp/bench/runs/r27-rerun` (4
rounds).

The rerun was halted after 94 of its 145 program runs, and continued the next morning after a
restart of the machine. The halt fell between the two halves of round 2 of `depth_cap_bench`: the
new build ran before it and the old one after it, when the same build was faster. That rerun had 9
rows of the program past the moved test, 7 of them htslib rows (+3.5% to +10.2%), and `par-sites` on
B at +10.1% (`tmp/r6/r27_compare2.txt`). So the flagged rows of this program were run again without
a break (`tmp/bench/runs/r27-rerun-depthcap`, 4 rounds), and the outcomes below use those runs
instead (`tmp/r6/r27_compare3.txt`).

29 of the 387 rows are past the moved test, 18 faster and 11 slower. 11 of the 29 do not use this
crate. Of the 18 that do, 8 are slower and 10 faster. `bench_cycle.sh instr` counts the same
instructions in both builds for these 18, within 0.05% (3 runs each; the faster rows of one program
in one count; `tmp/r6/r27_instr.txt` and `tmp/r6/r27_instr2.txt`). So none is counted as an effect
of the change, faster or slower: all are left unresolved, and the current-state tables stay as they
are. The machine was noisier than in earlier rounds: most rows of the rerun took longer than in the
full run in both builds, some twice as long. The cause was not looked into. Median ms, the 2 rounds
of the full run, then the 4 of the rerun, with the change over the 6 rounds:

| Row | before | after | change |
|---|---:|---:|---:|
| `chunk_sweep` 10 x 5 Mbp, 256 KiB, `par_depth` | 100.4 / 97.3 / 134.3 / 133.2 / 129.1 / 142.9 | 97.3 / 108.1 / 133.4 / 137.4 / 142.6 / 141.2 | +3.1% |
| `chunk_sweep` 1 x 64 Mbp, 1024 KiB, `pileup().for_each` | 401.4 / 405.6 / 531.3 / 526.9 / 514.8 / 566.3 | 451.2 / 403.6 / 567.3 / 553.7 / 544.5 / 521.7 | +3.4% |
| `fast_api_bench` whole file, heavy, `bam_records()` | 2357.9 / 2375.7 / 2483.8 / 2457.4 / 2412.0 / 2580.9 | 2493.4 / 2505.3 / 2523.1 / 2502.4 / 2507.2 / 2754.6 | +4.2% |
| `fast_api_bench` 300 x 1 kbp, light, `query().read_record()` | 82.8 / 85.7 / 88.2 / 91.4 / 84.2 / 85.3 | 86.9 / 87.0 / 87.9 / 87.0 / 83.6 / 101.0 | +2.9% |
| `io_api_bench` 1 x 64 Mbp, light, `io::IndexedReader` `query().records()` | 487.3 / 471.3 / 428.9 / 627.2 / 683.2 / 728.9 | 517.2 / 498.5 / 443.3 / 534.3 / 1050.7 / 750.7 | +7.8% |
| `longread_bench` `raw_records().next_into` | 200.7 / 201.0 / 222.2 / 219.6 / 216.0 / 208.6 | 208.7 / 206.3 / 253.1 / 232.9 / 209.8 / 210.8 | +4.0% |
| `pull_bench` `raw_records().next_into` | 138.7 / 159.7 / 244.1 / 246.4 / 240.0 / 244.2 | 137.9 / 181.6 / 248.6 / 260.3 / 249.4 / 242.1 | +3.8% |
| `write_bench` subset level 1, 1000 regions, `par_query_to_writer` (`recompress(true)`) | 358.0 / 369.8 / 349.7 / 347.1 / 351.9 / 353.7 | 402.4 / 383.0 / 377.1 / 418.7 / 341.1 / 358.4 | +6.8% |
| `batched_pileup_bench` B `par_pileup_windows` (N=2000 bp) | 59.1 / 52.6 / 75.5 / 70.2 / 71.2 / 75.3 | 54.1 / 49.7 / 74.5 / 69.6 / 72.0 / 65.9 | -4.7% |
| `batched_pileup_bench` B `par_fetch_regions` (1bp, gap=512K) | 22.3 / 18.6 / 26.2 / 26.3 / 25.0 / 28.6 | 18.5 / 19.8 / 27.6 / 25.0 / 25.8 / 24.3 | -4.2% |
| `batched_pileup_bench` B `par_fetch_regions` (N=2000bp, gap=64K) | 20.2 / 17.0 / 24.5 / 24.8 / 24.8 / 25.0 | 17.0 / 18.3 / 26.5 / 23.3 / 23.9 / 22.9 | -3.4% |
| `batched_pileup_bench` B `par_fetch_regions` (N=2000bp, gap=256K) | 20.4 / 17.0 / 23.9 / 25.4 / 25.0 / 26.1 | 17.3 / 18.1 / 23.5 / 24.3 / 23.1 / 22.0 | -6.6% |
| `batched_pileup_bench` B `par_fetch_regions` (N=10000bp, gap=64K) | 19.9 / 16.7 / 23.6 / 24.7 / 23.6 / 24.0 | 16.7 / 17.9 / 23.2 / 23.5 / 22.2 / 22.3 | -5.0% |
| `batched_pileup_bench` B `par_fetch_regions` (N=10000bp, gap=256K) | 19.7 / 16.7 / 23.5 / 24.4 / 22.2 / 26.4 | 16.8 / 17.8 / 23.0 / 23.6 / 21.9 / 21.9 | -5.7% |
| `batched_pileup_bench` C `par_pileup_windows` (N=10000 bp) | 24.4 / 24.1 / 34.6 / 33.5 / 32.4 / 37.6 | 23.3 / 23.3 / 33.7 / 35.8 / 32.1 / 32.9 | -3.0% |
| `chunk_sweep` 1 x 64 Mbp, 128 KiB, `par_depth` | 152.7 / 149.1 / 201.5 / 188.0 / 223.4 / 224.2 | 145.4 / 149.9 / 209.7 / 202.4 / 199.3 / 198.9 | -2.7% |
| `depth_cap_bench` on the deep sites, uncapped, `par-windows-500` | 441.1 / 489.5 / 699.1 / 706.5 / 589.9 / 573.0 | 435.1 / 435.0 / 566.7 / 548.3 / 496.7 / 551.8 | -12.6% |
| `write_bench` subset level 6 keep-all, `par_filter_to_writer` (`recompress(true)`) | 1532.1 / 1549.6 / 1570.9 / 1517.9 / 1503.5 / 1461.4 | 1479.4 / 1483.0 / 1545.2 / 1519.6 / 1427.5 / 1418.2 | -2.9% |
| stock: `trait_route` whole file, light, `noodles_bam` reader on inflated memory, `read_record()` | 102.6 / 104.5 / 164.5 / 143.4 / 131.9 / 136.0 | 97.8 / 100.6 / 139.7 / 143.8 / 124.2 / 133.9 | -5.2% |
| htslib: `depth_cap_bench` A `hts-persite` | 82.7 / 81.3 / 83.5 / 81.1 / 80.2 / 81.5 | 83.2 / 81.2 / 99.9 / 80.3 / 82.7 / 82.7 | +3.7% |
| stock: `ergo_bench` 1 x 64 Mbp, light, `MultithreadedReader` `query().records()` | 450.7 / 446.2 / 605.2 / 711.9 / 678.9 / 690.0 | 483.5 / 468.4 / 813.2 / 744.5 / 680.8 / 664.5 | +7.3% |
| stock: `io_api_bench` 300 x 200 bp every 2 kbp, light, 12 threads, `query().records()` | 3594.7 / 3494.8 / 3762.6 / 4487.4 / 5085.0 / 5377.8 | 3593.5 / 3563.8 / 3601.6 / 4726.6 / 5519.2 / 5519.6 | +2.3% |
| htslib: `batched_pileup_bench` A rust-htslib (N=500 bp) | 19.1 / 18.5 / 24.2 / 25.1 / 25.5 / 25.3 | 17.6 / 17.9 / 23.2 / 25.1 / 23.4 / 23.7 | -5.0% |
| htslib: `batched_pileup_bench` A rust-htslib (N=2000 bp) | 19.2 / 18.5 / 24.2 / 25.6 / 25.0 / 24.4 | 19.2 / 18.1 / 23.7 / 23.5 / 23.2 / 24.1 | -3.5% |
| htslib: `batched_pileup_bench` C rust-htslib (N=500 bp) | 65.0 / 54.9 / 75.5 / 79.9 / 79.5 / 86.8 | 54.9 / 58.9 / 74.2 / 74.6 / 70.8 / 70.9 | -8.0% |
| htslib: `batched_pileup_bench` C rust-htslib (N=2000 bp) | 54.2 / 48.2 / 60.7 / 63.2 / 65.4 / 66.8 | 48.2 / 49.3 / 60.5 / 60.7 / 56.1 / 57.5 | -7.1% |
| htslib: `depth_cap_bench` on the deep sites, uncapped, `hts-batch-500` | 1368.5 / 1363.4 / 2194.7 / 1794.6 / 1795.0 / 2391.0 | 1435.0 / 1379.6 / 1962.2 / 1748.7 / 1707.2 / 1788.6 | -6.7% |
| htslib: `depth_cap_bench` on the deep sites, uncapped, `hts-batch-2000` | 1324.4 / 1469.0 / 2248.2 / 2689.4 / 2193.3 / 2210.0 | 1386.5 / 1411.8 / 2004.1 / 1735.6 / 1715.3 / 1995.9 | -13.9% |
| htslib: `depth_cap_bench` on the deep sites, uncapped, `hts-batch-10000` | 1392.0 / 1375.7 / 2083.1 / 2004.0 / 2108.2 / 1995.7 | 1443.7 / 1421.9 / 2029.3 / 2003.5 / 1670.1 / 1816.2 | -4.6% |

Also unresolved by the compare itself: `batched_pileup_bench` A `par_fetch_regions` (N=10000bp,
gap=256K) -2.3%; `batched_pileup_bench` C `par_pileup_windows` (N=500 bp) -7.9%;
`batched_pileup_bench` C `par_pileup_windows` (N=2000 bp) -3.9%; `chunk_sweep` 30 x 1 Mbp, 512 KiB,
`par_query_fold` -2.2%; `chunk_sweep` 30 x 1 Mbp, 256 KiB, `par_query_fold` -2.4%; `chunk_sweep` 30
x 1 Mbp, 128 KiB, `par_depth` -2.9%; `chunk_sweep` 10 x 5 Mbp, 128 KiB, `pileup().for_each` -2.2%;
`chunk_sweep` 1 x 64 Mbp, 128 KiB, `par_query_fold` -2.5%; `depth_cap_bench` A `par-windows-500`
+2.9%; `depth_cap_bench` B `par-sites` +2.9%; `fast_api_bench` whole file, heavy, `par_records()`
+2.8%; `fast_api_bench` 300 x 1 kbp, light, `io::IndexedReader` `query().records()` +2.5%;
`fast_api_bench` 300 x 1 kbp, light, `query().par_records()` +2.3%; `fast_api_bench` 100 x 100 kbp,
light, `query().records()` -2.5%; `fast_api_bench` 100 x 100 kbp, heavy, `query().read_record()`
-2.1%; `fast_api_bench` 100 x 100 kbp, heavy, `query().par_records()` -2.4%; `io_api_bench` 100 x
100 kbp, light, `io::IndexedReader` `query().read_record()` +3.5%; `multi_mid_bench` 8 BAMs, 300 kbp
regions -3.1%; `multi_mid_bench` 8 BAMs, 1 Mbp regions -2.5%; `multi_mid_bench` 28 BAMs, 300 kbp
regions -2.5%; `one_mbp_bench` 30 x 1 Mbp, explicit 4 MiB + 1, `par_query_fold` +2.5%;
`one_mbp_bench` 30 x 1 Mbp, adaptive, `par_query_fold` -3.0%; `one_mbp_bench` 30 x 1 Mbp, adaptive,
`par_query_to_writer` with 10 regions -3.2%; `trait_route` whole file, light, `next_into()` -4.7%;
`trait_route` 300 x 1 kbp, stock reader on this crate's BGZF layer and index -2.4%; `write_bench`
level 1 `write_raw_record` -4.1%; `write_bench` subset level 1 keep-all, `par_filter_to_writer`
(`recompress(true)`) +4.1%; and the controls `batched_pileup_bench` A rust-htslib (N=10000 bp)
-2.2%; `batched_pileup_bench` C rust-htslib (N=10000 bp) -4.5%; `depth_cap_bench` B `hts-batch-500`
+2.2%; `io_api_bench` 100 x 100 kbp, light, 1 thread, `query().records()` -3.2%; `io_api_bench` 1 x
64 Mbp, light, 1 thread, `query().records()` -2.9%; `trait_route` whole file, light,
`MultithreadedReader` `read_record()` +7.7%; `trait_route` 300 x 1 kbp, stock reader, 1 thread,
`query().records()` -2.6%; `write_bench` level 1 stock writer (`write_all`) -4.3%; `write_bench`
level 1 rust-htslib writer -2.8%. The 8 slower ones of this crate execute the same instructions in
both builds as well, within 0.05%. The rest did not move.

### A job of an unindexed read finds its own first record

Without an index, `raw_records()`, `records()`, `bam_records()`, `par_records()` and
`query_unmapped()` have to find the record starts at which the file can be cut. They searched for
all of them before the first record (up to 511), inflated two to four records at each one, and then
inflated the file again to read it. On `longread.bam` the search inflated 600 MB, more than the file
(522 MB). Now each job searches for its own first record and reads on from the blocks it has
inflated (`src/unindexed_jobs.rs`). The records and their order are the same.

Before is `57b8def4e` with the changed benchmark program (build `57b8def4ef03-d4e209ee6`), after is
this change (build `57b8def4ef03-d64b50d87`), both built by `benchmarks/bench_cycle.sh build` with
12 layouts and rustc 1.100.1. After the build only Markdown files and `history.csv` changed. Full
run: `tmp/bench/runs/r29` (every program, 12 threads, 2 rounds in ABBA order; `history.csv` round
`r29-2026-12-28`). Rerun of the 22 flagged rows and of every row of the new input:
`tmp/bench/runs/r29-rerun` (4 rounds). One `ergo_bench` row was flagged only after that and has its
own rerun, `tmp/bench/runs/r29-rerun-ergo`. Outcomes in `tmp/r6/r29/compare3.txt`.

`longread_bench` has a second input since this round, `longread30.bam`, a row for `par_records()`,
and "`raw_records()` to the first record" instead of "`raw_records()` creation", which reads nothing
any more. Median ms, the 2 rounds of the full run, then the 4 of the rerun. These rows moved:

| Row | before | after | change | instructions |
|---|---:|---:|---:|---:|
| 280-300 kb: `raw_records().next_into` | 203.5 / 212.1 / 209.0 / 218.8 / 221.3 / 217.2 | 145.3 / 153.7 / 146.7 / 146.3 / 146.0 / 145.7 | -31.1% | -42.8% |
| 280-300 kb: `par_records()` | 174.7 / 187.4 / 180.1 / 193.1 / 185.4 / 193.1 | 129.2 / 133.6 / 124.7 / 125.9 / 123.5 / 122.0 | -31.9% | -41.5% |
| 280-300 kb: `raw_records()` to the first record | 98.9 / 104.8 / 104.0 / 106.3 / 107.8 / 98.8 | 4.0 / 4.1 / 3.8 / 3.8 / 4.1 / 4.1 | -96.1% | -97.9% |
| 10-30 kb: `raw_records().next_into` | 123.4 / 132.7 / 134.4 / 141.5 / 141.8 / 121.5 | 101.7 / 108.9 / 109.1 / 109.6 / 114.0 / 106.4 | -18.2% | -15.0% |
| 10-30 kb: `raw_records()` to the first record | 21.1 / 22.5 / 23.1 / 24.1 / 24.8 / 20.5 | 2.2 / 2.6 / 2.7 / 2.6 / 2.7 / 2.6 | -88.7% | -90.4% |

`par_records()` on the 10-30 kb reads is unresolved: 101.6 / 112.0 / 113.8 / 120.3 / 120.5 / 102.7
against 94.2 / 94.4 / 94.9 / 106.5 / 97.8 / 91.0 ms (-13.6%, with 10.8% fewer instructions). The row
has no history yet, so its band is wide.

With 4 threads (2 runs per build, not compared by the tool, `tmp/r6/r29/threads4.txt`),
`raw_records().next_into` takes 323.6 and 338.2 instead of 547.4 and 565.4 ms on the 280-300 kb
reads, and 263.0 and 263.8 instead of 310.0 and 310.5 ms on the 10-30 kb reads.

A job keeps the blocks of its search until it ends, so the peak memory of `raw_records()` grows:
from 59.9-62.0 to 70.4-71.0 MB on the 280-300 kb reads, and from 30.7-32.4 to 33.5-34.8 MB on the
10-30 kb reads. `par_records()` goes from 61.5 to 62.8-64.6 MB and from 19.4 to 20.0-20.1 MB (12
threads, 2 runs per build, `/usr/bin/time`, `tmp/r6/r29/memory.txt`; 1 MB is 1,000 KB).

Two rows are past the moved test and slower, both in `trait_route` (whole file with an index, light
work), where the changed search does not run:

| Row | before | after | change |
|---|---:|---:|---:|
| `bam_records()` | 281.4 / 273.0 / 272.3 / 271.1 / 270.4 / 284.9 | 291.4 / 316.5 / 284.4 / 310.1 / 282.5 / 300.3 | +7.9% |
| `next_into()` | 207.0 / 198.9 / 203.1 / 201.6 / 199.3 / 196.6 | 211.1 / 223.9 / 208.1 / 215.4 / 214.2 / 209.9 | +6.3% |

They execute the same instructions in both builds, within 0.05%. In a round, each build runs its own
layouts. Run alone, with the same 12 layouts for both builds, the rows show -1.0% and -0.5% (medians
of 12 runs, `tmp/r6/r29/trait_layouts.txt`), and `pull_bench` `raw_records().next_into` on the same
file shows -1.8% over 6 runs. So they are left unresolved, not counted as an effect of the change.

Also unresolved: `longread_bench` 280-300 kb `par_fold_records` -3.4%; `chunk_sweep` 1 x 64 Mbp,
4096 KiB, `pileup().for_each` +2.0%; `ergo_bench` 1 x 64 Mbp, light, `par_query_fold` +3.0%;
`io_api_bench` 100 x 100 kbp, light, `io::IndexedReader` `query().read_record()` +3.4%;
`one_mbp_bench` 30 x 1 Mbp, explicit 4 MiB + 1, `par_query_to_writer` with 10 regions +2.1%;
`stream_bench` pipe, `StreamReader` -2.6%; and the controls `ergo_bench` 300 x 1 kbp, light,
`MultithreadedReader` `query().records()` +2.9% and `io_api_bench` 1 x 64 Mbp, light, 12 threads,
`query().records()` +3.5%. The other benchmarks were run and did not move.

### `StreamReader` reads its source in pieces of 64 KiB

`StreamReader` read each BGZF block with two `read` calls, 18 bytes for its header and then the rest:
52,023 calls for `chr20_slice.bam`, half of the calling thread's time. Now a buffer of 64 KiB lies
between the source and the reader, as in `bgzf::Reader`, and the same file takes about 4,770 calls. The
records, their order and the errors are the same.

Before is build `57b8def4ef03-d64b50d87` (the code of `ac4661426`), after is this change (build
`ac4661426a22-d90be709e`), both built by `benchmarks/bench_cycle.sh build` with 12 layouts and rustc
1.100.1. After the build only Markdown files and `history.csv` changed. Full run:
`tmp/bench/runs/r30` (every program, 12 threads, 2 rounds in ABBA order, halted twice and resumed;
`history.csv` round `r30-2026-12-29`). Rerun of the flagged rows: `tmp/bench/runs/r30-rerun` (4
rounds). Outcomes in `tmp/r6/r30/compare2.txt`. Median ms, the 2 rounds of the full run, then the 4 of
the rerun. These rows moved:

| Row | before | after | change |
|---|---:|---:|---:|
| `stream_bench`, File: `StreamReader` | 142.2 / 145.2 / 145.6 / 142.1 / 138.6 / 155.8 | 121.9 / 119.3 / 123.6 / 114.7 / 116.6 / 128.0 | -16.7% |
| `bam_io_bench`, streaming read (file): `StreamReader` | 139.5 / 131.1 / 152.1 / 142.0 / 143.4 / 133.1 | 106.2 / 108.6 / 125.6 / 125.1 / 120.4 / 110.2 | -17.3% |
| `stream_bench`, Pipe: `StreamReader` | 261.4 / 259.5 / 265.9 / 251.0 / 240.4 / 264.6 | 318.3 / 319.7 / 292.0 / 293.4 / 298.5 / 297.5 | **+17.9%** |

**The slower pipe comes from the measurement.** In this round `bench_cycle.sh` still ran every program
under `perf stat`. Round 31 repeated these rows without it, and the pipe row is 23.7% faster
([Round 30's streaming rows, timed without `perf stat`](#round-30s-streaming-rows-timed-without-perf-stat)).
The same two programs, run in turns with and without it (12 threads, only this row, medians of 6
processes, `tmp/r6/r30/perf_effect.txt`):

| Pipe: `StreamReader` | before | after | change |
|---|---:|---:|---:|
| without `perf stat`, as users run it | 283.8 | 216.0 | -23.9% |
| under `perf stat -e instructions:u` | 256.0 | 309.3 | +20.8% |

Why the counter makes one way of reading a pipe faster and the other slower was not looked into. All
rows of `stream_bench` without `perf stat` (4 runs per build in ABBA order, geometric means of the run
medians, `tmp/r6/r30/plain/`):

| Row | 12 threads, before | after | change | 4 threads, before | after | change |
|---|---:|---:|---:|---:|---:|---:|
| File: `StreamReader` | 137.7 | 117.7 | -14.5% | 234.2 | 240.1 | +2.5% |
| Pipe: `StreamReader` | 284.3 | 219.3 | -22.9% | 266.6 | 231.1 | -13.3% |
| File: stock `MultithreadedReader` (same code) | 199.7 | 205.5 | +2.9% | 226.6 | 233.7 | +3.2% |
| Pipe: stock `MultithreadedReader` (same code) | 310.6 | 319.6 | +2.9% | 275.0 | 286.3 | +4.1% |

With 4 threads the file row does not change against stock: there the pool is the limit, not the calling
thread. Other buffer sizes, as a `BufReader` around the source of the old code (12 threads, medians of 7
passes, without `perf stat`, `tmp/r6/r30/probe.txt`, made with `pipe_probe.rs` next to it; the pipe was
measured twice):

| Buffer | File | Pipe |
|---|---:|---:|
| none | 131.0 | 285.3 / 282.4 |
| 4 KiB | 137.7 | 288.8 / 284.7 |
| 16 KiB | 117.5 | 232.3 / 241.7 |
| 32 KiB | 110.6 | 234.6 / 244.9 |
| 64 KiB | 110.1 | 213.2 / 229.9 |
| 256 KiB | 113.7 | 217.7 / 214.0 |

Two rows that don't run the changed code are past the moved test too, both faster with the same
instructions (within 0.02%): `depth_cap_bench` deep sites V-uncapped `par-sites` -5.1% and WORKLOAD A
`par-windows-500` -4.3%. They are not counted as an effect of the change.

Unresolved: `chunk_sweep` 10 x 5 Mbp, 4096 KiB `par_depth` -4.8% and 512 KiB `par_query_fold` -3.7%;
`csi_bench` 300 x 1 kb noodles-csi -4.8% and 1 x 60 Mb hts-csi -3.7%; `io_api_bench` 10 x 5 Mbp, light,
`io::IndexedReader` `query().read_record()` +5.8%; `trait_route` whole file, light, `next_into()` +7.3%;
`write_bench` level 1, whole contig, `par_query_to_writer` +2.8%; and the control `io_api_bench` whole
file, light, 12 threads, `records()` -5.0%. `csi_bench` 30 x 1 Mb noodles-csi (-2.7%) was flagged only
after the rerun and has none of its own. All of them execute the same instructions in both builds, within
0.05%. The other benchmarks were run and did not move.

### Round 30's streaming rows, timed without `perf stat`

No code of the crate changed in round 31. `bench_cycle.sh` no longer runs the timed programs under
`perf stat` (How benchmarks are run and compared, Instructions), so the rows of the previous entry were
measured again: build `ac4661426a22` (before round 30) against `ac4661426a22-d90be709e` (the code of
round 30), 12 threads, 2 rounds in ABBA order (`tmp/bench/runs/r31-stream`) and a 4-round rerun
(`tmp/bench/runs/r31-stream-rerun`). Outcomes in `tmp/r6/r31/compare_stream.txt`. Only these rows were
run, so `history.csv` has no round for it. Median ms, the 2 rounds, then the 4 of the rerun:

| Row | before | after | change | outcome |
|---|---:|---:|---:|---|
| `stream_bench`, File: `StreamReader` | 146.8 / 148.7 / 152.3 / 151.7 / 151.1 / 150.5 | 122.0 / 119.3 / 125.9 / 124.6 / 120.5 / 122.9 | -18.4% | moved |
| `stream_bench`, Pipe: `StreamReader` | 287.4 / 291.7 / 290.3 / 298.0 / 292.8 / 295.0 | 220.1 / 222.7 / 219.9 / 230.8 / 220.8 / 224.3 | -23.7% | moved |
| `bam_io_bench`, streaming read (file): `StreamReader` | 139.4 / 139.6 / 137.2 / 141.8 / 136.7 / 135.5 | 117.3 / 117.8 / 114.7 / 116.1 / 116.3 / 116.0 | -15.9% | moved |
| `stream_bench`, File: stock (same code) | 218.1 / 205.7 / 207.6 / 208.4 / 210.1 / 206.5 | 212.0 / 207.5 / 208.3 / 206.9 / 204.9 / 203.2 | -1.1% | noise |
| `stream_bench`, Pipe: stock (same code) | 318.6 / 324.5 / 323.6 / 322.4 / 328.9 / 321.7 | 316.6 / 324.1 / 323.1 / 324.4 / 317.2 / 319.7 | -0.7% | noise |
| `bam_io_bench`, streaming read (file): stock (same code) | 225.0 / 223.6 / 223.7 / 233.5 / 223.1 / 222.8 | 221.0 / 218.7 / 220.5 / 218.8 / 212.6 / 227.0 | -2.4% | unresolved |

**The settings of `StreamReader`** (batches of 4 blocks, 2 batches in flight per thread) were chosen in
round 11 under `perf stat`. Without it they are still the fastest on a pipe, and on a file no setting is
faster by more than the spread between runs (`stream_bench`, 12 threads, 4 runs each, median ms, build
`ac4661426a22-d90be709e`, `sweep` lines of `tmp/r6/r31/perf_or_not.tsv`):

| Blocks per batch, batches in flight | File | Pipe |
|---|---:|---:|
| **4, 24 (default)** | 114.5 / 114.7 / 114.2 / 116.0 | 215.3 / 217.1 / 215.5 / 213.1 |
| 2, 48 | 119.1 / 121.2 / 122.6 / 118.5 | 242.4 / 242.4 / 242.1 / 244.8 |
| 4, 48 | 113.0 / 116.0 / 116.9 / 114.8 | 226.4 / 238.5 / 227.3 / 235.8 |
| 8, 12 | 133.4 / 133.7 / 134.0 / 136.3 | 236.9 / 236.6 / 239.5 / 241.5 |
| 8, 24 | 113.6 / 116.5 / 116.2 / 116.8 | 261.4 / 257.7 / 258.4 / 256.9 |
| 16, 12 | 127.6 / 129.2 / 126.7 / 126.8 | 316.6 / 318.5 / 322.7 / 321.5 |
| 1, 96 | 129.3 / 128.3 / 131.0 / 131.2 | 415.2 / 427.6 / 400.7 / 430.2 |

### `bgzf::Reader` reads straight into its batches

`bgzf::Reader` (behind `io::Reader` and `io::IndexedReader`) read its source into a 64 KiB buffer and
copied every block from there into the batch that a pool thread inflates. Now a batch of at least 64
KiB (they grow to 512 KiB) is read straight into its own memory, as stock does, and only the end of its
last block goes through the buffer. Smaller batches, which short region queries use, are read as before.
A pass over `chr20_slice.bam` takes 1,201 `read` calls instead of 4,755, with about the same peak
memory (54.5-62.9 against 58.5-60.4 MiB, `tmp/r6/r32/reads_and_memory.txt`). The data, the positions and
the errors are the same.

Before is build `ac4661426a22-d90be709e` (the code of `b88826e79`; round 31 changed no code of the
crate), after is `c0657a63957c-d587962e0` (this change on `c0657a639`), both built by
`benchmarks/bench_cycle.sh build` with 12 layouts and rustc 1.100.1. After the build only Markdown files
and `history.csv` changed. Full run: `tmp/bench/runs/r32` (every program, 12 threads, 2 rounds in ABBA
order, the first full run without `perf stat`; `history.csv` round `r32-2026-12-30`). Rerun of the
flagged rows and of `io::Reader` `records()`: `tmp/bench/runs/r32-rerun` (4 rounds). Outcomes in
`tmp/r6/r32/compare2.txt`.

The rule for keeping the change was set before the run: the three whole-file rows with light work at
least 3% faster on average, and at least one of them moved. They are 3.6% faster. `io_api_bench`, whole
file, light work, median ms, the 2 rounds of the full run, then the 4 of the rerun:

| Row | before | after | change | outcome |
|---|---:|---:|---:|---|
| `io::Reader` `read_record()` | 188.3 / 184.8 / 195.3 / 199.8 / 189.8 / 190.6 | 181.6 / 178.3 / 187.6 / 183.6 / 183.8 / 183.3 | -4.4% | moved |
| `io::Reader` `records()` | 276.7 / 269.4 / 295.7 / 295.8 / 282.3 / 288.4 | 261.3 / 270.0 / 286.8 / 285.0 / 283.1 / 278.2 | -2.6% | noise |
| `io::IndexedReader` `records()` | 272.5 / 287.2 / 281.2 / 282.8 / 280.6 / 280.5 | 262.2 / 265.7 / 276.0 / 269.3 / 283.7 / 262.2 | -3.9% | unresolved |
| stock, 12 threads, `read_record()` (same code) | 173.9 / 162.3 / 170.1 / 167.1 / 166.7 / 162.6 | 174.8 / 171.4 / 170.7 / 180.5 / 172.7 / 172.6 | +4.0% | noise |
| stock, 12 threads, `records()` (same code) | 259.8 / 259.8 / 264.1 / 261.9 / 258.0 / 254.6 | 260.2 / 258.1 / 261.8 / 264.7 / 261.6 / 277.2 | +1.6% | noise |

The query of 1 x 64 Mbp through `io::IndexedReader` was 6-9% faster in the full run. With the rerun it is
-4.1% in `fast_api_bench` and +0.4% in `io_api_bench`, both noise.

Three rows that don't run the changed code are past the moved test too, with the same instructions
(within 0.11%): the stock row `io_api_bench` 1 x 64 Mbp, light, 12 threads, `query().records()` +3.0%,
`trait_route` 100 x 100 kbp `same, read_record()` -4.8% (it has a BGZF reader of its own) and
`batched_pileup_bench` WORKLOAD B `par_fetch_regions` -4.0%. They are not counted as an effect of the
change.

Unresolved, besides the row in the table: `ergo_bench` whole file, heavy, `bam_records().next_into()`
+2.7%; `write_bench` level 1, 1000 regions, `par_query_to_writer` +3.0%; and the control `write_bench`
level 1, 1000 regions, rust-htslib +2.3%. None of them runs the changed code, and all execute the same
instructions in both builds, within 0.05%. The other benchmarks were run and did not move.

### The jobs of an unindexed read follow the size of the records

Without an index, `raw_records()`, `records()`, `bam_records()` and `query_unmapped()` read a file in
ranges of a 512th of its length, 512 KiB at least and 8 MiB at most. That limit was from the time when
all range starts were searched before the first record. It made the size of a job depend on the length
of the file, not on what is in it:

- From about 4.3 GB on, a job of short reads held more than 32 MiB of records. Buffers of that size are
  not kept for the next job, so every job allocated new memory (one run before the change: 410,000 page
  faults per 312 MB of input instead of 7,000).
- In a small file of 280-300 kb reads a job held one or two records, and a fifth of the file was inflated
  twice, by the job and by the one before it.

Now a range is 512 KiB whatever the length of the file, and a job reads as many ranges as 64 records
take, 4 MiB at most, going by the records returned so far (`JobSizer` in `src/unindexed_jobs.rs`).
`par_records()`, which keeps no records, cuts the file into 8 jobs per thread, of 512 KiB to 4 MiB; above
2 GiB its jobs are as before. The records, their order and the errors are the same.

`longread_bench` is new in two ways: it also runs on short reads (`short` in `bench_cycle.sh`), and it has
a section with the start of a file of at least 5 GB, since no benchmark file was larger than 509 MB.
Before is `1c24c7f4e` with the changed benchmark program (build `1c24c7f4e39e-d96762c7d`), after is this
change (build `1c24c7f4e39e-da3623c12`), both built by `benchmarks/bench_cycle.sh build` with 12 layouts
and rustc 1.100.1. After the build only Markdown files and `history.csv` changed. Full run:
`tmp/bench/runs/r35` (every program, 12 threads, 2 rounds in ABBA order, halted once and resumed;
`history.csv` round `r35-2026-12-31`). Rerun of the flagged rows and of every row of `longread_bench`:
`tmp/bench/runs/r35-rerun` (4 rounds, halted twice). Outcomes in `tmp/r6/r35/compare2.txt`. Median ms, the
2 rounds of the full run, then the 4 of the rerun. These rows moved:

| Row | before | after | change | instructions |
|---|---:|---:|---:|---:|
| short reads, 5 GB: `raw_records().next_into` | 1647.3 / 1625.6 / 2054.3 / 1985.0 / 2023.0 / 1957.5 | 639.0 / 637.4 / 874.6 / 838.2 / 831.6 / 872.8 | -58.6% | -3.6% |
| short reads, 5 GB: `raw_records()` to the first record | 84.2 / 83.4 / 97.4 / 94.2 / 94.7 / 96.6 | 3.2 / 2.7 / 3.9 / 3.7 / 3.6 / 3.7 | -96.2% | -94.1% |
| short reads: `raw_records()` to the first record | 4.2 / 4.3 / 5.0 / 4.5 / 5.0 / 5.2 | 3.3 / 3.5 / 4.3 / 4.2 / 4.5 / 4.0 | -16.1% | -15.1% |
| 10-30 kb, 5 GB: `raw_records()` to the first record | 29.9 / 29.5 / 32.1 / 33.7 / 32.7 / 33.0 | 2.1 / 2.2 / 2.2 / 2.3 / 2.3 / 2.2 | -93.1% | -94.1% |
| 10-30 kb: `raw_records()` to the first record | 2.6 / 2.6 / 2.7 / 2.7 / 2.9 / 2.8 | 2.4 / 2.2 / 2.4 / 2.4 / 2.3 / 2.3 | -13.9% | -17.2% |
| 280-300 kb: `raw_records().next_into` | 151.8 / 152.3 / 180.4 / 182.0 / 183.2 / 169.7 | 123.1 / 121.1 / 131.9 / 134.0 / 134.4 / 130.3 | -23.8% | -17.7% |
| 280-300 kb: `par_records()` | 131.7 / 132.4 / 161.3 / 165.2 / 153.4 / 154.4 | 97.8 / 99.1 / 116.4 / 112.3 / 110.4 / 112.7 | -27.7% | -18.3% |
| 280-300 kb, 5 GB: `raw_records()` to the first record | 28.1 / 28.3 / 30.2 / 32.3 / 30.6 / 30.2 | 2.8 / 2.7 / 2.7 / 2.9 / 3.4 / 2.9 | -90.3% | -91.6% |
| 280-300 kb: `raw_records()` to the first record | 4.4 / 4.5 / 4.3 / 4.3 / 4.4 / 4.5 | 2.6 / 2.7 / 3.2 / 3.0 / 3.3 / 2.7 | -34.5% | -7.2% |

Reading a whole file did not move with reads of 10-30 kb (small file: `raw_records()` -3.3%,
`par_records()` -3.0%; 5 GB: `raw_records()` +1.5%) and with the small file of short reads (-2.5% and
+1.6%). `raw_records()` on the 5 GB file of 280-300 kb reads is unresolved, +2.7%: 393.7 / 391.6 / 437.0 /
452.8 / 428.5 / 431.3 against 404.5 / 400.8 / 448.5 / 443.6 / 461.9 / 444.1 ms. Its jobs were 8 MiB and are
4 MiB now, so it may be a small real loss.

Peak memory (12 threads, 2 runs per build, `ru_maxrss` of a process that runs only this row,
`tmp/r6/r35/memory.txt`; 1 MB is 1,000 KB):

| `raw_records()`, MB | before | after |
|---|---:|---:|
| short reads, 0.3 GB | 97.5 / 94.5 | 66.3 / 66.7 |
| short reads, 5 GB | 677.1 / 700.8 | 70.4 / 71.4 |
| 10-30 kb, 0.3 GB | 35.1 / 33.6 | 60.9 / 64.3 |
| 10-30 kb, 5 GB | 225.3 / 230.1 | 58.8 / 57.7 |
| 280-300 kb, 0.3 GB | 71.0 / 70.8 | 166.1 / 183.2 |
| 280-300 kb, 5 GB | 267.6 / 260.9 | 167.3 / 166.2 |

**With 280-300 kb reads in a small file it needs more than twice the memory**, about 14 MB per thread instead
of 6. `par_records()` stays at 18-21 MB, and at 63-65 MB with these reads.

Two limits were tried in short runs before the full one (12 threads, 3-4 runs per setting,
`tmp/r6/r35/sweep.txt`). With jobs of 16 records instead of 64, files of 10-30 kb reads took 3%
(small file) and 8% (large file) longer than before. With jobs of 2 MiB at most, the reads of 280-300 kb
need 104 instead of 166 MB in the small file, for the same time, but take 8-10% longer than before in the
large file. 3 MiB is in between (143 MB, +3%).

With 4 threads (2 runs per build, not compared by the tool, `tmp/r6/r35/threads4.txt`) `raw_records()` on the
large file of short reads takes 1125.1-1228.6 instead of 2611.0-2640.1 ms. On the small file of 280-300 kb
reads it takes 286.1-304.8 instead of 322.2-343.8 ms, and `par_records()` 255.6-285.9 instead of
315.4-335.3 ms. `par_records()` on the small file of short reads reads 5.4% slower (349.6 and 377.2 against
355.3 and 334.5 ms), with runs that overlap.

Also unresolved, none of which runs the changed code: `fast_api_bench` 10 x 5 Mbp, heavy,
`query().records()` +3.2%; `batched_pileup_bench` WORKLOAD B, `par_fetch_regions` at 1 bp +2.3% and at 2,000
bp +4.4%; `chunk_sweep` 30 x 1 Mbp, 256 KiB, `par_query_fold` +2.7%; `depth_cap_bench` WORKLOAD C,
`par-windows-500` -2.9%; `multi_mid_bench` 2 BAMs, 50 kbp regions -6.3%; `pull_bench` (with an index)
`raw_records().next_into` -2.4%; `trait_route` stock `Reader` on our BGZF layer, `read_record()`, 100 x 100
kbp -2.9% and 1 x 64 Mbp -4.5%; and the controls `fast_api_bench` whole file, heavy, stock `records()`
+4.4%, `ergo_bench` 1 x 64 Mbp, rust-htslib -3.5% and `depth_cap_bench` TILED-hts -2.4%. The other
benchmarks were run and did not move.

### The chunks of the ordered calls don't grow with the file

`par_chunks_ordered` and `par_filter_to_writer` keep the results of up to `max_in_flight` chunks in memory
(24 in `par_filter_to_writer` with 12 threads). Without an index a file was cut into at most 512 chunks,
so above 2 GiB the chunks grew with the file, and the memory with them: a chunk of a 100 GB file has 195 MB.
Now the length of the file makes a chunk 8 MiB at most; only above 512 GiB do the chunks grow again, so that
there are never more than 65,536 (`ChunkResults` in `src/sync.rs`). The same holds for a large part of a file
that its index does not cover, such as the unmapped reads at the end. The calls that return one result per
chunk (`par_map_chunks`, `par_fold_records` and others) keep the limit of 512 chunks, because they keep all
results until the end.

`longread_bench` has two new rows, which read the whole virtual file of 5 GB. Before is `a174aefba` with the
changed benchmark program (build `a174aefba04c-da404fddb`), after is this change (build
`a174aefba04c-d5e44f70f`), both built by `benchmarks/bench_cycle.sh build` with 12 layouts and rustc 1.100.1.
After the build only Markdown files and `history.csv` changed. Full run: `tmp/bench/runs/r36` (every program,
12 threads, 2 rounds in ABBA order; `history.csv` round `r36-2026-12-31`). Rerun of the flagged rows and of
every row on the 5 GB files: `tmp/bench/runs/r36-rerun` (4 rounds). Outcomes in `tmp/r6/r36/compare2.txt`.

**A file of 100 GB** (12 threads, 2 runs per setting in the order before, after, after, before, one binary
in which an environment variable sets the limit, `tmp/r6/r36/huge.txt`; not compared by the tool). The file
is virtual, so no disk was read. Memory is `ru_maxrss`, 1 MB is 1,000 KB:

| Call, reads | before | after | change |
|---|---:|---:|---:|
| `par_filter_to_writer`, short | 48.3 / 48.0 s, 2430 / 2361 MB | 38.1 / 37.7 s, 222 / 222 MB | -21.3% |
| `par_filter_to_writer`, 10-30 kb | 41.6 / 42.8 s, 2290 / 2345 MB | 30.4 / 30.3 s, 221 / 221 MB | -28.0% |
| `par_filter_to_writer`, 280-300 kb | 39.0 / 39.2 s, 2335 / 2419 MB | 30.9 / 30.8 s, 256 / 255 MB | -21.0% |
| `par_chunks_ordered` (counting), short | 32.6 / 32.2 s | 32.1 / 32.0 s | -0.9% |
| `par_chunks_ordered` (counting), 10-30 kb | 26.9 / 27.0 s | 27.2 / 27.3 s | +1.2% |
| `par_chunks_ordered` (counting), 280-300 kb | 25.8 / 25.4 s | 27.4 / 27.4 s | **+7.2%** |

Why the writer call is faster was not measured. Its output buffers above 16 MiB are not kept for the next
chunk (`BufPool`), so before, every chunk allocated new memory.

Peak memory of `par_filter_to_writer` on smaller files of short reads (`tmp/r6/r36/memory.txt`; one run per
build with a filter, `bam_io_bench`, output to `/dev/null`):

| File | before | after |
|---|---:|---:|
| 0.3 GB | 79 MB | 71 MB |
| 5.0 GB | 145 MB | 134 MB |
| 10.0 GB | 219 MB | 134 MB |

With a predicate that keeps every record, the 5 GB file takes 179-193 instead of 264-265 MB.

**These rows moved in the run and its rerun** (median ms, the 2 rounds of the full run, then the 4 of the
rerun):

| Row | before | after | change | instructions |
|---|---:|---:|---:|---:|
| 280-300 kb, 5 GB: `par_chunks_ordered`, the whole file | 1392.5 / 1379.1 / 1370.5 / 1356.9 / 1368.6 / 1373.0 | 1422.0 / 1419.4 / 1397.3 / 1396.0 / 1390.8 / 1402.3 | +2.3% | +1.2% |
| `ergo_bench` whole file, heavy: `bam_records().par_bridge()` | 3092.6 / 2975.2 / 2874.0 / 2849.1 / 2824.6 / 2866.4 | 3071.3 / 3412.4 / 2916.1 / 2944.1 / 3008.4 / 2928.7 | +4.5% | -0.01% |
| short reads: `raw_records()` to the first record | 4.0 / 4.1 / 3.4 / 3.4 / 3.5 / 3.5 | 3.6 / 3.5 / 3.2 / 3.3 / 3.4 / 3.1 | -6.6% | -0.4% |

The first is the cost of the change: every chunk start is searched for before the first chunk is read, and
with these reads a search inflates about 700 KB (compressed) that the chunk inflates again. A 5 GB file
has 85 more chunks than before, a 100 GB file about 11,400 more. The other two rows don't use the new
limit, and their instruction counts differ by less than 0.4%; the `par_bridge()` row is where it was in
the table of the current state (2878.86-3021.43 ms).

The other rows of the ordered calls on the 5 GB file did not move: `par_chunks_ordered` -0.3% (short) and
-1.1% (10-30 kb), `par_filter_to_writer` +0.5% (10-30 kb) and +1.4% (280-300 kb). `par_filter_to_writer`
on short reads is unresolved, +2.9%: 2006.9 / 2010.6 / 1908.7 / 1995.8 / 1999.6 / 1990.6 against 2134.6 /
2067.7 / 2049.6 / 2005.1 / 2011.5 / 1991.4 ms.

A limit of 4 MiB was tried in short runs before the full one (`tmp/r6/r36/sweep.txt`, 5 GB files, 4 runs per
setting): it needs 123-161 MB instead of 214-260 when every record is kept, but with 280-300 kb reads
`par_chunks_ordered` took 8% and `par_filter_to_writer` 16% longer than before the change.

With 4 threads (2 runs per build, not compared by the tool, `tmp/r6/r36/threads4.txt`) the two calls take
-1.6% to +1.2% on the three 5 GB files.

Not measured: a spinning disk or a network drive. There the searches cost more, because they are small reads
spread over the whole file, about 12,000 of 128 KB for 100 GB.

Also unresolved, none of which uses the new limit: `batched_pileup_bench` WORKLOAD B, `par_pileup_windows`
+2.2%; `depth_cap_bench` WORKLOAD B, `par-windows-500` -4.1%; `io_api_bench` whole file, light,
`io::Reader::read_record()` -3.5%; `one_mbp_bench` 30 x 1 Mbp with an explicit target of 4 MiB + 1,
`par_depth` +2.3%, `pileup` +2.5% and `par_query_fold` +2.9%; `pull_bench` `raw_records()` iterator +2.0%;
`write_bench` raw, level 6, `write_raw_record` +2.7%; and the controls `batched_pileup_bench` WORKLOAD A,
rust-htslib 500 bp -2.2%, `depth_cap_bench` WORKLOAD B `hts-batch-2000` -3.6%, WORKLOAD C `hts-batch-500`
-3.2% and TILED-hts -2.5%, `ergo_bench` 300 x 1 kb, stock `MultithreadedReader` -3.1%, and `write_bench`
record, level 6, stock `write_record` -3.9% and `write_alignment_record` -2.6%. The other benchmarks were run
and did not move.
