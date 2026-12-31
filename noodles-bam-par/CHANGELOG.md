# Changelog

## 0.1.0 - Unreleased

### Added

  * bam-par/docs: the crate docs start with a task table ("I want to ...") and a table of the
    pileup APIs (also on `PileupQuery`), and nearly every public item has a `# Examples` block
    (runnable where no file is needed, `no_run` on `sample.bam` otherwise); getters of a type
    link to the example of the type. The depth examples in the README and the crate docs use
    `RecordFilter::all().exclude_flags(UNMAPPED | SECONDARY | QC_FAIL | DUPLICATE)`, the set of
    `samtools depth`, `samtools mpileup` and `pysam`, not `mapped_primary()` (which also drops
    `SUPPLEMENTARY`). Documented: `PileupColumn::aligned_depth` equals `par_depth` only when
    `max_depth` drops no read and `min_base_quality` is 0 (`par_depth` applies neither);
    `MultiBamReader` takes its contigs from the header of the first reader; the pileup and
    depth APIs return the complete windows after a cancel (not always a prefix);
    `max_depth == 0` keeps one read per start position (it is not `samtools mpileup -d 0`);
    no column past the end of a contig; `par_depth_windows` skips windows without index data;
    results of several regions follow the header's contig order, not the order of the input.

  * bam-par/docs, examples: `BENCHMARKS.md` holds the benchmark tables, each with the output
    files its numbers are copied from: the fast API against stock `noodles-bam`, and the planner
    and pileup changes. Its "Current state" section has every benchmark of the full run on one
    build, with a list of where this crate is not faster, and a table of VCF-style sites on a
    generated 2,000x-12,000x BAM. The older README numbers, which had no output files, are left
    out (the README of `5fe581b32` has them). The crate docs and the README name the fastest way
    for each task: the raw pull loop, one shared pool for many independent BAMs,
    `MultiBamReader::par_pileup_sites`, the allocation-free `RecordRefExt` methods. New examples
    `noodles_api` (`io::IndexedReader` whole file and region, `io::Writer`) and `fast_query`
    (`ParallelReader::query`, `read_record`, `par_records`).

  * bam-par/bench: the benchmark programs moved from the gitignored `tmp/fair_12t_bench` into
    `benchmarks/`, a package with its own workspace like `fuzz/` (rust-htslib, a git dependency
    that needs libclang, stays out of the root lock file and the crate's tests).
    `bench_cycle.sh` builds the two commits and runs every program after a warm-up run, old
    and new in ABBA order; `bench_compare.py` compares one median per
    process run against a per-row noise band from `benchmarks/history.csv`, with the stock and
    htslib rows as paired controls, calls a row moved only after a rerun confirms it, and stops
    on a failed run, NaN, a missing row or a changed result. Each row now samples for at least
    1.5 s. `write_bench` measures `recompress(true)` again (its rows were NaN).
    `scripts/verify_strict.sh` gains `--miri` and `--benches`, and TSan runs with only
    crossbeam-deque's `Buffer` read and write suppressed. Both sides are built in one
    directory, `target/bench_src`, so that code that is the same compiles to the same binary
    (built in two directories, every crate's code was placed differently). Each build also
    links its timed programs in 12 function orders (lld `--shuffle-sections`) and every run uses
    its own, so each side is averaged over code layouts and the noise band includes their
    spread (up to 11% on a row for the same code). The thread count is one setting for the
    whole suite, `BENCH_THREADS` (default 12), recorded in `history.csv` (column `threads`) and
    used to keep the noise bands of different counts apart. An interleaved A/A run at 12 and 8
    threads kept 12: at 8 the rows spread more (median ratio 1.24, 95% interval 1.07-1.46). An
    interrupted round resumes only with the builds and settings it was started with (before, a
    different build, thread count, layout offset, round count or row filter relabelled the
    finished runs). See `BENCHMARKS.md`, How benchmarks are run and compared.

  * bam-par/bench: the comparison takes a round's own noise into account. The noise band of a row
    came mostly from earlier rounds, and rounds 23 to 27 were noisier than those, so 111 of 520
    stock and htslib rows, which run unchanged code, were flagged (now 33) and 105 rows ended
    unresolved (now 27). Each build's untimed warm-up run counts the instructions of every row,
    worker threads included, and `bench_compare.py` shows them next to the times and lists every
    row whose count changed by more than 1%. After a halt, `bench_cycle.sh` starts the interrupted
    program again from its warm-up (before, one program's runs could come from two states of the
    machine).

  * bam-par/bench: the timed benchmark runs no longer run under `perf stat`. Its counter made
    `stream_bench`'s `StreamReader` row on a pipe 44% slower and stock's 15% (the other measured
    rows: within about 7%, one of 4 ms 11% faster), by an amount that depends on the code, and had
    shown a 24% gain as an 18% loss. Instructions are still counted in the untimed warm-up runs.
    A round timed under `perf stat` can't be resumed or pooled with a run without it. See
    `BENCHMARKS.md`, How benchmarks are run and compared.
    `--allow-rows` accepts a section that only the new build has, with its output lines, and the
    printed `rerun` command has the script's path. `bench_cycle.sh self-test` checks the order of
    runs and resuming with fake programs; `verify_strict.sh --benches` runs it. See
    `BENCHMARKS.md`, The round's own noise.

  * bam-par/bench: `bench_cycle.sh` keeps its builds, results and build worktree in `tmp/bench/`
    and `verify_strict.sh` its logs, coverage profiles and temporary files in `tmp/verify/`, not in
    `target/`, which holds only what cargo builds and can be deleted at any time.

  * bam-par/fuzz: `verify_strict.sh --fuzz` builds and runs the fuzz targets in one target dir
    (with `CARGO_TARGET_DIR` set it had fuzzed binaries from 2026-12-09). `fuzz_unindexed_sync`
    builds a valid BAM from the input (records, BGZF block sizes) and checks that unindexed
    `raw_records()` and `par_filter_map_records` give every record, against the spec framing
    of the uncompressed bytes; before, random bytes never passed the first block's CRC32, so it
    had never reached the sync. `fuzz_bgzf_and_record` also streams records through valid BGZF
    blocks.

  * bam-par/fuzz: `fuzz_stream_reader` and `fuzz_indexed_query` also break one BAM record inside
    undamaged blocks (its size, name length, CIGAR count, sequence length, contig number,
    position, a CIGAR operation, or any byte), and `fuzz_indexed_query` also checks
    `ParallelReader::query`, with tasks of 1 byte to 16 KiB. The differences of
    `ParallelReader::query` from `noodles-bam` on such records are documented and pinned
    (`src/tests/malformed_records.rs`); its docs promised the same errors.

  * bam-par/fuzz: `fuzz_indexed_query` also compares `ParallelReader::records`,
    `query_unmapped` and `par_unmapped` with stock on damaged files, and `fuzz_stream_reader`
    `ParallelReader::records` without an index, in chunks of 1 byte to 16 KiB. A changed record
    size can now also swallow whole records after it.

  * bam-par/docs: the errors section says that a record that is too short for its own fields is
    not an error if the reader's filter drops it, or `query_unmapped` passes over it (the docs said
    that it always is), and that a read of the whole file can't tell a cut between two blocks.

  * bam-par/fuzz: three differential targets compare the drop-in readers with stock noodles on
    valid and damaged files built from the input: `fuzz_bgzf_reader` (`bgzf::Reader`: reads,
    `fill_buf`, seeks, positions, error kinds), `fuzz_stream_reader` (`StreamReader` and
    `io::Reader`, whole files) and `fuzz_indexed_query` (`io::IndexedReader` and `io::Reader`
    region queries over a stock BAI, one reader for many regions). `--fuzz` also runs fmt and
    clippy on `fuzz/`, which no check saw before (one target failed clippy). The `bgzf::Reader`
    docs now list both differences from stock that the README lists: bytes without the BGZF
    magic whose size field runs past the end of the file are `InvalidData` here and
    `UnexpectedEof` for stock (found by the new target, pinned by two tests). Also found and now
    documented (README, `IndexedReader::query`) and pinned: on a damaged file,
    `io::IndexedReader::query` reads other byte ranges than stock, so it returns the complete
    region where stock fails on damage behind it, and can fail on damage just before the region
    that stock does not read. A third difference was found later by the same targets, documented
    and pinned: a damaged block that inflates to fewer bytes than its size field says is always
    `InvalidData` here (`gzip -t` rejects it too); stock does not check the length, so it accepts
    the block if the missing bytes happen to equal what its buffer held before.

  * bam-par: `read_record(&mut bam::Record) -> io::Result<usize>` and
    `read_raw_record(&mut RawRecord) -> io::Result<usize>` on `StreamReader`,
    `ParallelBamRecords` (`read_record`), `ParallelRawRecords` (`read_raw_record`) and `Query`
    (`read_raw_record`; `read_record` existed). They return the block size of the record (its
    length without the 4-byte length prefix, as `noodles_bam::io::Reader::read_record`) and 0 at
    the end.
  * bam-par: `pub use rayon;`, `Debug` for every public type (it shows no record data), and
    `#[must_use]` on the builders and the lazy types (`Query`, `PileupQuery`, the pull iterators
    and `ParRecords`).

  * bam-par/query: `ParallelReader::query(&region)?` returns a `Query` with `records()`,
    `raw_records()`, `read_record(&mut record)` and `par_records()`. It returns the records of
    stock `noodles_bam::io::Reader::query`, in the same order, limited by the filter of the
    reader. It takes `&self`, so queries can run at the same time, and it reads in parallel
    ahead of the consumer with bounded memory. A region that is one small task (up to 128 KiB
    compressed) is read on the calling thread, without the pool. `read_record` returns the
    block size and 0 at the end, as in `noodles-bam`. A region of a whole reference sequence
    (no start and no end) also returns the records that have the reference sequence but no
    position, as stock does; `par_query`, `par_fetch_regions` and the other region closures
    still skip them.

  * bam-par/par_records: `ParallelReader::par_records()` and `Query::par_records()` return a
    `ParRecords`, a rayon `ParallelIterator` over `io::Result<bam::Record>` for work that costs
    more than reading a record. It runs on the pool of the reader, `collect` keeps file order,
    and `any`, `find_any`, `try_for_each` and an error stop the reading early. It cannot fail
    up front: an error while planning is the first item. A cancelled token gives `Interrupted`
    items, never a short result without an error.

  * bam-par/records: `ParallelReader::records()` is `bam_records()` without the `?`: an error
    while setting up is the first item. `ParallelReader::query_unmapped()` returns the records
    of stock `query_unmapped` (it starts at the last position of the index and keeps every
    record flagged unmapped, also one that has a position), limited by the filter of the reader.
    `par_unmapped` still returns only the records without a reference sequence.

  * bam-par/reader: the pipeline behind `ParallelRawRecords` takes file chunks or region tasks
    as jobs. A region task, or a chunk, larger than 8 MiB compressed is cut into pieces when it
    is dispatched. A scan that stops is told from a cancelled one by the stream, not by its
    return value, because a region scan also stops at the end of its region. A region job
    sends its records in parts (the first after about 64 KiB of record bytes, then doubling up
    to 1 MiB) while it is the job the consumer waits for, so a query of a few hundred kbp
    returns its first record before the whole front task is inflated; a file chunk still sends
    one message. The order, error, cancellation and panic behaviour is unchanged, and a job's
    parts together hold no more than its one buffer did.

  * bam-par/io: the `io` module has `Reader`, `IndexedReader` and `Writer` with the methods
    of `noodles_bam::io`, plus `parallel()` on the readers of a `File`. They inflate and
    deflate on a thread pool and return the same records. With `use noodles_bam_par as bam;`
    in place of `use noodles_bam as bam;`, `bam::io::Reader::new(file)`,
    `bam::io::indexed_reader::Builder` and `bam::io::Writer::new(sink)` compile and give the
    same results. The crate root now also re-exports `Record`, `RecordRef`, `Index`, `bai`,
    `fs`, `index` and `record` from `noodles_bam`.

  * bam-par/io: `io::Reader::from_bgzf(bgzf::Reader)` makes an `io::Reader` with the threads, pool,
    CRC check and read-ahead of a `bgzf::Builder`. Its region queries stop reading at the end of
    their chunks, as those of `io::Reader::new` do. The README and the docs recommended
    `io::Reader::from` for this, which takes any reader and so can't pass the end on: the same
    300 queries of 1 kb read 556 MiB instead of 188, with 2,662 ms of CPU instead of 599 and 861 ms
    of wall time instead of 311 (`tmp/r6/r22_probe_after.txt`, 12 threads, median of 7 passes); the
    records are the same. `io::Reader::from` is unchanged.

  * bam-par/bgzf: `bgzf::Reader` is a BGZF reader that implements `Read`, `BufRead`, `Seek`
    (inherent `seek`, `seek_by_uncompressed_position` and the `noodles_bgzf` traits). Its
    `virtual_position()` is the same as that of `noodles_bgzf::io::Reader` after every read.
    It works over a plain `Read` such as a pipe, and `Seek` is only needed to seek.
    `bgzf::Builder` sets the thread count or the pool, the CRC check and the read-ahead.
    Read-ahead starts small after opening and after each seek, grows with use, and is dropped
    on seek or drop. A region query tells it the end of each chunk, which is only a hint.
    `IndexedReader::query` plans chunks with the planner of this crate, so a query over a CSI
    built by `noodles-csi` no longer loses reads (stock `query` does).

  * bam-par/io: differences from stock `noodles-bam`.
    A file that ends inside a BGZF block header (1 to 17 bytes) is an `UnexpectedEof` error;
    stock reads it as a clean end. Random bytes are `InvalidData` (stock: `InvalidData` or
    `UnexpectedEof`). After a read error the BGZF reader reports the end of the data until the
    next seek (stock: it may keep returning errors). `seek_with_index` with a `SeekFrom` that
    is not `Start` returns `Unsupported` (stock panics). `io::Writer<W>` is generic over the
    sink `W` (stock: over the BGZF writer); `get_ref`, `get_mut` and `into_inner` return the
    `ParallelWriter<W>`, and `into_inner().finish()` returns the sink. `Writer::finish` of the
    `sam::alignment::io::Write` trait seals the file (stock: no-op). A writer that failed is
    never sealed with an EOF marker on drop.
    `io::writer::Builder::build_from_path` returns a `Writer<File>` without a `BufWriter`.
    The `io` builders have no thread setting: build a `bgzf::Reader` with `bgzf::Builder` and
    use `Reader::from`, or call them inside `ThreadPool::install`. `Reader::query` takes any
    `BinningIndex` (no `'static` bound), so it plans the chunks of that index and does not
    repair a CSI from `noodles-csi`. `parallel()` is Unix only (`Unsupported` elsewhere,
    because reading by position moves the file offset there), and `Unsupported` for an
    `IndexedReader` that holds an index other than a BAI, a CSI or a `noodles_bam::Index`.
    `bgzf::Builder::build_from_reader` returns an `io::Result`.

### Changed

  * bam-par/pileup: **Behaviour change.** `PileupConfig::max_depth` now follows `rust-htslib` and
    `pysam`: `fetch(region)`, then `pileup()` with `set_max_depth`, for each region you pass
    (each site of `par_pileup_sites*`, each sample of a `MultiBamReader`). It used to run
    htslib's admission over the whole contig, so a deep pile that ends before a region could
    still drop reads at the region. Now it runs only over the reads `fetch` returns for the
    region (mapped reads that pass the `RecordFilter` and touch it), in file order, with a
    fresh iterator per fetch. The rule itself is unchanged (the first read at a start is always
    kept, depth may exceed `max_depth`). Results differ from before only where a region's depth
    nears `max_depth`, and where regions or sites only touch (`1-1000` and `1001-2000`, sites
    `100` and `101`): they are separate fetches now. Overlapping or identical ones are still
    merged, so each column is reported once. Without regions each contig is one fetch (same as
    before); unlimited `max_depth`, `par_depth*` and the public planners are unchanged; results
    still do not depend on threads, windows, `PlanConfig` or `IoMode`. Sites never restart, except
    a site longer than an index leaf that is split across tasks (`Progress::pileup_restarts`
    otherwise only counts windows inside a large region, and a restart looks
    back at most to the start of its region). `depth_cap_bench` (benchmark tooling), `chr20_slice.bam`, 12T,
    `max_depth` 8000 on both sides, rust-htslib `fetch` + `pileup` at its best batch size, 2
    rounds, ms: 10k sparse sites `par_pileup_sites` 22.2 / 22.8 -> 12.2 / 11.5 (rust-htslib
    19-20), as 500 bp windows 22.6 / 23.0 -> 11.2 / 11.0; deep sites 41.5 / 41.8 -> 21.8 / 23.0
    (rust-htslib ~88), deep 500 bp windows 81.1 / 82.3 -> 61.7 / 62.9; 50k sites 42.3 / 40.1 ->
    20.9 / 22.7 (rust-htslib ~50), 500 bp windows 44.2 / 43.0 -> 25.0 / 25.0. Site restarts on
    the three site sets 304 / 199 / 446 -> 0.

  * bam-par/plan: `par_pileup_sites` puts only sites of one index leaf (`2^min_shift` bp, 16 kb
    for a BAI) into a task, so a task reads only around its sites and no longer streams the
    file between sites that happen to be close in compressed bytes (the coarse bins' chunks of
    their index queries reach far ahead). `plan_regions` is unchanged. Results are unchanged.
    `batched_pileup_bench`, `chr20_slice.bam`, 12T, 2 rounds: 10k sparse sites 32 -> 12 ms
    (0.57x -> 1.5x rust-htslib), 50k sites 51 -> 21-24 ms (0.95x -> 1.8-2.3x), 19.6k deep
    sites 36-39 -> 20 ms (2.2-2.5x -> 4.3-4.5x); blocks inflated on the 10k sites 7,154 -> 1,633.

  * bam-par/plan: region tasks (`plan_regions`, `par_fetch_regions*`, `par_query*` over
    several regions) take a region shorter than an index leaf (`2^min_shift` bp, 16 kb for a
    BAI) only if it starts in a leaf the task already reaches, or touches or overlaps the task's
    last region, so a task no longer streams the file between distant short regions that look
    close in compressed bytes (the coarse bins' chunks of their index queries reach far ahead).
    Regions of at least a leaf are grouped by bytes only (one task per long region made
    `par_query_to_writer` write more partial blocks and copy fewer). A region longer than a leaf
    is still one task; records and their order are unchanged, only task
    boundaries move. `sites_probe` (`fetch`),
    `chr20_slice.bam`, 12T, 2000 bp batches, 64 KiB gap / 512 KiB target: workload A 218 -> 1999
    tasks, 5,741 -> 1,639 blocks inflated (`par_pileup_windows` on the same regions: 1,641);
    workload B 453 -> 490 tasks, 4,397 -> 3,817 blocks; workload C 345 -> 2,499 tasks, 8,429 ->
    2,868 blocks. `batched_pileup_bench`, `par_fetch_regions` over the same 2000 bp regions, 64 KiB gap, 4
    alternating rounds, `d23c7c19a` -> this change: A 26.4-27.4 -> 10.9-11.2 ms (0.69x -> 1.72x
    rust-htslib), B 20.7-21.3 -> 18.5-19.8 ms, C 38.3-40.4 -> 17.3-18.2 ms; `region_bench`
    (3000 x 5 kb) 75 -> 64 ms; `write_bench` `par_query_to_writer` over 1000 regions of 16-48 kb
    unchanged (178 vs 179 ms pass-through, level 1).

  * bam-par/plan: `MultiBamReader::par_pileup_sites` (and `par_pileup_sites_fold`) puts only
    sites of one index leaf (`2^min_shift` bp of the coarsest index, 16 kb for a BAI) into a
    task, like `ParallelReader::par_pileup_sites`, so a task no longer streams every block
    between sites that look close in compressed bytes (the coarse bins' chunks of their index
    queries reach far ahead). This also holds for the pieces of a long site that the planner
    splits. Results are unchanged. `sites_probe` (`multi`), 2 readers of `chr20_slice.bam`, 12T,
    1-bp sites: blocks inflated A 11,486 -> 4,252, B 8,794 -> 7,634, C 16,860 -> 6,864 (two
    single-reader runs: 2 x 1,633, 2 x 3,817 and 2 x 2,866); time A 54 -> 29-30 ms, B 41 -> 36
    ms, C 75 -> 43 ms (one run before, two after; one single-reader run takes 11.7, 21.5 and
    23 ms).

  * bam-par/pileup: `MultiBamReader::par_pileup_sites` runs its tasks in the single reader's
    order (heavy tasks first, the rest in file order, four at a time), so neighbouring sites
    share a worker and its block cache instead of each inflating the blocks they share. Results
    are unchanged. Two BAMs now inflate what two single runs do (A 4,252 -> 3,264 blocks, 28 ->
    21 ms); numbers in `BENCHMARKS.md`.

  * bam-par/perf: the record decoder behind `records()`, `bam_records()`, `read_record` /
    `next_into`, the `query(..)` record loops, `StreamReader` and `par_records()` runs stock
    `read_record` over the record's bytes in place, instead of first copying them into a buffer of
    its own: each record is copied once, not twice. Validation and errors are unchanged. With light
    work the whole-file `ParallelReader::records()` takes 305.7-321.0 ms instead of
    326.6-439.9 ms and `query(..).records()` on 10 x 5 Mbp 197.5-208.0 instead of 219.6-249.7 ms
    (`fast_api_bench`, 12T); numbers in `BENCHMARKS.md`. The decoder now holds a raw pointer to
    the caller's slice during one decode (two `unsafe` items, checked with ASan and Miri).

  * bam-par/perf: `bgzf::Reader`, behind `io::Reader` and `io::IndexedReader`, inflates each
    batch of blocks on one pool thread, as stock's `MultithreadedReader` does. Before, every batch
    was split again across the pool, which woke most of it for each batch. Results are unchanged.
    With light work on 12 threads, the whole-file `io::Reader` `read_record()` takes 222.5-224.9 ms
    instead of 271.4-274.0 ms (`io_api_bench`), and `io::IndexedReader` `query().records()` on
    1 x 64 Mbp 480.6-494.3 ms instead of 605.6-627.2 ms (`fast_api_bench`). The process's system
    time over 7 passes fell from 5.44 to 1.53 s. Numbers in `BENCHMARKS.md`.

  * bam-par/perf: `StreamReader` keeps `2 x pool threads` batches of 4 blocks in flight by default
    (at most 256 batches; before, 3 batches of `max(4 x threads, 16)` blocks) and inflates each
    batch on one pool thread when at least as many batches as pool threads are in flight, as
    `bgzf::Reader` does; with fewer it still splits a batch across the pool. Before, every batch
    woke most of the pool. Records, order and errors are unchanged. On 12 threads a file takes
    148.1-156.4 ms instead of 280.6-292.7 ms and a pipe 263.0-268.7 instead of 380.9-389.2 ms
    (`stream_bench`), now faster than stock's `MultithreadedReader` on both; peak RSS fell from
    37 to 17 MiB. Numbers in `BENCHMARKS.md`.

  * bam-par/perf: the whole-file pull iterators (`records()`, `raw_records()`, `bam_records()`,
    `par_records()`) plan the file with the index and split every oversized index chunk at
    record starts; the planner now syncs the cut guesses of all those chunks in one parallel pass
    instead of one pass per chunk. The plan, records, order and errors are unchanged. On
    `chr20_slice.bam` this removes 32 pool round trips (about 10 ms) before each iterator's first
    record: the calling thread of `records()` blocks 111-123 times in 7 passes instead of
    348-388, and `pull_bench` `raw_records().next_into` takes 152.8-158.9 ms instead of
    157.1-162.9 ms. Numbers in `BENCHMARKS.md`.

  * bam-par/perf: record sync (finding record starts in unindexed BAMs and in oversized chunks)
    keeps a candidate start that waits for more data together with how far its record chain has been
    checked, and resumes the check there when the next BGZF block arrives. Before, the whole chain
    was checked again after every block, so with long reads every complete record was checked once
    per block of the next one. Cuts, plans, records and errors are unchanged. On `longread_bench`
    (300 kbp reads, unindexed), with the block-search fix below (Fixed), planning takes 176.8-185.8
    ms instead of 187.1-194.5 ms and `raw_records().next_into` 289.5-298.4 instead of 300.3-313.7
    ms. Numbers in `BENCHMARKS.md`.

  * bam-par/perf: record sync tries a byte offset as a record start only if the fourth byte of its
    `block_size` is 0 or 1 (a `block_size` of at most 16 MiB, the limit the chain check already
    used), found with `memchr2`, instead of calling the chain check at every offset; and the
    quality-score check of a candidate record compares the maximum of each 4 KiB chunk, a vectorized
    loop, instead of one byte at a time. Cuts, plans, records and errors are unchanged. On
    `longread_bench` (300 kbp reads, unindexed) planning takes 100.8-107.3 ms instead of 174.7-181.1
    ms, `raw_records().next_into` 215.6-223.6 instead of 288.7-298.6 ms, and `par_fold_records`
    105.8-109.6 instead of 112.5-114.5 ms. Numbers in `BENCHMARKS.md`.

  * bam-par/perf: without an index, `raw_records()`, `records()`, `bam_records()`, `par_records()`
    and `query_unmapped()` no longer search for every chunk start before the first record. Each job
    searches for its own first record and reads on from the blocks that the search inflated, which
    were inflated twice before; where two chunks meet, the job that comes second reads what is
    missing in between. Records and order are unchanged. On `longread_bench` `raw_records().next_into`
    takes 145.3-153.7 instead of 203.5-221.3 ms with reads of 280-300 kb and 101.7-114.0 instead of
    121.5-141.8 ms with reads of 10-30 kb, and the first record comes after 3.8-4.1 instead of
    98.8-107.8 ms. Creating the iterator reads nothing, so a source that fails is reported in file
    order, after the records before the bad place (before, the call could fail without any record).
    The peak memory of `raw_records()` is up to 11 MB higher at 12 threads. Numbers in `BENCHMARKS.md`.

  * bam-par/perf: without an index, the jobs of `raw_records()`, `records()`, `bam_records()` and
    `query_unmapped()` follow the size of the records, not the length of the file: 512 KiB compressed
    at first, then what 64 records take, 4 MiB at most (or `PlanConfig::target_chunk_bytes`, if that
    is less). Before, they grew with the file to 8 MiB, so a file of several GB was read slowly and
    with much memory: at the start of a 5 GB file of short reads (`longread_bench`)
    `raw_records().next_into` takes 831.6-874.6 instead of 1957.5-2054.3 ms and 71 instead of 701 MB,
    and the first record comes after 3.6-3.9 instead of 94.2-97.4 ms. With reads of 280-300 kb a small
    file takes 130.3-134.4 instead of 169.7-183.2 ms, but 166-183 instead of 71 MB with 12 threads.
    `par_records()` without an index splits a file of up to 2 GiB in 8 jobs per thread, of 512 KiB to
    4 MiB, and takes 110.4-116.4 instead of 153.4-165.2 ms with these reads. Records, order and errors
    are unchanged. Numbers in `BENCHMARKS.md`.

  * bam-par/bench: `longread_bench` also runs on short reads (`short` in `bench_cycle.sh`), and a new
    section reads the start of a file of at least 5 GB, which repeats the records of the input without
    needing space for them. No benchmark had read a file larger than 509 MB.

  * bam-par/perf: without an index, the chunks of `par_chunks_ordered` and `par_filter_to_writer` no
    longer grow with the file. They were a 512th of it above 2 GiB; now the length of the file makes
    them 8 MiB at most (files over 512 GiB: a 65,536th). The memory of these calls grew with them: on
    a file of 100 GB `par_filter_to_writer` needs 221-256 MB instead of 2.3-2.4 GB with 12 threads, and
    takes 21-28% less time. `par_chunks_ordered` with 280-300 kb reads takes 2% longer on 5 GB and 7%
    longer on 100 GB, because it searches for more chunk starts. On a large file the closures of
    `par_chunks_ordered` are called more often, with smaller chunks. The calls that return one result
    per chunk still use at most 512. `PlanConfig::target_chunk_bytes` documents both limits. Numbers in
    `BENCHMARKS.md`.

  * bam-par/bench: `longread_bench` reads the whole file of 5 GB with `par_chunks_ordered` and
    `par_filter_to_writer`.

  * bam-par/perf: `ParallelWriter` keeps `max(8 x pool threads, 64)` blocks in flight as batches
    of 4 blocks by default (`batch_blocks`; before, 4 batches of `max(2 x threads, 16)` blocks,
    the same number of blocks) and compresses each batch on one pool thread when at least as many
    batches as pool threads can be in flight, as stock's `MultithreadedWriter` and htslib compress
    each block on one thread; with a large explicit `batch_blocks` (fewer batches than threads) a
    batch is still split across the pool. Before, every batch woke most of the pool. Block
    boundaries, output bytes and errors are unchanged. On 12 threads `write_raw_record` takes
    687.3-715.5 ms at level 1 instead of 920.3-981.0 ms (stock 692.9-757.3 ms) and
    1437.2-1478.1 instead of 1779.7-1806.6 ms at level 6, read + write at level 1 774.2-800.1
    instead of 1379.3-1452.4 ms (`write_bench`); the process's system time over 5 passes fell
    from 9.35-10.17 to 3.39-3.84 s. Numbers in `BENCHMARKS.md`.

  * bam-par/perf: `bgzf::Reader`, and so `io::Reader` and `io::IndexedReader`, keeps about
    256 KiB of compressed data in flight per pool thread by default, as stock
    `MultithreadedReader` does: `threads / 2` batches of up to 512 KiB, at least 2 and at most
    256 (`read_ahead_batches`; before, `threads + 2` batches, at most 16, about 7 MiB at 12
    threads). Region queries start at the same depth. `bgzf::Reader::new`, which the `io`
    readers use, follows the same default. Bytes, virtual positions and errors are unchanged.
    The calling thread now reads most of the inflated data from L3 instead of DRAM. On 12
    threads with light work, a whole-file `read_record()` loop takes 192.7-199.0 ms instead of
    226.7-250.6 ms (stock 172.6-182.5 ms), `records()` 283.5-302.0 instead of 323.4-341.6 ms,
    and a 1 x 64 Mbp `io::IndexedReader` query 475.9-506.0 instead of 495.5-536.2 ms; peak RSS
    of the `read_record()` loop fell from 109-115 to 62-67 MB. Numbers in `BENCHMARKS.md`.

  * bam-par/docs: the comparisons with stock `noodles` in the README ("How fast") and
    `BENCHMARKS.md` use upstream after the merge `2a8298d79`, whose rewritten `MultithreadedReader`
    is about twice as fast on a whole file. Stock is now faster for one loop over the whole file
    on the caller's thread and for writing alone; this crate stays
    faster with work on the workers, on region queries and in pileup. The README's writing row,
    which was already out of date before the merge, is replaced; numbers in `BENCHMARKS.md`.

  * bam-par/pileup: with a depth cap, the admission of each site or region keeps the ends of the
    reads that start at or before its first base in a plain vector instead of a heap, since none
    of them can expire there. Results are unchanged. On about 8,000x deep sites, 8,120 dense
    sites with `max_depth` 8000 take 345-376 ms instead of 384-401 ms (`par_pileup_sites`, 12T);
    numbers in `BENCHMARKS.md`.

  * bam-par/docs: the README and the crate docs of `lib.rs` are rewritten and shortened. They
    start with the noodles API (`use noodles_bam_par as bam;`), then the fast API with one table
    of which method to use and in which order each method returns its results (the `_fold`
    methods: `par_fold_records` one value per chunk in file order, `par_query_fold` and
    `par_fetch_regions` one per task in genomic order, `par_fetch_regions_fold` and
    `par_pileup_sites_fold` one per worker thread in no fixed order), then other tasks (filter to
    BAM, `stdin`, many regions, depth, pileup, tumor/normal), "Coming from noodles-bam" (the
    differences from stock `noodles-bam`, `ParallelReader::records()` always starting at the
    first record, `par_unmapped` against `query_unmapped`, and the deprecated names with their
    new names), "Errors and cancellation" and a list of the advanced APIs. `bam_par_count` uses
    `ParallelReader::open`.

  * bam-par/reader: a BAM without an index opens (`open`, `from_path`, `builder(..).build()`, a
    file and a custom `ReadAt` source). Every call that needs an index (regions, windows,
    pileups, `query`, `query_unmapped`, `par_unmapped*`, `par_query_to_writer`, ...) returns
    `NotFound` with a message that says to run `samtools index` or to pass the index with
    `.index(..)`. `par_query_to_writer` with no regions now also checks for the index first. A
    damaged or unreadable index is still an error, `MultiBamReader` still requires indexes, and
    `ignore_index` is unchanged. `allow_unindexed`, `from_path_unindexed` and
    `from_source_unindexed` still work and are no longer needed.
  * bam-par/stream_reader: a cancelled `StreamReader` is an error, not an early end. `read_record`,
    `read_raw_record` and every `for_each_*` return `Interrupted` for as long as the token is
    cancelled; the iterators yield it once and then end. Nothing is lost or repeated after
    `CancelToken::reset`, also when the cancel came between a deferred error and its records,
    with a record pending across two batches, or before the first record. A cancel after the
    last record was delivered is a clean end. Before, these calls returned `Ok(false)`,
    `Ok(())` or `None`, which cannot be told from the end of the stream.
  * bam-par: the module `aux` lives in `src/aux_tags.rs` (`aux.rs` is a reserved name on
    Windows); the path `noodles_bam_par::aux` is unchanged.

  * bam-par/planner: with the default `target_chunk_bytes` and more than one thread, a region
    that is split (one region, a few large ones, or the windows of `par_windows*`,
    `par_depth*` and the pileup APIs, also in `MultiBamReader`) now uses the chunk target
    `4 MiB.min((compressed bytes of the region / (2 x threads)).max(256 KiB))` for splitting
    and for merging, instead of always splitting at 4 MiB. A 1 Mbp query on 12 threads is no
    longer cut into one or two tasks. Input of at least `2 x threads x 4 MiB` keeps the old
    plan, as do an explicit target, one thread, regions inside one index leaf, and the free
    functions `plan_regions`, `plan_windows` and `plan_regions_for_sites` (they have no thread
    count). `ParallelReader::plan_*` show the new plan. Records, order, depth and pileup columns
    are unchanged; only the number of per-task and per-window parts returned by `par_*` calls
    (`par_query_fold`, `par_windows`, `par_depth_windows`, `pileup(..).windows`, ...) can grow.
    `MultiBamReader` also stops adapting its site-task target for a single thread.

  * bam-par/pileup: `PileupConfig::min_base_quality` treats a missing quality (`0xFF`, a
    record without `QUAL`) as passing every threshold, like `record.qual()[qpos] >= min`
    with `rust-htslib` (neither `htslib` nor `noodles` filter by base quality). Before, such
    bases were dropped as soon as `min_base_quality > 0`. Deletions and ref-skips have no
    query base and stay unfiltered.

  * bam-par/multi: `MultiBamReader::new` returns `InvalidInput` (naming the contig, both
    lengths and the two reader indices) when a contig present in several headers has
    different lengths. Different contig orders and contigs missing from some samples stay
    allowed.

  * bam-par/planner: a region (or site) that starts beyond the end of its contig selects
    nothing, as with stock `noodles-bam` `query` and `htslib` `fetch`, instead of failing
    the whole call with `InvalidInput`. It is skipped by `plan_regions`, `plan_sites`,
    `plan_windows`, `par_fetch_regions*`, `par_query*`, `par_windows*`, `par_pileup_*`,
    `par_depth_windows`, `par_query_to_writer` and the `MultiBamReader` equivalents (the
    other regions are processed; `TargetRegion::original_index` still indexes the input
    slice); `par_depth` returns an empty `Vec`. An end past the contig is clamped as
    before. An unknown contig name and a reversed interval (start > end, also beyond the
    contig) stay `InvalidInput`.

  * bam-par/pileup: zero-length CIGAR ops behave exactly like htslib's `resolve_cigar2`
    (verified on 783 CIGARs against real htslib). A zero-length `M`/`=`/`X`/`D`/`N` is an op
    of its own and takes the first column of what follows, reporting its own type there
    (`5M0D5M`: the sixth column is a deletion, `5M0N5M`: a ref-skip; `0D5M`: the first
    column is a deletion); zero-length `I`, `S`, `H`, `P` and `0M` between aligned ops change
    nothing. A zero-length `I`/`D` is never an indel (`Indel::Insertion(0)` /
    `Indel::Deletion(0)` are gone: `5M0D`, `5M0I` and `5M0D5M` report no indel at the fifth
    column). `par_depth` / `par_depth_windows` follow the same columns (a zero-length `D`/`N` removes the
    column it takes over, as `samtools depth` does). Reads without a zero-length op take the
    unchanged fast path.

  * bam-par/sync: the unindexed record-start check accepts any stored CIGAR when a `CG:B,I` /
    `CG:B,i` tag replaces it (the `bam_tag2cigar` rule: first op `l_seq S`, placed record, tag
    with at least `n_cigar_op` elements; before, only `[l_seq S, mN]`), and zero-length ops
    (including the `0S mN` placeholder of an empty `SEQ`). Planning of such files splits
    where it used to find no plausible record start; the records read are the same.

  * bam-par/writer: `ParallelWriter` is a pipeline. Full batches of staged blocks are now
    owned pool jobs (at most four in flight, buffers recycled) instead of a synchronous
    `par_iter` followed by the sink writes: the caller keeps encoding and staging while
    earlier batches deflate, and writes finished batches to the sink in order (only the
    caller touches the sink, so `W` needs no new bounds and the writer stays `Send`/`Sync`
    exactly when `W` is). The bytes written are identical to before for the same input and
    configuration. A sink error, a compression error or a panic in a batch job latches the
    writer as before (no EOF marker, later calls fail, nothing is written after the
    failure; a job panic is re-raised on the caller), but may now surface on a later call or
    on `flush` / `try_finish` / `finish`, and `bytes_written()` / `get_ref()` only reflect
    batches already handed to the sink. `flush`, `try_finish`, `finish` and
    `write_compressed_bytes` wait for every batch in flight first; `Drop` drains them and
    seals the output as before. Compression errors now latch the writer too. One
    `libdeflate` compressor is cached per worker thread and level (instead of one per Rayon
    split), and block frames are compressed into reused full-length buffers without a
    per-block zero fill. 12 threads vs 12 threads (6.3 M records, preloaded):
    `write_raw_record` ~2990 -> ~2050 ms at level 6 and ~1990 -> ~1290 ms at level 1.
    `write_record` / `write_alignment_record` reuse one encoder buffer instead of growing a
    new one per record: 300 k records ~240 -> ~120 ms at level 6, ~200 -> ~100 ms at level 1.

  * bam-par/subset: `par_filter_to_writer` and `par_query_to_writer` copy input BGZF blocks
    verbatim when the whole payload of a block is output contiguously and in order (every
    record with bytes in the block kept and belonging to the task; records may straddle
    block edges, and a run of kept records covering several blocks copies the fully covered
    ones). Every block is still inflated and CRC-checked; only the deflate is skipped, and
    only for input blocks of 16 KiB..=65,280 bytes read with CRC verification on. Copied
    blocks keep the input's compression level and block size; each end of a copied run adds
    one short block, so the block count can rise slightly. Blocks of an input that was
    written with other levels or tiny blocks behave as before (recompressed). Empty blocks
    and EOF markers are never copied; the output still ends in exactly one EOF marker.
    New `ParallelWriterBuilder::recompress(bool)` (default `false`: pass-through on) restores
    the old behaviour, which recompresses everything at the writer's level; new
    `ParallelWriter::copied_blocks()` reports the number of copied blocks. Kept counts,
    `Interrupted` on cancel, writer failure on error or panic, and record order are
    unchanged. Whole-contig / keep-all subsetting of the 298 MiB test BAM at level 6:
    ~1780 / ~1860 ms -> ~640 ms each (about 1000 ms/1060 ms at level 1 -> ~625 ms), output
    size unchanged to +0.1 %.

  * bam-par/pileup: `PileupConfig::max_depth` now reproduces htslib's `bam_plp`
    `maxcnt` read admission **exactly** in every pileup: single-BAM window mode
    (`pileup()`, `pileup_regions()`, `par_pileup*`, `par_pileup_windows`,
    `par_pileup_windows_fold`), single-BAM site mode (`par_pileup_sites`,
    `par_pileup_sites_fold`) and `MultiBamReader` (`par_pileup`,
    `par_pileup_windows[_fold]`, `par_pileup_sites[_fold]`), where every sample (BAM)
    follows htslib on its own over the reads its reader's `RecordFilter` accepts.
    A column equals what an htslib pileup iterator yields (over the fetched region, see
    "Changed"): reads are admitted in file order (after the `RecordFilter`); the first read at each start
    is always kept; a later read at the same start `P` is dropped iff at least
    `max_depth` kept reads have an exclusive end `>= P` (kept reads that still cover `P`,
    and kept reads whose last base is the one just before `P`: htslib only removes reads
    ending before `P - 1` when it emits a column).
    Consequences: column depth **may exceed `max_depth`**; `max_depth == 0` keeps only
    the first read per start (none at `tid 0 / pos 0`, like htslib); `max_depth >=
    i32::MAX` (incl. `usize::MAX`) is unlimited; reads with the `UNMAPPED` flag are
    skipped before admission (previously placed-unmapped reads could enter the pileup);
    zero-reference-span reads never appear in a column. The old behaviour (at most
    `max_depth` active reads per column) is gone from all paths.
    Results do not depend on window or task boundaries, `PlanConfig`
    (`target_chunk_bytes`, `max_targets_per_task`, ...), thread count or `IoMode`: when
    the index stream of a window cannot decide a read's admission (reads that
    start before the window's index leaf, or deep piles whose admission depends on
    earlier reads), the window is transparently re-read from further back (4x longer
    look-back per attempt, ending at the start of its region), emitting each column
    exactly once. New `Progress::pileup_restarts()` and
    `Progress::pileup_restart_comp_bytes()` expose how often and how much. In a
    `MultiBamReader` only the affected sample is re-read (its own index, with its own leaf
    size, decides the look-back); the other samples keep their streams, and the counters
    are those of the reader whose stream was re-read. Multi-BAM samples may have different
    headers (the same contig can have different tids), indexes (BAI / CSI of any
    `min_shift`) and filters.
    Cross-checked against real htslib 1.25 (`bam_plp_auto` over whole contigs, restricted to
    the requested columns; before the per-region rule of "Changed") on synthetic adversarial BAMs (BAI, CSI `min_shift` 14 and 12) and
    a real 298 MiB BAM: 0 mismatches (CSIs built by `noodles-csi` lose long reads in
    htslib too, see `TODO.md`).

  * bam-par/planner: the pileup APIs (`par_pileup_windows*` and everything built on
    them, also `MultiBamReader`) place internal byte-balanced window boundaries at
    `index leaf start + 1024` bp instead of exactly on a leaf start (`MultiBamReader`: the
    leaf of the reader with the largest index `min_shift`, leaves nest), so reads shorter
    than 1 kb that start in the previous leaf never force a restart. The snapped
    `emit_interval` / `fetch_interval` are visible in the `&WindowTask` passed to
    `par_pileup_windows` callbacks; user region starts and `max_window_bp` cuts are not
    moved. `par_pileup_sites*` (and `MultiBamReader::par_pileup_sites*`) does the same for
    the internal byte-balanced splits of sites that span several index leaves.
    `plan_windows`, `ParallelReader::plan_windows`, `par_windows*`, `par_depth_windows`,
    `MultiBamReader::plan_windows_in_order`, `plan_regions_for_sites`,
    `ParallelReader::plan_sites` and `RegionTask` are unchanged.

  * bam-par/reader: `raw_records()` / `bam_records()` are now a pipeline. One owned
    chunk job per pool thread stays in flight (instead of a per-batch barrier), records
    are served straight from each chunk's own buffer (no second copy) and buffers are
    recycled. Memory is bounded by about `max(threads, 2)` chunk buffers. Error, cancel
    and prefix semantics are unchanged; dropping the iterator never blocks.

  * bam-par: `bam::Record` decoding (`bam_records()`, `StreamReader::records()`,
    `next_bam_record`, `RawRecord::to_bam_record`) reuses one persistent decoder and
    allocates nothing per record once the destination has grown; the owning iterators
    do one exact-size allocation per record.

  * bam-par/sync: unindexed planning finds record boundaries in long-read BAMs (records
    of hundreds of KiB): record starts are searched in following blocks (up to 4 MiB of
    compressed data per guess) and a chain of >= 2 fully validated records covering
    >= 256 KiB is accepted (the 4-record chain still applies to short reads).

  * bam-par/reader: `raw_records()` / `bam_records()` memory no longer grows with the file
    size. Planned chunks above ~8 MiB compressed (oversized index chunks are planned in at most
    512 pieces) are split lazily into pieces of that size, each cut synchronized to a record
    start when the piece is dispatched; without an index no chunk is larger than that.

  * bam-par/progress: `Progress::snapshot()` documents that its fields are read
    independently; `CancelToken` documents that it must not be reset during a call, and
    the unordered `par_*` APIs that they may return `Ok` with an incomplete result on
    cancellation. `ParallelReaderBuilder::thread_pool` documents the cross-pool blocking
    caveat.

  * bam-par/block_stream: the per-thread buffer pool keeps at most 4 idle streams
    (was 32) and releases spill buffers larger than 1 MiB.

  * bam-par/bgzf: `bgzf::Reader` keeps up to 4 MiB of the blocks of the latest region query, and
    the next query uses those that it needs again, instead of reading and inflating them once more.
    Queries of nearby regions, such as the targets of a panel, mostly read the same blocks. 300
    regions of 200 bp, one every 2 kb, take 76% less time with `io::Reader` (`Reader::new` and
    `Reader::from_bgzf`) and 61% less with `io::IndexedReader`; `io::Reader` also takes 7-11% less
    on random regions of 1 kb and 100 kb (`BENCHMARKS.md`, Queries of nearby regions use blocks
    again). Only ranges of up to 64 KiB of compressed data per read-ahead batch are kept.
    `Reader::get_mut` drops the kept blocks at the next seek.

  * bam-par: built on the crates of noodles 0.122.0 (`noodles-bam` 0.101.0, `noodles-bgzf`
    0.55.0). A file that ends inside its BAM header is now `UnexpectedEof` in every reader, as in
    `noodles-bam` 0.101.0, whose code reads the header; before, a cut inside a header line was
    usually `InvalidData`. A test pins it for a cut at every byte of a header.
    No benchmark shows a confirmed effect of the merge (`BENCHMARKS.md`, Merge of noodles 0.122.0).
    `scripts/verify_strict.sh` first checks that `benchmarks/Cargo.lock` is up to date: a merge of
    an upstream release leaves it behind, and then the benchmarks don't build (`TESTING.md`, Run
    the checks).

  * bam-par/stream: `StreamReader` reads its source in pieces of 64 KiB instead of two small reads
    per BGZF block, so the source needs no `BufReader` of its own. With 12 threads a file takes
    16-18% less time and a pipe 24% less; with 4 threads a pipe takes 13% less and a file the same
    (`BENCHMARKS.md`, Round 30's streaming rows, timed without `perf stat`, and `StreamReader`
    reads its source in pieces of 64 KiB). `StreamReader::into_inner` documents that the source is
    at an unspecified position once records were read; it can now be up to 64 KiB further along.

  * bam-par/bgzf: `bgzf::Reader` reads its source straight into the batches that are inflated, in
    pieces of up to 512 KiB, instead of copying every block out of a 64 KiB buffer. With 12 threads
    `io::Reader::read_record()` over a whole file takes 4% less time (`BENCHMARKS.md`,
    `bgzf::Reader` reads straight into its batches). A source of your own gets larger buffers to
    fill than before.

### Deprecated

  * bam-par: `ParallelReader::bam_records` (use `records`), `ParallelBamRecords::next_into`
    (use `read_record`), `ParallelRawRecords::next_into` (use `read_raw_record`),
    `StreamReader::next_bam_record` (use `read_record`) and `StreamReader::next_raw_record_into`
    (use `read_raw_record`). They forward to the new names, and return `bool` as before.

### Fixed

  * bam-par/reader: `ParallelReader::query_unmapped` and `par_unmapped*` returned no reads and no
    error for a file that was cut before the position where its index has the unmapped reads. They
    now fail with `UnexpectedEof`, as the region calls do. A file that has no unmapped reads and
    no BGZF end marker still gives an empty result.

  * bam-par: reads could be lost without an error in the calls that read the whole file or the
    unmapped reads in chunks (`records`, `raw_records`, `par_records`, `par_for_each_record`,
    `par_fold_records`, `par_chunks_ordered`, `par_filter_to_writer`, `par_unmapped*`, ...). If the
    size field of a record was too large, its chunk read past the start of the next chunk and
    still counted as complete. A valid file with whole BAM records in an array of a read could
    give made-up reads the same way, if the search for a chunk start (without an index, or in a
    long part of the file that the index does not divide) ended inside the array. Both are now
    `InvalidData`, after the records before it. The check is done once per chunk.
    No confirmed effect on speed (`BENCHMARKS.md`, A chunk of a whole-file read must end where the
    next one starts).

  * bam-par: a region call lost reads without an error if a record in the middle of the region had
    a contig number that is not in the header. The scan took it for the first record after the
    region and ended there. `ParallelReader::query`, `par_fetch_regions*`, the window, depth and
    pileup calls, `par_query_to_writer` and `MultiBamReader` were affected; only a broken file
    has such a record. It is now `InvalidData`, as in htslib, after the records before it.
    `noodles-bam`, and so `io::Reader` and `io::IndexedReader`, leaves the record out and goes on.
    No confirmed effect on speed (`BENCHMARKS.md`, Region scans fail at a contig number that is not in
    the header).

  * bam-par/bgzf: a region query that starts in the block that `bgzf::Reader` has loaded, as
    queries of sorted, nearby regions often do, kept the read-ahead limit of the query before, or
    none, and read past its own chunks. The records were right; only work was wasted. It
    affected `io::IndexedReader` and the `io::Reader` of `Reader::new` and `Reader::from_bgzf`.
    `seek` now takes the end of the new chunk also when it does not have to load a block:
    `io::IndexedReader` takes 7-8% less time on 300 sorted regions of 200 bp, one every 2 kb, and
    `io::Reader` about the same (`BENCHMARKS.md`, A query that starts in the loaded block stops at
    its own end). `io_api_bench` has these regions as a new section.

  * bam-par/plan: record sync could miss the BGZF block a cut guess lands before. It accepted a
    candidate block only if the whole block after it was inside the 128 KiB window read from the
    guess, so a guess far enough before a block start that the two blocks did not fit, and nearly
    every guess in a file of full 64 KiB blocks (compression level 0), found no block and the cut
    was dropped: the planner made fewer, larger chunks (on generated long-read files 32 of 297
    guesses at the default level and 146 of 149 at level 0). Records were not lost. Now only the
    header of the next block has to be in the window, and the window also holds that header after a
    block of the largest size.

  * bam-par/depth: `par_depth` with a token already cancelled before the call returned an empty
    `Vec` and did not check the region. Its docs promise one value per base of the region, zero
    for windows a cancel stops, which a cancel during the run already gave. Now it checks the
    region first (an unknown contig is `InvalidInput`) and returns one zero per base.
  * bam-par/plan: `ParallelReader::plan_windows` listed windows without index data when the
    reader's `PileupConfig::skip_empty` was `false`, although `par_windows`, whose plan it
    documents, never runs them. It now plans as `par_windows` does. `plan_sites` still follows
    the reader's `PileupConfig`, as `par_pileup_sites` does with that config; its docs say so.

  * bam-par/reader: a cancel that arrived while a pull iterator (`ParallelRawRecords`,
    `ParallelBamRecords`, `Query::records`, `records()`, `query_unmapped()`) was about to
    dispatch its first jobs ended the iteration as a clean end: the pull returned `None`, with
    no record and no error, instead of `Interrupted`, so a cancelled run looked like an empty
    or complete one. The iterator checked the token, then dispatched, and the dispatch checks
    the token again; a cancel in between left nothing in flight, which the iterator took for
    "no more jobs". Now it is `Interrupted` (once, then `None`) whenever jobs are left. The
    defect has been there since the pipelined pull iterators (commit `1466c3d65`); it needs a cancel inside a window of a few nanoseconds, so it was never seen
    in practice.

  * bam-par/stream_reader: a cancel after the last record of a `StreamReader` no longer
    hides a damaged end of the stream. The reader ended cleanly (`Ok(0)` / `Ok(())`), also after
    `CancelToken::reset`, when the only batches left in flight were empty blocks (the BGZF EOF
    block) that had not been inflated and CRC32-checked yet, so a bad CRC32 or ISIZE of the EOF
    block was never reported. Now the empty batches in flight are waited for and checked before
    the clean end is reported, and a failure is returned once as the error of that call (as any
    stream error; then the reader is finished). A cancel after the last record of an intact
    stream is still a clean end. Introduced with the visible cancellation (`e1dedbb8a`).

  * bam-par/block_stream: a read of the source that failed (or panicked) while the compressed
    window of a stream was being refilled left the thread-local stream buffers claiming a
    window they no longer held. The next read of the same file on that thread (a retry after a
    transient I/O error, or the next query after a panic in a `ReadAt`) could take shifted bytes
    for the first block and fail with a bogus `InvalidData` error such as "BGZF ISIZE ...
    exceeds 64 KiB limit". The window is now marked empty before it is overwritten.

  * bam-par/planner: regions, windows, `par_depth` and the pileup APIs no longer lose reads
    over a CSI built by `noodles-csi`. That crate stores, per bin, the first record of the
    bin's own subtree, not the first record that overlaps the bin's first window. A read that
    starts in an earlier leaf and sits in a higher bin was before that offset and was cut off at
    every window or region start inside the leaf it reaches into. Now the offsets of a CSI are
    used only when a leaf near the query, or one of the first leaf bins of the contig, shows
    spec-style (htslib) offsets; else the chunks of the ancestor bins are read from their
    start, which makes tiny queries over a noodles-built CSI about 1.6x slower. BAI and
    htslib-built CSI plans and chunks are unchanged. Tiles of a CSI also no
    longer span from an early chunk of a high bin when they are ordered and merged.

  * bam-par/pileup: a cancelled pileup no longer emits columns built from the reads read
    before the cancellation. After a `CancelToken` fired, the end-of-stream flush of window
    mode, site mode and `MultiBamReader` (and a window of `par_depth_windows` / `par_depth`)
    used the partial read set, so the last columns of the running tasks were too shallow (or
    raw depth-difference markers). Now no column is emitted after the stream stopped; the
    columns delivered before are exact. The unordered `par_*` APIs still return `Ok` with an
    incomplete result, but a window or task cut short is no longer returned partly filled
    (`par_pileup_windows`, `par_pileup_sites`, `par_depth_windows` and the multi-BAM ones drop
    it; `par_depth` zeroes it; the `_fold` variants keep the columns folded before the cut).
    Cancellation is read from the stream (not the token), so a cancel followed by a `reset`
    is still seen, and an early stop requested by the engine is not mistaken for it.

  * bam-par/writer: a panic in the `predicate` of `par_filter_to_writer` /
    `par_query_to_writer` no longer leaves a truncated BAM that looks complete. The writer
    is marked failed on unwind (a caller that caught the panic gets an error from
    `try_finish` and no EOF marker), and `ParallelWriter::drop` never appends the EOF
    marker while the thread is panicking.

  * bam-par/ordered, progress: a `CancelToken` that is reset while an ordered call runs
    (`par_chunks_ordered`, `par_fetch_regions_ordered`, `par_windows_ordered`, the writer
    APIs, `MultiBamReader::par_windows_ordered`) no longer hangs the caller waiting for a
    skipped task, and a chunk cut short by the cancellation is never delivered as complete.
    The executor latches the first observed cancellation; `CancelToken` counts
    cancellations so a cancel-then-reset during the call is still seen.

  * bam-par/block_stream, stream_reader: a corrupt `block_size` (up to 512 MiB) in a record
    crossing a BGZF block boundary no longer allocates and zero-fills that size up front;
    the record buffer grows as bytes arrive and the error is `UnexpectedEof`.

  * bam-par/block_stream: an index range whose end lies beyond the file (a BAM truncated at
    a block boundary, opened with its original `.bai`/`.csi`) is `UnexpectedEof` instead
    of silently yielding no records. A range ending exactly at the end of the file (also
    a file without the BGZF EOF marker, as htslib only warns) stays valid.

  * bam-par/stream_reader: on a CRC error or a malformed record the valid records before
    it in the same batch are delivered first, then the error once, then the stream ends
    (as `ParallelRawRecords`); the whole batch used to be dropped.

  * bam-par/reader: `par_query_to_writer(&[], ..)` with an already cancelled token returns
    `Interrupted` (and fails the writer) like the non-empty path.

  * bam-par/pileup, depth, region queries: reads with more than 65,535 CIGAR ops (ONT,
    minimap2 stores the placeholder `<l_seq>S <ref_span>N` and the real CIGAR in
    `CG:B,I`) are now walked over the CIGAR htslib uses (`bam_tag2cigar`), everywhere a
    span or a CIGAR walk matters: pileup columns (bases, qualities, deletions, ref-skips,
    indels, head/tail), `par_depth*`, region/window overlap and the multi-BAM pileup.
    Previously the pileup treated every column of such a read as a ref-skip and
    `par_depth` reported 0. `ActiveCursor` keeps its 64 bytes; its CIGAR offset and op
    counters are `u32`. New `PileupSegment::effective_cigar_bytes()` (the CG-resolved
    CIGAR); `cigar_bytes()` still returns the stored one. `RecordRefExt::alignment_span_fast`,
    `query_alignment_span_fast` and `alignment_end_fast` follow htslib's CG rules (a superset
    of noodles' canonical two-op `[kS, mN]` resolution; see their docs for the rare layouts).

  * bam-par/pileup: `PileupSegment::indel()` now follows htslib's `resolve_cigar2` at the
    last base of an `M`/`=`/`X`/`D`/`N` op (found by the real-htslib cross-check): adjacent
    `D` ops merge (`1D2D` reports `3D`, nothing inside the deletion), `I` ops separated only
    by `P` are summed (`1I2P2I` reports `3I`), `N` followed by `D` or `I` reports it, and
    `M P D` reports nothing. Previously only the first following op was reported and `N`
    never reported an indel. Canonical CIGARs are unaffected.

  * bam-par/reader, bam-par/stream_reader: a panic inside an owned pool job (a crate
    bug, or a panicking `ReadAt` source in the pull iterators) no longer aborts the
    process through Rayon's default panic handler. The job catches it, sends the
    payload back through its channel, and the consuming `next()` / `next_into` /
    `next_bam_record` / `for_each_*` call re-raises it with `resume_unwind` (as the
    scoped `par_iter` did before the pipelined iterators). The iterator is finished
    first, so later calls return `None` / `Ok(false)` instead of hanging, and the pool
    stays usable. A panic in the `Read` source of a `StreamReader` likewise leaves the
    reader finished instead of half-resumed.

  * bam-par/reader: `raw_records()` / `bam_records()` (and `next_into`) now deliver
    every record before a failing chunk in file order, then the error exactly
    once, then `None`; previously records of earlier chunks were served after the
    error and the failing chunk's valid prefix and all later chunks were lost.
    Cancellation yields the exact prefix, then one `io::ErrorKind::Interrupted`,
    then `None` (it used to end like a clean EOF, possibly after gappy output).

  * bam-par/reader: `par_filter_to_writer` / `par_query_to_writer` return
    `io::ErrorKind::Interrupted` when cancelled and mark the `ParallelWriter`
    failed on cancellation, input errors and predicate errors, so dropping it no
    longer seals a truncated BAM with an EOF marker. The callback-style
    `par_*_ordered` APIs keep returning `Ok` with a strict-prefix output on
    cancellation (now documented).

  * bam-par/ordered: Rework the bounded ordered executor so producers never block
    on the consumer; the calling thread reorders and runs the consumer. This fixes
    a deadlock when consumer/producer code runs Rayon work on the same pool and
    removes the 5 ms polling. The `Cons: Send` bound was dropped from
    `par_chunks_ordered`, `par_fetch_regions_ordered`, `par_query_ordered` and
    `par_windows_ordered`.

  * bam-par/filter: `RecordFilter::matches_record{,_ref}` no longer rejects records
    with an invalid reference ID (`< -1`) unless a `ref_id` constraint is set, matching
    the raw 32-byte path; an invalid or out-of-range `ref_id` constraint matches nothing
    on every path.

  * bam-par/block_stream: `IoMode::Mmap` rejects a length larger than the real file
    size (`InvalidInput`) instead of risking `SIGBUS`; a `ReadAt` that reports more
    bytes than the buffer size now yields `InvalidData` instead of panicking.

  * bam-par/planner: CSI region queries back off the linear offset (like the BAI
    path) so placed-unmapped reads that precede the first mapped read of their window
    are found in htslib-built indices.

### Added

  * bam-par: Add standalone parallel BAM reader crate (`ParallelReader`) with zero
    upstream changes to `noodles-bam`.

  * bam-par/block_stream: Add L2-cache-resident per-worker `BlockStream` with
    adaptive chunk-aware `IoMode::Pread` (including Windows `FileExt::seek_read`
    support), opt-in Unix `IoMode::Mmap`, hardware BGZF CRC32 verification
    (`verify_crc: true` default), sliding-window compressed read-ahead clamping
    (`stream_raw_while_with_hint`), and multi-block record spill handling.

  * bam-par/sync: Add O(1) BGZF member framing and deterministic 4-record
    structural synchronization for unindexed and unsorted BAMs
    (`plan_unindexed_file`), bounded at `MAX_UNINDEXED_CHUNKS` (`512`) with
    forced CRC32 verification and mid-block `end_vpos` clamping during probing.

  * bam-par/planner: Support unified `.bai` and `.csi` indices, compressed
    byte-weighted whole-file partitioning, parallel coalesced BED scheduling
    (`plan_regions`), byte-balanced genomic windows (`plan_windows`), and
    unplaced unmapped tail scanning (`par_unmapped`).

  * bam-par/multi: Add synchronized multi-BAM windowed reader (`MultiBamReader`)
    and lockstep multi-sample column pileup (`MultiBamReader::{par_pileup,
    par_pileup_windows}`, `MultiPileupColumn`) for paired Tumor/Normal and
    cohort `mpileup`.

  * bam-par/ordered: Add deadlock-free bounded-memory ordered chunk/window
    streaming (`par_chunks_ordered`, `par_windows_ordered`).

  * bam-par/filter: Add 32-byte raw BAM header filter pushdown (`RecordFilter`)
    covering flags, MAPQ, read length bounds, absolute template length, and
    reference sequence ID.

  * bam-par/pileup, reader: Add streaming `pysam`-style per-base column
    pileup engine (`PileupConfig`, `PileupColumn`, `PileupSegment`, `Indel`,
    16-byte packed `SegmentEntry` with inline `base`/`qual` + 2-bit
    `indel_kind`, htslib-style `max_depth` admission (see Changed), single-pass
    `step_pos`/`flush_until`, fluent `ParallelReader::{pileup, pileup_regions}` /
    `PileupQuery`, `ParallelReaderBuilder::pileup_config`,
    `ParallelReader::{par_pileup, par_pileup_with, par_pileup_map,
    par_pileup_filter_map, par_pileup_reduce, par_pileup_windows}`) with reusable
    `RawRecord` pools and `max_depth`/`min_base_quality`/`skip_empty`.

  * bam-par/reader, planner, multi: Add high-level `ParallelReader` helpers
    (`open`, `par_for_each_record`, `par_fold_records`,
    `par_filter_map_records`, `par_reduce_records`, `par_query`,
    `par_query_fold`, `par_query_filter_map`, `par_query_reduce`, zero-copy
    disjoint-slice `par_depth`, `par_depth_windows`) and
    `WindowTask`/`MultiWindowTask` interval helpers (`emit_range`, `emit_len`,
    `fetch_range`).

  * bam-par/ext, aux: Add `RecordRefExt` with zero-allocation single-pass CIGAR
    span/end (`alignment_span_fast`, `alignment_end_fast`) and zero-copy raw
    BAM auxiliary tag scanning (`aux_raw`, `aux_int`, `aux_str`, `aux_float`).

  * bam-par/examples, benches: Add crisp SDK examples (`bam_par_count`,
    `bam_par_depth`, `bam_par_pileup`) and `harness = false` A/B verification
    benchmarks (`benches/{bam_par_count,bam_par_pileup,bam_par_vcf_count}`).

  * bam-par/raw_record, progress: Add 1-copy owned `RawRecord` (implementing
    `sam::alignment::Record` and `to_bam_record()`), cooperative `CancelToken`,
    and lock-free per-block `Progress` telemetry.

  * bam-par/writer: Add `ParallelWriter` / `ParallelWriterBuilder`, a parallel
    `libdeflate` BGZF-compressing BAM writer (`compression_level` `0..=12`,
    `threads` / `thread_pool` / `batch_blocks`, `from_path` / `build_from_path`)
    with in-order block output, `sam::alignment::io::Write` support, zero-decode
    `write_raw_record` / `write_compressed_bytes`, and the 28-byte EOF marker on
    `finish` (best-effort on `Drop`). After a sink I/O error the writer refuses
    further writes instead of re-sending already delivered blocks.

  * bam-par/stream_reader: Add pipelined `StreamReader` / `StreamReaderBuilder` for
    unseekable `std::io::Read` sources (`stdin`, pipes, sockets): the caller's
    thread reads BGZF frames while up to `read_ahead_batches` (default `2 x pool threads`) batches
    of `batch_blocks` frames are inflated and CRC32-verified on a Rayon pool, with
    in-place record scanning, zero-copy cross-batch stitching, `RecordFilter`
    pushdown, `for_each_record` / `for_each_raw_record` callbacks, `raw_records()` /
    `records()` pull iterators, `CancelToken`, and `Progress`.

  * bam-par/block_stream, reader: Add pluggable `ReadAt` byte sources
    (`Vec<u8>` and `Arc<[u8]>` provided) with
    `ParallelReader::{from_source, from_source_unindexed}`,
    `ParallelReaderBuilder::from_source`, and `BlockStream::from_read_at`.

  * bam-par/reader: Add `ParallelReader::par_filter_to_writer` and
    `par_query_to_writer` for parallel BAM-to-BAM filtering and (deduplicated)
    region subsetting with zero-decode raw record passthrough.

  * bam-par/reader: Add bounded-memory ordered streaming
    (`par_fetch_regions_ordered`, `par_query_ordered`) and pull iterators
    (`ParallelReader::{raw_records, bam_records}`, `ParallelRawRecords`,
    `ParallelBamRecords`).

  * bam-par/ext: Add `RecordRefExt::{query_alignment_span_fast,
    decode_quality_ascii_into, decode_quality_ascii_string_into}` and AVX2
    `decode_sequence_into` / `decode_sequence_string_into` (scalar fallback),
    also implemented for `RawRecord`.
