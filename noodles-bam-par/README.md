# noodles-bam-par

**`noodles-bam-par`** provides high-throughput, parallel BGZF BAM reading, coalesced BED/region fetching, byte-balanced genomic windowing, and zero-copy `noodles_bam::RecordRef` extensions as a standalone sibling crate alongside `noodles-bam` (**0 modifications** to `noodles-bam/`).

## Features & Integrity

- **Whole-BAM, `.bai`/`.csi` & unindexed**: Auto-discovers `.bam.bai` / `.bai` / `.bam.csi` / `.csi`, or uses O(1) BGZF + 4-record sync (`allow_unindexed(true)`) for unindexed/unsorted BAMs.
- **L2-resident I/O & full validation**: Chunk-aware `pread` (or opt-in Unix `mmap`) keeping RSS at `~7–9 MB`, with hardware `libdeflate` CRC32 (`verify_crc: true`) and upstream BAM record bounds checks enabled by default.
- **Zero-copy BAM extensions**: `RecordRefExt` adds allocation-free `alignment_end_fast()` (no `Box<dyn Cigar>`), zero-copy `aux_*` lookups, 32B header `RecordFilter` pushdown, and 1-copy `RawRecord`.
- **BED coalescing, pileup windows & telemetry**: Deduplicates overlapping BGZF sweeps (`par_fetch_regions`), balances exon/intron depth (`par_windows_with`, `MultiBamReader`), and supports bounded ordered streaming, `CancelToken`, and `Progress`.

## Usage

Add to `Cargo.toml`:

```toml
[dependencies]
noodles-bam-par = { path = "../noodles-bam-par" }
noodles-core = { path = "../noodles-core" }
noodles-sam = { path = "../noodles-sam" }
```

### 1. Whole-BAM Parallel Scan (`.bai`/`.csi`/Unindexed + Filter Pushdown + Aux)

Pushes `RecordFilter` to the 32B header and accumulates per-worker totals with zero shared locks:

```rust
use noodles_bam_par::{ParallelReader, Progress, RecordFilter, RecordRefExt};

let progress = Progress::new();
let filter = RecordFilter::mapped_primary().min_mapq(20).proper_pair().abs_tlen_range(50, 1000);

let reader = ParallelReader::builder("sample.bam")
    .allow_unindexed(true)
    .threads(12)
    .filter(filter)
    .progress(progress.clone())
    .build()?;

let per_chunk = reader.par_map_chunks(|_, stream| {
    let (mut reads, mut bases, mut nm_sum) = (0u64, 0u64, 0i64);
    stream.for_each_record(|rec| {
        reads += 1;
        bases += rec.sequence().len() as u64;
        if let Some(nm) = rec.aux_int(*b"NM")? {
            nm_sum += nm;
        }
        Ok(())
    })?;
    Ok((reads, bases, nm_sum))
})?;
```

### 2. Coalesced Region Fetching + 1-Copy Owned `RawRecord`

Merges nearby BED intervals into one `RegionTask` so shared BGZF blocks inflate once (`orig_idx` indexes `&regions`):

```rust
use noodles_bam_par::{ParallelReader, RawRecord, RecordFilter, RecordRefExt};
use noodles_core::Region;

let regions: Vec<Region> = vec!["chr20:100000-101000".parse()?, "chr20:101500-102000".parse()?];
let reader = ParallelReader::builder("sample.bam").filter(RecordFilter::mapped_primary()).build()?;

let hits = reader.par_fetch_regions(&regions, |_task, stream| {
    let mut local = Vec::new();
    stream.for_each_raw_record(|orig_idx, raw, rec| {
        let _end = rec.alignment_end_fast().transpose()?; // zero-alloc CIGAR end
        local.push((orig_idx, RawRecord::from_raw_bytes(raw)?));
        Ok(())
    })?;
    Ok(local)
})?;
```

### 3. Byte-Weighted Windowed Pileup + Paired Tumor/Normal `MultiBamReader`

Reuses one `scratch` buffer per thread (`Vec::new`), converts `emit_interval`'s `Option<Position>` bounds (`NonZeroUsize`) into 1-based `usize`, and clips reads to `[start, end]` so boundary-spanning reads are never double-counted:

```rust
use noodles_bam_par::{MultiBamReader, ParallelReader, RecordFilter, RecordRefExt};
use noodles_core::Region;

let region: Region = "chr20:1-20000000".parse()?;
let filter = RecordFilter::mapped_primary();

let tumor = ParallelReader::builder("tumor.bam").filter(filter).build()?;
let normal = ParallelReader::builder("normal.bam").filter(filter).build()?;
let multi = MultiBamReader::new(vec![tumor, normal])?; // index 0 = tumor, 1 = normal

multi.par_windows_with(Some(&[region]), Vec::new, |scratch: &mut Vec<(u32, u32)>, task, streams| {
    // `Interval` returns `Option<Position>`; `.get()` extracts 1-based `usize`.
    let start = task.emit_interval.start().map(|p| p.get()).unwrap_or(1);
    let end = task.emit_interval.end().map(|p| p.get()).unwrap_or(start);
    scratch.clear();
    scratch.resize(end - start + 1, (0, 0));

    for bam_idx in 0..2 {
        streams.for_each_record(bam_idx, |rec| {
            if let (Some(s), Some(e)) = (rec.alignment_start().transpose()?, rec.alignment_end_fast().transpose()?) {
                for pos in s.get().max(start)..=e.get().min(end) {
                    if bam_idx == 0 { scratch[pos - start].0 += 1; } else { scratch[pos - start].1 += 1; }
                }
            }
            Ok(())
        })?;
    }
    Ok(task.window_index)
})?;
```

## Fair Release Benchmarks (12T AMD Ryzen 7 5800X, CRC32 ON, Exact Parity Verified)

Both stock `noodles` and `noodles-bam-par` execute the **identical** counting loop, raw-CIGAR pileup kernel, reusable `bam::Record` buffers (`query.read_record`), and indexed `query_unmapped`:

| Dataset / Workload | Baseline (Stock `noodles`) | `noodles-bam-par` (12T `Pread`) | Speedup / Notes |
|---|---:|---:|---|
| `NA12878.chrom20` (298 MiB, 3.24M reads) — Whole-BAM scan (scalar) | `1,214.7 ms` (12T) | **`195.2 ms`** | **`6.22×`** pure reader · `8.4 MB` RSS |
| `NA12878.chrom20` — Bounded `--ordered` (`max_in_flight=24`, matched AVX2 tally) | `451.9 ms` (12T) | **`124.2 ms`** | **`3.64×`** · **`6.9 MB` RSS** |
| `NA12878.chrom20` — `--tlen 90-150` pushdown (4,710 kept, matched AVX2 tally) | `394.4 ms` (12T) | **`103.4 ms`** | **`3.81×`** · `2.88 GB/s` · `8.6 MB` RSS |
| `NA12878.mapped` (16.2 GB WGS, 172.7M reads, warm cache, matched AVX2 tally) | `27,152.2 ms` (12T) | **`6,241.0 ms`** (`.bai`) / **`5,934.9 ms`** (`--unindexed`) | **`4.35×`–`4.57×`** · `29.1M reads/s` · **`8.2 MB` RSS** |
| `WES_IL_N_1` (`chr20:1-20M`, depth=100.5M, reusable scratch) | `862.1 ms` (1T `query.read_record`) | **`100.6 ms`** (69 windows) | **`8.57×`** · exact 0-mismatch |
| `WES_IL_N_1` (10,000 BEDs, depth=11.66M) | `780.6 ms` (12T naive Rayon) | **`286.8 ms`** (7,886 coalesced tasks) | **`2.72×`** · exact parity |
| Paired Tumor/Normal (`WES_IL_T_1` + `WES_IL_N_1`, 26.6 GB, `chr20:1-20M`) | `1,759.0 ms` (1T) / `1,086.4 ms` (2T) | **`265.7 ms`** (`MultiBamReader`, 61 wins) | **`6.62×`** vs 1T · **`4.09×`** vs 2T |
| `WES_IL_N_1` (`--unmapped`, 0.7 MiB tail, 14,244 reads) | `23.9 ms` (1T `query_unmapped`) | **`19.6 ms`** (`scan=5.8 ms`) | **`1.22×`** · exact parity |

## Verify & Run Examples

```bash
cargo clippy -p noodles-bam-par --all-targets -- -D warnings
cargo test -p noodles-bam-par --release
cargo test -p noodles-bam-par --doc
cargo doc -p noodles-bam-par --no-deps
cargo run --release -p noodles-bam-par --example bam_par_count -- <sample.bam> --threads 12
cargo run --release -p noodles-bam-par --example bam_par_pileup -- <sample.bam> --threads 12 --verify-region chr20:1-20000000
```

## Under the Hood: How It Makes BAM Loading Faster

Stock queue-based BGZF readers only parallelize decompression while funnelling every record through **1 consumer thread**. `noodles-bam-par` runs the entire pipeline end-to-end on each core in L2-resident 64 KiB blocks:

```text
Stock queue reader:  [BGZF Workers] ──► [Bounded Queue] ──► [1 Consumer: parse + filter + user code]  (1-core bottleneck)
noodles-bam-par:     [Worker 0..N: pread/mmap ─► inflate+CRC32 ─► 32B filter ─► zero-copy callback]   (scales linearly)
```

All **9 optimizations**, ranked by measured runtime reduction:

1. **End-to-end per-core pipeline (`−78%` to `−84%`, `4.6×–6.2×` whole-BAM)**: Eliminates the serial consumer thread and cross-thread queue churn; I/O, `libdeflate` inflate+CRC32, validation, filtering, and callbacks run per core (`chrom20` scalar: `1,215 ms -> 195 ms`; `16.2 GB` WGS: `27.2 s -> 5.9 s`).
2. **Compressed-byte-weighted windows + reusable `scratch` (`−88%` total / `8.57×` WES pileup; `−51%` from `scratch` reuse)**: Splits pileup and `MultiBamReader` cohorts by compressed bytes instead of fixed bp (`WES chr20:1-20M: 862 ms -> 101 ms`) and reuses one buffer per thread (`204 ms -> 101 ms`).
3. **Parallel `.bai`/`.csi` planning, LPT scheduling & zero-gap BED coalescing (`−63%`, `2.72×` on 10k BEDs)**: Queries indices in parallel, schedules largest chunks first (LPT) to prevent tail stragglers, and merges nearby BED intervals into one BGZF sweep (`781 ms -> 287 ms`).
4. **Adaptive `64–256 KiB` L2-resident `pread` vs `mmap` (`−62%` vs `mmap` on 16.2 GB WGS)**: Fits hot worker buffers inside L2 cache (`~8 MB` RSS vs `13.15 GB` mapped RSS), avoids multi-GB minor page-fault/dTLB shootdowns (`16.45 s -> 6.24 s`), and clamps read-ahead to region spans.
5. **Zero-allocation raw CIGAR & O(1) raw `aux_*` scanning (`RecordRefExt`, `−29%` on CIGAR-heavy loops)**: `alignment_end_fast()` reads packed 4-byte CIGAR words inline (no `Box<dyn Cigar>` heap allocation; `1,216 ms -> 862 ms`) and `aux_*()` skips tags in O(1) pointer steps.
6. **Zero-copy `RecordRef<'_>` over the 64 KiB inflate buffer (+ 1-copy `RawRecord`)**: Eliminates per-record `memcpy` into `bam::Record` (bundled in #1; only cross-block straddling records touch a reusable `spill_buf`).
7. **32-byte header `RecordFilter` pushdown (`−15%` on selective scans)**: Rejects non-matching reads directly from the raw 32-byte BAM header inside `BlockStream` before full bounds validation or callback dispatch (`--tlen 90-150`: `121.5 ms -> 103.4 ms`, `2.88 GB/s`).
8. **O(1) BGZF framing + 4-record sync (`plan_unindexed_file`, `−5%` on 16.2 GB WGS; `−99.7%` open time)**: Skips `.bai` parsing (`open: 458 ms -> 1.5 ms`, RSS `38.9 MB -> 8.2 MB`) and unlocks full multi-core scaling on unindexed or unsorted BAMs.
9. **Per-block atomics & bounded sliding-window ordering (overhead avoidance: `+2.2%` ordered, `~180×` fewer atomics)**: Updates `Progress` / checks `CancelToken` once per BGZF block (not per record) and preserves strict genomic order via `max_in_flight` backpressure (`124.2 ms`, `6.9 MB` RSS).

**Example — why byte-weighted windows beat fixed-bp splits and 1T `pileup()`:**

```text
Exon (1000x depth)     Intron (2x depth)               Exon (800x depth)
[w0][w1][w2][w3]       [             w4             ]  [w5][w6][w7]
└─── ~4 MiB compressed each; strictly disjoint emit_interval [start, end] ───┘
```

Unlike single-threaded `pysam`/`rust-htslib` `pileup()` iterators, each worker owns a disjoint `task.emit_interval` (`[start, end]`) and reuses a thread-local `scratch[pos - start]` buffer across windows.
