# noodles-bam-par

**`noodles-bam-par`** provides high-throughput, parallel BGZF BAM reading, coalesced BED/region fetching, byte-balanced genomic windowing, and zero-copy `noodles_bam::RecordRef` extensions as a standalone sibling crate alongside `noodles-bam` (**0 modifications** to `noodles-bam/`).

## Features & Integrity

- **Whole-BAM, `.bai`/`.csi` & unindexed**: Auto-discovers `.bam.bai` / `.bai` / `.bam.csi` / `.csi`, or uses O(1) BGZF + 4-record sync (`allow_unindexed(true)`) for unindexed/unsorted BAMs.
- **L2-resident I/O & full validation**: Chunk-aware `pread` (or opt-in Unix `mmap`) keeping RSS at `~7–9 MB`, with hardware `libdeflate` CRC32 (`verify_crc: true`) and upstream BAM record bounds checks enabled by default.
- **Zero-copy BAM extensions**: `RecordRefExt` adds allocation-free `alignment_end_fast()` (no `Box<dyn Cigar>`), zero-copy `aux_*` lookups, 32B header `RecordFilter` pushdown, and 1-copy `RawRecord`.
- **BED coalescing, column pileup & telemetry**: Deduplicates overlapping BGZF sweeps (`par_fetch_regions`), runs `pysam`-style per-base column pileups (`par_pileup`, `par_pileup_windows`), computes CIGAR depth (`par_depth`), balances exon/intron windows (`par_windows_with`, `MultiBamReader`), and supports bounded ordered streaming, `CancelToken`, and `Progress`.

## Usage

Add to `Cargo.toml`:

```toml
[dependencies]
noodles-bam-par = { path = "../noodles-bam-par" }
noodles-core = { path = "../noodles-core" }
noodles-sam = { path = "../noodles-sam" }
```

### 1. Whole-BAM Parallel Scan (`open`, `par_fold_records`, & `builder`)

Use [`ParallelReader::open`] for simple reads or `ParallelReader::builder` for custom filters / unindexed scans:

```rust
use noodles_bam_par::{ParallelReader, RecordFilter, RecordRefExt};

let reader = ParallelReader::builder("sample.bam")
    .allow_unindexed(true)
    .filter(RecordFilter::mapped_primary().min_mapq(20))
    .build()?;

let per_chunk = reader.par_fold_records(
    || (0u64, 0u64, 0i64),
    |(reads, bases, nm_sum), rec| {
        *reads += 1;
        *bases += rec.sequence().len() as u64;
        if let Some(nm) = rec.aux_int(*b"NM")? {
            *nm_sum += nm;
        }
        Ok(())
    },
)?;
```

### 2. Single-Region Query & Coalesced BED Fetching

`par_query` streams a single region directly; `par_fetch_regions` merges nearby BED intervals into one `RegionTask` so shared BGZF blocks inflate once:

```rust
use noodles_bam_par::{ParallelReader, RawRecord, RecordFilter, RecordRefExt};
use noodles_core::Region;

let reader = ParallelReader::open("sample.bam")?;
reader.par_query(&"chr20:100000-200000".parse()?, |_rec| Ok(()))?;

let regions: Vec<Region> = vec!["chr20:100000-101000".parse()?, "chr20:101500-102000".parse()?];
let filtered = ParallelReader::builder("sample.bam").filter(RecordFilter::mapped_primary()).build()?;
let hits = filtered.par_fetch_regions(&regions, |_task, stream| {
    let mut local = Vec::new();
    stream.for_each_raw_record(|orig_idx, raw, rec| {
        let _end = rec.alignment_end_fast().transpose()?; // zero-alloc CIGAR end
        local.push((orig_idx, RawRecord::from_raw_bytes(raw)?));
        Ok(())
    })?;
    Ok(local)
})?;
```

### 3. Parallel `pysam`-Style Column Pileup, Depth, & Paired Tumor/Normal

`par_pileup` yields per-base columns (`pos`, `depth`, base/qual, indels) across parallel byte-weighted windows, `par_depth` matches `samtools depth` (`M`/`=`/`X`, skipping `D`/`N`) in one call, and `MultiBamReader` pairs cohorts using `task.emit_range()` / `task.emit_len()`:

```rust
use noodles_bam_par::{MultiBamReader, ParallelReader, RecordFilter, RecordRefExt};
use noodles_core::Region;

let region: Region = "chr20:1-20000000".parse()?;
let filter = RecordFilter::mapped_primary();

let single = ParallelReader::builder("sample.bam").filter(filter).build()?;
single.par_pileup(&region, |col| {
    for seg in col.segments() {
        if let Some(_base) = seg.base() {
            let _qual = seg.qual();
        }
    }
    Ok(())
})?;
let depths = single.par_depth(&region)?; // 1-line region depth

let tumor = ParallelReader::builder("tumor.bam").filter(filter).build()?;
let normal = ParallelReader::builder("normal.bam").filter(filter).build()?;
let multi = MultiBamReader::new(vec![tumor, normal])?; // index 0 = tumor, 1 = normal

multi.par_windows_with(Some(&[region]), Vec::new, |scratch: &mut Vec<(u32, u32)>, task, streams| {
    let (start, end) = task.emit_range();
    scratch.clear();
    scratch.resize(task.emit_len(), (0, 0));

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

**Choosing the right pileup API** (on `WES_IL_N_1 chr20:1-20M`, `12T`):
- **`par_pileup` / `par_pileup_map` / `par_pileup_filter_map` / `par_pileup_reduce`** (`~8 lines`, `171.8 ms`): `pysam`-style per-base columns (`base`, `qual`, `indel`, `RecordRef`), Rayon-style return values configured via `builder.pileup_config(...)`; **`2.88×`** faster than 12T Rayon-sharded `rust-htslib` (`495.2 ms`) and **`17.96×`** faster than `rust-htslib set_threads(12)` (`3,085.5 ms`).
- **`par_depth` / `par_depth_windows`** (`1 line`): `samtools depth` coverage without per-column active-read buffering.
- **`par_windows_with`** (`106.3 ms`): zero-copy custom read-centric loops (`4.66×` faster than 12T `rust-htslib` `pileup()`).

## Fair Release Benchmarks (12T AMD Ryzen 7 5800X, CRC32 ON, Exact Parity Verified)

Both stock `noodles` and `noodles-bam-par` execute the **identical** counting loop, raw-CIGAR pileup kernel, reusable `bam::Record` buffers (`query.read_record`), and indexed `query_unmapped`:

| Workload | Baseline (Stock `noodles`) | `noodles-bam-par` (12T `Pread`) | Speedup / Notes |
|---|---:|---:|---|
| `NA12878.chrom20` (298 MiB, 3.24M reads) — Whole-BAM scan (scalar) | `1,214.7 ms` (12T) | **`195.3 ms`** | **`6.22×`** · `--unindexed`: `193.6 ms` |
| `NA12878.chrom20` — `--tlen 90-150` header pushdown (4,710 kept) | — | **`104.1 ms`** (`min 100.5 ms`) | **`2.86–2.97 GB/s`** comp |
| `NA12878.mapped` (16.2 GB WGS, 172.7M reads, `--unindexed`) | — | **`9,164.3 ms` med** (`min 9,101.6 ms`) | `open: 1.1 ms` · **`9.2 MB` RSS** |
| `WES_IL_N_1` (`chr20:1-20M`, depth=100.5M, reusable scratch) | `862.1 ms` (1T `query.read_record`) | **`106.3 ms`** (`min 100.6 ms`) | **`8.11×`–`8.57×`** · exact 0-mismatch |
| `WES_IL_N_1` (`chr20:1-20M`, `par_pileup_windows` base+qual+indel) | `1,360.6 ms` (1T) / `495.2 ms` (12T `rust-htslib` sharded) / `3,085.5 ms` (`htslib` `set_threads(12)`) | **`171.8 ms`** (12T, 69 wins) | **`7.92×`** vs 1T · **`2.88×`** vs 12T `htslib` · **`17.96×`** vs `set_threads(12)` · exact `htslib` parity (`5.41M` cols) |
| `WES_IL_N_1` (10,000 BEDs, depth=11.66M) | `780.6 ms` (12T naive Rayon) | **`277.7 ms`** (7,886 coalesced tasks) | **`2.81×`** · exact parity |
| Paired Tumor/Normal (`WES_IL_T_1` + `WES_IL_N_1`, 26.6 GB, `chr20:1-20M`) | `1,759.0 ms` (1T) / `1,086.4 ms` (2T) | **`265.7 ms`** (`MultiBamReader`, 61 wins) | **`6.62×`** vs 1T · **`4.09×`** vs 2T |
| `WES_IL_N_1` (`--unmapped`, 0.7 MiB tail, 14,244 reads) | `23.9 ms` (1T `query_unmapped`) | **`19.6 ms`** (`scan=5.8 ms`) | **`1.22×`** · exact parity |
| VCF variant REF/ALT count (`chrom20`, 1k / 10k / 50k sites) | `114.2` / `1,080.3` / `5,277.9 ms` (12T) | **`10.2` / `107.7` / `109.2 ms`** | **`11.2×` / `10.0×` / `48.4×`** vs 12T |
| VCF variant REF/ALT count (`WES_IL_N_1`, 1k / 10k / 50k sites) | `115.3` / `830.5` / `3,614.0 ms` (12T) | **`10.9` / `253.8` / `3,019.7 ms`** | **`10.6×` / `3.27×` / `1.20×`** vs 12T |

## Verify & Run Examples

```bash
cargo clippy -p noodles-bam-par --all-targets -- -D warnings
cargo test -p noodles-bam-par --all-features
cargo doc -p noodles-bam-par --no-deps
cargo run --release -p noodles-bam-par --example bam_par_count -- <sample.bam> --threads 12
cargo run --release -p noodles-bam-par --example bam_par_pileup -- <sample.bam> --threads 12 --verify-region chr20:1-20000000 --verify-columns chr20:1-20000000
cargo run --release -p noodles-bam-par --example bam_par_vcf_count -- <sample.bam> --threads 12 --count 10000
```

## Under the Hood: How It Makes BAM Loading Faster

Stock queue-based BGZF readers only parallelize decompression while funnelling all records through **1 consumer thread**. `noodles-bam-par` runs the entire pipeline end-to-end on each core in L2-resident 64 KiB blocks:

```text
Stock queue reader:  [BGZF Workers] ──► [Bounded Queue] ──► [1 Consumer: parse + filter + user code]  (1-core bottleneck)
noodles-bam-par:     [Worker 0..N: pread/mmap ─► inflate+CRC32 ─► 32B filter ─► zero-copy callback]   (scales linearly)
```

All **9 optimizations**, ranked by measured runtime reduction:

1. **End-to-end per-core pipeline (`−84%`, `6.22×` whole-BAM scalar)**: Eliminates the serial consumer thread and cross-thread queue churn; I/O, `libdeflate` inflate+CRC32, validation, filtering, and callbacks run per core (`chrom20` scalar: `1,215 ms -> 195.3 ms`; `16.2 GB` WGS unindexed: `9.1 s` / `9.2 MB` RSS).
2. **Compressed-byte-weighted windows + reusable `scratch` (`−88%` total / `8.1×–8.57×` WES pileup; `−51%` from `scratch` reuse)**: Splits pileup and `MultiBamReader` cohorts by compressed bytes instead of fixed bp (`WES chr20:1-20M: 862 ms -> 106 ms`) and reuses one buffer per thread (`204 ms -> 101 ms`).
3. **Parallel `.bai`/`.csi` planning, LPT scheduling & zero-gap BED coalescing (`−64%`, `2.81×` on 10k BEDs)**: Queries indices in parallel, schedules largest chunks first (LPT) to prevent tail stragglers, and merges nearby BED intervals into one BGZF sweep (`781 ms -> 277.7 ms`).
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
