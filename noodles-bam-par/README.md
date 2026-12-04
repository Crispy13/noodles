# noodles-bam-par

**`noodles-bam-par`** provides high-throughput, parallel BGZF BAM reading, coalesced BED/region fetching, byte-balanced genomic windowing, and zero-copy `noodles_bam::RecordRef` extensions as a standalone sibling crate alongside `noodles-bam` (**0 modifications** to `noodles-bam/`).

## Features

- **Full-pipeline parallelism**: Eliminates the single-threaded consumer bottleneck of queue-based BGZF readers by running file I/O (`pread` or opt-in Unix `mmap`), `libdeflate` inflation, CRC32 verification, filtering, and user callbacks independently per worker in L2-resident buffers (`~7–9 MB` total RSS).
- **`.bai`, `.csi`, & unindexed/unsorted BAMs**: Auto-discovers `.bam.bai` / `.bai` / `.bam.csi` / `.csi`, or uses O(1) BGZF member framing + deterministic 4-record structural synchronization (`allow_unindexed(true)`) to parallelize unindexed or unsorted BAM files.
- **Zero-copy `RecordRefExt`**: Allocation-free `alignment_end_fast()` (avoids `Box<dyn Cigar>`), zero-copy raw BAM auxiliary tag lookups (`aux_raw`, `aux_int`, `aux_str`, `aux_float`), and runtime-dispatched AVX2 SIMD helpers (`count_gc_fast`, `qual_stats_fast`, `unpack_seq_*`) with portable scalar fallbacks.
- **32-byte raw header filter pushdown**: `RecordFilter` rejects unwanted reads directly on the 32-byte BAM binary header inside `BlockStream` (`flags`, `mapq`, `min/max read length`, `abs(tlen)`, `ref_id`, `proper_pair`).
- **Coalesced BED & windowed pileup**: Deduplicates overlapping BGZF blocks across arbitrary BED intervals (`par_fetch_regions`) and partitions genomic windows by compressed byte weight (`par_windows_with`, `MultiBamReader` for synchronized Tumor/Normal or cohort analysis).
- **Bounded ordered streaming & telemetry**: Deadlock-free `par_chunks_ordered` / `par_windows_ordered`, 1-copy owned `RawRecord`, cooperative `CancelToken`, and lock-free per-block `Progress`.

## Validation & Integrity Guarantees

- Hardware PCLMULQDQ BGZF CRC32 verification (`libdeflate`) is **enabled by default** (`verify_crc: true`).
- Every record is validated with the same BAM binary bounds invariant as `noodles_bam::io::Reader` before yielding `RecordRef<'_>`.

## Usage

Add to `Cargo.toml`:

```toml
[dependencies]
noodles-bam-par = { path = "../noodles-bam-par" }
noodles-core = { path = "../noodles-core" }
noodles-sam = { path = "../noodles-sam" }
```

### 1. Whole-BAM Parallel Scan (`.bai`/`.csi`/Unindexed + Filter Pushdown + SIMD + Aux)

```rust
use noodles_bam_par::{ParallelReader, Progress, RecordFilter, RecordRefExt};

let progress = Progress::new();
let filter = RecordFilter::mapped_primary()
    .min_mapq(20)
    .proper_pair()
    .abs_tlen_range(50, 1000);

let reader = ParallelReader::builder("sample.bam")
    .allow_unindexed(true)
    .threads(12)
    .filter(filter)
    .progress(progress.clone())
    .build()?;

let per_chunk = reader.par_map_chunks(|_, stream| {
    let (mut reads, mut gc, mut q30) = (0u64, 0u64, 0u64);
    stream.for_each_record(|rec| {
        reads += 1;
        gc += rec.count_gc_fast();
        q30 += rec.qual_stats_fast(30).1;
        let _nm = rec.aux_int(*b"NM")?;
        Ok(())
    })?;
    Ok((reads, gc, q30))
})?;
```

### 2. Coalesced Region Fetching + 1-Copy Owned `RawRecord`

```rust
use noodles_bam_par::{ParallelReader, RawRecord, RecordFilter, RecordRefExt};
use noodles_core::Region;

let regions: Vec<Region> = vec!["chr20:100000-101000".parse()?, "chr20:101500-102000".parse()?];
let reader = ParallelReader::builder("sample.bam")
    .filter(RecordFilter::mapped_primary())
    .build()?;

let hits = reader.par_fetch_regions(&regions, |_task, stream| {
    let mut local = Vec::new();
    stream.for_each_raw_record(|orig_idx, raw, rec| {
        let _end = rec.alignment_end_fast().transpose()?;
        local.push((orig_idx, RawRecord::from_raw_bytes(raw)?));
        Ok(())
    })?;
    Ok(local)
})?;
```

### 3. Byte-Weighted Windowed Pileup + Paired Tumor/Normal `MultiBamReader`

```rust
use noodles_bam_par::{MultiBamReader, ParallelReader, RecordFilter};
use noodles_core::Region;

let region: Region = "chr20:1-20000000".parse()?;
let filter = RecordFilter::mapped_primary();

let tumor = ParallelReader::builder("tumor.bam").filter(filter).build()?;
let normal = ParallelReader::builder("normal.bam").filter(filter).build()?;
let multi = MultiBamReader::new(vec![tumor, normal])?;

multi.par_windows_with(Some(&[region]), Vec::new, |scratch: &mut Vec<u32>, task, streams| {
    let len = task.emit_interval.end().unwrap().get() - task.emit_interval.start().unwrap().get() + 1;
    scratch.clear();
    scratch.resize(len, 0);
    streams.for_each_record(0, |_tumor_rec| Ok(()))?;
    streams.for_each_record(1, |_normal_rec| Ok(()))?;
    Ok(task.window_index)
})?;
```

## Fair Release Benchmarks (12T AMD Ryzen 7 5800X, CRC32 ON, Exact Parity Verified)

Both stock `noodles` and `noodles-bam-par` execute the **identical** SIMD/scalar GC+Q30 loop, identical raw-CIGAR pileup kernel, reusable `bam::Record` buffers (`query.read_record`), and indexed `query_unmapped`:

| Dataset / Workload | Baseline (Stock `noodles`) | `noodles-bam-par` (12T `Pread`) | Speedup / Notes |
|---|---:|---:|---|
| `NA12878.chrom20` (298 MiB, 3.24M reads) — Scalar GC+Q30 | `1,214.7 ms` (12T) | **`195.2 ms`** | **`6.22×`** pure reader · `8.4 MB` RSS |
| `NA12878.chrom20` (298 MiB, 3.24M reads) — AVX2 GC+Q30 | `451.9 ms` (12T, AVX2) | **`121.5 ms`** | **`3.72×`** pure reader (`10.00×` vs scalar) · `8.8 MB` RSS |
| `NA12878.chrom20` — Bounded `--ordered` (`max_in_flight=24`) | `451.9 ms` (12T, AVX2) | **`124.2 ms`** | **`3.64×`** · **`6.9 MB` RSS** |
| `NA12878.chrom20` — `--tlen 90-150` pushdown (4,710 kept) | `394.4 ms` (12T, AVX2) | **`103.4 ms`** | **`3.81×`** · `2.88 GB/s` · `8.6 MB` RSS |
| `NA12878.mapped` (16.2 GB WGS, 172.7M reads, warm cache) | `27,152.2 ms` (12T, AVX2) | **`6,241.0 ms`** (`.bai`) / **`5,934.9 ms`** (`--unindexed`) | **`4.35×`–`4.57×`** · `29.1M reads/s` · **`8.2 MB` RSS** |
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
