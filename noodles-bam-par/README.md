# noodles-bam-par

**`noodles-bam-par`** provides high-throughput, parallel BGZF BAM reading, coalesced BED/region fetching, byte-balanced genomic windowing, and zero-copy `noodles_bam::RecordRef` extensions as a standalone sibling crate alongside `noodles-bam` (**0 modifications** to `noodles-bam/`).

## Features & Integrity

- **Whole-BAM, `.bai`/`.csi` & unindexed**: Auto-discovers `.bam.bai` / `.bai` / `.bam.csi` / `.csi`, or uses O(1) BGZF + 4-record sync for unindexed/unsorted BAMs (a BAM without an index opens; the calls that need one return `NotFound`).
- **L2-resident I/O & full validation**: Chunk-aware `pread` (or opt-in Unix `mmap`) keeping RSS at `~7–9 MB`, with hardware `libdeflate` CRC32 (`verify_crc: true`) and upstream BAM record bounds checks enabled by default.
- **Zero-copy BAM extensions**: `RecordRefExt` (also implemented for `RawRecord`) adds allocation-free `alignment_end_fast()` (no `Box<dyn Cigar>`), zero-copy `aux_*` lookups, AVX2 `decode_sequence_into()` / `decode_sequence_string_into()`, direct header/CIGAR/aux accessors on `PileupSegment`, 32B header `RecordFilter` pushdown, and 1-copy `RawRecord`.
- **BED coalescing, column pileup & telemetry**: Deduplicates overlapping BGZF sweeps (`par_fetch_regions`), runs `pysam`-style per-base column pileups (`par_pileup`, `par_pileup_windows`, `par_pileup_sites`, `MultiBamReader::par_pileup_sites`, zero-copy `PileupSegment::raw_bytes` / `to_raw_record`), computes `O(N_reads + L)` CIGAR depth via in-place difference arrays (`par_depth`), balances exon/intron windows (`par_windows_with`, `MultiBamReader`), and supports bounded ordered streaming, `RecordFilter::require_flags`, `CancelToken`, and `Progress`.

## Which API Should I Use?

| Workload | Recommended API | Why |
|---|---|---|
| Whole-BAM scan / stats (indexed or unindexed) | `par_fold_records` / `par_chunks_ordered` | End-to-end per-core inflate + filter (`~7–9 MB` RSS) |
| One large region (`pysam`-style column pileup) | `pileup` / `par_pileup` | Byte-balanced windows, 16B `SegmentEntry`, zero-copy `PileupSegment::raw_bytes` |
| One large region (coverage depth only) | `par_depth` | Single dense `Vec<u32>` via in-place difference array (`O(N_reads + L)`), no active-read buffering |
| BAM-to-BAM filtering or region subsetting | `par_filter_to_writer` / `par_query_to_writer` + `ParallelWriter` | Parallel inflate + filter, raw records copied without decode/re-encode, fully kept input BGZF blocks copied without re-deflating, output in file order |
| Streaming from `stdin` / pipes / sockets | `StreamReader` | Pipelined: sequential frame read, parallel batch inflate + CRC32 + filter, strict stream order |
| In-memory or custom byte sources (your own S3/HTTP/VFS range reader) | `ParallelReader::from_source` / `from_source_unindexed` + `ReadAt` | Same per-core pipeline as files; `ReadAt` is implemented for `Vec<u8>` / `Arc<[u8]>`, implement it for anything else |
| Many BED intervals or batched VCF sites (counting bases/REF/ALT, skipping gaps) | `par_fetch_regions` / `par_fetch_regions_fold` | Byte-coalesced BGZF sweep, zero-copy `RecordRef`, skips gap bases |
| Clustered VCF sites needing `PileupColumn` or full per-read materialization | `par_pileup_sites` / `par_pileup_sites_fold` | Incremental 64B `ActiveCursor` CIGAR walk, same-bin dedup, jumps gap bases, worker-scoped fold |
| Many batched regions needing full `PileupColumn` | `pileup_regions` / `par_pileup_windows` / `par_pileup_windows_fold` | One parallel pass over all batches (never loop `par_pileup`) |
| Many independent BAMs over the same sites (N-BAM cohort) | `thread_pool(pool)` + `readers.par_iter()` + `par_pileup_sites_fold` | One shared Rayon pool across all BAMs with TLS buffer reuse & cross-BAM work-stealing |
| Paired Tumor/Normal or joint multi-sample `mpileup` | `MultiBamReader::par_pileup` / `par_pileup_windows` / `par_pileup_windows_fold` / `par_pileup_sites` / `par_pileup_sites_fold` | Joint compressed-byte windows, direct-to-slab `O(depth)` push streaming, worker-scoped fold |

> [!TIP]
> **Avoid These Common Slow Patterns:**
> 1. **Don't rebuild `ParallelReader` per query, and share ONE pool across N-BAM cohorts** — `open`/`build` parses `.bai`/`.csi` from disk and reusing readers keeps thread-local `BlockStream`/`PileupEngine` buffers warm without extra per-reader pool memory. Note that `.threads(N)` spawns a private pool per reader; for N concurrent BAMs, omit `.threads(N)` or pass `.thread_pool(Arc::clone(&pool))`, sort BAMs largest-first, and run `readers.par_iter()` inside that single pool so idle workers work-steal across BAMs.
> 2. **Don't loop `reader.par_pileup(&batch)` or `reader.par_query(&batch)`** (`<16 kb` batches re-allocate buffers and get 0 intra-batch parallelism) → **Do** pass the entire `&[Region]` slice once to `par_pileup_sites_fold`, `par_pileup_sites`, `par_fetch_regions`, or `par_pileup_windows`.
> 3. **Reuse worker scratch (`par_pileup_sites_fold` + `decode_sequence_into`) & consider `mimalloc` at `16T–24T+`** — For full per-read materialization across millions of reads, prefer `par_pileup_sites_fold` + AVX2-accelerated `PileupSegment::decode_sequence_into` / `raw_name_bytes` / direct `PileupSegment` header & `aux_*` accessors over `rec.sequence().iter().collect::<String>()` + per-task `Vec`s, keep CRC32 ON (`verify_crc(true)` default), and for binaries allocating millions of owned `String`/`Vec`s across `16–24+` threads, setting `mimalloc` as `#[global_allocator]` eliminates glibc arena-growth page faults.

## Usage

Add to `Cargo.toml`:

```toml
[dependencies]
noodles-bam-par = { path = "../noodles-bam-par" }
noodles-core = { path = "../noodles-core" }
noodles-sam = { path = "../noodles-sam" }
```

### 1. Whole-BAM Parallel Scan (`open`, `par_fold_records`, & `builder`)

Use [`ParallelReader::open`] for simple reads or `ParallelReader::builder` for custom filters (a BAM without an index opens too; only the calls that need an index fail):

```rust
use noodles_bam_par::{ParallelReader, RecordFilter, RecordRefExt};

let reader = ParallelReader::builder("sample.bam")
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

### 3. Parallel `pysam`-Style Column Pileup, Depth, & Paired Tumor/Normal `mpileup`

`reader.pileup(&region)` builds a fluent `PileupQuery` yielding per-base columns (`pos`, `depth`, lazy `base()`/`qual()`, indels) across parallel byte-weighted windows; `par_depth` matches `samtools depth` (`M`/`=`/`X`, skipping `D`/`N`) in one call; and `MultiBamReader::par_pileup` steps multiple BAM cohorts in lockstep:

```rust
use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig, RecordFilter};
use noodles_core::Region;

let region: Region = "chr20:1-20000000".parse()?;
let filter = RecordFilter::mapped_primary();

let single = ParallelReader::builder("sample.bam").filter(filter).build()?;
let col_counts = single
    .pileup(&region)
    .min_base_quality(20)
    .skip_empty(true)
    .map(|col| Ok((col.pos(), col.depth())))?;
let depths = single.par_depth(&region)?; // 1-line region depth

let tumor = ParallelReader::builder("tumor.bam").filter(filter).build()?;
let normal = ParallelReader::builder("normal.bam").filter(filter).build()?;
let multi = MultiBamReader::new(vec![tumor, normal])?; // index 0 = tumor, 1 = normal

multi.par_pileup(&region, PileupConfig::default().with_min_base_quality(20), |col| {
    let _tumor_depth = col.sample(0).depth();
    let _normal_depth = col.sample(1).depth();
    Ok(())
})?;
```

**`max_depth` is htslib's, exactly.** `PileupConfig::max_depth` (default `8000`) reproduces `bam_plp_set_maxcnt` admission in every pileup API (single-BAM windows and sites, `MultiBamReader` per sample): reads are admitted in file order after the `RecordFilter`; the first read at a start position is always kept, a later read at the same start is dropped once `max_depth` kept reads still reach it. So a column's depth **can exceed** `max_depth`, `0` keeps one read per start, `>= i32::MAX` (e.g. `usize::MAX`) is unlimited, and `UNMAPPED` reads never enter a pileup.
Columns equal an htslib iterator over the whole contig whatever the regions, windows, threads or `PlanConfig` (a task that cannot decide a read's admission re-reads further back, see `Progress::pileup_restarts`). `CG:B,I` long CIGARs (> 65,535 ops, ONT/minimap2) are honoured by the pileup, `par_depth`, region overlap and span APIs.

`min_base_quality` drops bases below the threshold but keeps a missing quality (`0xFF`), like `record.qual()[qpos] >= min` in `rust-htslib`; deletions and ref-skips are never filtered. Zero-length CIGAR ops follow htslib's `resolve_cigar2` (a zero-length `D`/`N` takes the next column; no zero-length indel is reported). After a cancellation no column is built from a partial read set, and a window or task cut short is left out of the result. A region that starts beyond its contig selects nothing (as in stock `noodles-bam` and `htslib`) instead of failing the call; `MultiBamReader::new` rejects a contig whose length differs between the samples.

**Choosing the right pileup API** (on `WES_IL_N_1 chr20:1-20M`, **12T pre-opened vs 12T pre-opened**, CRC32 ON):
- **`pileup(...)` / `par_pileup*`** (**`142.0 ms`**): fluent `pysam`-style per-base columns (`base`, `qual`, `indel`, `RecordRef`) with 16-byte packed `SegmentEntry` and 64B `ActiveCursor` slab; **`2.53×`** faster than **12T pre-opened Rayon-sharded `rust-htslib`** (`360.0 ms`) and **`19.36×`** faster than **`rust-htslib set_threads(12)`** (`2,748.8 ms`).
- **`par_pileup_sites`**: site-jumping `PileupColumn` over discrete/clustered sites (deduplicates same-16kb-bin queries, skips gap bases and non-hitting read copies; **`54.3 ms`** vs `107.2 ms` best batched `rust-htslib` [`1.98×`] on 20k `38x` hotspot sites, and **`46.8 ms`** vs `49.2 ms` [`1.05×`] on 48.7k `7.7x` shallow sites without manual batching).
- **`par_depth` / `par_depth_windows`** (`1 line`): zero-copy `samtools depth` coverage via `O(N_reads + L)` in-place difference arrays + 1-op CIGAR fast path without per-column active-read buffering.
- **`par_windows_with`** (**`95.0 ms`**): zero-copy custom read-centric loops (**`1.11×`–`1.23×`** faster than **12T Rayon-sharded stock `noodles-bam`**: `105.5 ms` equal-bp / `116.7 ms` byte-win).
- **`MultiBamReader::par_pileup` / `par_pileup_sites`** (**`367.6 ms`** head-to-head; `301.0 ms` standalone): `O(depth)` streaming lockstep multi-sample `mpileup` over joint byte-balanced windows (**`3.43×`–`3.63×`** faster than 12T Rayon `rust-htslib`) and site-jumping cohort pileup (`par_pileup_sites`).

### 4. Batched VCF-Site Counting (`chr1:100`, `chr1:103`, ...)

Group clustered variant sites into `2–10 kb` batch intervals once, then pass `&batch_regions` in a single `par_fetch_regions` call so shared BGZF blocks inflate once, CRC32 verification stays ON, and non-target gap bases (`101`, `102`) are never stepped:

```rust
use noodles_bam_par::{ParallelReader, PlanConfig, RecordFilter};
use noodles_core::Region;

// Greedy 2–10 kb batches covering clustered sites (e.g. chr1:100 and chr1:103 -> chr1:100-103)
let batch_regions: Vec<Region> = vec!["chr1:100-103".parse()?, "chr1:5000-5120".parse()?];
let batch_sites: Vec<Vec<usize>> = vec![vec![100, 103], vec![5000, 5042, 5120]];

// Build once (verify_crc = true default) and pass all batches in ONE parallel call:
let reader = ParallelReader::builder("sample.bam")
    .filter(RecordFilter::mapped_primary())
    .plan_config(PlanConfig::default().with_target_chunk_bytes(1024 * 1024))
    .build()?;

let hits = reader.par_fetch_regions(&batch_regions, |_task, stream| {
    let mut local = Vec::new();
    stream.for_each_record(|orig_batch_idx, rec| {
        let _sites_in_batch = &batch_sites[orig_batch_idx];
        // Walk raw CIGAR once across `_sites_in_batch`
        if let Some(start) = rec.alignment_start().transpose()? {
            local.push((orig_batch_idx, start.get()));
        }
        Ok(())
    })?;
    Ok(local)
})?;
```

## General BAM I/O

Beyond analytics, the crate covers everyday BAM plumbing: writing, BAM-to-BAM filtering, streaming and custom sources.

- **`ParallelWriter`**: parallel `libdeflate` BGZF writer (`compression_level` `0..=12`, default `6`; `threads` / `thread_pool` / `batch_blocks` / `recompress`). Accepts any `sam::alignment::Record` (and implements `sam::alignment::io::Write`) or raw BAM record bytes (no `block_size`, length-checked only) via `write_raw_record`. Compression is pipelined: full batches are deflated on the pool in the background (a bounded number in flight) while the caller keeps encoding, and are written to the sink in order on the caller's thread (the sink needs no `Send`). A write or compression error can therefore surface on a later call or on `flush`/`finish`. Always call `finish()`; `Drop` only finalizes best-effort and ignores errors. After an error the writer refuses further writes.
- **Filtering / subsetting**: `ParallelReader::par_filter_to_writer` (whole file) and `par_query_to_writer` (regions; overlapping regions are merged so each record is written once, needs `.bai`/`.csi`) apply the reader's `RecordFilter` plus your predicate in parallel and write records in file order without decoding them. An input BGZF block whose whole payload is kept (contiguously, in order) is copied verbatim instead of being deflated again (it is still inflated and CRC-checked); such blocks keep the input's compression level, and each parallel chunk and each end of a copied run adds a short BGZF block. Use `ParallelWriterBuilder::recompress(true)` to always recompress at the writer's level instead (`ParallelWriter::copied_blocks()` reports how many blocks were copied). Both return `io::ErrorKind::Interrupted` when the reader's `CancelToken` fires, and any cancellation or error leaves the `ParallelWriter` failed (writes error, `Drop` appends no EOF marker), so a truncated output is never sealed as a complete BAM. The callback-style `par_*_ordered` APIs instead return `Ok` after delivering a strict prefix on cancel.
- **`StreamReader`** for `stdin`, pipes and sockets: any `std::io::Read` (need not be `Send`); inflate runs `read_ahead_batches` (default `3`) batches ahead on the global or a private Rayon pool. Push (`for_each_record` / `for_each_raw_record`) or pull (`raw_records()` / `records()` / `read_raw_record` / `read_record`). A cancelled reader returns `Interrupted` instead of an early end.
- **Custom sources**: implement `ReadAt` (`len` + `read_at`, short reads allowed) and use `ParallelReader::from_source(src, index)` / `from_source_unindexed(src)` / `ParallelReaderBuilder::from_source(src)`. Only `Vec<u8>` and `Arc<[u8]>` are provided; object-store readers are yours to implement.
- **Ordered streaming & pull iterators**: `par_fetch_regions_ordered` / `par_query_ordered` (and `par_chunks_ordered`) deliver results to a consumer in planning order with at most `max_in_flight` buffered; `ParallelReader::raw_records()` / `records()` iterate the whole file in order with bounded memory.
- **`RecordRefExt` decoding**: `decode_sequence_into`, `decode_quality_ascii_into` (Phred+33, empty if qualities are missing; `*_string_into` variants), `query_alignment_span_fast`; AVX2 with a scalar fallback.

```rust
use noodles_bam_par::{ParallelReader, ParallelWriter, RecordFilter};
use noodles_core::Region;

let reader = ParallelReader::builder("in.bam")
    .filter(RecordFilter::mapped_primary().min_mapq(20))
    .build()?;

// Whole-file BAM -> BAM filter (reader filter + your predicate).
let mut out = ParallelWriter::builder().compression_level(6).threads(12).build_from_path("out.bam")?;
out.write_header(reader.header())?;
let kept = reader.par_filter_to_writer(&mut out, |rec| Ok(rec.template_length().abs() < 1000))?;
out.finish()?;

// Region subset (needs an index).
let regions: Vec<Region> = vec!["chr20:1-1000000".parse()?, "chr20:900000-2000000".parse()?];
let mut sub = ParallelWriter::from_path("chr20.bam")?;
sub.write_header(reader.header())?;
reader.par_query_to_writer(&regions, &mut sub, |_rec| Ok(true))?;
sub.finish()?;
```

```rust
use noodles_bam_par::{RecordFilter, RecordRefExt, StreamReader};

// `cat sample.bam | my-tool`: any `std::io::Read` works (stdin, pipe, socket, ...).
let mut stream = StreamReader::builder()
    .filter(RecordFilter::mapped_primary().min_mapq(20))
    .threads(8)
    .build(std::io::stdin().lock())?;
let (mut seq, mut qual) = (Vec::new(), Vec::new());
stream.for_each_record(|rec| {
    rec.decode_sequence_into(&mut seq);
    rec.decode_quality_ascii_into(&mut qual); // FASTQ-style ASCII
    Ok(())
})?;
// Or pull owned records: `for rec in stream.raw_records() { let rec = rec?; ... }`
```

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

## Fair Release Benchmarks (12T vs 12T on AMD Ryzen 7 5800X, CRC32 ON, Exact Parity Verified)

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

## Verify, Examples, & Benchmarks

```bash
cargo clippy -p noodles-bam-par --all-targets -- -D warnings
cargo test -p noodles-bam-par --all-features
cargo doc -p noodles-bam-par --no-deps

# Crisp SDK examples
cargo run --release -p noodles-bam-par --example bam_par_count -- <sample.bam>
cargo run --release -p noodles-bam-par --example bam_par_depth -- <sample.bam> chr20:1-20000000
cargo run --release -p noodles-bam-par --example bam_par_pileup -- <sample.bam> chr20:1-20000000

# Full parity & A/B release benchmarks
cargo bench -p noodles-bam-par --bench bam_par_count -- <sample.bam> --threads 12
cargo bench -p noodles-bam-par --bench bam_par_pileup -- <sample.bam> --threads 12 --verify-region chr20:1-20000000 --verify-columns chr20:1-20000000
cargo bench -p noodles-bam-par --bench bam_par_pileup -- <tumor.bam> --normal <normal.bam> --threads 12 --verify-region chr20:1-20000000 --verify-mpileup chr20:1-20000000
cargo bench -p noodles-bam-par --bench bam_par_vcf_count -- <sample.bam> --threads 12 --count 50000
```

## Under the Hood: How It Makes BAM Loading Faster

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
