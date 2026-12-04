# Roadmap: `noodles-bam-par` & Parallel `noodles` Extensions

## Phase 1 — Tier 1 Speed & Zero-Conflict Architecture (In Progress)
- [x] Zero-conflict sibling workspace crate `noodles-bam-par` (+1 line in root `Cargo.toml`, zero edits to `noodles-bam`)
- [x] Extension trait `RecordRefExt` (zero-alloc `alignment_span_fast` / `alignment_end_fast`, no `Box<dyn Cigar>`)
- [x] 32-byte raw BAM header `RecordFilter` pushdown (`exclude_flags`, `include_flags`, `min_mapq`)
- [x] O(1) BGZF sync + deterministic 4-record BAM boundary sync (`plan_unindexed_range` for unsorted/unindexed BAMs & huge unmapped tails)
- [x] Optional Unix `IoMode::Mmap` + `madvise` (`MADV_SEQUENTIAL` / `MADV_RANDOM`) alongside `IoMode::Pread`

---

## Phase 2 — Production Hardening & Bioinformatics Features
- [ ] **Unified `.bai` + `.csi` support (`noodles_bam::Index`)**
  - Auto-discover `.bam.bai`, `.bai`, `.bam.csi`, `.csi`.
  - Support chromosomes `> 512 Mb` (`samtools index -c`) in `planner.rs` (`plan_whole_file`, `plan_regions`, `plan_windows`).
- [ ] **Zero-panic hardening & malformed BAM audit**
  - Eliminate all remaining internal `.unwrap()` / `.expect()` calls across `block_stream.rs`, `planner.rs`, `reader.rs`, and `sync.rs`.
  - Checked `u16::try_from(uoffset)` for boundary 65,536-byte uncompressed BGZF blocks.
  - Explicit fuzz & regression tests: 0-read BAMs, 0-contig BAMs, missing seq (`l_seq = 0`), missing quals (`0xFF`), placed unmapped reads (`UNMAPPED` with `tid >= 0`), `CG:B,I` long CIGARs (`> 65,535` ops), truncated BGZF blocks, and non-monotonic `.bai` entries.
- [ ] **Atomic early cancellation across Rayon workers**
  - Shared `AtomicBool` so if any worker hits a corrupt BGZF/BAM record or user error on a 100+ GB file, all other Rayon workers abort immediately instead of finishing remaining chunks.
- [ ] **Owned conversion & zero-copy aux-tag ergonomics (`RecordRefExt`)**
  - `RecordRefExt::to_record(&self) -> io::Result<noodles_bam::Record>` (single `memcpy` conversion when callers retain records past a closure invocation).
  - Fast zero-copy aux-tag lookup (`find_tag_bytes`, `nm()`, `md()`, `rg()`, `rx()`, `mc()`) directly over `rec.data().as_bytes()` without full tag-map iteration overhead.
- [ ] **Parallel BAM/BGZF writer (`ParallelWriter`) + on-the-fly `.bai`/`.csi` indexing**
  - Per-worker Rayon serialization of BAM records into 64 KiB uncompressed buffers + parallel `libdeflater::Compressor` compression.
  - Sequential ordered flush of pre-compressed BGZF frames with automatic virtual-position capture to emit `.bai`/`.csi` alongside the BAM (like `samtools --write-index`).
- [ ] **Umbrella `noodles` crate integration & optional CLI polish**
  - Optional re-export behind `bam-parallel` in the top-level `noodles` crate if desired.
  - Exposing `par_query_unmapped` for dedicated unmapped-tail pipelines.

---

## Phase 3 — Cross-Format Parallel Engine (`noodles-bgzf`, `noodles-vcf`, `noodles-bcf`)
- [ ] **Extract generic BGZF `BlockStream` & `IoMode` into a shared crate / `noodles-bgzf-par`**
  - Decouple generic `(VirtualPosition, block_slice)` decompression + CRC32 + `Mmap`/`Pread` + unindexed BGZF sync from BAM-specific record parsing.
- [ ] **`.tbi` / `.csi` byte-weighted planner & line/record framing for `noodles-vcf` (`.vcf.gz`)**
  - Split indexed `.vcf.gz` files on `.tbi`/`.csi` virtual offsets (or newline-synced BGZF sync for unindexed `.vcf.gz`) and yield zero-copy VCF record lines across Rayon workers.
- [ ] **`.csi` byte-weighted planner & record framing for `noodles-bcf` (`.bcf`)**
  - Binary `[l_shared: u32][l_indiv: u32]` record framing over shared BGZF `BlockStream`, enabling 5×–10× parallel cohort genotype/INFO scanning.
