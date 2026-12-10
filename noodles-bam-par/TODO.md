# TODO

## I/O and planning

- **Compressed-block pass-through in `par_query_to_writer`** when the predicate keeps every record of a chunk: copy the BGZF blocks instead of inflate + deflate. Large saving for "subset by region" workloads.
- **Whole-file planning cost on large WGS `.bai`, and file-order chunk scheduling**: planning walks the whole index before the first chunk starts, and chunks are handed out in file order. Both add start-up latency and a tail on 100 GB-class inputs.
- **`raw_records()` on unindexed long-read BAMs**: about 190 ms of planning with 512 KiB targets (0.78x vs stock). Use a larger chunk target when records are long.
- **`sync.rs` plausibility accepts a CG placeholder only as exactly `[kS, N]`**: htslib accepts any stored CIGAR when `CG:B,I` is present (see `effective_cigar`), but the unindexed-sync plausibility check only waives the query-length test for exactly `[l_seq S, N]`. A CG record with another shape is rejected as a record start.

## Index (upstream)

- **`noodles-csi` `BinnedIndex` sets each bin's `loffset` from the bin's own subtree**, not from the first overlapping record (CSI spec, htslib). Queries on noodles-built CSIs can miss long reads that sit in higher bins. Confirmed with real htslib: `fetch` over a noodles-built CSI loses reads in 78 of 400 random windows that a htslib-built BAI/CSI returns, and the pileup APIs inherit the loss. Report upstream; it cannot be fixed in this crate (htslib-built CSIs and noodles-built BAIs are fine).

## Pileup

- **Checkpoint cache for deep regions**: a task that cannot decide admission restarts from further back and replays; with deep piles this is O(D^2 / W). Caching admission state at leaf boundaries would make restarts O(D).
- **Adaptive initial look-back for long-read windows**: the look-back starts at a fixed size and grows 4x per attempt, so 20-60 kb reads can need several restarts. Start from the read-length scale seen in the index or the first chunk.
- **Restarts at sites just past a leaf start** cost a 1-leaf look-back (+10% on a 4-sample 20k-site panel, multi-BAM). Options: share the look-back across samples, or a small linear-index-guided look-back.

## Verification

- **TSan has not been run**: needs `rustup component add rust-src --toolchain nightly`, then `scripts/verify_strict.sh --sanitizers`.
