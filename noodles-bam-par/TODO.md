# TODO

## I/O and planning

- **Whole-file planning cost on large WGS `.bai`, and file-order chunk scheduling**: planning walks the whole index before the first chunk starts, and chunks are handed out in file order. Both add start-up latency and a tail on 100 GB-class inputs.
- **`raw_records()` on unindexed long-read BAMs**: about 190 ms of planning with 512 KiB targets (0.78x vs stock). Use a larger chunk target when records are long.

## Index (upstream)

- **`noodles-csi` `BinnedIndex` sets each bin's `loffset` from the bin's own subtree**, not from the first record overlapping the bin's first window (CSI spec, htslib). Its own `query` is still affected: it can miss long reads that sit in higher bins (confirmed with real htslib: 78 of 400 random windows lost). This crate works around it: `query_index_fast` ignores the `loffset`s of a CSI that shows no spec-style `loffset` in the leaves near the query or among the first leaf bins of the contig (`csi_offsets_cover_overlaps`) and reads the chunks of the ancestor bins from their start. That costs extra blocks on deep data; a spec-style (htslib) CSI or a BAI avoids it. Still report upstream.

## Pileup

- **Checkpoint cache for deep regions**: a task that cannot decide admission restarts from further back and replays; with deep piles this is O(D^2 / W). Caching admission state at leaf boundaries would make restarts O(D).
- **Adaptive initial look-back for long-read windows**: the look-back starts at a fixed size and grows 4x per attempt, so 20-60 kb reads can need several restarts. Start from the read-length scale seen in the index or the first chunk.
- **Restarts at sites just past a leaf start** cost a 1-leaf look-back (+10% on a 4-sample 20k-site panel, multi-BAM). Options: share the look-back across samples, or a small linear-index-guided look-back.

## Verification

- **TSan has not been run**: needs `rustup component add rust-src --toolchain nightly`, then `scripts/verify_strict.sh --sanitizers`.
