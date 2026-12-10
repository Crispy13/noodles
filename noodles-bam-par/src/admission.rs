//! Exact reproduction of htslib's `bam_plp` read admission (`max_depth` / `maxcnt`).
//!
//! htslib decides in `bam_plp_push` whether a read enters the pileup buffer:
//!
//! ```text
//! if (iter->tid == b->core.tid && iter->pos == b->core.pos && iter->mp->cnt > iter->maxcnt) drop;
//! ...
//! if (iter->tail->end > iter->pos || iter->tail->b.core.tid > iter->tid) append;
//! ```
//!
//! # Rule H (per contig, reads in file order, after the user filter, unmapped / `tid < 0` skipped)
//!
//! * The first read (R1) at each start `P` is always kept, because `iter->pos != P` while it is
//!   pushed. Exception: the iterator starts at `tid 0, pos 0` (`calloc`), so for contig 0 every
//!   read at `P == 0`, R1 included, goes through the generic check below (R1 is dropped iff
//!   `maxcnt == 0`, and is then "not kept" if it has zero span).
//! * A later read at `P` is dropped iff `#(kept reads with end0 >= P) >= maxcnt` (`mp->cnt` is the
//!   list length plus one sentinel, and reads are only removed while emitting column
//!   `iter->pos`; `end0 = start0 + ref_span` is exclusive, so a read whose last base is `P - 1`
//!   still counts).
//! * A read that is not dropped is appended only if `end > iter->pos`; a zero-span non-R1 read at
//!   `P` is therefore *not kept* and never counts. A zero-span R1 *is* kept and counts for later
//!   reads at the same `P` only (its `end0 == P`).
//! * Column depth can exceed `maxcnt`. `maxcnt >= i32::MAX` is treated as unlimited.
//!
//! This module has no dependency on windowing or threading: feed it the reads of one contig in file
//! order and it returns the htslib verdict per read, so any partition of the work that streams the
//! same reads reproduces the same kept set.
//!
//! # Index-query streams
//!
//! A stream that starts mid-contig (from an index query for the leaf `[Yq, Yq + 2^min_shift)`) is
//! a file-order *suffix* of the contig's reads that contains every read with `end0 > Yq`. A start
//! `P` is *complete* iff `P >= Yq + 1`: every read with `end0 >= P` and start `<= P` is present
//! (anything missing has `end0 <= Yq < P`), and so are all reads at start `P`. Reads at incomplete
//! starts get [`Verdict::Unknown`]; for complete starts the exact counts `K` (Keep verdicts with
//! `end0 >= P`) and `U` (Unknown verdicts with `end0 >= P`) bracket the true count in
//! `[K, K + U]`, which decides Drop (`K >= maxcnt`), Keep (`K + U < maxcnt`) or Unknown.
//! Callers pass `complete_from = Some(Yq + 1)`.

// Allowed until the pileup engines consume this module: wired in stage 3.
#![allow(dead_code)]

use std::{cmp::Reverse, collections::BinaryHeap};

/// `maxcnt` values at or above this are "unlimited" (htslib passes an `int`).
const UNLIMITED: usize = i32::MAX as usize;
/// Queues are compacted when they exceed `max(2 * last exact count, MIN_COMPACT)` entries.
const MIN_COMPACT: usize = 1024;

/// The htslib outcome of one read, see the [module docs](self).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum Verdict {
    /// Appended to the pileup buffer: the read is part of every column it covers.
    Keep,
    /// Dropped by the `maxcnt` check.
    Drop,
    /// Passed the `maxcnt` check but not appended (zero reference span, not the first read at its
    /// start). Never part of any column, never counts. Also returned for zero-span reads that were
    /// either dropped or not appended (both are "not kept"; the distinction cannot matter).
    NotKept,
    /// Only for index-query streams: whether htslib kept this read cannot be decided from the
    /// stream alone. Columns covered by it are uncertain, see [`Admission::is_certain`].
    Unknown,
}

/// Multiset of `end0` values of live (potentially counted) reads, with lazy exact counting.
///
/// `len()` is an upper bound of `#(end0 >= P)`; [`EndQueue::exact`] prunes expired entries (valid
/// because `P` never decreases within a contig) and returns the exact count. Pruning happens at
/// most once per distinct `P` and, apart from that, only when the queue has grown past twice its
/// last exact size, so memory stays within a constant factor of the live set.
#[derive(Debug)]
struct EndQueue {
    heap: BinaryHeap<Reverse<u64>>,
    /// `len()` is exact for this `P` (all entries `>= P`). `u64::MAX` = none.
    pruned_for: u64,
    compact_at: usize,
}

impl EndQueue {
    fn new() -> Self {
        Self {
            heap: BinaryHeap::new(),
            pruned_for: u64::MAX,
            compact_at: MIN_COMPACT,
        }
    }

    fn clear(&mut self) {
        self.heap.clear();
        self.pruned_for = u64::MAX;
        self.compact_at = MIN_COMPACT;
    }

    /// Upper bound of the number of entries with `end0 >= P` for the current `P`.
    #[inline(always)]
    fn len(&self) -> usize {
        self.heap.len()
    }

    /// Exact number of entries with `end0 >= p`. `p` must not decrease between calls.
    #[inline]
    fn exact(&mut self, p: u64) -> usize {
        if self.pruned_for != p {
            self.prune(p);
        }
        self.heap.len()
    }

    #[cold]
    fn prune(&mut self, p: u64) {
        while let Some(&Reverse(e)) = self.heap.peek() {
            if e >= p {
                break;
            }
            self.heap.pop();
        }
        self.pruned_for = p;
        self.compact_at = (2 * self.heap.len()).max(MIN_COMPACT);
    }

    /// Bulk prune for the memory bound: when the queue has doubled since the last prune most
    /// entries are typically expired, so an O(n) filter + heapify beats n pops.
    #[cold]
    fn compact(&mut self, p: u64) {
        let mut v = std::mem::take(&mut self.heap).into_vec();
        v.retain(|&Reverse(e)| e >= p);
        self.heap = BinaryHeap::from(v);
        self.pruned_for = p;
        self.compact_at = (2 * self.heap.len()).max(MIN_COMPACT);
    }

    /// Adds `end0` (always `>= p`, the start of the read being admitted).
    #[inline(always)]
    fn push(&mut self, end0: u64, p: u64) {
        debug_assert!(end0 >= p);
        self.heap.push(Reverse(end0));
        if self.heap.len() > self.compact_at {
            self.compact(p);
        }
    }
}

/// Per-contig htslib read admission state machine.
///
/// ```text
/// let mut a = Admission::new(max_depth);
/// a.begin_contig(tid, None);                 // stream starts at the contig's first record
/// for read in reads_in_file_order {          // mapped, tid >= 0, passed the user filter
///     match a.admit(start0, end0) { Verdict::Keep => ..., _ => ... }
/// }
/// ```
///
/// `admit` is O(1) amortized (a heap push and a length compare) while the live depth stays
/// below `maxcnt`; once the upper bound reaches `maxcnt` the exact count is recomputed at most
/// once per distinct start.
#[derive(Debug)]
pub(crate) struct Admission {
    maxcnt: usize,
    unlimited: bool,
    /// `true` iff the contig is `tid 0` and the stream is complete (iterator starts at 0/0).
    quirk0: bool,
    complete_from: Option<u64>,
    cur_p: u64,
    have_cur: bool,
    known: EndQueue,
    unknown: EndQueue,
    unknown_max_end0: u64,
    unknown_min_start0: u64,
}

impl Admission {
    /// `maxcnt` is htslib's `bam_plp_set_maxcnt` (default 8000). `>= i32::MAX` means unlimited.
    pub(crate) fn new(maxcnt: usize) -> Self {
        Self {
            maxcnt,
            unlimited: maxcnt >= UNLIMITED,
            quirk0: false,
            complete_from: None,
            cur_p: 0,
            have_cur: false,
            known: EndQueue::new(),
            unknown: EndQueue::new(),
            unknown_max_end0: 0,
            unknown_min_start0: u64::MAX,
        }
    }

    /// Starts a new contig stream (resets all state, keeps allocations).
    ///
    /// * `complete_from == None`: the stream begins at the contig's first record, so every verdict
    ///   is exact (including the `tid 0 / pos 0` iterator quirk).
    /// * `complete_from == Some(q)`: an index-query stream; starts `>= q` are complete (stage 3
    ///   passes `q = Yq + 1`, `Yq` being the query leaf start), earlier starts yield
    ///   [`Verdict::Unknown`]. The first-read-at-start rule is only applied to complete starts and
    ///   the `tid 0 / pos 0` quirk is not (a suffix stream is never the start of the iterator).
    pub(crate) fn begin_contig(&mut self, tid: usize, complete_from: Option<u64>) {
        self.quirk0 = tid == 0 && complete_from.is_none();
        self.complete_from = complete_from;
        self.cur_p = 0;
        self.have_cur = false;
        self.known.clear();
        self.unknown.clear();
        self.unknown_max_end0 = 0;
        self.unknown_min_start0 = u64::MAX;
    }

    /// Admits the next read of the contig (file order: `start0` non-decreasing). `end0 =
    /// start0 + reference span` of the effective CIGAR, exclusive, `end0 >= start0`.
    #[inline]
    pub(crate) fn admit(&mut self, start0: u64, end0: u64) -> Verdict {
        debug_assert!(end0 >= start0);
        debug_assert!(
            !self.have_cur || start0 >= self.cur_p,
            "reads must be start-sorted"
        );
        let has_span = end0 > start0;
        let new_start = !(self.have_cur && self.cur_p == start0);
        self.cur_p = start0;
        self.have_cur = true;
        let complete = self.complete_from.is_none_or(|q| start0 >= q);
        // First read at this start; the iterator quirk makes every read at tid0:0 "generic".
        let r1 = new_start && !(self.quirk0 && start0 == 0);

        if self.unlimited {
            return if complete {
                if r1 || has_span {
                    Verdict::Keep
                } else {
                    Verdict::NotKept
                }
            } else if has_span {
                Verdict::Keep
            } else {
                // Zero span: kept iff it is the true R1 of its start, which a suffix stream
                // cannot tell. It never shows up in a column, so nothing is tracked.
                Verdict::Unknown
            };
        }

        if !complete {
            if has_span {
                self.track_unknown(start0, end0);
            }
            return Verdict::Unknown;
        }
        if r1 {
            self.known.push(end0, start0);
            return Verdict::Keep;
        }
        // Generic check: the true count of kept reads with end0 >= P lies in [K, K + U].
        if self.known.len() + self.unknown.len() < self.maxcnt {
            return self.not_dropped(start0, end0, has_span);
        }
        let k = self.known.exact(start0);
        if k >= self.maxcnt {
            return Verdict::Drop;
        }
        let u = self.unknown.exact(start0);
        if k + u < self.maxcnt {
            return self.not_dropped(start0, end0, has_span);
        }
        if has_span {
            self.track_unknown(start0, end0);
            Verdict::Unknown
        } else {
            Verdict::NotKept
        }
    }

    #[inline(always)]
    fn not_dropped(&mut self, start0: u64, end0: u64, has_span: bool) -> Verdict {
        if has_span {
            self.known.push(end0, start0);
            Verdict::Keep
        } else {
            Verdict::NotKept
        }
    }

    #[inline]
    fn track_unknown(&mut self, start0: u64, end0: u64) {
        self.unknown.push(end0, start0);
        self.unknown_max_end0 = self.unknown_max_end0.max(end0);
        self.unknown_min_start0 = self.unknown_min_start0.min(start0);
    }

    /// Whether column `col` (0-based) has exactly the htslib content, given that **every read
    /// with start `<= col` has already been admitted** (call it at the earliest after the last
    /// such read; reads admitted later only affect later or not-yet-certain columns).
    ///
    /// A column is certain iff no [`Verdict::Unknown`] read (with non-zero span) covers it, i.e.
    /// `col >= max end0 of Unknown reads`; and, for a suffix stream, `col >= Yq` (reads covering
    /// `col` all have `end0 > col >= Yq` and are therefore in the stream; for `col < Yq` some
    /// could be missing). Columns of a complete stream are always certain.
    #[inline]
    pub(crate) fn is_certain(&self, col: u64) -> bool {
        self.complete_from
            .is_none_or(|q| col >= q.saturating_sub(1))
            && col >= self.unknown_max_end0
    }

    /// Number of queued `end0` entries (memory-bound checks in tests).
    #[cfg(test)]
    pub(crate) fn queue_len(&self) -> usize {
        self.known.len() + self.unknown.len()
    }

    /// Smallest start of an [`Verdict::Unknown`] read with non-zero span, if any.
    #[inline]
    pub(crate) fn unknown_min_start0(&self) -> Option<u64> {
        (self.unknown_min_start0 != u64::MAX).then_some(self.unknown_min_start0)
    }

    /// Largest `end0` (exclusive) of an [`Verdict::Unknown`] read with non-zero span, if any.
    /// Every column `>= ` this value is not covered by an Unknown read.
    #[inline]
    pub(crate) fn unknown_max_end0(&self) -> Option<u64> {
        (self.unknown_max_end0 != 0).then_some(self.unknown_max_end0)
    }
}
