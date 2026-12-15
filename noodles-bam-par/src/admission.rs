//! Exact reproduction of htslib's `bam_plp` read admission (`max_depth` / `maxcnt`), applied per
//! fetched region.
//!
//! htslib decides in `bam_plp_push` whether a read enters the pileup buffer:
//!
//! ```text
//! if (iter->tid == b->core.tid && iter->pos == b->core.pos && iter->mp->cnt > iter->maxcnt) drop;
//! ...
//! if (iter->tail->end > iter->pos || iter->tail->b.core.tid > iter->tid) append;
//! ```
//!
//! # Rule H (per fetch, reads in file order, after the user filter, unmapped / `tid < 0` skipped)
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
//! This module has no dependency on windowing or threading: feed an [`Admission`] the reads of
//! one fetch in file order and it returns the htslib verdict per read.
//!
//! # One fetch per region
//!
//! `PileupConfig::max_depth` is the `max_depth` of a rust-htslib `fetch(region)` + `pileup()`: the
//! iterator sees only the reads `fetch` returns for the region the caller asked for, i.e. the
//! mapped reads that pass the reader's filter and overlap the region by htslib's test
//! `start0 < region_end0_exclusive && max(end0, start0 + 1) > region_start0`, in file order, and
//! it is created fresh for every fetch (so the `tid 0 / pos 0` quirk applies to each fetch on
//! contig 0). Regions that overlap are one fetch (their union), regions that only touch are
//! separate fetches. [`FetchAdmission`] applies the overlap test and keeps one [`Admission`] per
//! fetch of a task, so the result never depends on how the work is split into windows or tasks.
//!
//! # Index-query streams
//!
//! A task's stream comes from an index query for the leaf `[Yq, Yq + 2^min_shift)` (or several
//! queries, one per tile). It contains every read with `end0 > Yq`, so for a fetch region that
//! starts at or after `Yq` it holds every read of the fetch: [`Complete::All`]. Only a fetch that
//! began before the stream (the first fetch of a window or of a continuation piece of a split
//! region) sees a file-order *suffix* of its reads. For it a start `P` is *complete* iff
//! `P >= Yq + 1`: every read with `end0 >= P` and start `<= P` is present (anything missing has
//! `end0 <= Yq < P`), and so are all reads at start `P`. Reads at incomplete starts get
//! [`Verdict::Unknown`]; for complete starts the exact counts `K` (Keep verdicts with
//! `end0 >= P`) and `U` (Unknown verdicts with `end0 >= P`) bracket the true count in
//! `[K, K + U]`, which decides Drop (`K >= maxcnt`), Keep (`K + U < maxcnt`) or Unknown. Such a
//! suffix stream is [`Complete::From`]`(Yq + 1)`; callers re-read it from further back (at most
//! to the leaf of the fetch's start, where it is [`Complete::All`]) if a column cannot be
//! certified, see [`Admission::is_certain`].

use std::{
    cmp::Reverse,
    collections::{BinaryHeap, VecDeque},
};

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
///
/// While `maxcnt` is large compared with the live depth the exact count is rarely needed, so the
/// entries are kept in a plain vector (a push is a store, a prune a filter); once a prune finds a
/// live set of [`HEAP_SWITCH`] entries or more, or when `maxcnt` is small to begin with, they live
/// in a min-heap where pruning pops only the expired entries.
///
/// A queue that is cleared with a *floor* starts in a prefix phase: the caller guarantees that
/// every entry is `>= floor` (a fetch region starting at `floor` only ever pushes ends of reads
/// that overlap it), so while `P <= floor` no entry can expire. Pushes then only store into
/// the vector, whatever the mode, and [`EndQueue::exact`] is `len()` without a prune. The first
/// call with `P > floor` leaves the prefix and continues as above.
#[derive(Debug)]
struct EndQueue {
    heap: BinaryHeap<Reverse<u64>>,
    vec: Vec<u64>,
    /// Entries are in `vec` (unordered) instead of `heap`.
    vec_mode: bool,
    /// `len()` is exact for this `P` (all entries `>= P`). `u64::MAX` = none.
    pruned_for: u64,
    compact_at: usize,
    /// In the prefix phase: every entry is `>= floor`, and all of them are in `vec`.
    in_prefix: bool,
    floor: u64,
}

/// A live set of this many entries (after a prune) moves a vector queue to the heap.
const HEAP_SWITCH: usize = 128;
/// `maxcnt` at or below this starts in heap mode (its exact count is needed constantly).
const VEC_MODE_MIN_MAXCNT: usize = 1024;

impl EndQueue {
    fn new() -> Self {
        Self {
            heap: BinaryHeap::new(),
            vec: Vec::new(),
            vec_mode: false,
            pruned_for: u64::MAX,
            compact_at: MIN_COMPACT,
            in_prefix: false,
            floor: 0,
        }
    }

    /// Empties the queue. `floor = Some(f)`: every entry pushed from now on is `>= f`, which
    /// starts the prefix phase (see the type docs).
    fn clear(&mut self, vec_mode: bool, floor: Option<u64>) {
        self.heap.clear();
        self.vec.clear();
        self.vec_mode = vec_mode;
        self.pruned_for = u64::MAX;
        self.compact_at = MIN_COMPACT;
        self.in_prefix = floor.is_some();
        self.floor = floor.unwrap_or(0);
    }

    /// Ends the prefix phase at the first `p > floor`: the entries move to the structure of the
    /// current mode, pruned for `p`.
    #[cold]
    fn leave_prefix(&mut self, p: u64) {
        self.in_prefix = false;
        if self.vec_mode {
            self.compact(p);
        } else {
            let v: Vec<Reverse<u64>> = self
                .vec
                .drain(..)
                .filter(|&e| e >= p)
                .map(Reverse)
                .collect();
            self.heap = BinaryHeap::from(v);
            self.pruned_for = p;
            self.compact_at = (2 * self.heap.len()).max(MIN_COMPACT);
        }
    }

    /// Whether the entries live in the heap (memory and path checks in tests).
    #[cfg(test)]
    fn uses_heap(&self) -> bool {
        !self.in_prefix && !self.vec_mode
    }

    /// Upper bound of the number of entries with `end0 >= P` for the current `P`.
    #[inline(always)]
    fn len(&self) -> usize {
        // One of the two is always empty.
        self.vec.len() + self.heap.len()
    }

    /// Exact number of entries with `end0 >= p`. `p` must not decrease between calls.
    #[inline]
    fn exact(&mut self, p: u64) -> usize {
        if self.in_prefix {
            if p <= self.floor {
                // Every entry is `>= floor >= p`.
                return self.vec.len();
            }
            self.leave_prefix(p);
        }
        if self.pruned_for != p {
            self.prune(p);
        }
        self.len()
    }

    #[cold]
    fn prune(&mut self, p: u64) {
        if self.vec_mode {
            self.compact(p);
            return;
        }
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
    /// entries are typically expired, so an O(n) filter (+ heapify) beats n pops.
    #[cold]
    fn compact(&mut self, p: u64) {
        if self.vec_mode {
            self.vec.retain(|&e| e >= p);
            if self.vec.len() >= HEAP_SWITCH {
                self.heap = BinaryHeap::from(self.vec.drain(..).map(Reverse).collect::<Vec<_>>());
                self.vec_mode = false;
            }
        } else {
            let mut v = std::mem::take(&mut self.heap).into_vec();
            v.retain(|&Reverse(e)| e >= p);
            self.heap = BinaryHeap::from(v);
        }
        self.pruned_for = p;
        self.compact_at = (2 * self.len()).max(MIN_COMPACT);
    }

    /// Adds `end0` (always `>= p`, the start of the read being admitted).
    #[inline(always)]
    fn push(&mut self, end0: u64, p: u64) {
        debug_assert!(end0 >= p);
        if self.in_prefix {
            if p <= self.floor {
                debug_assert!(end0 >= self.floor);
                self.vec.push(end0);
                return;
            }
            self.leave_prefix(p);
        }
        if self.vec_mode {
            self.vec.push(end0);
            if self.vec.len() > self.compact_at {
                self.compact(p);
            }
        } else {
            self.heap.push(Reverse(end0));
            if self.heap.len() > self.compact_at {
                self.compact(p);
            }
        }
    }
}

/// Which read starts of a fetch stream are *complete* (see the [module docs](self)).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) enum Complete {
    /// The stream holds every read of the fetch from its first one: every verdict is exact,
    /// including the `tid 0 / pos 0` iterator quirk.
    All,
    /// An index-query stream that began before the fetch's first read: starts `>= q` (0-based)
    /// are complete. Callers pass `q = Yq + 1` where `Yq` is the 0-based start of the query leaf.
    From(u64),
}

/// Per-fetch htslib read admission state machine.
///
/// ```text
/// let mut a = Admission::new(max_depth);
/// a.begin_fetch(tid, Complete::All, region_start0);  // the stream holds every read of the fetch
/// for read in reads_of_the_fetch_in_file_order {      // mapped, passed the user filter, overlap the region
///     match a.admit(start0, end0) { Verdict::Keep => ..., _ => ... }
/// }
/// ```
///
/// `admit` is O(1) amortized (a queue push and a length compare) while the live depth stays
/// below `maxcnt`; once the upper bound reaches `maxcnt` the exact count is recomputed at most
/// once per distinct start.
#[derive(Debug)]
pub(crate) struct Admission {
    maxcnt: usize,
    unlimited: bool,
    /// `true` iff the contig is `tid 0` and the stream is complete (iterator starts at 0/0).
    quirk0: bool,
    /// `true` iff every start is complete ([`Complete::All`]).
    all_complete: bool,
    /// Starts `>= complete_from` are complete (`0` for [`Complete::All`]).
    complete_from: u64,
    /// Start of the previously admitted read (`u64::MAX` = none yet).
    cur_p: u64,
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
            all_complete: true,
            complete_from: 0,
            cur_p: u64::MAX,
            known: EndQueue::new(),
            unknown: EndQueue::new(),
            unknown_max_end0: 0,
            unknown_min_start0: u64::MAX,
        }
    }

    /// Changes `maxcnt` (the next [`Self::begin_fetch`] resets all other state), so pooled
    /// instances can be reused across calls with different configurations.
    pub(crate) fn set_maxcnt(&mut self, maxcnt: usize) {
        self.maxcnt = maxcnt;
        self.unlimited = maxcnt >= UNLIMITED;
    }

    /// Starts a new fetch stream (resets all state, keeps allocations). The stream must hold
    /// only reads that overlap the fetch region, whose first base is `region_start0` (0-based), by
    /// htslib's overlap test.
    ///
    /// * [`Complete::All`]: the stream holds every read of the fetch, so every verdict is exact
    ///   (including the `tid 0 / pos 0` iterator quirk).
    /// * [`Complete::From`]: an index-query suffix stream; starts below `q` yield
    ///   [`Verdict::Unknown`]. The first-read-at-start rule is only applied to complete starts and
    ///   the `tid 0 / pos 0` quirk not at all (a suffix is never the start of the iterator).
    ///
    /// `region_start0` changes only the work, never a verdict: every read of the stream has
    /// `end0 > region_start0`, or is a zero-span read at `start0 >= region_start0`, so while the
    /// reads start at or before `region_start0` every kept read still counts and the end queues
    /// need no pruning (see [`EndQueue`]). For a one-base region that holds for every read.
    pub(crate) fn begin_fetch(&mut self, tid: usize, complete: Complete, region_start0: u64) {
        self.begin(tid, complete, Some(region_start0));
    }

    /// [`Self::begin_fetch`] without the overlap guarantee (a whole contig, as the tests feed it):
    /// the end queues are pruned from the first read on.
    #[cfg(test)]
    pub(crate) fn begin_contig(&mut self, tid: usize, complete: Complete) {
        self.begin(tid, complete, None);
    }

    /// Whether the end queue of the kept reads has switched to its heap.
    #[cfg(test)]
    pub(crate) fn known_uses_heap(&self) -> bool {
        self.known.uses_heap()
    }

    fn begin(&mut self, tid: usize, complete: Complete, floor: Option<u64>) {
        self.quirk0 = tid == 0 && matches!(complete, Complete::All);
        (self.all_complete, self.complete_from) = match complete {
            Complete::All => (true, 0),
            Complete::From(q) => (false, q),
        };
        self.cur_p = u64::MAX;
        let vec_mode = self.maxcnt > VEC_MODE_MIN_MAXCNT;
        self.known.clear(vec_mode, floor);
        self.unknown.clear(vec_mode, floor);
        self.unknown_max_end0 = 0;
        self.unknown_min_start0 = u64::MAX;
    }

    /// Admits the next read of the fetch (file order: `start0` non-decreasing). `end0 =
    /// start0 + reference span` of the effective CIGAR, exclusive, `end0 >= start0`.
    #[inline]
    pub(crate) fn admit(&mut self, start0: u64, end0: u64) -> Verdict {
        debug_assert!(end0 >= start0);
        debug_assert!(
            self.cur_p == u64::MAX || start0 >= self.cur_p,
            "reads must be start-sorted"
        );
        let has_span = end0 > start0;
        let new_start = self.cur_p != start0;
        self.cur_p = start0;
        let complete = start0 >= self.complete_from;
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
    /// `col >= max end0 of Unknown reads`; and, for a suffix stream, `col >= Yq` (`Yq = q - 1`:
    /// reads covering `col >= Yq` all have `end0 > Yq` and are therefore in the stream; for
    /// `col < Yq` some could be missing). Columns of a complete stream are always certain.
    #[inline]
    pub(crate) fn is_certain(&self, col: u64) -> bool {
        self.all_complete
            || (col >= self.unknown_max_end0 && col >= self.complete_from.saturating_sub(1))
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
    #[cfg(test)]
    #[inline]
    pub(crate) fn unknown_max_end0(&self) -> Option<u64> {
        (self.unknown_max_end0 != 0).then_some(self.unknown_max_end0)
    }
}

/// One fetch region of a task: 1-based inclusive `[start, end]`, as the caller asked for it
/// (overlapping regions already merged into their union).
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub(crate) struct Seg {
    pub(crate) start: usize,
    pub(crate) end: usize,
}

/// The admission of one stream (one sample of one task) over the task's fetch regions.
///
/// Every read is tested against the regions with htslib's overlap test and fed to the
/// [`Admission`] of each region it overlaps, never to another one. [`Self::admit`] reports
/// whether the read is kept for at least one region and lists the regions it was *not* kept for
/// in [`Self::not_kept`]; a column of region `s` must only contain the reads that were kept for
/// `s`.
///
/// The regions are sorted and disjoint. Only the first one can start before the stream (its
/// verdicts are then a suffix, see the [module docs](self)); every other region is complete.
/// Admissions are created lazily with the first read that overlaps the region and recycled once
/// the reads have moved past it, so a task with many regions holds a handful of them. Each one
/// is started with its region's first base ([`Admission::begin_fetch`]), so the reads that start
/// at or before it (all of them, for a one-base site) need no pruning of the end queues.
#[derive(Debug)]
pub(crate) struct FetchAdmission {
    maxcnt: usize,
    unlimited: bool,
    tid: usize,
    segs: Vec<Seg>,
    /// `Some(q)`: the first region's stream is a suffix whose complete starts are `>= q`.
    first_from: Option<u64>,
    /// Admissions of regions `base..base + slots.len()`.
    slots: VecDeque<Admission>,
    base: usize,
    pool: Vec<Admission>,
    /// First region whose end is `>=` the start of the last admitted read (reads are start-sorted).
    cursor: usize,
    /// Regions (indices into the task's region list) the last admitted read was not kept for.
    /// Only filled when [`Self::admit`] returns `true`.
    pub(crate) not_kept: Vec<u32>,
    /// The task has exactly one region (the common case): `one` is its admission and
    /// `one_start..=one_end` its bounds, and [`Self::admit`] needs no per-region bookkeeping.
    single_mode: bool,
    one: Admission,
    one_start: usize,
    one_end: usize,
}

impl FetchAdmission {
    pub(crate) fn new() -> Self {
        Self {
            maxcnt: usize::MAX,
            unlimited: true,
            tid: 0,
            segs: Vec::new(),
            first_from: None,
            slots: VecDeque::new(),
            base: 0,
            pool: Vec::new(),
            cursor: 0,
            not_kept: Vec::new(),
            single_mode: false,
            one: Admission::new(usize::MAX),
            one_start: 0,
            one_end: 0,
        }
    }

    /// Starts a pass over a stream: `segs` are the fetch regions, `first_from = Some(Yq + 1)` iff
    /// the stream is a suffix for the first one.
    pub(crate) fn begin(
        &mut self,
        tid: usize,
        segs: &[Seg],
        maxcnt: usize,
        first_from: Option<u64>,
    ) {
        debug_assert!(segs.windows(2).all(|w| w[0].end < w[1].start));
        self.maxcnt = maxcnt;
        self.unlimited = maxcnt >= UNLIMITED;
        self.tid = tid;
        self.segs.clear();
        self.segs.extend_from_slice(segs);
        self.reset(first_from);
    }

    /// Starts the same pass again over a different stream (`first_from` as for [`Self::begin`]).
    pub(crate) fn reset(&mut self, first_from: Option<u64>) {
        self.first_from = first_from;
        self.pool.extend(self.slots.drain(..));
        self.base = 0;
        self.cursor = 0;
        self.not_kept.clear();
        self.single_mode = self.segs.len() == 1;
        if let [seg] = self.segs[..] {
            (self.one_start, self.one_end) = (seg.start, seg.end);
            self.one.set_maxcnt(self.maxcnt);
            let complete = first_from.map_or(Complete::All, Complete::From);
            self.one
                .begin_fetch(self.tid, complete, (seg.start - 1) as u64);
        }
    }

    /// Admits the next read of the stream (file order, `start1` the 1-based start, `span` the
    /// reference span of its effective CIGAR). Returns `true` iff the read is kept for at least
    /// one region and has a span; the regions it was not kept for are in [`Self::not_kept`].
    #[inline]
    pub(crate) fn admit(&mut self, start1: usize, span: u64) -> bool {
        if self.single_mode {
            // Reads are tested against the one region with htslib's overlap test (a zero-span
            // read counts as one base); `Admission` does the rest.
            if start1 > self.one_end || start1 + (span.max(1) as usize) - 1 < self.one_start {
                return false;
            }
            if self.unlimited {
                return span > 0;
            }
            let start0 = (start1 - 1) as u64;
            return self.one.admit(start0, start0 + span) == Verdict::Keep && span > 0;
        }
        let k = self.segs.len();
        while self.cursor < k && self.segs[self.cursor].end < start1 {
            self.cursor += 1;
        }
        self.not_kept.clear();
        if self.cursor >= k {
            return false;
        }
        // Last base htslib's overlap test looks at: a zero-span read counts as one base.
        let eff_end = start1 + (span.max(1) as usize) - 1;
        let a = self.cursor;
        if self.segs[a].start > eff_end {
            return false;
        }
        if self.unlimited {
            return span > 0;
        }
        let mut b = a;
        while b + 1 < k && self.segs[b + 1].start <= eff_end {
            b += 1;
        }
        self.sync_slots(a, b);
        let start0 = (start1 - 1) as u64;
        let end0 = start0 + span;
        let mut any = false;
        for j in a..=b {
            let kept = self.slots[j - self.base].admit(start0, end0) == Verdict::Keep && span > 0;
            if kept {
                any = true;
            } else {
                self.not_kept.push(j as u32);
            }
        }
        any
    }

    /// Makes the admissions of regions `a..=b` available (`a` never decreases).
    fn sync_slots(&mut self, a: usize, b: usize) {
        while self.base < a && !self.slots.is_empty() {
            let done = self.slots.pop_front().expect("non-empty");
            self.pool.push(done);
            self.base += 1;
        }
        if self.slots.is_empty() {
            self.base = a;
        }
        while self.base + self.slots.len() <= b {
            let j = self.base + self.slots.len();
            let mut adm = self
                .pool
                .pop()
                .unwrap_or_else(|| Admission::new(self.maxcnt));
            adm.set_maxcnt(self.maxcnt);
            let complete = match self.first_from {
                Some(q) if j == 0 => Complete::From(q),
                _ => Complete::All,
            };
            adm.begin_fetch(self.tid, complete, (self.segs[j].start - 1) as u64);
            self.slots.push_back(adm);
        }
    }

    /// The admission of the first region while its stream is a suffix.
    #[inline]
    fn first_slot(&self) -> Option<&Admission> {
        if self.single_mode {
            return self.first_from.is_some().then_some(&self.one);
        }
        if self.first_from.is_some() && self.base == 0 {
            self.slots.front()
        } else {
            None
        }
    }

    /// [`Admission::is_certain`] for the 1-based column `col1` of region `seg`; only the first
    /// region of a suffix stream can be uncertain. Call it with every read that starts at or
    /// before `col1` already admitted.
    #[inline]
    pub(crate) fn is_certain(&self, seg: u32, col1: usize) -> bool {
        if seg != 0 || self.first_from.is_none() {
            return true;
        }
        // No read overlapped the region (yet): nothing is missing from an empty column.
        self.first_slot()
            .is_none_or(|a| a.is_certain((col1 - 1) as u64))
    }

    /// Smallest start (0-based) of an undecided read of the first region, if any.
    #[inline]
    pub(crate) fn unknown_min_start0(&self) -> Option<u64> {
        self.first_slot().and_then(Admission::unknown_min_start0)
    }
}
