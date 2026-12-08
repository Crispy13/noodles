//! Lock-free cooperative cancellation and per-block progress telemetry.

use std::sync::{
    Arc,
    atomic::{AtomicBool, AtomicU64, Ordering},
};

/// Shared cooperative cancellation token checked once per BGZF block.
#[derive(Clone, Debug, Default)]
pub struct CancelToken(Arc<AtomicBool>);

impl CancelToken {
    /// Creates a new active (non-cancelled) token.
    pub fn new() -> Self {
        Self(Arc::new(AtomicBool::new(false)))
    }

    /// Signals cancellation to all readers and workers sharing this token.
    #[inline]
    pub fn cancel(&self) {
        self.0.store(true, Ordering::Relaxed);
    }

    /// Returns `true` if cancellation has been requested.
    #[inline(always)]
    pub fn is_cancelled(&self) -> bool {
        self.0.load(Ordering::Relaxed)
    }

    /// Resets the cancellation flag back to `false`.
    pub fn reset(&self) {
        self.0.store(false, Ordering::Relaxed);
    }
}

/// Point-in-time snapshot of [`Progress`] counters.
#[derive(Clone, Copy, Debug, Default, Eq, PartialEq)]
pub struct ProgressSnapshot {
    /// Total compressed BGZF bytes decoded across all workers.
    pub comp_bytes_done: u64,
    /// Total uncompressed bytes inflated from BGZF blocks across all workers.
    pub uncomp_bytes_inflated: u64,
    /// Total BGZF blocks inflated across all workers.
    pub blocks_inflated: u64,
    /// Total BGZF block lookups satisfied by a worker's decompressed LRU cache.
    pub cache_hits: u64,
    /// Total BAM records that passed filter pushdown and were yielded.
    pub records_passed: u64,
    /// Total BAM records rejected by 32-byte [`RecordFilter`](crate::RecordFilter) pushdown.
    pub records_filtered: u64,
}

/// Thread-safe progress tracker updated once per BGZF block (zero per-record atomic contention).
#[derive(Debug, Default)]
pub struct Progress {
    comp_bytes_done: AtomicU64,
    uncomp_bytes_inflated: AtomicU64,
    blocks_inflated: AtomicU64,
    cache_hits: AtomicU64,
    records_passed: AtomicU64,
    records_filtered: AtomicU64,
}

impl Progress {
    /// Allocates a shared [`Progress`] instance wrapped in `Arc`.
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    /// Records one completed BGZF block, its uncompressed payload size, and its record counts.
    #[inline]
    pub(crate) fn add_block(&self, comp_bytes: u64, uncomp_bytes: u64, passed: u64, filtered: u64) {
        self.comp_bytes_done
            .fetch_add(comp_bytes, Ordering::Relaxed);
        self.uncomp_bytes_inflated
            .fetch_add(uncomp_bytes, Ordering::Relaxed);
        self.blocks_inflated.fetch_add(1, Ordering::Relaxed);
        if passed > 0 {
            self.records_passed.fetch_add(passed, Ordering::Relaxed);
        }
        if filtered > 0 {
            self.records_filtered.fetch_add(filtered, Ordering::Relaxed);
        }
    }

    /// Records a worker LRU cache hit that avoided re-inflating a BGZF block.
    #[inline]
    pub(crate) fn add_cache_hit(&self) {
        self.cache_hits.fetch_add(1, Ordering::Relaxed);
    }

    /// Records passed and filtered record counts without incrementing block counts.
    #[inline]
    pub(crate) fn add_records(&self, passed: u64, filtered: u64) {
        if passed > 0 {
            self.records_passed.fetch_add(passed, Ordering::Relaxed);
        }
        if filtered > 0 {
            self.records_filtered.fetch_add(filtered, Ordering::Relaxed);
        }
    }

    /// Returns a consistent counter snapshot.
    pub fn snapshot(&self) -> ProgressSnapshot {
        ProgressSnapshot {
            comp_bytes_done: self.comp_bytes_done.load(Ordering::Relaxed),
            uncomp_bytes_inflated: self.uncomp_bytes_inflated.load(Ordering::Relaxed),
            blocks_inflated: self.blocks_inflated.load(Ordering::Relaxed),
            cache_hits: self.cache_hits.load(Ordering::Relaxed),
            records_passed: self.records_passed.load(Ordering::Relaxed),
            records_filtered: self.records_filtered.load(Ordering::Relaxed),
        }
    }

    /// Resets all counters back to zero.
    pub fn reset(&self) {
        self.comp_bytes_done.store(0, Ordering::Relaxed);
        self.uncomp_bytes_inflated.store(0, Ordering::Relaxed);
        self.blocks_inflated.store(0, Ordering::Relaxed);
        self.cache_hits.store(0, Ordering::Relaxed);
        self.records_passed.store(0, Ordering::Relaxed);
        self.records_filtered.store(0, Ordering::Relaxed);
    }
}
