//! Lock-free cooperative cancellation and per-block progress telemetry.

use std::sync::{
    Arc,
    atomic::{AtomicBool, AtomicU64, Ordering},
};

/// Shared cooperative cancellation token checked once per BGZF block.
///
/// Do not [`reset`](Self::reset) a token while a call using it is still running: the call may
/// already have observed the cancellation. The ordered APIs latch a cancellation the first time
/// any thread sees it (a later `reset` does not resurrect the run), but the unordered `par_*`
/// APIs only stop early and may return `Ok` with an incomplete result. After a cancellation the
/// pileup APIs never deliver a column built from a partial read set: the columns handed to the
/// callback are exact, and a window or task cut short is left out of the per-window / per-task
/// results (`par_pileup_windows`, `par_pileup_sites`, `par_depth_windows`, the `MultiBamReader`
/// equivalents) or zeroed (`par_depth`); the per-worker `*_fold` accumulators keep the columns
/// folded before the cut.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::CancelToken;
///
/// let token = CancelToken::new();
/// let for_another_thread = token.clone(); // clones share one flag
/// assert!(!token.is_cancelled());
///
/// for_another_thread.cancel();
/// assert!(token.is_cancelled());
///
/// token.reset(); // only when no call that uses the token is running
/// assert!(!token.is_cancelled());
/// ```
///
/// To use it, pass it to [`ParallelReaderBuilder::cancel_token`](crate::ParallelReaderBuilder::cancel_token)
/// and call `cancel()` from any thread.
#[derive(Clone, Debug, Default)]
pub struct CancelToken(Arc<TokenState>);

#[derive(Debug, Default)]
struct TokenState {
    cancelled: AtomicBool,
    /// Number of [`CancelToken::cancel`] calls ever made; survives [`CancelToken::reset`].
    cancels: AtomicU64,
}

impl CancelToken {
    /// Creates a new active (non-cancelled) token.
    ///
    /// See the example on [`CancelToken`].
    pub fn new() -> Self {
        Self::default()
    }

    /// Signals cancellation to all readers and workers sharing this token.
    ///
    /// See the example on [`CancelToken`].
    #[inline]
    pub fn cancel(&self) {
        // Count first: a thread that sees `cancelled` (Acquire) also sees the count.
        self.0.cancels.fetch_add(1, Ordering::Relaxed);
        self.0.cancelled.store(true, Ordering::Release);
    }

    /// Returns `true` if cancellation has been requested.
    ///
    /// See the example on [`CancelToken`].
    #[inline(always)]
    pub fn is_cancelled(&self) -> bool {
        self.0.cancelled.load(Ordering::Acquire)
    }

    /// Resets the cancellation flag back to `false`.
    ///
    /// Only call this when no operation using the token is running (see the type docs).
    ///
    /// See the example on [`CancelToken`].
    pub fn reset(&self) {
        self.0.cancelled.store(false, Ordering::Release);
    }

    #[inline]
    fn cancel_count(&self) -> u64 {
        self.0.cancels.load(Ordering::Acquire)
    }
}

/// Remembers how often a set of tokens had been cancelled when it was created, so a call can tell
/// that a cancellation happened during it even if the token was [reset](CancelToken::reset)
/// before the call looked again.
pub(crate) struct CancelWatch {
    tokens: Vec<(CancelToken, u64)>,
}

impl CancelWatch {
    pub(crate) fn new<'a>(tokens: impl IntoIterator<Item = &'a CancelToken>) -> Self {
        Self {
            tokens: tokens
                .into_iter()
                .map(|t| (t.clone(), t.cancel_count()))
                .collect(),
        }
    }

    /// `true` if any watched token is cancelled now or was cancelled since the watch was created.
    #[inline]
    pub(crate) fn tripped(&self) -> bool {
        self.tokens
            .iter()
            .any(|(t, n)| t.is_cancelled() || t.cancel_count() != *n)
    }
}

/// Copy of the [`Progress`] counters; the fields are read independently (see [`Progress::snapshot`]).
///
/// # Examples
///
/// ```
/// use noodles_bam_par::Progress;
///
/// let progress = Progress::new();
/// let snapshot = progress.snapshot(); // a plain copy of the counters
/// assert_eq!(snapshot.blocks_inflated, 0);
/// assert_eq!(snapshot.records_passed + snapshot.records_filtered, 0);
/// ```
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
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, Progress};
///
/// let progress = Progress::new();
/// let reader = ParallelReader::builder("sample.bam")
///     .progress(progress.clone())
///     .build()?;
///
/// let n = reader.records().count();
/// let snapshot = progress.snapshot();
/// println!("{n} records, {} blocks inflated", snapshot.blocks_inflated);
/// # Ok::<_, std::io::Error>(())
/// ```
///
/// Read `snapshot()` from another thread to show progress while a long call runs.
#[derive(Debug, Default)]
pub struct Progress {
    comp_bytes_done: AtomicU64,
    uncomp_bytes_inflated: AtomicU64,
    blocks_inflated: AtomicU64,
    cache_hits: AtomicU64,
    records_passed: AtomicU64,
    records_filtered: AtomicU64,
    pileup_restarts: AtomicU64,
    pileup_restart_comp_bytes: AtomicU64,
}

impl Progress {
    /// Allocates a shared [`Progress`] instance wrapped in `Arc`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::Progress;
    ///
    /// let progress = Progress::new(); // an `Arc<Progress>`, to share with a reader
    /// assert_eq!(progress.snapshot().comp_bytes_done, 0);
    /// ```
    pub fn new() -> Arc<Self> {
        Arc::new(Self::default())
    }

    /// Atomically adds batched block and record counters accumulated by a worker stream.
    #[inline]
    pub(crate) fn add_batch(
        &self,
        comp_bytes: u64,
        uncomp_bytes: u64,
        blocks: u64,
        cache_hits: u64,
        passed: u64,
        filtered: u64,
    ) {
        if comp_bytes > 0 {
            self.comp_bytes_done
                .fetch_add(comp_bytes, Ordering::Relaxed);
        }
        if uncomp_bytes > 0 {
            self.uncomp_bytes_inflated
                .fetch_add(uncomp_bytes, Ordering::Relaxed);
        }
        if blocks > 0 {
            self.blocks_inflated.fetch_add(blocks, Ordering::Relaxed);
        }
        if cache_hits > 0 {
            self.cache_hits.fetch_add(cache_hits, Ordering::Relaxed);
        }
        if passed > 0 {
            self.records_passed.fetch_add(passed, Ordering::Relaxed);
        }
        if filtered > 0 {
            self.records_filtered.fetch_add(filtered, Ordering::Relaxed);
        }
    }

    /// Records one `max_depth` certificate restart of a window-mode pileup task that re-read
    /// `comp_bytes` compressed bytes (see [`PileupConfig::max_depth`](crate::PileupConfig::max_depth)).
    #[inline]
    pub(crate) fn add_pileup_restart(&self, comp_bytes: u64) {
        self.pileup_restarts.fetch_add(1, Ordering::Relaxed);
        self.pileup_restart_comp_bytes
            .fetch_add(comp_bytes, Ordering::Relaxed);
    }

    /// Number of times a window-mode pileup task had to restart with a longer look-back stream to
    /// reproduce `htslib`'s `max_depth` read admission for its region exactly (cumulative until
    /// [`Self::reset`]).
    ///
    /// Restarts are rare: they only happen for a window that starts inside a large region (not
    /// in the region's first index leaf), when reads that start before the window's index leaf
    /// reach its columns, or a deep pile makes admission depend on earlier reads, and
    /// `max_depth` is finite. The look-back never goes before the start of the region. Site
    /// mode does not restart (every site is a region of its own, so its stream holds all its
    /// reads), except for a long site that the planner splits across tasks. Restarts never
    /// change results, only cost.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::Progress;
    ///
    /// let progress = Progress::new();
    /// assert_eq!(progress.pileup_restarts(), 0);
    /// assert_eq!(progress.pileup_restart_comp_bytes(), 0);
    /// ```
    pub fn pileup_restarts(&self) -> u64 {
        self.pileup_restarts.load(Ordering::Relaxed)
    }

    /// Compressed BGZF bytes spanned by all restart streams counted in [`Self::pileup_restarts`]
    /// (the whole restart stream, look-back included).
    ///
    /// See [`Progress::pileup_restarts`].
    pub fn pileup_restart_comp_bytes(&self) -> u64 {
        self.pileup_restart_comp_bytes.load(Ordering::Relaxed)
    }

    /// Returns a counter snapshot. Each field is read independently (relaxed), so it is not an
    /// atomic snapshot across fields while workers are still running.
    ///
    /// See the example on [`Progress`].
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
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::Progress;
    ///
    /// let progress = Progress::new();
    /// progress.reset();
    /// assert_eq!(progress.snapshot(), Default::default());
    /// ```
    pub fn reset(&self) {
        self.comp_bytes_done.store(0, Ordering::Relaxed);
        self.uncomp_bytes_inflated.store(0, Ordering::Relaxed);
        self.blocks_inflated.store(0, Ordering::Relaxed);
        self.cache_hits.store(0, Ordering::Relaxed);
        self.records_passed.store(0, Ordering::Relaxed);
        self.records_filtered.store(0, Ordering::Relaxed);
        self.pileup_restarts.store(0, Ordering::Relaxed);
        self.pileup_restart_comp_bytes.store(0, Ordering::Relaxed);
    }
}
