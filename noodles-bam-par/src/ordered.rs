//! Deadlock-free bounded-memory ordered parallel execution over Rayon.
//!
//! The calling thread owns ordering and the consumer; Rayon workers only run non-blocking
//! producer jobs:
//!
//! * The caller hands task indices to short-lived pool jobs (`rayon::in_place_scope`). A job pops
//!   queued indices, runs `producer`, and sends `(idx, result)` over a channel. Jobs never wait for
//!   the consumer, so user code that itself runs Rayon work (`par_iter`, `pool.install`, a writer
//!   compressing through the same pool) can never wedge a worker underneath a suspended consumer.
//! * The caller receives the results, restores index order in a `BTreeMap`, and calls `consumer`
//!   strictly in order. A task index is only handed out while `idx < next_emit + max_in_flight`,
//!   which bounds buffered results.
//! * When the caller is itself a worker of the pool that runs the jobs, it never blocks: it keeps
//!   executing pool work (`rayon::yield_now`) until the next result arrives.

use std::{
    collections::{BTreeMap, VecDeque},
    io,
    sync::{
        Mutex, MutexGuard, PoisonError,
        atomic::{AtomicBool, Ordering},
        mpsc,
    },
    time::Duration,
};

use crate::progress::CancelToken;

/// Message from a producer job to the calling thread.
enum Msg<T> {
    /// Task `idx` finished successfully.
    Done(usize, T),
    /// Something changed (error recorded, task skipped after a stop); the caller re-checks state.
    Wake,
    /// A job unwound (panic in `producer` / `init`); the caller must stop waiting.
    Panicked,
}

struct Queue {
    /// Indices handed out by the caller and not yet picked up by a job.
    pending: VecDeque<usize>,
    /// Number of live jobs (spawned and not yet observed an empty queue).
    active: usize,
}

/// Aborts the whole call if a job (or the caller's consumer) unwinds.
struct AbortOnUnwind<'a, T> {
    stop: &'a AtomicBool,
    call_cancel: &'a CancelToken,
    wake: Option<mpsc::Sender<Msg<T>>>,
    armed: bool,
}

impl<T> Drop for AbortOnUnwind<'_, T> {
    fn drop(&mut self) {
        if self.armed {
            self.stop.store(true, Ordering::SeqCst);
            self.call_cancel.cancel();
            if let Some(tx) = &self.wake {
                let _ = tx.send(Msg::Panicked);
            }
        }
    }
}

#[inline]
fn lock<T>(m: &Mutex<T>) -> MutexGuard<'_, T> {
    m.lock().unwrap_or_else(PoisonError::into_inner)
}

/// Runs `tasks[0..N]` in parallel across Rayon while delivering results to `consumer(idx, T)`
/// strictly in index order `0, 1, 2, ...` with at most `max_in_flight` results buffered.
///
/// `init` runs lazily once per producer job (a job keeps its state for every task it picks up
/// back-to-back). The first error from `init`, `producer` or `consumer` wins: it cancels
/// `call_cancel` and is returned. On cancellation (`call_cancel` or `is_user_cancelled`) the
/// consumer has seen a strict prefix of the results and `Ok(())` is returned. Cancellation is
/// latched when first observed, so `is_user_cancelled` should itself also report a cancellation
/// that was reset again before it was polled (see `CancelWatch`): a producer cut short by it may
/// return a partial result, which is only discarded if the cancellation is seen afterwards.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_ordered_bounded<Task, S, T, Init, Prod, Cons, CancelFn>(
    pool: Option<&rayon::ThreadPool>,
    tasks: &[Task],
    max_in_flight: usize,
    call_cancel: &CancelToken,
    is_user_cancelled: CancelFn,
    init: Init,
    producer: Prod,
    consumer: Cons,
) -> io::Result<()>
where
    Task: Sync,
    T: Send,
    Init: Fn() -> io::Result<S> + Sync,
    Prod: Fn(&mut S, &Task) -> io::Result<T> + Sync,
    Cons: FnMut(usize, T) -> io::Result<()>,
    CancelFn: Fn() -> bool + Sync,
{
    run_ordered_bounded_checked(
        pool,
        tasks,
        max_in_flight,
        call_cancel,
        is_user_cancelled,
        init,
        producer,
        consumer,
    )
    .map(|_| ())
}

/// Like [`run_ordered_bounded`], additionally reporting whether every task was consumed
/// (`Ok(true)`) or the run stopped early because of cancellation (`Ok(false)`).
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_ordered_bounded_checked<Task, S, T, Init, Prod, Cons, CancelFn>(
    pool: Option<&rayon::ThreadPool>,
    tasks: &[Task],
    max_in_flight: usize,
    call_cancel: &CancelToken,
    is_user_cancelled: CancelFn,
    init: Init,
    producer: Prod,
    mut consumer: Cons,
) -> io::Result<bool>
where
    Task: Sync,
    T: Send,
    Init: Fn() -> io::Result<S> + Sync,
    Prod: Fn(&mut S, &Task) -> io::Result<T> + Sync,
    Cons: FnMut(usize, T) -> io::Result<()>,
    CancelFn: Fn() -> bool + Sync,
{
    if tasks.is_empty() {
        return Ok(true);
    }

    let total = tasks.len();
    let window_cap = max_in_flight.max(1);
    let n_threads = pool
        .map(rayon::ThreadPool::current_num_threads)
        .unwrap_or_else(rayon::current_num_threads)
        .max(1);
    let n_workers = n_threads.min(total).min(window_cap);
    // A caller that is a worker of the pool running the jobs must keep executing pool work while
    // it waits; a blocking `recv` could wait on a job that needs this very thread.
    let on_worker = match pool {
        Some(p) => p.current_thread_index().is_some(),
        None => rayon::current_thread_index().is_some(),
    };

    let stop = AtomicBool::new(false);
    let first_err: Mutex<Option<io::Error>> = Mutex::new(None);
    let queue = Mutex::new(Queue {
        pending: VecDeque::new(),
        active: 0,
    });
    let (tx, rx) = mpsc::channel::<Msg<T>>();

    let is_cancelled = || call_cancel.is_cancelled() || is_user_cancelled();
    // The first thread that observes a cancellation latches it in `stop`: a token that is reset
    // afterwards cannot revive the run (a waiting caller would block for results that were
    // skipped, and a result cut short by the cancellation would look complete).
    let stopped = || {
        if stop.load(Ordering::SeqCst) {
            return true;
        }
        if is_cancelled() {
            stop.store(true, Ordering::SeqCst);
            return true;
        }
        false
    };
    let record_err = |e: io::Error| {
        let mut slot = lock(&first_err);
        if slot.is_none() {
            *slot = Some(e);
        }
        drop(slot);
        stop.store(true, Ordering::SeqCst);
        call_cancel.cancel();
    };

    // One producer job: keeps picking queued task indices until the queue runs dry.
    let run_job = |tx: mpsc::Sender<Msg<T>>| {
        let mut guard = AbortOnUnwind {
            stop: &stop,
            call_cancel,
            wake: Some(tx),
            armed: true,
        };
        let send = |msg: Msg<T>| {
            if let Some(tx) = &guard.wake {
                let _ = tx.send(msg);
            }
        };
        let mut state: Option<S> = None;
        loop {
            let idx = {
                let mut q = lock(&queue);
                match q.pending.pop_front() {
                    Some(i) => i,
                    None => {
                        q.active -= 1;
                        break;
                    }
                }
            };
            if stopped() {
                send(Msg::Wake);
                continue;
            }
            if state.is_none() {
                match init() {
                    Ok(s) => state = Some(s),
                    Err(e) => {
                        record_err(e);
                        send(Msg::Wake);
                        continue;
                    }
                }
            }
            let Some(ws) = state.as_mut() else {
                continue;
            };
            match producer(ws, &tasks[idx]) {
                // A result computed while cancelling may be partial: never deliver it.
                Ok(val) if !stopped() => send(Msg::Done(idx, val)),
                Ok(_) => send(Msg::Wake),
                Err(e) => {
                    record_err(e);
                    send(Msg::Wake);
                }
            }
        }
        guard.armed = false;
    };
    let run_job = &run_job;

    // The calling thread: dispatches indices inside the window, reorders, runs the consumer.
    macro_rules! drive {
        ($scope:expr) => {{
            let scope = $scope;
            let mut abort = AbortOnUnwind::<T> {
                stop: &stop,
                call_cancel,
                wake: None,
                armed: true,
            };
            let mut next_emit = 0usize;
            let mut dispatched = 0usize;
            let mut ready: BTreeMap<usize, T> = BTreeMap::new();

            while next_emit < total {
                if stopped() {
                    break;
                }
                while dispatched < total && dispatched < next_emit + window_cap {
                    let spawn_job = {
                        let mut q = lock(&queue);
                        q.pending.push_back(dispatched);
                        let spawn_job = q.active < n_workers;
                        if spawn_job {
                            q.active += 1;
                        }
                        spawn_job
                    };
                    if spawn_job {
                        let job_tx = tx.clone();
                        scope.spawn(move |_| run_job(job_tx));
                    }
                    dispatched += 1;
                }

                if let Some(val) = ready.remove(&next_emit) {
                    if let Err(e) = consumer(next_emit, val) {
                        record_err(e);
                        break;
                    }
                    next_emit += 1;
                    continue;
                }

                let msg = if on_worker {
                    let mut idle_spins = 0u32;
                    loop {
                        match rx.try_recv() {
                            Ok(m) => break m,
                            Err(mpsc::TryRecvError::Disconnected) => break Msg::Panicked,
                            Err(mpsc::TryRecvError::Empty) => {}
                        }
                        if matches!(rayon::yield_now(), Some(rayon::Yield::Executed)) {
                            idle_spins = 0;
                        } else {
                            idle_spins = idle_spins.saturating_add(1);
                            if idle_spins < 64 {
                                std::thread::yield_now();
                            } else {
                                std::thread::sleep(Duration::from_micros(20));
                            }
                        }
                    }
                } else {
                    rx.recv().unwrap_or(Msg::Panicked)
                };
                match msg {
                    Msg::Done(idx, val) => {
                        ready.insert(idx, val);
                    }
                    Msg::Wake => {}
                    Msg::Panicked => break,
                }
            }

            abort.armed = false;
            if next_emit < total {
                // Early exit (error / cancellation): remaining queued tasks are skipped.
                stop.store(true, Ordering::SeqCst);
            }
            next_emit >= total
        }};
    }

    let completed = match pool {
        Some(p) => p.in_place_scope(|scope| drive!(scope)),
        None => rayon::in_place_scope(|scope| drive!(scope)),
    };

    if let Some(err) = lock(&first_err).take() {
        return Err(err);
    }
    Ok(completed)
}
