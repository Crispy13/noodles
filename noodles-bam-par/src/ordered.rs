//! Deadlock-free bounded-memory ordered parallel execution over Rayon.

use std::{
    collections::BTreeMap,
    io,
    sync::{Condvar, Mutex},
    time::Duration,
};

use rayon::prelude::*;

use crate::progress::CancelToken;

struct OrderedShared<T> {
    next_claim: usize,
    next_emit: usize,
    draining: bool,
    aborted: bool,
    buffer: BTreeMap<usize, T>,
    err: Option<io::Error>,
}

struct PanicAbortGuard<'a, T> {
    state: &'a Mutex<OrderedShared<T>>,
    cvar: &'a Condvar,
    call_cancel: &'a CancelToken,
    armed: bool,
}

impl<T> Drop for PanicAbortGuard<'_, T> {
    fn drop(&mut self) {
        if self.armed {
            self.call_cancel.cancel();
            if let Ok(mut guard) = self.state.lock() {
                guard.aborted = true;
                guard.draining = false;
                guard.buffer.clear();
                self.cvar.notify_all();
            }
        }
    }
}

/// Runs `tasks[0..N]` in parallel across Rayon while delivering results to `consumer(idx, T)`
/// strictly in index order `0, 1, 2, ...` with at most `max_in_flight` results buffered.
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
    Cons: FnMut(usize, T) -> io::Result<()> + Send,
    CancelFn: Fn() -> bool + Sync,
{
    if tasks.is_empty() {
        return Ok(());
    }

    let total = tasks.len();
    let window_cap = max_in_flight.max(1);
    let n_threads = pool
        .map(rayon::ThreadPool::current_num_threads)
        .unwrap_or_else(rayon::current_num_threads)
        .max(1);
    let n_workers = n_threads.min(total).min(window_cap);

    let is_cancelled = || call_cancel.is_cancelled() || is_user_cancelled();

    let state = Mutex::new(OrderedShared {
        next_claim: 0,
        next_emit: 0,
        draining: false,
        aborted: false,
        buffer: BTreeMap::new(),
        err: None,
    });
    let cvar = Condvar::new();
    let consumer_mutex = Mutex::new(consumer);

    let work = || {
        (0..n_workers).into_par_iter().for_each(|_| {
            let mut abort_guard = PanicAbortGuard {
                state: &state,
                cvar: &cvar,
                call_cancel,
                armed: true,
            };

            let run_worker = || {
                let mut worker_state: Option<S> = None;

                loop {
                    let idx = {
                        let Ok(mut guard) = state.lock() else {
                            return;
                        };
                        loop {
                            if guard.err.is_some() || guard.aborted || is_cancelled() {
                                guard.buffer.clear();
                                cvar.notify_all();
                                return;
                            }
                            if guard.next_claim >= total {
                                return;
                            }
                            if guard.next_claim - guard.next_emit < window_cap {
                                let i = guard.next_claim;
                                guard.next_claim += 1;
                                break i;
                            }
                            let (next_g, _) =
                                match cvar.wait_timeout(guard, Duration::from_millis(5)) {
                                    Ok(pair) => pair,
                                    Err(_) => return,
                                };
                            guard = next_g;
                        }
                    };

                    let ws = match worker_state.as_mut() {
                        Some(s) => s,
                        None => match init() {
                            Ok(s) => worker_state.insert(s),
                            Err(e) => {
                                if let Ok(mut guard) = state.lock() {
                                    if guard.err.is_none() {
                                        guard.err = Some(e);
                                        call_cancel.cancel();
                                    }
                                    guard.buffer.clear();
                                    cvar.notify_all();
                                }
                                return;
                            }
                        },
                    };

                    let res = producer(ws, &tasks[idx]);

                    let Ok(mut guard) = state.lock() else {
                        return;
                    };
                    match res {
                        Ok(val) => {
                            if guard.err.is_some() || guard.aborted || is_cancelled() {
                                guard.buffer.clear();
                                cvar.notify_all();
                                return;
                            }
                            guard.buffer.insert(idx, val);
                        }
                        Err(e) => {
                            if guard.err.is_none() {
                                guard.err = Some(e);
                                call_cancel.cancel();
                            }
                            guard.buffer.clear();
                            cvar.notify_all();
                            return;
                        }
                    }

                    if !guard.draining
                        && guard.err.is_none()
                        && !guard.aborted
                        && !is_cancelled()
                        && guard.buffer.contains_key(&guard.next_emit)
                    {
                        guard.draining = true;
                        loop {
                            if guard.err.is_some() || guard.aborted || is_cancelled() {
                                guard.buffer.clear();
                                break;
                            }
                            let emit_idx = guard.next_emit;
                            let Some(item) = guard.buffer.remove(&emit_idx) else {
                                break;
                            };
                            drop(guard);

                            let cons_res = match consumer_mutex.lock() {
                                Ok(mut cons) => (*cons)(emit_idx, item),
                                Err(_) => Err(io::Error::other("ordered consumer lock poisoned")),
                            };

                            guard = match state.lock() {
                                Ok(g) => g,
                                Err(_) => return,
                            };
                            if let Err(e) = cons_res {
                                if guard.err.is_none() {
                                    guard.err = Some(e);
                                    call_cancel.cancel();
                                }
                                guard.buffer.clear();
                                break;
                            }
                            guard.next_emit += 1;
                            cvar.notify_all();
                        }
                        guard.draining = false;
                        cvar.notify_all();
                    }
                }
            };

            run_worker();
            abort_guard.armed = false;
        });
    };

    match pool {
        Some(p) => p.install(work),
        None => work(),
    }

    let mut guard = state
        .lock()
        .map_err(|_| io::Error::other("ordered state lock poisoned"))?;
    if let Some(err) = guard.err.take() {
        return Err(err);
    }

    Ok(())
}
