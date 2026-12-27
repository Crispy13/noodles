//! Shared timing and row output for the benchmark programs in `src/bin/`.
//!
//! Every timed row of a program goes through [`record`], which writes one line to the TSV file
//! named by `$BENCH_ROWS` (nothing is written when it is unset). The human output of each program
//! is printed by the program itself and does not change. `bench_compare.py` reads the TSV files.
//!
//! The environment:
//!
//! * `BENCH_ROWS`: path of the TSV file this process writes (truncated at the first row).
//! * `BENCH_MIN_TIME`: seconds of samples per row, default 1.5. `0` keeps the program's own count.
//! * `BENCH_MAX_SAMPLES`: most samples per row, default 50 (never below the program's own count).
//! * `BENCH_FILTER`: a regex on `section/label`; rows that don't match are not run.
//! * `BENCH_COUNT`: if set, a counting run: rows get an instruction count, and [`sample`] takes at
//!   most 3 samples. Its times are not used.
//!
//! The time budget follows Google Benchmark's `min_time` and Criterion's `measurement_time`:
//! [`sample`] takes at least the program's own iteration count and keeps sampling until
//! `BENCH_MIN_TIME` has passed, up to `BENCH_MAX_SAMPLES`. A row whose own count already takes
//! longer than the budget stops at that count, so long rows cost what they did before.
//!
//! TSV columns: `program section label n median_ms check times_ms instructions`, where `times_ms`
//! is the comma-separated samples (sorted), `check` is the row's result (record count, depth sum,
//! output size) that must not change between builds, and `instructions` is the median instruction
//! count of a sample. Rows with `n = 0` carry only a check. `bench_cycle.sh` appends
//! `#exit <status>` when the process ends.
//!
//! The instructions are those of the whole process in user mode, worker threads and child
//! processes (`stream_bench`'s pipe) included, which is why a program calls [`init`] first, before
//! it starts a thread. They hardly depend on what else the machine does, unlike the time. They are
//! counted in runs of their own (`BENCH_COUNT`), since a counter makes thread switches slower (6% on
//! a `csi_bench` row under WSL). The column is empty in other runs and where the system allows no
//! counter.

use std::{
    collections::HashSet,
    env,
    fmt::Display,
    fs::File,
    io::{self, BufWriter, Read, Write},
    ops::Deref,
    os::fd::FromRawFd,
    path::Path,
    sync::{Mutex, MutexGuard, OnceLock},
    time::Instant,
};

use regex::Regex;

/// A counter of the instructions that this process executes in user mode, in the thread that opens
/// it and every thread started from it later (`perf_event_open` with `inherit`).
struct Counter(File);

/// The start of the kernel's `perf_event_attr` (its first published size, 64 bytes).
#[repr(C)]
struct PerfEventAttr {
    kind: u32,
    size: u32,
    config: u64,
    sample_period: u64,
    sample_type: u64,
    read_format: u64,
    flags: u64,
    rest: [u64; 2],
}

impl Counter {
    fn open() -> io::Result<Self> {
        const PERF_TYPE_HARDWARE: u32 = 0;
        const PERF_COUNT_HW_INSTRUCTIONS: u64 = 1;
        const TOTAL_TIME_ENABLED_AND_RUNNING: u64 = 1 | 1 << 1;
        const INHERIT: u64 = 1 << 1;
        const EXCLUDE_KERNEL_AND_HV: u64 = 1 << 5 | 1 << 6;
        let attr = PerfEventAttr {
            kind: PERF_TYPE_HARDWARE,
            size: size_of::<PerfEventAttr>() as u32,
            config: PERF_COUNT_HW_INSTRUCTIONS,
            sample_period: 0,
            sample_type: 0,
            read_format: TOTAL_TIME_ENABLED_AND_RUNNING,
            flags: INHERIT | EXCLUDE_KERNEL_AND_HV,
            rest: [0; 2],
        };
        // This process on any CPU, no group, closed on exec.
        let (pid, cpu, group, close_on_exec): (libc::pid_t, _, _, libc::c_ulong) = (0, -1, -1, 1 << 3);
        // SAFETY: `attr` is a valid `perf_event_attr` of the size it states and outlives the call.
        let fd = unsafe {
            libc::syscall(libc::SYS_perf_event_open, &raw const attr, pid, cpu, group, close_on_exec)
        };
        if fd < 0 {
            return Err(io::Error::last_os_error());
        }
        // SAFETY: the call succeeded, so `fd` is an open descriptor that nothing else owns.
        Ok(Self(unsafe { File::from_raw_fd(fd as libc::c_int) }))
    }

    /// The count so far; `None` if the counter did not run all the time (more counters than the
    /// CPU has), since the count would then be an estimate.
    fn read(&self) -> Option<u64> {
        let mut buf = [0; 24];
        (&self.0).read_exact(&mut buf).ok()?;
        let [count, enabled, running] =
            [0, 8, 16].map(|i| u64::from_ne_bytes(buf[i..i + 8].try_into().unwrap()));
        (enabled == running).then_some(count)
    }
}

static COUNTER: OnceLock<Option<Counter>> = OnceLock::new();

/// Starts counting instructions if `BENCH_COUNT` is set. Call it first in `main`: only threads
/// started after it, from the calling thread or its descendants, are counted.
///
/// # Panics
///
/// Panics if a counting run gets no counter.
pub fn init() {
    COUNTER.get_or_init(|| {
        env::var_os("BENCH_COUNT")
            .map(|_| Counter::open().unwrap_or_else(|e| panic!("BENCH_COUNT: perf_event_open: {e}")))
    });
}

fn counting() -> bool {
    matches!(COUNTER.get(), Some(Some(_)))
}

fn instructions() -> Option<u64> {
    COUNTER.get()?.as_ref()?.read()
}

/// The instructions executed from [`start`](Self::start) to [`stop`](Self::stop), for programs that
/// time their samples themselves (see [`Samples::push`]).
pub struct Count(Option<u64>);

impl Count {
    /// Notes the count now.
    pub fn start() -> Self {
        Self(instructions())
    }

    /// The instructions since; `None` in a run that doesn't count.
    pub fn stop(self) -> Option<u64> {
        instructions().zip(self.0).map(|(end, start)| end - start)
    }
}

/// The samples of one row: the times in milliseconds, which it derefs to, and the instructions.
#[derive(Clone, Debug, Default)]
pub struct Samples {
    ms: Vec<f64>,
    counts: Vec<u64>,
}

impl Samples {
    /// Adds one sample.
    pub fn push(&mut self, ms: f64, instructions: Option<u64>) {
        self.ms.push(ms);
        self.counts.extend(instructions);
    }

    /// Sorts the times ascending.
    pub fn sort(&mut self) {
        self.ms.sort_by(f64::total_cmp);
    }

    /// These instruction counts with other times, for programs whose runs time a part of
    /// themselves. The counts are those of the whole runs.
    pub fn with_times(self, ms: Vec<f64>) -> Self {
        Self { ms, ..self }
    }

    /// The median instruction count of a sample, if every sample has one.
    fn instructions(&self) -> Option<u64> {
        let mut counts = self.counts.clone();
        counts.sort_unstable();
        (!counts.is_empty() && counts.len() == self.ms.len()).then(|| counts[counts.len() / 2])
    }
}

impl Deref for Samples {
    type Target = [f64];

    fn deref(&self) -> &[f64] {
        &self.ms
    }
}

struct State {
    program: String,
    section: String,
    out: Option<BufWriter<File>>,
    filter: Option<Regex>,
    min_time: f64,
    max_samples: usize,
    seen: HashSet<(String, String)>,
}

fn state() -> MutexGuard<'static, State> {
    static STATE: OnceLock<Mutex<State>> = OnceLock::new();
    STATE
        .get_or_init(|| {
            let program = env::args_os()
                .next()
                .and_then(|a| Path::new(&a).file_name().map(|n| n.to_string_lossy().into_owned()))
                .unwrap_or_default();
            let out = env::var_os("BENCH_ROWS").map(|p| {
                let mut w = BufWriter::new(
                    File::create(&p).unwrap_or_else(|e| panic!("BENCH_ROWS {p:?}: {e}")),
                );
                writeln!(w, "program\tsection\tlabel\tn\tmedian_ms\tcheck\ttimes_ms\tinstructions")
                    .unwrap();
                w.flush().unwrap();
                w
            });
            let filter = env::var("BENCH_FILTER")
                .ok()
                .filter(|s| !s.is_empty())
                .map(|s| Regex::new(&s).unwrap_or_else(|e| panic!("BENCH_FILTER: {e}")));
            let num = |k: &str, d: f64| {
                env::var(k).map_or(d, |v| {
                    v.parse().unwrap_or_else(|e| panic!("{k}={v}: {e}"))
                })
            };
            Mutex::new(State {
                program,
                section: String::new(),
                out,
                filter,
                min_time: num("BENCH_MIN_TIME", 1.5),
                max_samples: num("BENCH_MAX_SAMPLES", 50.0) as usize,
                seen: HashSet::new(),
            })
        })
        .lock()
        .unwrap_or_else(|e| e.into_inner())
}

fn clean(s: &str) -> String {
    s.trim().replace(['\t', '\n', '\r'], " ")
}

/// Starts a section: the rows recorded after this belong to it. Use the heading the program
/// prints, so a row in the TSV can be found in the human output.
pub fn section(name: impl AsRef<str>) {
    state().section = clean(name.as_ref());
}

/// The current section.
pub fn current_section() -> String {
    state().section.clone()
}

/// Whether the row `label` of the current section runs under `BENCH_FILTER`.
pub fn want(label: impl AsRef<str>) -> bool {
    let s = state();
    match &s.filter {
        None => true,
        Some(re) => re.is_match(&format!("{}/{}", s.section, clean(label.as_ref()))),
    }
}

/// Whether any row runs under `BENCH_FILTER`, given every label the caller could record, for
/// skipping setup work that only those rows need.
pub fn want_any<S: AsRef<str>>(labels: impl IntoIterator<Item = S>) -> bool {
    labels.into_iter().any(|l| want(l))
}

/// Runs `f` under the time budget (see the crate docs) and returns the samples, sorted by time, and
/// the last result. Warm-up is the caller's: run `f` once before this if the
/// program did so before.
pub fn sample<T>(min_iters: usize, mut f: impl FnMut() -> T) -> (Samples, T) {
    match try_sample(min_iters, || Ok::<T, std::convert::Infallible>(f())) {
        Ok(r) => r,
        Err(e) => match e {},
    }
}

/// [`sample`] for a fallible `f`; the first error stops sampling and is returned.
pub fn try_sample<T, E>(
    min_iters: usize,
    mut f: impl FnMut() -> Result<T, E>,
) -> Result<(Samples, T), E> {
    let (min_time, max_samples) = {
        let s = state();
        (s.min_time, s.max_samples)
    };
    const COUNTED_SAMPLES: usize = 3;
    let (min_iters, max_samples) = if counting() {
        (min_iters.clamp(1, COUNTED_SAMPLES), COUNTED_SAMPLES)
    } else {
        (min_iters.max(1), max_samples)
    };
    let max = max_samples.max(min_iters);
    let mut ts = Samples::default();
    let mut spent = 0.0;
    let mut last;
    loop {
        let count = Count::start();
        let t = Instant::now();
        last = std::hint::black_box(f()?);
        let ms = t.elapsed().as_secs_f64() * 1e3;
        ts.push(ms, count.stop());
        spent += ms;
        if ts.len() >= max || (ts.len() >= min_iters && spent >= min_time * 1e3) {
            break;
        }
    }
    ts.sort();
    Ok((ts, last))
}

/// The median of `times_ms` (the mean of the middle two for an even count).
pub fn median(times_ms: &[f64]) -> f64 {
    let mut t = times_ms.to_vec();
    t.sort_by(f64::total_cmp);
    match t.len() {
        0 => f64::NAN,
        n if n % 2 == 1 => t[n / 2],
        n => (t[n / 2 - 1] + t[n / 2]) / 2.0,
    }
}

/// Writes the timed row `label` of the current section to `$BENCH_ROWS`. `check` is the row's
/// result that must be the same in every build (use `""` if it has none).
///
/// # Panics
///
/// Panics if the row was already recorded in this section, since the comparison matches rows by
/// section and label.
pub fn record(label: impl AsRef<str>, samples: &Samples, check: impl Display) {
    write_row(label.as_ref(), samples, &check.to_string());
}

/// Writes a row with no timing, only a result that must be the same in every build (a coverage
/// sum, a parity count).
pub fn check(label: impl AsRef<str>, value: impl Display) {
    write_row(label.as_ref(), &Samples::default(), &value.to_string());
}

fn write_row(label: &str, samples: &Samples, check: &str) {
    let times_ms: &[f64] = samples;
    let mut s = state();
    let label = clean(label);
    let key = (s.section.clone(), label.clone());
    assert!(
        s.seen.insert(key),
        "{}: row recorded twice: {:?} / {label:?}",
        s.program,
        s.section
    );
    let line = format!(
        "{}\t{}\t{label}\t{}\t{}\t{}\t{}\t{}",
        s.program,
        s.section,
        times_ms.len(),
        if times_ms.is_empty() { String::new() } else { format!("{:.4}", median(times_ms)) },
        clean(check),
        times_ms.iter().map(|t| format!("{t:.4}")).collect::<Vec<_>>().join(","),
        samples.instructions().map(|n| n.to_string()).unwrap_or_default(),
    );
    if let Some(w) = s.out.as_mut() {
        writeln!(w, "{line}").and_then(|()| w.flush()).expect("write BENCH_ROWS");
    }
}

#[cfg(test)]
mod tests {
    use std::{hint::black_box, sync::mpsc, thread};

    use super::*;

    const ROUNDS: u64 = 20_000_000;

    fn work() {
        let mut x = 1u64;
        for i in 0..ROUNDS {
            x = black_box(x.wrapping_mul(31).wrapping_add(i));
        }
        black_box(x);
    }

    /// The calling thread's count of the same work is the expected value.
    #[test]
    fn counter_includes_a_running_worker_thread() {
        let counter = Counter::open().expect("perf_event_open (kernel.perf_event_paranoid <= 2)");
        let read = || counter.read().expect("the counter ran all the time");
        let (go, start) = mpsc::channel::<()>();
        let (done, finished) = mpsc::channel();
        let worker = thread::spawn(move || {
            // Stays alive after its work, as the workers of a pool do.
            while start.recv().is_ok() {
                work();
                done.send(()).unwrap();
            }
        });

        let a = read();
        work();
        let b = read();
        go.send(()).unwrap();
        finished.recv().unwrap();
        let c = read();
        drop(go);
        worker.join().unwrap();

        let (here, there) = (b - a, c - b);
        assert!(here > ROUNDS, "{here} instructions for {ROUNDS} rounds");
        let ratio = there as f64 / here as f64;
        assert!((0.99..1.01).contains(&ratio), "worker {there}, calling thread {here}");
    }

    #[test]
    fn samples_have_the_median_count_only_if_every_sample_was_counted() {
        let mut s = Samples::default();
        for (ms, n) in [(3.0, 30), (1.0, 10), (2.0, 50)] {
            s.push(ms, Some(n));
        }
        s.sort();
        assert_eq!((&s[..], s.instructions()), (&[1.0, 2.0, 3.0][..], Some(30)));
        s.push(4.0, None);
        assert_eq!(s.instructions(), None);
    }
}
