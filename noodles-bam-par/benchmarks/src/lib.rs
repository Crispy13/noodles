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
//!
//! The time budget follows Google Benchmark's `min_time` and Criterion's `measurement_time`:
//! [`sample`] takes at least the program's own iteration count and keeps sampling until
//! `BENCH_MIN_TIME` has passed, up to `BENCH_MAX_SAMPLES`. A row whose own count already takes
//! longer than the budget stops at that count, so long rows cost what they did before.
//!
//! TSV columns: `program section label n median_ms check times_ms`, where `times_ms` is the
//! comma-separated samples (sorted) and `check` is the row's result (record
//! count, depth sum, output size) that must not change between builds. Rows with `n = 0` carry
//! only a check. `bench_cycle.sh` appends `#exit <status>` when the process ends.

use std::{
    collections::HashSet,
    env,
    fmt::Display,
    fs::File,
    io::{BufWriter, Write},
    path::Path,
    sync::{Mutex, MutexGuard, OnceLock},
    time::Instant,
};

use regex::Regex;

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
                writeln!(w, "program\tsection\tlabel\tn\tmedian_ms\tcheck\ttimes_ms").unwrap();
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

/// Runs `f` under the time budget (see the crate docs) and returns the samples in milliseconds,
/// sorted ascending, and the last result. Warm-up is the caller's: run `f` once before this if the
/// program did so before.
pub fn sample<T>(min_iters: usize, mut f: impl FnMut() -> T) -> (Vec<f64>, T) {
    match try_sample(min_iters, || Ok::<T, std::convert::Infallible>(f())) {
        Ok(r) => r,
        Err(e) => match e {},
    }
}

/// [`sample`] for a fallible `f`; the first error stops sampling and is returned.
pub fn try_sample<T, E>(
    min_iters: usize,
    mut f: impl FnMut() -> Result<T, E>,
) -> Result<(Vec<f64>, T), E> {
    let (min_time, max_samples) = {
        let s = state();
        (s.min_time, s.max_samples)
    };
    let min_iters = min_iters.max(1);
    let max = max_samples.max(min_iters);
    let mut ts = Vec::with_capacity(min_iters);
    let mut spent = 0.0;
    let mut last;
    loop {
        let t = Instant::now();
        last = std::hint::black_box(f()?);
        let ms = t.elapsed().as_secs_f64() * 1e3;
        ts.push(ms);
        spent += ms;
        if ts.len() >= max || (ts.len() >= min_iters && spent >= min_time * 1e3) {
            break;
        }
    }
    ts.sort_by(f64::total_cmp);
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
pub fn record(label: impl AsRef<str>, times_ms: &[f64], check: impl Display) {
    write_row(label.as_ref(), times_ms, &check.to_string());
}

/// Writes a row with no timing, only a result that must be the same in every build (a coverage
/// sum, a parity count).
pub fn check(label: impl AsRef<str>, value: impl Display) {
    write_row(label.as_ref(), &[], &value.to_string());
}

fn write_row(label: &str, times_ms: &[f64], check: &str) {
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
        "{}\t{}\t{label}\t{}\t{}\t{}\t{}",
        s.program,
        s.section,
        times_ms.len(),
        if times_ms.is_empty() { String::new() } else { format!("{:.4}", median(times_ms)) },
        clean(check),
        times_ms.iter().map(|t| format!("{t:.4}")).collect::<Vec<_>>().join(","),
    );
    if let Some(w) = s.out.as_mut() {
        writeln!(w, "{line}").and_then(|()| w.flush()).expect("write BENCH_ROWS");
    }
}
