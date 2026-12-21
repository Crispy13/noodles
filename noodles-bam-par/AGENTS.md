# noodles-bam-par

## Crate rules

- Work only inside this crate. Don't edit the upstream `noodles-*` crates or the
  root `Cargo.toml`. Add dependencies only to this crate's `Cargo.toml` and to
  its own nested packages (`fuzz/`, `benchmarks/`, each with its own
  `[workspace]`). Never add a git or C-library dependency (such as rust-htslib)
  to this crate's dev-dependencies: it would enter the lock file of every
  noodles crate.
- Keep CRC32 verification on by default.
- Commit or push only when asked.

## Test rules

Read `TESTING.md` before adding or changing tests.

- Every bug fix needs a regression test. Run it against the unfixed code and
  report the failure. New behaviour needs tests too, including error paths.
- Reuse existing fixtures and oracles. Put new unit suites in
  `src/tests/<topic>.rs`, not in `src/tests.rs`.
- Get expected values from stock noodles, htslib, the spec or a naive oracle,
  never from this crate's output.
- Test one behaviour per test, and name the test after it.
- Check the error kind or value. A bare `is_err()` is not enough.
- Don't sleep to wait for threads. Use fixed or printed seeds and unique temp
  dirs.
- Never weaken, `#[ignore]` or delete a test to make it pass.

## Checks

- While working, run only the related tests, `cargo fmt` and `cargo clippy`.
- When a change is finished, run the full checks first, then the benchmarks:
  1. `scripts/verify_strict.sh`; add `--sanitizers` for unsafe or threading
     code, `--miri` for changes to the record decoder's unsafe code, and
     `--benches` when `benchmarks/` changed. If the code changes afterwards,
     run them again.
  2. For code changes, every benchmark, old against new (`BENCHMARKS.md`, How
     benchmarks are run and compared): `benchmarks/bench_cycle.sh build` for
     both, `run` (each program old, new, new, old), then
     `benchmarks/bench_compare.py compare`. Don't pick only the benchmarks you
     expect to change. A hard error (a failed run, NaN, a missing row, a
     different check value or output) stops the round until it is explained.
  3. No row is `moved` before a rerun. Rows marked `rerun` get a 4-round
     rerun of only those rows and their sections' control rows (`compare`
     prints the `bench_cycle.sh rerun` command), compared with
     `compare <round> --with <rerun>`. Each row ends as moved, noise or
     unresolved. `bench_cycle.sh instr` gives a row's instruction count when
     wall time can't decide.
  4. `bench_compare.py record <round dir> --round <id>` appends the round to
     `benchmarks/history.csv`, which the same commit includes.
  5. Every 5 rounds, also run the current build against the oldest build in
     `history.csv` at the suite's thread count (`BENCH_THREADS`), so that small
     changes can't add up unseen.
- For a change to a small internal piece, a Criterion microbenchmark in
  `benchmarks/` may be added next to the full suite; it doesn't replace it.
- When a change moves a benchmark (outcome `moved`), the same commit records it
  in `BENCHMARKS.md`: update the current-state table and add a per-change entry
  with the before and after rows, copied from the output files, with the
  program, input, threads, rounds, the round directory, the `history.csv`
  round and the two build records. Say in one line that the other benchmarks
  were run and did not move, and list the unresolved rows. The CHANGELOG keeps
  a short summary and points to `BENCHMARKS.md`.
- With subagents, the main agent runs the full checks and benchmarks. A subagent
  runs the related tests and reports what it left unchecked.
- Say what you ran, skipped and left untested.
