# noodles-bam-par

## Crate rules

- Work only inside this crate. Don't edit the upstream `noodles-*` crates or the
  root `Cargo.toml`. Add dependencies only to this crate's `Cargo.toml`.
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
- Run the full checks once per change, when it is finished:
  `scripts/verify_strict.sh`, plus `--sanitizers` for unsafe or threading code.
  If the code changes afterwards, run them again.
- For code changes, also run every benchmark before and after. Don't pick only
  the ones you expect to change.
- When a change moves a benchmark beyond noise (confirmed by a 4-round rerun),
  the same commit records it in `BENCHMARKS.md`: update the current-state table
  and add a per-change entry with the before and after rows, copied from the
  output files, with the program, input, threads, rounds and source path. Say
  in one line that the other benchmarks were run and did not move. The
  CHANGELOG keeps a short summary and points to `BENCHMARKS.md`.
- With subagents, the main agent runs the full checks and benchmarks. A subagent
  runs the related tests and reports what it left unchecked.
- Say what you ran, skipped and left untested.
