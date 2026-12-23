# Testing guide

Rules for adding or changing tests in `noodles-bam-par`, for people and coding
agents. **Must** rules block a change. **Should** rules need a stated reason to
skip. Numbers in brackets refer to the [sources](#sources). Rules marked
*(project)* are our own choices, not a cited standard.

They apply to new and changed tests. Do not rewrite old tests only to match.

## Checklist

- [ ] I searched for existing coverage and fixtures first.
- [ ] A bug fix has a regression test that failed before the fix.
- [ ] Expected values do not come from the code under test.
- [ ] Each test checks one behaviour, and its name says which.
- [ ] Errors are checked by kind or value, not only with `is_err()`.
- [ ] Boundaries, empty input, malformed input and error paths are covered.
- [ ] Nothing depends on sleeps, unrecorded seeds, test order or shared files.
- [ ] No existing test was weakened, ignored or deleted to get a pass.
- [ ] `scripts/verify_strict.sh` passes, and the report says what was not tested.

## 1. Choose what to test

- **Must** add tests for new behaviour, including how it fails. If breaking it
  would matter, it needs a test [1].
- **Must** test both sides of every boundary: the last valid value and its
  closest invalid neighbour [2].
- **Should** split inputs into groups the code treats alike, and cover each
  group, valid and invalid, at least once [2].
- **Should** prefer the public API [3]. Rust also allows testing private
  functions [4]; do so when their cases are hard to reach from outside.

Cases that matter in this crate *(project)*:

| Area | Cases |
|---|---|
| Input | empty file, header only, one record, unmapped only |
| BGZF | empty block, record spanning blocks, truncated block, bad CRC32, missing EOF block |
| Regions | first and last base, contig end, past the end, empty contig, overlapping regions |
| Records | no CIGAR, zero-length operations, long CIGAR (`CG` tag), missing qualities (`0xFF`) |
| Threads | 1 and several threads give the same result, in the same order where order is promised |
| Control flow | callback error, callback panic, cancel, cancel then reset, reuse after failure |
| Output | a failed or panicked write never looks like a complete file |

## 2. Regression tests

- **Must** add a test that exhibits the bug. SQLite does not count a bug as fixed
  until it has one [5].
- **Must** run that test against the unfixed code and confirm that it fails for
  the expected reason *(project)*. A compile error or an unrelated panic does not
  count. Include the failure output in the report.
- **Must** also run the rest of the suite. Confirming the fix and checking for
  side effects are separate steps [2].

To get the unfixed code, undo only the fix or use a separate worktree. Do not use
`git stash`, because worktrees share one stash.

## 3. Correct expected values

**Must** use a source independent of the code under test *(project)*. SQLite does
this by comparing its answers with other database engines [5]. Good sources:

1. A value worked out by hand from the SAM/BAM specification.
2. Stock `noodles`, or documented htslib behaviour.
3. A simple, obviously correct implementation written in the test.
4. A property that must hold, such as "writing then reading returns the same
   records" or "chunk size does not change the result".

Never paste this crate's output in as the expected value. Comparing two of its
own code paths is useful, but both can share a bug, so it is not enough alone.

## 4. Readable tests

- **Must** test one behaviour per test. An "and" in the name usually means it
  should be split [3].
- **Must** name the behaviour, for example
  `range_past_end_of_file_returns_unexpected_eof` [3].
- **Should** set up, run, then assert, in that order [6].
- **Should** keep loops and conditions out of simple tests [3]. Generated and
  matrix tests need them, so their failure messages must print the failing case.
- **Should** check results, not which internal functions were called [3].
- **Should** accept some repetition if it keeps the test clear on its own [3].

Check the actual error:

```rust
// Weak: passes for any error, including the wrong one.
assert!(result.is_err());

// Better: passes only for the intended kind of error.
let err = result.unwrap_err();
assert_eq!(err.kind(), io::ErrorKind::UnexpectedEof);
```

If several failures share a kind, also check a stable part of the message. For
panics, use `#[should_panic(expected = "...")]` or inspect the caught payload.

## 5. Repeatable tests

- **Must not** use a sleep to wait for another thread [7]. Use a channel, barrier
  or condition variable, with a generous timeout only to stop a hang.
- **Must** pass in any order and in parallel. Each test creates its own data [1].
- **Must** use a unique temporary directory, and respect `TMPDIR` *(project)*.
- **Must** use fixed seeds, or print the seed on failure. Turn each failing
  random case into a permanent test *(project)*.
- **Must not** assert on elapsed time. Speed belongs in benchmarks *(project)*.
- **Must** treat a flaky test as a bug: the same code both passes and fails, and
  the cause may be a real defect [8]. Never just rerun it until it passes.

Run each new concurrency test 20 times in release mode *(project)*. This can find
a race but cannot prove there is none.

## 6. Documentation tests

- **Should** give each public item an example, or link to one nearby [9].
- **Must** use `?` in examples, not `unwrap()`. Hide setup lines with `#` [9].
- **Must** document errors and panics in `# Errors` and `# Panics` [9].
- **Should** let examples run. Use `no_run` when one needs a real file, and
  `compile_fail` only to show that misuse is rejected [10].
- **Must not** use `ignore` to hide a broken example *(project)*.

Doctests explain the API. They do not replace edge-case tests.

## 7. Where tests go

| Kind | Location |
|---|---|
| Unit tests that need private access | `src/tests/<topic>.rs`, declared in `src/tests.rs` |
| Public API, stress and property tests | `tests/*.rs` |
| Shared integration helpers | `tests/common/mod.rs` |
| Fuzzing of untrusted bytes | `fuzz/fuzz_targets/` |
| Speed | `benches/` |

Do not add new suites to the body of `src/tests.rs`; it is already too large
*(project)*. Do not add a test dependency without asking *(project)*.

## 8. Run the checks

From the repository root:

```sh
# One test. Check that the summary shows it ran: a filter that matches nothing
# still succeeds.
cargo test -p noodles-bam-par --lib <test_name>

# Required: format, clippy, docs, doctests, debug and release tests.
noodles-bam-par/scripts/verify_strict.sh

# When they apply.
noodles-bam-par/scripts/verify_strict.sh --sanitizers  # unsafe or threading
noodles-bam-par/scripts/verify_strict.sh --fuzz        # parsing, BGZF, record sync, readers
# It also runs fmt and clippy on fuzz/, its own workspace. The default FUZZ_TIME
# of 10 s per target is a smoke run; after a change to that code, run it with
# FUZZ_TIME=600. A target that reads the input as a BGZF file must build valid
# blocks from it (fuzz/fuzz_targets/common.rs): random bytes never pass the CRC32
# check, so the code after it is never reached. The reader targets compare with
# stock noodles and allow only the documented differences (common.rs).
noodles-bam-par/scripts/verify_strict.sh --coverage    # large changes

# Changes to pileup, depth, admission or the planner: the cross-checks against
# real htslib (rust-htslib, so built from benchmarks/ with tmp/env.sh sourced).
# Each prints a TOTAL line; both must report 0 mismatches.
source tmp/env.sh
cargo build --release --locked --manifest-path noodles-bam-par/benchmarks/Cargo.toml \
    --bin htslib_oracle_diff --bin htslib_admission_diff
target/release/htslib_oracle_diff          # 30 adversarial BAMs, about 20 s
target/release/htslib_admission_diff all --dir tmp/hdiff \
    --bam tmp/bench_data/chr20_slice.bam   # every pileup API, about 13 min
```

After a merge of an upstream release:

1. Update the lock file of the benchmarks, which names the versions of the
   noodles crates, and check that nothing else in it changed:
   `cargo update --workspace --manifest-path noodles-bam-par/benchmarks/Cargo.toml`.
   `verify_strict.sh` stops at its first step until this is done.
2. Read what upstream changed in `noodles-bam`, `-bgzf`, `-csi`, `-core` and
   `-sam`. Tests that compare with stock follow it, so a change of an error or a
   result needs a look at this crate's docs too.
3. Run `verify_strict.sh`, `--benches` and `--fuzz` with `FUZZ_TIME=600`, then
   the benchmarks, the commit before the merge against the merged code.

`--sanitizers` skips ThreadSanitizer, with a message, if the nightly `rust-src`
component is missing. Report that as skipped, not passed.

Coverage shows what was **not** run. High coverage does not prove that tests
check anything [11], so this guide sets no target percentage. Mutation testing is
a stronger check: it breaks the code on purpose and reports breaks that no test
notices. If `cargo-mutants` is installed, limit it to your change [12]:

```sh
mkdir -p tmp
git diff HEAD > tmp/change.diff
TMPDIR="$PWD/tmp" cargo mutants --in-diff tmp/change.diff --package noodles-bam-par
```

## 9. Changing existing tests

A refactor, new feature or bug fix should rarely need an existing test to change.
An intended behaviour change does [3]. When a test fails, assume the code is wrong
first.

**Must not** loosen an assertion, add `#[ignore]`, shrink the inputs or delete a
test to get a pass *(project)*. If the test itself is wrong, say why, cite the
correct behaviour and change it visibly.

## 10. Report

State which tests were added and what each protects, the before-fix failure for
each bug, the commands run with their results, and anything skipped or untested.
Testing can show that defects exist, not that there are none [2].

## Sources

1. *Software Engineering at Google*, [ch. 11, Testing Overview](https://abseil.io/resources/swe-book/html/ch11.html)
2. ISTQB, [Foundation Level Syllabus v4.0.1](https://www.istqb.org/wp-content/uploads/2024/11/ISTQB_CTFL_Syllabus_v4.0.1.pdf), sections 1.3, 2.2.3, 4.2.1 and 4.2.2
3. *Software Engineering at Google*, [ch. 12, Unit Testing](https://abseil.io/resources/swe-book/html/ch12.html)
4. *The Rust Programming Language*, [Test Organization](https://doc.rust-lang.org/book/ch11-03-test-organization.html)
5. SQLite, [How SQLite Is Tested](https://www.sqlite.org/testing.html)
6. *The Rust Programming Language*, [How to Write Tests](https://doc.rust-lang.org/book/ch11-01-writing-tests.html)
7. Martin Fowler, [Eradicating Non-Determinism in Tests](https://martinfowler.com/articles/nonDeterminism.html)
8. Google Testing Blog, [Flaky Tests at Google](https://testing.googleblog.com/2016/05/flaky-tests-at-google-and-how-we.html)
9. [Rust API Guidelines: Documentation](https://rust-lang.github.io/api-guidelines/documentation.html)
10. *The rustdoc book*, [Documentation tests](https://doc.rust-lang.org/rustdoc/write-documentation/documentation-tests.html)
11. Google Testing Blog, [Code Coverage Best Practices](https://testing.googleblog.com/2020/08/code-coverage-best-practices.html)
12. *cargo-mutants*, [Incremental tests of modified code](https://mutants.rs/in-diff.html)
