#!/usr/bin/env bash
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
CRATE_DIR="$(cd "$SCRIPT_DIR/.." && pwd)"
ROOT_DIR="$(cd "$CRATE_DIR/.." && pwd)"
MANIFEST="$ROOT_DIR/Cargo.toml"
# Target dirs of the coverage, sanitizer and Miri builds: cargo's output only.
WORK_DIR="${CARGO_TARGET_DIR:-$ROOT_DIR/target}/noodles_bam_par_verify"
# Logs, coverage profiles and temporary files (kept out of target/ and of the system /tmp).
SCRATCH_DIR="$ROOT_DIR/tmp/verify"

# Run the exhaustive `pileup_admission_windows` matrix (release builds: the full cartesian
# product of max_depth x threads x chunk size x window cap x halo; debug builds: a 6x larger
# random sample). Seeds are printed (`NOODLES_BAM_PAR_MATRIX_SEED=<n>` replays a run).
export NOODLES_BAM_PAR_FULL_MATRIX=1

RUN_FAST=1
RUN_COV=0
RUN_SAN=0
RUN_FUZZ=0
RUN_MIRI=0
RUN_BENCHES=0

for arg in "$@"; do
    case "$arg" in
        --coverage)
            RUN_FAST=0
            RUN_COV=1
            ;;
        --sanitizers)
            RUN_FAST=0
            RUN_SAN=1
            ;;
        --fuzz)
            RUN_FAST=0
            RUN_FUZZ=1
            ;;
        --miri)
            RUN_FAST=0
            RUN_MIRI=1
            ;;
        --benches)
            RUN_FAST=0
            RUN_BENCHES=1
            ;;
        --full)
            RUN_FAST=1
            RUN_COV=1
            RUN_SAN=1
            RUN_FUZZ=1
            RUN_MIRI=1
            ;;
        *)
            echo "Unknown option: $arg" >&2
            echo "Usage: $0 [--coverage] [--sanitizers] [--fuzz] [--miri] [--benches] [--full]" >&2
            exit 2
            ;;
    esac
done

check_bench_lock() {
    # benchmarks/ is its own workspace with a tracked lock file, which names the versions of the
    # noodles crates: after an upstream release it is out of date and the benchmarks, built with
    # --locked, don't build. (fuzz/Cargo.lock is not tracked: cargo updates it by itself.)
    local manifest="$CRATE_DIR/benchmarks/Cargo.toml"
    local host_triple
    host_triple="$(rustc -vV | awk '/^host:/ { print $2 }')"
    echo "=== benchmarks/Cargo.lock is up to date ==="
    if ! cargo metadata --locked --filter-platform "$host_triple" --format-version 1 \
        --manifest-path "$manifest" >/dev/null; then
        echo "The check of benchmarks/Cargo.lock failed. If it is out of date, update it with:" >&2
        echo "    cargo update --workspace --manifest-path $manifest" >&2
        return 1
    fi
}

run_fast_gate() {
    echo "=== [1/5] cargo fmt --check ==="
    cargo fmt --manifest-path "$MANIFEST" --all -- --check

    echo "=== [2/5] cargo clippy --all-targets -- -D warnings ==="
    cargo clippy --manifest-path "$MANIFEST" -p noodles-bam-par --all-targets -- -D warnings

    echo "=== [3/5] RUSTDOCFLAGS='-D warnings' cargo doc ==="
    RUSTDOCFLAGS="-D warnings" cargo doc --manifest-path "$MANIFEST" -p noodles-bam-par --no-deps

    echo "=== [4/5] cargo nextest run --all-features + doctests ==="
    if command -v cargo-nextest >/dev/null 2>&1; then
        cargo nextest run --manifest-path "$MANIFEST" -p noodles-bam-par --all-features --status-level=fail --final-status-level=pass
    else
        cargo test --manifest-path "$MANIFEST" -p noodles-bam-par --all-features --tests --lib
    fi
    cargo test --manifest-path "$MANIFEST" -p noodles-bam-par --doc

    echo "=== [5/5] cargo test --release ==="
    if command -v cargo-nextest >/dev/null 2>&1; then
        cargo nextest run --manifest-path "$MANIFEST" -p noodles-bam-par --release --all-features --status-level=fail --final-status-level=pass
    else
        cargo test --manifest-path "$MANIFEST" -p noodles-bam-par --release --lib --tests
    fi
}

run_coverage() {
    echo "=== LLVM Source-Based Coverage (noodles-bam-par/src/) ==="
    local sysroot host_triple bin_dir profdata_bin cov_bin cov_dir target_dir profdata
    sysroot="$(rustc --print sysroot)"
    host_triple="$(rustc -vV | awk '/^host:/ { print $2 }')"
    bin_dir="$sysroot/lib/rustlib/$host_triple/bin"
    profdata_bin="$bin_dir/llvm-profdata"
    cov_bin="$bin_dir/llvm-cov"
    if [[ ! -x "$profdata_bin" || ! -x "$cov_bin" ]]; then
        echo "Missing llvm-profdata/llvm-cov in $bin_dir (install rustup component llvm-tools)" >&2
        exit 1
    fi

    cov_dir="$SCRATCH_DIR/cov"
    target_dir="$WORK_DIR/cov_target"
    profdata="$cov_dir/merged.profdata"
    rm -rf "$cov_dir"
    mkdir -p "$cov_dir"

    RUSTFLAGS="-C instrument-coverage" \
    LLVM_PROFILE_FILE="$cov_dir/p-%p-%m.profraw" \
    CARGO_TARGET_DIR="$target_dir" \
        cargo test --manifest-path "$MANIFEST" -p noodles-bam-par --all-features --lib --tests

    "$profdata_bin" merge -sparse "$cov_dir"/*.profraw -o "$profdata"

    # Ask cargo for the exact test executables it just built (their location depends on the
    # cargo version/build-dir layout; globbing a directory can pick up stale binaries).
    local objects=()
    while IFS= read -r exe; do
        objects+=("-object=$exe")
    done < <(
        RUSTFLAGS="-C instrument-coverage" \
        CARGO_TARGET_DIR="$target_dir" \
            cargo test --manifest-path "$MANIFEST" -p noodles-bam-par --all-features --lib --tests \
            --no-run --message-format=json 2>/dev/null |
            grep -o '"executable":"[^"]*"' | sed -e 's/^"executable":"//' -e 's/"$//'
    )
    if [[ ${#objects[@]} -eq 0 ]]; then
        echo "No instrumented test executables found" >&2
        exit 1
    fi

    "$cov_bin" report \
        --instr-profile="$profdata" \
        --ignore-filename-regex='tests\.rs|/tests/|/\.cargo/|/\.rustup/|noodles-(bam|bgzf|csi|sam|core)/' \
        --show-branch-summary=false \
        "${objects[@]}"
}

run_sanitizers() {
    echo "=== Nightly AddressSanitizer (ASan) ==="
    local host_triple san_target
    host_triple="$(rustc -vV | awk '/^host:/ { print $2 }')"
    san_target="$WORK_DIR/san"

    RUSTFLAGS="-Zsanitizer=address" \
    CARGO_TARGET_DIR="$san_target/asan" \
        cargo +nightly test --manifest-path "$MANIFEST" -p noodles-bam-par --all-features --target "$host_triple" --lib --tests

    echo "=== Nightly ThreadSanitizer (TSan) ==="
    # scripts/tsan_suppressions.txt covers only crossbeam-deque's speculative Buffer read/write
    # (see the file); any other race fails the run. TSan prints how many reports it suppressed.
    local nightly_sysroot
    nightly_sysroot="$(rustup run nightly rustc --print sysroot 2>/dev/null || true)"
    if [[ -n "$nightly_sysroot" && -f "$nightly_sysroot/lib/rustlib/src/rust/library/Cargo.lock" ]]; then
        TSAN_OPTIONS="suppressions=$SCRIPT_DIR/tsan_suppressions.txt:print_suppressions=1" \
        RUSTFLAGS="-Zsanitizer=thread" \
        CARGO_TARGET_DIR="$san_target/tsan" \
            cargo +nightly test --manifest-path "$MANIFEST" -p noodles-bam-par --all-features -Z build-std --target "$host_triple" --lib --tests
    else
        echo "[SKIP] TSan skipped: nightly rust-src not installed (install with: rustup component add rust-src --toolchain nightly)"
    fi
}

run_miri() {
    # Miri checks the unsafe code of the record decoder (raw_record.rs `Feeder`) for undefined
    # behaviour. It can't run C (libdeflate), so only the tests that avoid it are run; they
    # build their inputs in memory under cfg(miri). Takes about 10 minutes.
    echo "=== cargo +nightly miri test --lib tests::record_decoder ==="
    MIRIFLAGS="-Zmiri-disable-isolation" \
    CARGO_TARGET_DIR="$WORK_DIR/miri" \
        cargo +nightly miri test --manifest-path "$MANIFEST" -p noodles-bam-par --lib tests::record_decoder
}

run_benches() {
    # The bench package (benchmarks/) is its own workspace and needs libclang for rust-htslib's
    # bindgen: BENCH_ENV (default tmp/env.sh) is sourced in a subshell for this step only.
    local bench_dir="$CRATE_DIR/benchmarks"
    local env_file="${BENCH_ENV:-$ROOT_DIR/tmp/env.sh}"
    echo "=== benchmarks: clippy -D warnings, unit tests, bench_compare.py and bench_cycle.sh self-tests ==="
    (
        if [[ -f "$env_file" ]]; then
            set +u
            # shellcheck disable=SC1090
            source "$env_file"
            set -u
        fi
        cargo clippy --release --manifest-path "$bench_dir/Cargo.toml" --all-targets --locked -- -D warnings
        cargo test --release --manifest-path "$bench_dir/Cargo.toml" --lib --locked
    )
    mkdir -p "$SCRATCH_DIR/bench_selftest"
    TMPDIR="$SCRATCH_DIR/bench_selftest" python3 "$bench_dir/bench_compare.py" self-test
    TMPDIR="$SCRATCH_DIR/bench_selftest" "$bench_dir/bench_cycle.sh" self-test
    rm -rf "$SCRATCH_DIR/bench_selftest"
}

run_fuzz() {
    local fuzz_time="${FUZZ_TIME:-10}"
    local host_triple
    host_triple="$(rustc -vV | awk '/^host:/ { print $2 }')"
    local targets=(
        fuzz_aux_and_cigar fuzz_bgzf_and_record fuzz_unindexed_sync fuzz_pileup_and_depth
        fuzz_bgzf_reader fuzz_stream_reader fuzz_indexed_query
    )
    # One target dir for the build and the run: `cargo fuzz build` would otherwise follow
    # CARGO_TARGET_DIR while the run below looked in fuzz/target, and fuzzed stale binaries.
    local fuzz_target_dir="$CRATE_DIR/fuzz/target"

    # `fuzz/` is its own workspace, so the fmt and clippy gates of the crate do not see it.
    echo "=== fuzz/: cargo fmt --check, cargo clippy --bins -- -D warnings ==="
    cargo fmt --manifest-path "$CRATE_DIR/fuzz/Cargo.toml" -- --check
    cargo clippy --manifest-path "$CRATE_DIR/fuzz/Cargo.toml" --bins \
        --target-dir "$fuzz_target_dir/lint" -- -D warnings

    echo "=== cargo +nightly fuzz build + parallel ${#targets[@]}-target run (${fuzz_time}s per target) ==="
    cargo +nightly fuzz build --fuzz-dir "$CRATE_DIR/fuzz" --target-dir "$fuzz_target_dir"

    local bin_dir="$fuzz_target_dir/$host_triple/release"
    local pids=()
    local logs=()
    for t in "${targets[@]}"; do
        local art_dir="$CRATE_DIR/fuzz/artifacts/$t"
        local corp_dir="$CRATE_DIR/fuzz/corpus/$t"
        local log_file="$SCRATCH_DIR/fuzz/${t}.log"
        mkdir -p "$art_dir" "$corp_dir" "$SCRATCH_DIR/fuzz/tmp"
        TMPDIR="$SCRATCH_DIR/fuzz/tmp" "$bin_dir/$t" \
            -artifact_prefix="$art_dir/" \
            -max_total_time="$fuzz_time" \
            "$corp_dir" >"$log_file" 2>&1 &
        pids+=("$!")
        logs+=("$log_file")
    done

    local failed=0
    for idx in "${!targets[@]}"; do
        local t="${targets[$idx]}"
        local pid="${pids[$idx]}"
        local log_file="${logs[$idx]}"
        if wait "$pid"; then
            local summary
            summary="$(grep -E "DONE|Done " "$log_file" | tail -n 2 | tr '\n' ' ' || true)"
            echo "  [PASS] $t: ${summary:-completed}"
        else
            echo "  [FAIL] $t (log: $log_file):" >&2
            cat "$log_file" >&2
            failed=1
        fi
    done

    rm -rf "$SCRATCH_DIR/fuzz"
    if [[ "$failed" -ne 0 ]]; then
        return 1
    fi
}

if [[ "$RUN_FAST" -eq 1 || "$RUN_BENCHES" -eq 1 ]]; then
    check_bench_lock
fi
if [[ "$RUN_FAST" -eq 1 ]]; then
    run_fast_gate
fi
if [[ "$RUN_COV" -eq 1 ]]; then
    run_coverage
fi
if [[ "$RUN_SAN" -eq 1 ]]; then
    run_sanitizers
fi
if [[ "$RUN_FUZZ" -eq 1 ]]; then
    run_fuzz
fi
if [[ "$RUN_MIRI" -eq 1 ]]; then
    run_miri
fi
if [[ "$RUN_BENCHES" -eq 1 ]]; then
    run_benches
fi
