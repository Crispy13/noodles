#!/usr/bin/env bash
# Builds and runs the benchmark suite for an old and a new build of noodles-bam-par.
#
#   bench_cycle.sh build <rev|.>                     build the bench package of a commit, or of HEAD
#                                                    with the working tree's changes to
#                                                    noodles-bam-par (`.`)
#   bench_cycle.sh run <old id> <new id> <round> [--rounds N]
#                                                    every program: a warm-up run, then ABBA order
#                                                    (old new new old ...; default 2 rounds)
#   bench_cycle.sh rerun <old id> <new id> <round> --rows <name>:<regex> [--rows ...] [--rounds N]
#                        [--layout-offset K]         only these rows (BENCH_FILTER), default 4 rounds
#   bench_cycle.sh instr <old id> <new id> <name>:<regex> [--times N]
#                                                    instructions:u of one row, old against new
#   bench_cycle.sh list                              the programs and their arguments
#
# Every build is made in the same git worktree, tmp/bench/src, so that code that is the same
# in two builds is compiled to the same machine code at the same place (see cmd_build). Each build
# also links its timed programs in BENCH_LAYOUTS other function orders (layout<k>/), and every
# timed run uses its own: round r runs the old build's layout 2g-1 and the new build's layout 2g,
# g = r + the layout offset (0 for run, 2 for rerun), so each side is averaged over layouts.
# Builds go to tmp/bench/bins/<id>/ with build.txt (commit, diff hash, toolchain, flags, lock
# hash); <id> is the short commit, plus `-d<hash>` for uncommitted changes. Runs go to
# tmp/bench/runs/<round>/: <name>_<old|new>_<r>.{txt,tsv,perf}, warmup/<name>.{txt,tsv},
# meta.json, fail.txt, log.txt.
# A run is skipped when its .tsv already ends with `#exit`, so an interrupted round resumes, with
# the same builds and settings (rounds, rows, layout offset, BENCH_THREADS; otherwise it stops).
# Compare with bench_compare.py (see BENCHMARKS.md, "How benchmarks are run and compared").
#
# Environment: BENCH_DATA (inputs, default tmp/bench_data), BENCH_WORK (scratch for written BAMs,
# default /dev/shm/bench_cycle, a RAM disk as in earlier rounds), BENCH_ENV (sourced before
# building and running, default tmp/env.sh: conda's libclang for rust-htslib's bindgen),
# BENCH_TIMEOUT (seconds per program run, default 1800), BENCH_LAYOUTS (link orders per build,
# default 12: the 2 rounds of a run and the 4 of its rerun, two sides each), BENCH_THREADS (the
# thread count of every program: this crate's pool, stock's workers and htslib's threads, default
# 12, which spread less than 8 in round 18's A/A (BENCHMARKS.md, Thread count); `onembp4` keeps
# its 4. meta.json records it; a build whose own bench_cycle.sh predates the
# setting, `bench threads` missing from its build.txt, runs only at 12).
set -euo pipefail

ROOT="$(git -C "$(dirname "${BASH_SOURCE[0]}")" rev-parse --show-toplevel)"
REL="noodles-bam-par/benchmarks"
# What is kept goes to tmp/bench/; target/ holds only what cargo builds and can be deleted.
BINS="$ROOT/tmp/bench/bins"
RUNS="$ROOT/tmp/bench/runs"
BUILD_TARGET="$ROOT/target/bench_build"
SRC="$ROOT/tmp/bench/src"
SRC_TAG="source dir: tmp/bench/src"
LAYOUTS="${BENCH_LAYOUTS:-12}"
LAYOUT_ARG="-Wl,--shuffle-sections=.text*="
RUSTFLAGS_BENCH="-C llvm-args=-align-all-functions=6"
DATA="${BENCH_DATA:-$ROOT/tmp/bench_data}"
WORK="${BENCH_WORK:-/dev/shm/bench_cycle}"
ENV_FILE="${BENCH_ENV:-$ROOT/tmp/env.sh}"
TIMEOUT="${BENCH_TIMEOUT:-1800}"
THREADS="${BENCH_THREADS:-12}"

die() { echo "bench_cycle: $*" >&2; exit 2; }

[[ "$THREADS" =~ ^[1-9][0-9]*$ ]] || die "BENCH_THREADS must be a positive integer, not '$THREADS'"

# Builds made before the thread count was a setting hard-code 12 in some programs and would
# ignore it, so they run only at 12.
check_threads() {
  local b
  [ "$THREADS" = 12 ] && return
  for b in "$@"; do
    grep -qxF "bench threads: argument" "$BINS/$b/build.txt" ||
      die "build $b runs its programs only at 12 threads (no 'bench threads' in its build.txt), not $THREADS"
  done
}

load_env() {
  # tmp/env.sh activates conda and cd's to the repo root.
  if [ -f "$ENV_FILE" ]; then
    set +u
    # shellcheck disable=SC1090
    source "$ENV_FILE"
    set -u
  fi
  cd "$ROOT"
}

# name|binary|arguments ($B chr20 slice, $L long reads, $D deep sites prefix, $W scratch, $C csi
# work dir, $P panel cohort dir, $T the thread count). Same programs and arguments as the earlier
# full runs.
programs() {
  cat <<'EOF'
fast|fast_api_bench|$B 7 $T
io|io_api_bench|$B $W 7 $T
trait|trait_route|$B $T
region|region_bench|$B $T 7
ergo|ergo_bench|$B $T 5
chunk|chunk_sweep|$B $T
onembp4|one_mbp_bench|$B $W 4 5
pull|pull_bench|$B $T 5
stream|stream_bench|$B $T 5
batched|batched_pileup_bench|$B $T
depthcap|depth_cap_bench|$B --threads $T
deep|depth_cap_bench|$D.bam 5 --sites $D.tsv --uncapped --threads $T
panel|multi_bam_panel_bench|--dir $P --iters 3 --threads $T
mid|multi_mid_bench|$B $T 5
csi|csi_bench|$B $C $T 5
long|longread_bench|$L $T 5
write|write_bench|$B $W $T 5
bamio|bam_io_bench|$B $W $T 3
EOF
}

# The binaries that runs time (each once).
program_bins() { programs | cut -d'|' -f2 | sort -u; }

ALL_BINS="fast_api_bench io_api_bench trait_route region_bench ergo_bench chunk_sweep one_mbp_bench pull_bench stream_bench batched_pileup_bench depth_cap_bench multi_bam_panel_bench multi_mid_bench csi_bench longread_bench write_bench bam_io_bench gen_longread gen_deep_sites htslib_admission_diff htslib_oracle_diff"

tree_hash() {
  # Hash of the uncommitted changes and untracked files that a working-tree build would include.
  (cd "$ROOT" && {
    git diff HEAD -- noodles-bam-par ':(exclude)noodles-bam-par/benchmarks/history.csv'
    git ls-files --others --exclude-standard -- noodles-bam-par | LC_ALL=C sort | while read -r f; do
      echo "== $f"; cat "$f"; done
  } | sha256sum | cut -c1-8)
}

# Checks out commit $1 in the build worktree $SRC, with nothing else in it.
prepare_src() {
  local sha="$1"
  # $SRC sits inside this repository: without a worktree of its own there, git -C "$SRC" would
  # act on the main working tree, so check where it points before anything is checked out.
  if [ "$(git -C "$SRC" rev-parse --show-toplevel 2>/dev/null)" != "$SRC" ]; then
    [ ! -e "$SRC" ] || die "$SRC exists but is not a git worktree; remove it"
    # --force: also if a deleted $SRC is still registered (without pruning other worktrees).
    git worktree add --force --detach "$SRC" "$sha" >/dev/null
    [ "$(git -C "$SRC" rev-parse --show-toplevel 2>/dev/null)" = "$SRC" ] ||
      die "could not create the git worktree $SRC"
  fi
  git -C "$SRC" checkout --quiet --detach --force "$sha"
  git -C "$SRC" clean -fdq
}

# Every build is made in the one worktree $SRC, also for `.`, whose changes are copied there.
# `benchmarks/` is its own Cargo workspace and its path dependencies lie outside it, so cargo
# hashes their absolute paths into the metadata of every crate: two builds from different
# directories differ in every symbol, codegen unit and function order, also where their code is
# the same, and stock rows read differently (up to 5%, BENCHMARKS.md, "Builds"). The worktree is
# kept, so cargo recompiles only what changed.
cmd_build() {
  local rev="${1:?usage: bench_cycle.sh build <rev|.>}" sha id
  load_env
  if [ "$rev" = "." ]; then
    [ -z "$(git status --porcelain --untracked-files=no -- . ':(exclude)noodles-bam-par')" ] ||
      die "uncommitted changes outside noodles-bam-par would not be built; commit or stash them"
    sha=$(git rev-parse HEAD)
    id=${sha:0:12}
    if [ -n "$(git status --porcelain -- noodles-bam-par ':(exclude)noodles-bam-par/benchmarks/history.csv')" ]; then
      id="$id-d$(tree_hash)"
    fi
  else
    sha=$(git rev-parse --verify "$rev^{commit}") || die "no such commit: $rev"
    id=${sha:0:12}
    git cat-file -e "$sha:$REL/Cargo.toml" 2>/dev/null ||
      die "$rev has no $REL (commits before it use tmp/fair_12t_bench and tmp/c8_bench_all.sh)"
  fi
  local out="$BINS/$id"
  if [ -f "$out/build.txt" ]; then
    local have
    have=$(sed -n 's/^layouts: \([0-9]*\).*/\1/p' "$out/build.txt")
    if grep -qxF "$SRC_TAG" "$out/build.txt" && [ "${have:-0}" -ge "$LAYOUTS" ]; then
      echo "$id (already built: $out)"
      return
    fi
    echo "bench_cycle: rebuilding $id (made in another directory or with fewer than $LAYOUTS layouts)" >&2
  fi
  prepare_src "$sha"
  if [ "$rev" = "." ]; then
    # The same changes that tree_hash hashes: the diff to HEAD and the untracked files.
    if ! git diff --quiet HEAD -- noodles-bam-par ':(exclude)noodles-bam-par/benchmarks/history.csv'; then
      git diff HEAD --binary -- noodles-bam-par ':(exclude)noodles-bam-par/benchmarks/history.csv' |
        git -C "$SRC" apply
    fi
    git ls-files -z --others --exclude-standard -- noodles-bam-par |
      tar -C "$ROOT" --null -T - -cf - | tar -C "$SRC" -xf -
  fi
  mkdir -p "$out"
  CARGO_TARGET_DIR="$BUILD_TARGET" RUSTFLAGS="$RUSTFLAGS_BENCH" \
    cargo build --release --locked --manifest-path "$SRC/$REL/Cargo.toml" >&2
  for b in $ALL_BINS; do cp "$BUILD_TARGET/release/$b" "$out/"; done
  # Layouts: the same objects linked again with lld's seeded shuffle of the function sections
  # (setup randomization: a change moves the functions placed after it, by up to 11% on a row, so
  # one link order per side is one random draw). `cargo rustc` relinks one program without
  # compiling the libraries again.
  rm -rf "${out:?}"/layout*
  local k b
  for k in $(seq "$LAYOUTS"); do
    mkdir -p "$out/layout$k"
    for b in $(program_bins); do
      CARGO_TARGET_DIR="$BUILD_TARGET" RUSTFLAGS="$RUSTFLAGS_BENCH" \
        cargo rustc --quiet --release --locked --manifest-path "$SRC/$REL/Cargo.toml" --bin "$b" \
        -- -C "link-arg=$LAYOUT_ARG$k" >&2
      cp "$BUILD_TARGET/release/$b" "$out/layout$k/"
    done
  done
  {
    echo "id: $id"
    echo "commit: $sha"
    echo "source: $([ "$rev" = "." ] && echo "working tree" || echo "commit $rev")"
    echo "$SRC_TAG"
    echo "uncommitted diff hash: $([ "$rev" = "." ] && tree_hash || echo none)"
    echo "rustc: $(rustc -V)"
    echo "cargo: $(cargo -V)"
    echo "RUSTFLAGS: $RUSTFLAGS_BENCH"
    echo "layouts: $LAYOUTS (layout<k>/: the timed programs linked with $LAYOUT_ARG<k>)"
    echo "features: default"
    echo "Cargo.lock sha256: $(sha256sum "$SRC/$REL/Cargo.lock" | cut -c1-16)"
    # Whether its programs take the thread count (BENCH_THREADS); builds without this line run at 12.
    if grep -q BENCH_THREADS "$SRC/$REL/bench_cycle.sh"; then echo "bench threads: argument"; fi
    echo "built: $(date -Is)"
  } > "$out/build.txt"
  echo "$id"
}

prepare_inputs() {
  local newbin="$1"
  B="$DATA/chr20_slice.bam"; L="$DATA/longread.bam"; D="$DATA/deep_sites"
  W="$WORK"; C="$DATA/csi"; P="$DATA/panel_28"; T="$THREADS"
  [ -f "$B" ] && [ -f "$B.bai" ] || die "missing input $B (+ .bai)"
  mkdir -p "$W" "$C" "$P"
  [ -f "$L" ] || "$newbin/gen_longread" "$L" >&2
  [ -f "$D.bam" ] || "$newbin/gen_deep_sites" "$D" >&2
  # The panel program generates its cohort on first use and says so in its output; generate it
  # here (no row runs under this filter) so every run prints the same lines.
  [ -f "$P/panel_27.bam" ] || BENCH_FILTER='^$x' "$newbin/multi_bam_panel_bench" --dir "$P" --iters 1 >&2
  export B L D W C P T
}

run_one() {
  # run_one <out dir> <name> <side> <round> <bin dir> <binary> <args> [filter]
  local o="$1" n="$2" side="$3" r="$4" dir="$5" bin="$6" args="$7" filter="${8:-}"
  local base="$o/${n}_${side}_$r"
  if [ -f "$base.tsv" ] && grep -q '^#exit' "$base.tsv"; then return; fi
  local argv t0 rc=0
  argv=$(eval echo "$args")
  t0=$(date +%s)
  # shellcheck disable=SC2086
  BENCH_ROWS="$base.tsv" BENCH_FILTER="$filter" timeout "$TIMEOUT" \
    perf stat -e instructions:u -x, -o "$base.perf" -- "$dir/$bin" $argv < /dev/null > "$base.txt" 2>&1 || rc=$?
  [ -f "$base.tsv" ] || echo "program	section	label	n	median_ms	check	times_ms" > "$base.tsv"
  echo "#exit $rc" >> "$base.tsv"
  [ "$rc" = 0 ] || echo "FAIL $n $side $r exit $rc" >> "$o/fail.txt"
  echo "$(date -Is) $n $side $r exit $rc $(( $(date +%s) - t0 ))s" >> "$o/log.txt"
  rm -f "${W:?}"/*
}

warm_up() {
  # warm_up <out dir> <name> <bin dir> <binary> <args> [filter]
  # One discarded run with each row's minimum sample count (as hyperfine's --warmup): the first
  # run after another program can be slow (bam_io_bench right after write_bench: 5-12%, twice
  # in a row in the A/A runs), and that would land in the old side's spread.
  local o="$1" n="$2" dir="$3" bin="$4" args="$5" filter="${6:-}"
  local argv t0 rc=0
  argv=$(eval echo "$args")
  t0=$(date +%s)
  mkdir -p "$o/warmup"
  # shellcheck disable=SC2086
  BENCH_MIN_TIME=0 BENCH_ROWS="$o/warmup/$n.tsv" BENCH_FILTER="$filter" timeout "$TIMEOUT" \
    "$dir/$bin" $argv < /dev/null > "$o/warmup/$n.txt" 2>&1 || rc=$?
  [ "$rc" = 0 ] || echo "FAIL $n warmup exit $rc" >> "$o/fail.txt"
  echo "$(date -Is) $n warmup exit $rc $(( $(date +%s) - t0 ))s" >> "$o/log.txt"
  rm -f "${W:?}"/*
}

write_meta() {
  local o="$1" old="$2" new="$3" rounds="$4" filter="$5" offset="$6"
  python3 - "$o/meta.json" "$BINS/$old/build.txt" "$BINS/$new/build.txt" "$rounds" "$filter" "$offset" "$THREADS" <<'EOF'
import json, os, platform, sys
def rec(p):
    d = dict(l.split(": ", 1) for l in open(p).read().strip().split("\n"))
    return {"build": d["id"], "sha": d["commit"], "record": d}
out, old, new, rounds, flt, offset, threads = sys.argv[1:]
g = range(int(offset) + 1, int(offset) + int(rounds) + 1)
meta = {"old": rec(old), "new": rec(new), "rounds": int(rounds), "order": "warm-up, then ABBA per program",
        "filter": flt or None, "layout_offset": int(offset), "threads": int(threads),
        "layouts": {"old": [2 * x - 1 for x in g], "new": [2 * x for x in g]},
        "cpus": os.cpu_count(), "kernel": platform.release()}
# A round that exists is resumed: the runs that ended are kept, so it must go on with the settings
# they ran with (a round from before the thread count was recorded ran at 12).
if os.path.exists(out):
    with open(out) as f:
        prev = json.load(f)
    def settings(m):
        return {"old build": m["old"]["build"], "new build": m["new"]["build"], "rounds": m.get("rounds"),
                "rows": m.get("filter") or None, "layout offset": m.get("layout_offset", 0),
                "threads": m.get("threads") or 12}
    a, b = settings(prev), settings(meta)
    diff = [f"{k} {a[k]!r} (now {b[k]!r})" for k in a if a[k] != b[k]]
    if diff:
        print(f"bench_cycle: {os.path.dirname(out)} was started with other settings: " + "; ".join(diff)
              + ". Resume it with the same ones, or use a new round name.", file=sys.stderr)
        sys.exit(2)
json.dump(meta, open(out, "w"), indent=1)
EOF
}

cmd_run() {
  local old="${1:?old build id}" new="${2:?new build id}" round="${3:?round name}"; shift 3
  local rounds=2 rows=() rerun=0 offset=""
  while [ $# -gt 0 ]; do
    case "$1" in
      --rounds) rounds="$2"; shift 2 ;;
      --rows) rows+=("$2"); shift 2 ;;
      --rerun) rerun=1; shift ;;
      --layout-offset) offset="$2"; shift 2 ;;
      *) die "unknown argument $1" ;;
    esac
  done
  [ -f "$BINS/$old/build.txt" ] || die "no build $old (bench_cycle.sh build <rev>)"
  [ -f "$BINS/$new/build.txt" ] || die "no build $new (bench_cycle.sh build <rev>)"
  [ "$rerun" = 0 ] || [ ${#rows[@]} -gt 0 ] || die "rerun needs --rows <name>:<regex>"
  check_threads "$old" "$new"
  # A rerun continues the seeds after those of the first two rounds, so its runs are new layouts.
  [ -n "$offset" ] || offset=$((2 * rerun))
  local top=$((2 * (rounds + offset))) b
  for b in "$old" "$new"; do
    [ -d "$BINS/$b/layout$top" ] ||
      die "build $b has fewer than $top layouts (BENCH_LAYOUTS=$top bench_cycle.sh build <rev>)"
  done
  load_env
  local o="$RUNS/$round"
  mkdir -p "$o"
  prepare_inputs "$BINS/$new"
  write_meta "$o" "$old" "$new" "$rounds" "$([ "$rerun" = 1 ] && printf '%s ' "${rows[@]}")" "$offset"
  # ABBA per program (old new new old for 2 rounds): the runs of one program sit next to each
  # other, so a drift of the machine over the whole round (seen in the first A/A run: the last
  # set 2-6% faster than the first) neither adds to a row's noise nor, being linear over the
  # few minutes of one program, biases old against new.
  local r side n bin args filter
  while IFS='|' read -r n bin args; do
    filter=""
    if [ "$rerun" = 1 ]; then
      local spec pats=()
      for spec in "${rows[@]}"; do [ "${spec%%:*}" = "$n" ] && pats+=("(${spec#*:})"); done
      [ ${#pats[@]} -gt 0 ] || continue
      filter=$(IFS='|'; echo "${pats[*]}")
    fi
    # The last run of the program is old in an even round and new in an odd one; if it is done
    # (a resumed round), so is the program.
    local last=new; [ $((rounds % 2)) = 0 ] && last=old
    if ! grep -qs '^#exit' "$o/${n}_${last}_${rounds}.tsv"; then
      warm_up "$o" "$n" "$BINS/$old" "$bin" "$args" "$filter"
    fi
    for r in $(seq "$rounds"); do
      local order="old new"; [ $((r % 2)) = 0 ] && order="new old"
      for side in $order; do
        local g=$((r + offset)) dir
        if [ "$side" = old ]; then dir="$BINS/$old/layout$((2 * g - 1))"; else dir="$BINS/$new/layout$((2 * g))"; fi
        run_one "$o" "$n" "$side" "$r" "$dir" "$bin" "$args" "$filter"
      done
    done
  done < <(programs)
  echo done > "$o/done.txt"
  echo "$o"
}

cmd_instr() {
  local old="${1:?old build id}" new="${2:?new build id}" spec="${3:?<name>:<regex>}"; shift 3
  local times=3
  [ "${1:-}" = "--times" ] && times="$2"
  check_threads "$old" "$new"
  load_env
  local n="${spec%%:*}" re="${spec#*:}" line bin args
  line=$(programs | grep "^$n|") || die "no program $n"
  IFS='|' read -r n bin args <<< "$line"
  prepare_inputs "$BINS/$new"
  local o="$RUNS/instr_$(date +%Y%m%d_%H%M%S)"
  mkdir -p "$o"
  # Instructions of the row = (run with the row) - (run with no row): setup cancels out.
  # BENCH_MIN_TIME=0 keeps the sample count fixed, so both builds run the same iterations.
  local i side argv
  argv=$(eval echo "$args")
  for i in $(seq "$times"); do
    for side in old new; do
      local dir="$BINS/$old"; [ "$side" = new ] && dir="$BINS/$new"
      for f in row none; do
        local flt="$re"; [ "$f" = none ] && flt='^$x'
        # shellcheck disable=SC2086
        BENCH_MIN_TIME=0 BENCH_FILTER="$flt" BENCH_ROWS="$o/${side}_${f}_$i.tsv" \
          perf stat -e instructions:u -x, -o "$o/${side}_${f}_$i.perf" -- \
          "$dir/$bin" $argv < /dev/null > "$o/${side}_${f}_$i.txt" 2>&1
        rm -f "${W:?}"/*
      done
    done
  done
  python3 - "$o" "$times" <<'EOF'
import statistics, sys
o, times = sys.argv[1], int(sys.argv[2])
def ins(p):
    for l in open(p):
        c = l.strip().split(",")
        if len(c) > 2 and c[2].startswith("instructions"):
            return int(float(c[0]))
def timed(p):
    return [l.split("\t")[1] + "/" + l.split("\t")[2] for l in open(p).read().split("\n")[1:]
            if l and not l.startswith("#") and l.split("\t")[3] != "0"]
rows = timed(f"{o}/old_row_1.tsv")
if not rows or timed(f"{o}/new_row_1.tsv") != rows:
    sys.exit(f"the filter matched no row, or not the same rows in both builds: {rows} [{o}]")
print("rows: " + "; ".join(rows))
res = {}
for side in ("old", "new"):
    res[side] = [ins(f"{o}/{side}_row_{i}.perf") - ins(f"{o}/{side}_none_{i}.perf") for i in range(1, times + 1)]
    print(f"{side}: row instructions:u {', '.join(f'{x:.4g}' for x in res[side])}")
a, b = statistics.median(res["old"]), statistics.median(res["new"])
print(f"median {a:.4g} -> {b:.4g} ({(b / a - 1) * 100:+.2f}%)  [{o}]")
EOF
}

case "${1:-}" in
  build) shift; cmd_build "$@" ;;
  run) shift; cmd_run "$@" ;;
  rerun) shift; o="${1:?}"; nw="${2:?}"; rd="${3:?}"; shift 3; cmd_run "$o" "$nw" "$rd" --rounds 4 --rerun "$@" ;;
  instr) shift; cmd_instr "$@" ;;
  list) programs ;;
  *) sed -n '2,25p' "${BASH_SOURCE[0]}"; exit 2 ;;
esac
