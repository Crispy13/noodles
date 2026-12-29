#!/usr/bin/env python3
"""Compares two builds' benchmark runs row by row (Python standard library only).

Usage:
  bench_compare.py compare <round dir> [--with <rerun dir>]... [--history FILE] [--legacy]
                   [--legacy-pool <dir>]... [--allow-rows REGEX] [--controls FILE]
  bench_compare.py record <round dir> --round ID [--history FILE]
  bench_compare.py planted <round dir> [--factors 1.03,1.05,1.10] [--history FILE]
  bench_compare.py self-test

A round dir holds `<name>_<old|new>_<r>.tsv` (rows from src/lib.rs), `<name>_<side>_<r>.txt`
(the human output), `warmup/<name>_<side>.tsv` and `.perf` (each build's counting run), `meta.json`
and `fail.txt`, as written by bench_cycle.sh. `--legacy` reads the text outputs of the old
`tmp/fair_12t_bench` runs instead (for validation against past rounds).

Method:
* The unit is one median per process run; iterations are never pooled.
* Hard errors: a failed or partial run, NaN, a row missing from some runs, a different check
  value, or a different non-timing token in the human output (after the masks in controls.json).
* Change: the mean of the log run-medians of `new` minus that of `old` (with the ABBA order of
  bench_cycle.sh this cancels a linear drift).
* Noise bands per row: max(2%, k sigma sqrt(1/n_old + 1/n_new)) with k = 2 (screen) and k = 3
  (moved), sigma being the robust spread (1.4826 MAD) of the log run-medians within one build of
  one round, pooled over this round and the history, and shrunk towards the program's typical
  sigma (4 pseudo-observations). In a round with layouts (meta.json `layouts`: each run linked in
  its own function order) the runs of one build spread over layouts too, and only history
  rounds with layouts are pooled (`record` writes each run's layout seed). Only history rounds at
  the round's thread count (meta.json `threads`, history column `threads`, empty = 12) are
  pooled, and a rerun must have run at the round's count. It must also have been timed the same way
  (meta.json `timed_under_perf_stat`, missing in rounds from before round 31, which were): the
  counter changes some rows by up to 44%. The history pools both kinds, since it gives only the spread
  within a build, which is about the same (BENCHMARKS.md, Instructions).
* The round's own noise: a row's sigma comes mostly from earlier rounds, but one round can be
  several times noisier than another (the machine's state). So each program's sigmas are
  multiplied by a factor, the spread of this round's runs of one build over the spread that the
  sigmas predict (robust, shrunk by the evidence the runs hold), never below 1. A rerun
  gets its own factors, and a pooled change the matching mix. The change itself is not used, so a
  real one does not widen its band.
* Instructions: a row's count per sample, from each build's untimed run (warmup/<name>_<side>.tsv,
  8th column; builds from before round 28 have none), is shown for every row that is not noise, and rows whose count changed by
  more than 1% are listed. It hardly depends on the machine's state, but it doesn't decide an
  outcome: the same instructions can still take longer.
* Paired control: a row is also compared after subtracting, per run, the mean log median of the
  control rows (stock / htslib, per controls.json) of the same section. The control is used only
  for rows where it lowers the noise (normalised sigma below raw sigma).
* Outcome (validated on three past rounds and two A/A runs, see BENCHMARKS.md). A row is
    noise  if the raw change is within the 2-sigma band, even if the control moved;
    rerun  otherwise. Every such row gets a 4-round rerun of only those rows
           (`bench_cycle.sh rerun`); rows already past the moved test below are marked so. At 3
           sigma about one row in 370 passes by chance, so even these are confirmed by the rerun
           (as LNT's --rerun or Mozilla's retriggers do).
  `compare <round> --with <rerun dir>` pools the rerun with the round. A rerun row is then
    moved       if the pooled raw change is beyond the 3-sigma band and, where a control is used,
                the pooled normalised change is beyond its 3-sigma band with the same sign, and
                the rerun on its own shows a raw change beyond its 2-sigma band, with the same
                sign (in the ABBA order the two `new` runs of a program are adjacent, so one
                disturbance can hit both; pooled with a clean rerun it would only be diluted);
    noise       if the pooled raw change is within the 2-sigma band;
    unresolved  otherwise.
  A row the first pass flags but the rerun lacks stays `not rerun`.
"""

import argparse
import csv
import glob
import json
import math
import os
import random
import re
import shlex
import statistics
import sys
from collections import defaultdict

HERE = os.path.dirname(os.path.abspath(__file__))
DEFAULT_HISTORY = os.path.join(HERE, "history.csv")
DEFAULT_CONTROLS = os.path.join(HERE, "controls.json")
HISTORY_COLS = ["round", "commit", "build", "program", "section", "label", "run", "median_ms", "instructions",
                "layout", "threads"]
MIN_BAND = 0.02  # 2%
K_SIGMA = 3.0  # moved
K_SCREEN = 2.0  # below this: noise
PRIOR_DF = 4.0
WINSOR_Q = 0.9  # squared residuals above this quantile count as the quantile ...
WINSOR_MEAN = 0.831  # ... and this is then their mean for normal noise (chi-squared, 1 df)
BIRGE_SE = 1.0  # standard errors by which a round's variance ratio must exceed 1 to count
MIN_INSTR_CHANGE = 0.01  # 1%
FILE_RE = re.compile(r"^(?P<name>.+)_(?P<side>old|new)_(?P<r>\d+)\.(?P<ext>tsv|txt)$")


class HardError(Exception):
    pass


# ---------------------------------------------------------------------------------------------
# loading
# ---------------------------------------------------------------------------------------------

class Run:
    """One process run: rows {(section, label): (median, check, n)}; row_instructions
    {(section, label): count per sample} in a counting run."""

    def __init__(self, name, side, rnd, path):
        self.name, self.side, self.round, self.path = name, side, rnd, path
        self.rows = {}
        self.order = []
        self.row_instructions = {}
        self.text = None


def load_controls(path):
    if path and os.path.exists(path):
        with open(path) as f:
            return json.load(f)
    return {}


def read_tsv(run, errors):
    with open(run.path, newline="") as f:
        lines = f.read().split("\n")
    exit_line = [l for l in lines if l.startswith("#exit")]
    if not exit_line:
        errors.append(f"{run.path}: partial output (no '#exit' line; the run did not finish)")
    elif exit_line[-1].split()[-1] != "0":
        errors.append(f"{run.path}: the run failed ({exit_line[-1]})")
    body = [l for l in lines if l and not l.startswith("#")]
    if not body or not body[0].startswith("program\t"):
        errors.append(f"{run.path}: no TSV header")
        return
    for l in body[1:]:
        c = l.split("\t")
        # 8 columns since the programs count instructions (round 28), 7 before.
        if len(c) not in (7, 8):
            errors.append(f"{run.path}: bad row {l!r}")
            continue
        _, section, label, n, med, check, times = c[:7]
        key = (section, label)
        if key in run.rows:
            errors.append(f"{run.path}: row twice: {section} / {label}")
        n = int(n)
        m = float(med) if med else None
        if n > 0 and (m is None or math.isnan(m) or any(math.isnan(float(t)) for t in times.split(","))):
            errors.append(f"{run.path}: NaN in {section} / {label}")
        run.rows[key] = (m, check, n)
        run.order.append(key)
        if len(c) == 8 and c[7]:
            run.row_instructions[key] = int(c[7])


def read_clock(path):
    """The clock in GHz of a counting run, from its `perf stat -x,` output, or None: cycles:u over the
    CPU time of all threads. It falls when something outside this system (WSL's host) takes CPU
    time, and with a larger share of kernel time."""
    found = {}
    if os.path.exists(path):
        with open(path) as f:
            for l in f:
                c = l.strip().split(",")
                if len(c) > 2:
                    try:
                        found[c[2].split(":")[0]] = float(c[0])
                    except ValueError:
                        pass
    cyc, ms = found.get("cycles"), found.get("task-clock")
    return cyc / ms / 1e6 if cyc and ms else None


# ---- legacy text outputs ----------------------------------------------------------------------

RANGE_RE = re.compile(r"\[\s*\d+(?:\.\d+)?\s*-\s*\d+(?:\.\d+)?\s*\]")
RATIO_RE = re.compile(r"\d+\.\d+x\b")
BEFORE_RANGE_RE = re.compile(r"(\d+\.\d+)(?=\s*\[\s*\d+(?:\.\d+)?\s*-)")
MS_RE = re.compile(r"(\d+\.\d+)(?=\s*ms\b)")
NUM_RE = re.compile(r"\d+(?:\.\d+)?")


def legacy_rows(text):
    """Timing rows of an old text output: {(section, label): median}.

    A timing is a decimal before ` ms` or before a `[min-max]` range; ranges and `1.23x` ratios
    are not timings. The section is the nearest line above without a timing (its index and text,
    numbers masked); the label is the line with numbers masked, `@<column>` for a line with more
    than one timing, and `#<k>` when the same label repeats in a section."""
    rows = {}
    section = "0:"
    for i, line in enumerate(text.split("\n")):
        pos = sorted({m.start(1): m.group(1) for m in BEFORE_RANGE_RE.finditer(line)}.items())
        no_range = RANGE_RE.sub(lambda m: " " * len(m.group(0)), line)
        no_range = RATIO_RE.sub(lambda m: " " * len(m.group(0)), no_range)
        seen = {p for p, _ in pos}
        for m in MS_RE.finditer(no_range):
            if m.start(1) not in seen:
                pos.append((m.start(1), m.group(1)))
        pos.sort()
        masked = " ".join(NUM_RE.sub("#", RANGE_RE.sub("", line)).split())
        if not pos:
            if masked:
                section = f"{i}:{masked}"
            continue
        for j, (_, v) in enumerate(pos):
            label, k = f"{masked} @{j}", 1
            while (section, label + (f" #{k}" if k > 1 else "")) in rows:
                k += 1
            rows[(section, label + (f" #{k}" if k > 1 else ""))] = float(v)
    return rows


def load_dir(d, legacy=False, errors=None):
    """All runs of a round dir: {name: {side: [Run]}}."""
    errors = [] if errors is None else errors
    out = defaultdict(lambda: defaultdict(list))
    ext = "txt" if legacy else "tsv"
    for p in sorted(glob.glob(os.path.join(d, f"*.{ext}"))):
        m = FILE_RE.match(os.path.basename(p))
        if not m or m.group("ext") != ext:
            continue
        run = Run(m.group("name"), m.group("side"), int(m.group("r")), p)
        if legacy:
            with open(p, errors="replace") as f:
                text = f.read()
            run.text = text
            for key, v in legacy_rows(text).items():
                run.rows[key] = (v, "", 1)
                run.order.append(key)
            if not run.rows:
                errors.append(f"{p}: no timing rows (failed run?)")
        else:
            read_tsv(run, errors)
            txt = p[:-4] + ".txt"
            if os.path.exists(txt):
                with open(txt, errors="replace") as f:
                    run.text = f.read()
        out[run.name][run.side].append(run)
    fail = os.path.join(d, "fail.txt")
    if os.path.exists(fail) and os.path.getsize(fail) > 0:
        with open(fail) as f:
            errors.append(f"{fail}: " + f.read().strip().replace("\n", "; "))
    return out


def load_counts(d, name, side):
    """The counting run of a build (bench_cycle.sh warm_up): ({(section, label): instructions per
    sample}, clock in GHz); empty and None for rounds or builds without it. Its errors are not
    reported here: a failed one is in fail.txt."""
    base = os.path.join(d, "warmup", f"{name}_{side}")
    run = Run(name, side, 0, base + ".tsv")
    if os.path.exists(run.path):
        read_tsv(run, [])
    return run.row_instructions, read_clock(base + ".perf")


def read_meta(d):
    p = os.path.join(d, "meta.json")
    if os.path.exists(p):
        with open(p) as f:
            return json.load(f)
    return {}


def meta_threads(meta):
    """The thread count a round ran at (bench_cycle.sh BENCH_THREADS); rounds from before it was
    recorded ran at 12."""
    return int(meta.get("threads") or 12)


def meta_perf_stat(meta):
    """Whether a round's timed runs ran under `perf stat`, as they did before round 31, whose
    bench_cycle.sh was the first to record it."""
    return meta.get("timed_under_perf_stat", True)


# ---------------------------------------------------------------------------------------------
# checks: row sets, check values, human output
# ---------------------------------------------------------------------------------------------

def check_rows(name, sides, errors, allow):
    """Returns whether the new build has rows, allowed by `allow`, that the old one lacks."""
    runs = sides["old"] + sides["new"]
    if not sides["old"] or not sides["new"]:
        errors.append(f"{name}: runs of only one side ({', '.join(s for s in sides if sides[s])})")
        return False
    added = False
    keys = set().union(*(r.rows.keys() for r in runs))
    for k in sorted(keys):
        if allow and allow.search(f"{k[0]}/{k[1]}"):
            added |= all(k not in r.rows for r in sides["old"]) and all(k in r.rows for r in sides["new"])
            continue
        missing = [os.path.basename(r.path) for r in runs if k not in r.rows]
        if missing:
            errors.append(f"{name}: row {k[0]} / {k[1]} missing from {', '.join(missing)}")
            continue
        checks = {r.rows[k][1] for r in runs}
        if len(checks) > 1:
            by = "; ".join(f"{os.path.basename(r.path)}={r.rows[k][1]}" for r in runs)
            errors.append(f"{name}: check differs in {k[0]} / {k[1]}: {by}")
    return added


DECIMAL_RE = re.compile(r"\d+\.\d+")


def masked_text(text, masks):
    out = []
    for line in text.split("\n"):
        for m in masks:
            line = re.sub(m, "<masked>", line)
        out.append(" ".join(DECIMAL_RE.sub("#", line).split()))
    return out


def added_lines(ref, cur):
    """The lines of `cur` that are not in `ref`, if `cur` is `ref` with lines added, and None; else
    (None, the first line of `ref` that is missing or changed)."""
    extra, i = [], 0
    for l in cur:
        if i < len(ref) and l == ref[i]:
            i += 1
        else:
            extra.append(l)
    return (extra, None) if i == len(ref) else (None, i)


def check_text(name, sides, errors, masks, added=False, notes=None):
    """Every token that isn't a decimal (timings, ratios, sizes in MiB) must be the same in every
    run of both builds. With `added` (the new build has allowed rows that the old one lacks) the
    new build's output may have more lines, which go to `notes`; every other line must match."""
    runs = [r for r in sides["old"] + sides["new"] if r.text is not None]
    if len(runs) < 2:
        return
    def txt(r):
        return os.path.basename(r.path)[:-4] + ".txt"

    ref = masked_text(runs[0].text, masks)
    if added and runs[0].side == "old":
        new = next((r for r in runs if r.side == "new"), None)
        extra, bad = added_lines(ref, masked_text(new.text, masks)) if new else ([], None)
        if bad is not None:
            errors.append(f"{name}: line {bad + 1} of {txt(runs[0])} is not in {txt(new)} (in this order): {ref[bad]!r}")
            return
        if extra:
            notes.append(f"  {name}: {len(extra)} lines only in the new build's output:\n"
                         + "\n".join(f"    | {l}" for l in extra if l))
        # Runs of one build must still be the same, so each side is compared with its first run.
        for s in ("old", "new"):
            check_text(name, {"old": [r for r in runs if r.side == s], "new": []}, errors, masks)
        return
    for r in runs[1:]:
        cur = masked_text(r.text, masks)
        if len(cur) != len(ref):
            errors.append(f"{name}: {txt(r)} has {len(cur)} lines, {txt(runs[0])} {len(ref)}")
            continue
        for i, (a, b) in enumerate(zip(ref, cur)):
            if a != b:
                errors.append(f"{name}: line {i + 1} differs: {txt(runs[0])}: {a!r} vs {txt(r)}: {b!r}")
                break


# ---------------------------------------------------------------------------------------------
# statistics
# ---------------------------------------------------------------------------------------------

def robust_sigma(residuals):
    if not residuals:
        return None
    return 1.4826 * statistics.median(abs(x) for x in residuals)


def group_residuals(groups):
    """Residuals of the log values within each group, scaled by sqrt(n/(n-1)) so one residual has
    the variance of one value. Returns (residuals, degrees of freedom)."""
    res, df = [], 0
    for xs in groups:
        if len(xs) < 2:
            continue
        m = sum(xs) / len(xs)
        s = math.sqrt(len(xs) / (len(xs) - 1))
        res += [(x - m) * s for x in xs]
        df += len(xs) - 1
    return res, df


def control_patterns(controls, name):
    c = controls.get(name, {})
    return [re.compile(p) for p in c.get("controls", [])]


def is_control(pats, label):
    return any(p.search(label) for p in pats)


def norm_values(run, key, pats):
    """log(row) minus the mean log of the section's control rows in the same run, or None."""
    sec, label = key
    if is_control(pats, label):
        return None
    ctl = [math.log(v[0]) for (s, l), v in run.rows.items()
           if s == sec and l != label and is_control(pats, l) and v[0] and v[0] > 0]
    v = run.rows.get(key)
    if not ctl or not v or not v[0] or v[0] <= 0:
        return None
    return math.log(v[0]) - sum(ctl) / len(ctl)


class Sigma:
    """Per-row sigma of the log run-medians (raw and control-normalised), from history groups and
    this round's own groups, shrunk towards the program's median row sigma."""

    def __init__(self):
        self.groups = defaultdict(list)  # (name, sec, label, kind) -> [ [log values of one build] ]

    def add(self, name, key, kind, xs):
        if len(xs) >= 2:
            self.groups[(name, key[0], key[1], kind)].append(xs)

    def finish(self):
        self.raw = {}
        by_prog = defaultdict(list)
        for k, gs in self.groups.items():
            res, df = group_residuals(gs)
            if df > 0:
                s = robust_sigma(res)
                self.raw[k] = (s, df)
                by_prog[(k[0], k[3])].append(s)
        self.prior = {k: statistics.median(v) for k, v in by_prog.items() if v}

    def get(self, name, key, kind):
        s, df = self.raw.get((name, key[0], key[1], kind), (None, 0))
        p = self.prior.get((name, kind))
        if p is None and s is None:
            return None
        if p is None:
            return s
        if s is None:
            return p
        return math.sqrt((PRIOR_DF * p * p + df * s * s) / (PRIOR_DF + df))


def band(sigma, n_old, n_new, k=None):
    k = K_SIGMA if k is None else k
    if sigma is None:
        return math.log(1 + MIN_BAND)
    return max(math.log(1 + MIN_BAND), k * sigma * math.sqrt(1 / n_old + 1 / n_new))


def noise_scales(data, sig, controls):
    """How much noisier the rounds in one directory were than their rows' sigmas say:
    {(program, "raw" | "norm"): factor >= 1}. Only the residuals within one build are used, so a
    change between the builds has no effect. A run's residuals are split into its shift (their
    mean) and each row's own part, which is winsorised, so a few disturbed rows don't set the
    factor.

    The rows of one process run share its drift, so many rows can hold little evidence. A
    program's degrees of freedom are divided by the design effect of its runs (Kish): with
    unrelated rows each row counts, with fully shared noise only the runs do. By that weight a
    program's variance ratio is shrunk (PRIOR_DF) towards the one of all programs, and that
    towards 1. A ratio within its own standard error of 1, sqrt(2 / degrees of freedom), says
    nothing about the round (the Birge test of consistency) and leaves the bands as they are."""
    found = defaultdict(dict)  # kind -> name -> (variance ratio, effective degrees of freedom)
    for name, sides in data.items():
        pats = control_patterns(controls, name)
        z = {"raw": defaultdict(list), "norm": defaultdict(list)}  # kind -> run -> [residual / sigma]
        df = {"raw": 0, "norm": 0}  # of one row
        for key in set().union(*(r.rows.keys() for rs in sides.values() for r in rs)):
            raw, norm = side_values({s: sides.get(s, []) for s in ("old", "new")}, key, pats)
            for kind, by_side in (("raw", raw), ("norm", norm)):
                s = sig.get(name, key, kind)
                res, d = group_residuals(by_side.values())
                if s and d:
                    df[kind] = max(df[kind], d)
                    for i, x in enumerate(res):
                        z[kind][i].append(x / s)
        for kind, runs in z.items():
            if not runs:
                continue
            shifts = [statistics.fmean(r) for r in runs.values()]
            shared = statistics.fmean(m * m for m in shifts)
            own = sorted((x - m) ** 2 for r, m in zip(runs.values(), shifts) for x in r)
            cut = own[int(WINSOR_Q * (len(own) - 1))]
            total = shared + statistics.fmean(min(x, cut) for x in own) / WINSOR_MEAN
            rows = len(own) / len(shifts)
            eff = min(rows, total / shared) if shared > 0 else rows
            found[kind][name] = (total, df[kind] * eff)

    scales = {}
    for kind, by_name in found.items():
        weight = sum(d for _, d in by_name.values())
        suite = (sum(v * d for v, d in by_name.values()) + PRIOR_DF) / (weight + PRIOR_DF)
        for name, (v, d) in by_name.items():
            v = (v * d + PRIOR_DF * suite) / (d + PRIOR_DF)
            scales[(name, kind)] = math.sqrt(v) if v > 1 + BIRGE_SE * math.sqrt(2 / (d + PRIOR_DF)) else 1.0
    return scales


def pooled_scale(parts):
    """The factor of a mean over runs from several directories, [(n_old, n_new, factor)]: the
    standard error with each run's own factor over the one without any."""
    n_old, n_new = sum(p[0] for p in parts), sum(p[1] for p in parts)
    if not n_old or not n_new:
        return 1.0
    var = sum(o * f * f / n_old ** 2 + n * f * f / n_new ** 2 for o, n, f in parts)
    return math.sqrt(var / (1 / n_old + 1 / n_new))


def load_history(path):
    if not path or not os.path.exists(path):
        return []
    with open(path, newline="") as f:
        return list(csv.DictReader(f))


def has_layouts(meta):
    """Whether the round ran each run with its own link order (bench_cycle.sh layouts)."""
    return bool(meta.get("layouts"))


def history_sigma(sig, hist, controls, layouts=False, threads=12):
    """Adds the history's within-build groups (one group per round and build). For a round with
    layouts only history rounds with layouts count: within one layout the runs spread much less
    than across layouts, and pooling them would narrow the band below the layout spread. Only
    history rounds at the round's thread count count (an empty `threads` is 12): most rows keep
    their names at another count, but not their spread."""
    runs = defaultdict(lambda: defaultdict(dict))  # (round, build, program) -> run -> {(sec,label): med}
    for h in hist:
        if not h["median_ms"] or h["section"].startswith("#"):
            continue
        if layouts and not h.get("layout"):
            continue
        if int(h.get("threads") or 12) != threads:
            continue
        runs[(h["round"], h["build"], h["program"])][h["run"]][(h["section"], h["label"])] = float(h["median_ms"])
    for (rnd, build, prog), by_run in runs.items():
        pats = control_patterns(controls, prog)
        keys = set().union(*(r.keys() for r in by_run.values()))
        for key in keys:
            xs = [math.log(r[key]) for r in by_run.values() if key in r and r[key] > 0]
            sig.add(prog, key, "raw", xs)
            ns = []
            for r in by_run.values():
                fake = Run(prog, "", 0, "")
                fake.rows = {k: (v, "", 1) for k, v in r.items()}
                nv = norm_values(fake, key, pats)
                if nv is not None:
                    ns.append(nv)
            sig.add(prog, key, "norm", ns)


# ---------------------------------------------------------------------------------------------
# compare
# ---------------------------------------------------------------------------------------------

def side_values(runs_by_side, key, pats):
    raw = {s: [math.log(r.rows[key][0]) for r in rs if key in r.rows and r.rows[key][0] and r.rows[key][0] > 0]
           for s, rs in runs_by_side.items()}
    norm = {s: [v for v in (norm_values(r, key, pats) for r in rs if key in r.rows) if v is not None]
            for s, rs in runs_by_side.items()}
    return raw, norm


def row_regex(keys):
    """A BENCH_FILTER regex (Rust regex syntax) matching exactly these (section, label) rows."""
    def esc(t):
        return re.sub(r"([\\.+*?()|\[\]{}^$])", r"\\\1", t)
    return "^(" + "|".join(esc(f"{s}/{l}") for s, l in keys) + ")$"


def scaled(s, f):
    return None if s is None else s * f


def judge(raw, norm, sig, name, key, has_ctl, rerun=False, scales=(1.0, 1.0)):
    """The outcome of one row (see the module docs) and its numbers: (outcome, raw change, raw
    3-sigma band, normalised change or None, normalised band or None, whether the control was
    used). `scales` are the noise factors of the raw and the normalised values."""
    o, n = raw["old"], raw["new"]
    d_raw = sum(n) / len(n) - sum(o) / len(o)
    s_raw = scaled(sig.get(name, key, "raw"), scales[0])
    b_raw = band(s_raw, len(o), len(n))
    b_screen = band(s_raw, len(o), len(n), K_SCREEN)
    d_norm = b_norm = None
    use_ctl = False
    if has_ctl and norm["old"] and norm["new"]:
        no, nn = norm["old"], norm["new"]
        d_norm = sum(nn) / len(nn) - sum(no) / len(no)
        s_norm = scaled(sig.get(name, key, "norm"), scales[1])
        b_norm = band(s_norm, len(no), len(nn))
        use_ctl = s_norm is not None and s_raw is not None and s_norm < s_raw
    if abs(d_raw) <= b_screen:
        out = "noise"
    elif abs(d_raw) > b_raw and (not use_ctl or (abs(d_norm) > b_norm and (d_raw > 0) == (d_norm > 0))):
        out = "moved"
    else:
        out = "unresolved" if rerun else "rerun"
    return out, d_raw, b_raw, d_norm, b_norm, use_ctl


def pct(x):
    return f"{(math.exp(x) - 1) * 100:+.1f}%" if x is not None else "-"


def bandpct(x, d=None):
    """A log band as a percentage, on the side of the change d (the test is |log change| > band,
    so a -10.3% change is past a band shown as +11.1%; on its own side that band is -10.0%)."""
    if x is None:
        return "-"
    v = math.exp(-x) - 1 if d is not None and d < 0 else math.exp(x) - 1
    return f"{v * 100:+.1f}%" if d is not None else f"{v * 100:.1f}%"


def compare(args):
    controls = load_controls(args.controls)
    errors, notes = [], []
    dirs = [args.dir] + (args.with_ or [])
    data = [load_dir(d, args.legacy, errors) for d in dirs]
    allow = re.compile(args.allow_rows) if args.allow_rows else None
    threads = meta_threads(read_meta(args.dir))
    how = {True: "under perf stat", False: "without perf stat"}
    perf_stat = meta_perf_stat(read_meta(args.dir))
    if not args.legacy:
        for d in dirs[1:]:
            t = meta_threads(read_meta(d))
            if t != threads:
                errors.append(f"{d} ran at {t} threads, {args.dir} at {threads}: they can't be pooled")
            p = meta_perf_stat(read_meta(d))
            if p != perf_stat:
                errors.append(f"{d} was timed {how[p]}, {args.dir} {how[perf_stat]}: they can't be pooled")
    for d, dd in zip(dirs, data):
        meta = read_meta(d)
        for name, sides in sorted(dd.items()):
            added = check_rows(name, sides, errors, allow)
            if not meta.get("filter") and not args.legacy:
                check_text(name, sides, errors, controls.get(name, {}).get("masks", []), added, notes)
    if errors:
        print("HARD ERRORS (the round can't be compared until these are explained):")
        for e in errors:
            print("  " + e)
        if not args.ignore_errors:
            return 2

    sig = Sigma()
    if not args.legacy:
        history_sigma(sig, load_history(args.history), controls, has_layouts(read_meta(args.dir)), threads)
    pool = [load_dir(d, True, []) for d in (args.legacy_pool or [])] if args.legacy else []
    for dd in data + pool:
        for name, sides in dd.items():
            pats = control_patterns(controls, name)
            for side, rs in sides.items():
                keys = set().union(*(r.rows.keys() for r in rs)) if rs else set()
                for key in keys:
                    raw, norm = side_values({side: rs}, key, pats)
                    sig.add(name, key, "raw", raw[side])
                    sig.add(name, key, "norm", norm[side])
    sig.finish()
    dir_scales = [noise_scales(dd, sig, controls) for dd in data]

    def row_scales(which, name, key, pats):
        """The (raw, normalised) noise factors of a row's runs pooled over the directories `which`."""
        parts = ([], [])
        for i in which:
            vals = side_values({s: data[i].get(name, {}).get(s, []) for s in ("old", "new")}, key, pats)
            for p, kind, v in zip(parts, ("raw", "norm"), vals):
                p.append((len(v["old"]), len(v["new"]), dir_scales[i].get((name, kind), 1.0)))
        return tuple(pooled_scale(p) for p in parts)

    names = sorted(set().union(*(dd.keys() for dd in data)))
    summary, details, instr_moved = [], [], []
    to_rerun = {}
    rerun = bool(args.with_)
    # The rows each program's rerun runs contain: only these can end as moved.
    rerun_keys = defaultdict(set)
    for dd in data[1:]:
        for name, sides in dd.items():
            for rs in sides.values():
                for r in rs:
                    rerun_keys[name].update(k for k, v in r.rows.items() if v[2] > 0)
    for name in names:
        runs = {"old": [], "new": []}
        for dd in data:
            for s in runs:
                runs[s] += dd.get(name, {}).get(s, [])
        if not runs["old"] or not runs["new"]:
            continue
        rr_runs = {s: [r for dd in data[1:] for r in dd.get(name, {}).get(s, [])] for s in ("old", "new")}
        pats = control_patterns(controls, name)
        keys = []
        for r in runs["old"]:
            for k in r.order:
                if k not in keys and r.rows[k][2] > 0:
                    keys.append(k)
        outcomes = defaultdict(int)
        counts = {s: [load_counts(d, name, s) for d in dirs] for s in runs}
        flagged = []
        for key in keys:
            raw, norm = side_values(runs, key, pats)
            if not raw["old"] or not raw["new"]:
                continue
            has_ctl = bool(norm["old"]) and bool(norm["new"])
            confirmed = rerun and key in rerun_keys[name]
            scales = row_scales(range(len(dirs)), name, key, pats)
            out, d_raw, b_raw, d_norm, b_norm, used = judge(raw, norm, sig, name, key, has_ctl, confirmed, scales)
            note = ""
            if confirmed and out == "moved":
                rr_raw = side_values(rr_runs, key, pats)[0]
                if rr_raw["old"] and rr_raw["new"]:
                    d_rr = statistics.mean(rr_raw["new"]) - statistics.mean(rr_raw["old"])
                    s_rr = scaled(sig.get(name, key, "raw"), row_scales(range(1, len(dirs)), name, key, pats)[0])
                    b_rr = band(s_rr, len(rr_raw["old"]), len(rr_raw["new"]), K_SCREEN)
                    ok = abs(d_rr) > b_rr and (d_rr > 0) == (d_raw > 0)
                else:
                    d_rr, b_rr, ok = None, None, False
                note = f"  (the rerun alone: {pct(d_rr)}, 2-sigma band {bandpct(b_rr, d_rr)})"
                if not ok:
                    out = "unresolved"
            if not confirmed and out != "noise":
                if rerun:
                    out = "not rerun"
                elif out == "moved":
                    out, note = "rerun", "  (past the moved test; confirm by the rerun)"
                    outcomes["past"] += 1
            outcomes[out] += 1
            if out != "noise":
                flagged.append(key)
            counted = {s: [c[key] for c, _ in counts[s] if key in c] for s in runs}
            instr = ""
            if counted["old"] and counted["new"]:
                a, b = statistics.median(counted["old"]), statistics.median(counted["new"])
                instr = f"{a:.4g} -> {b:.4g} ({(b / a - 1) * 100:+.2f}%)"
                if abs(b / a - 1) > MIN_INSTR_CHANGE:
                    instr_moved.append((abs(b / a - 1), f"  {(b / a - 1) * 100:+8.2f}%  {name:<10} {key[0]} / {key[1]}"
                                                        f"  ({a:.4g} -> {b:.4g}; time {pct(d_raw)}, {out})"))
            if out != "noise" or args.all:
                o = [math.exp(x) for x in raw["old"]]
                n = [math.exp(x) for x in raw["new"]]
                ctl = ("is a control" if is_control(pats, key[1]) else
                       "control used" if used else "control not used (noisier)" if has_ctl else "no control")
                details.append(
                    f"  {out:<10} {name:<10} {key[0]} / {key[1]}{note}\n"
                    f"             raw {pct(d_raw)} (band {bandpct(b_raw, d_raw)})"
                    f"  normalised {pct(d_norm)} (band {bandpct(b_norm, d_norm)}) {ctl}\n"
                    f"             old {' '.join(f'{x:.1f}' for x in o)}  new {' '.join(f'{x:.1f}' for x in n)} ms"
                    + (f"\n             instructions per sample {instr}" if instr else ""))
        if flagged:
            # The rerun takes the control rows of the flagged rows' sections too, so the
            # normalised change is pooled over all rounds as well.
            secs = {k[0] for k in flagged}
            to_rerun[name] = flagged + [k for k in keys if k[0] in secs and k not in flagged
                                        and is_control(pats, k[1])]
        total = sum(v for k, v in outcomes.items() if k != "past")
        if rerun:
            flags = (f"moved {outcomes['moved']:>3}  unresolved {outcomes['unresolved']:>3}  "
                     f"not rerun {outcomes['not rerun']:>3}")
        else:
            flags = f"rerun {outcomes['rerun']:>3} (past the moved test {outcomes['past']:>2})"
        noise = " + ".join(f"{s[(name, 'raw')]:.1f}" for s in dir_scales if (name, "raw") in s)
        clocks = [[c for _, c in counts[s] if c] for s in ("old", "new")]
        clock_txt = "  clock " + "/".join(f"{statistics.mean(c):.2f}" for c in clocks) + " GHz" if all(clocks) else ""
        summary.append(f"  {name:<10} rows {total:>4}  {flags}  noise {outcomes['noise']:>4}  bands x{noise or '1.0'}"
                       f"{clock_txt}")
    print(f"== {' + '.join(dirs)} ({threads} threads)")
    print("\n".join(summary))
    print("bands x: the round's own noise over what the rows' history says (at least 1), rerun after the +;"
          " clock: old/new")
    if notes:
        print("allowed by --allow-rows:\n" + "\n".join(notes))
    if instr_moved:
        print(f"instruction count changed by more than {MIN_INSTR_CHANGE:.0%} (the time decides the outcome):")
        print("\n".join(l for _, l in sorted(instr_moved, reverse=True)))
    if details:
        print("\n".join(details))
    if to_rerun and not args.legacy:
        meta = read_meta(args.dir)
        ids = [meta.get(s, {}).get("build", f"<{s} id>") for s in ("old", "new")]
        rnd = os.path.basename(os.path.normpath(args.dir))
        print(f"\n{'rows still to rerun' if rerun else 'rerun'} (with their sections' control rows):")
        # The rerun continues the layout seeds after those of the rounds compared so far.
        offset = ""
        if has_layouts(meta):
            done = sum(read_meta(d).get("rounds", 0) + read_meta(d).get("layout_offset", 0) * (i == 0)
                       for i, d in enumerate(dirs))
            offset = f" --layout-offset {done}"
        env = f"BENCH_THREADS={threads} " if threads != 12 else ""
        script = os.path.join(os.path.relpath(HERE), "bench_cycle.sh")
        print(f"  {env}{script} rerun {ids[0]} {ids[1]} {rnd}-rerun{offset}"
              + "".join(f" \\\n    --rows {shlex.quote(n + ':' + row_regex(k))}" for n, k in sorted(to_rerun.items())))
    return 2 if errors else 0


# ---------------------------------------------------------------------------------------------
# history
# ---------------------------------------------------------------------------------------------

def migrate_history(path):
    """Rewrites a history written before a column was added, with the new columns empty."""
    if not path or not os.path.exists(path):
        return
    with open(path, newline="") as f:
        rows = list(csv.reader(f))
    if not rows or rows[0] == HISTORY_COLS:
        return
    head = rows[0]
    if head != HISTORY_COLS[: len(head)]:
        raise SystemExit(f"{path}: unexpected columns {head}")
    pad = [""] * (len(HISTORY_COLS) - len(head))
    with open(path, "w", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(HISTORY_COLS)
        w.writerows(r + pad for r in rows[1:])


def record(args):
    errors = []
    data = load_dir(args.dir, False, errors)
    if errors:
        print("refusing to record a round with hard errors:\n  " + "\n  ".join(errors))
        return 2
    meta = read_meta(args.dir)
    if meta.get("filter"):
        print("refusing to record a filtered (rerun) round")
        return 2
    hist = load_history(args.history)
    if any(h["round"] == args.round for h in hist):
        print(f"round {args.round} is already in {args.history}")
        return 2
    migrate_history(args.history)
    lay = meta.get("layouts") or {}
    thr = str(meta["threads"]) if meta.get("threads") else ""
    new = not os.path.exists(args.history)
    with open(args.history, "a", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        if new:
            w.writerow(HISTORY_COLS)
        n = 0
        for name, sides in sorted(data.items()):
            for side, rs in sorted(sides.items()):
                b = meta.get(side, {})
                row_counts = load_counts(args.dir, name, side)[0]
                for r in sorted(rs, key=lambda r: r.round):
                    run_id = f"{side}{r.round}"
                    seeds = lay.get(side) or []
                    seed = str(seeds[r.round - 1]) if r.round <= len(seeds) else ""
                    for key in r.order:
                        m, _, cnt = r.rows[key]
                        if cnt > 0:
                            w.writerow([args.round, b.get("sha", ""), b.get("build", side), name, key[0], key[1],
                                        run_id, f"{m:.4g}", row_counts.get(key, "") if r.round == 1 else "", seed, thr])
                            n += 1
    print(f"appended {n} rows of round {args.round} to {args.history}")
    return 0


# ---------------------------------------------------------------------------------------------
# planted changes (power on real noise)
# ---------------------------------------------------------------------------------------------

def planted(args):
    controls = load_controls(args.controls)
    errors = []
    data = load_dir(args.dir, args.legacy, errors)
    sig = Sigma()
    if not args.legacy:
        meta = read_meta(args.dir)
        history_sigma(sig, load_history(args.history), controls, has_layouts(meta), meta_threads(meta))
    for name, sides in data.items():
        pats = control_patterns(controls, name)
        for side, rs in sides.items():
            for key in set().union(*(r.rows.keys() for r in rs)):
                raw, norm = side_values({side: rs}, key, pats)
                sig.add(name, key, "raw", raw[side])
                sig.add(name, key, "norm", norm[side])
    sig.finish()
    noise = noise_scales(data, sig, controls)
    factors = [float(x) for x in args.factors.split(",")]
    print("rows flagged (rerun) / rows, then those past the moved test, per program, row duration and planted")
    print("change (only the row itself is scaled); band = median 3-sigma band of the class")
    print(f"  {'program':<10} {'class':<8} " + " ".join(f"{f:>11}" for f in factors) + "   band   A/A flagged")
    for name, sides in sorted(data.items()):
        pats = control_patterns(controls, name)
        keys = [k for k in sides["old"][0].order if sides["old"][0].rows[k][2] > 0] if sides.get("old") else []
        cls = defaultdict(lambda: [defaultdict(int), 0, 0, defaultdict(int), []])
        for key in keys:
            raw, norm = side_values(sides, key, pats)
            if not raw.get("old") or not raw.get("new"):
                continue
            med = math.exp(statistics.median(raw["old"]))
            c = "<30ms" if med < 30 else ("<300ms" if med < 300 else ">=300ms")
            has_ctl = bool(norm.get("old")) and bool(norm.get("new"))
            sc = tuple(noise.get((name, kind), 1.0) for kind in ("raw", "norm"))
            aa = judge(raw, norm, sig, name, key, has_ctl, scales=sc)
            cls[c][1] += 1
            cls[c][2] += aa[0] != "noise"
            cls[c][4].append(aa[2])
            for f in factors:
                lf = math.log(f)
                r2 = {"old": raw["old"], "new": [x + lf for x in raw["new"]]}
                n2 = {"old": norm["old"], "new": [x + lf for x in norm["new"]]}
                out = judge(r2, n2, sig, name, key, has_ctl, scales=sc)[0]
                cls[c][0][f] += out != "noise"
                cls[c][3][f] += out == "moved"
        for c in ("<30ms", "<300ms", ">=300ms"):
            if c in cls:
                det, tot, aa, mv, bands = cls[c]
                print(f"  {name:<10} {c:<8} " + " ".join(f"{det[f]:>3}/{tot:<3}{mv[f]:>4}" for f in factors)
                      + f"  {bandpct(statistics.median(bands)):>6}   {aa}/{tot}")
    return 0


# ---------------------------------------------------------------------------------------------
# self-test
# ---------------------------------------------------------------------------------------------

def self_test(_args):
    import io
    import shutil
    import tempfile
    from contextlib import redirect_stdout

    base = tempfile.mkdtemp(prefix="bench_compare_selftest_", dir=os.environ.get("TMPDIR") or None)
    rng = random.Random(7)
    true = {("sec A", f"ours row {i}"): 20 + 15 * i for i in range(40)}
    true.update({("sec A", "stock control"): 100.0, ("sec B", "rust-htslib control"): 50.0})
    true.update({("sec B", f"ours b {i}"): 300 + 10 * i for i in range(40)})
    controls = {"prog": {"controls": ["^(stock|rust-htslib) "], "masks": []}}
    cpath = os.path.join(base, "controls.json")
    with open(cpath, "w") as f:
        json.dump(controls, f)

    def write_round(d, scale=None, nan=None, drop=None, check=None, partial=False, fail=None, sigma=0.005,
                    drift_sigma=0.02, rounds=2, only=None, layout_sigma=0.0, layouts=False, layout_offset=0,
                    threads=None, instr=None, new_section=None, changed_line=False, clock=None, perf_stat=None):
        os.makedirs(d, exist_ok=True)
        # Each scenario its own fixed seed, so adding one doesn't change the others' noise.
        rng.seed(os.path.basename(d))
        meta = {}
        if layouts:
            # As bench_cycle.sh writes it: each run its own link order, old odd seeds, new even.
            g = range(layout_offset + 1, layout_offset + rounds + 1)
            meta.update({"rounds": rounds, "layout_offset": layout_offset,
                         "layouts": {"old": [2 * x - 1 for x in g], "new": [2 * x for x in g]}})
        if threads is not None:
            meta["threads"] = threads
        if perf_stat is not None:
            meta["timed_under_perf_stat"] = perf_stat
        if meta:
            with open(os.path.join(d, "meta.json"), "w") as f:
                json.dump(meta, f)
        for side in ("old", "new"):
            for r in range(1, rounds + 1):
                rows = ["program\tsection\tlabel\tn\tmedian_ms\tcheck\ttimes_ms"]
                drift = rng.gauss(0, drift_sigma)  # per-process shift shared by all rows (clocks)
                for (s, l), m in true.items():
                    if only is not None and (s, l) not in only:
                        continue
                    if side == "new" and drop and (s, l) == drop and r == 2:
                        continue
                    v = m * math.exp(drift + rng.gauss(0, sigma))
                    if layout_sigma:
                        # The link order of this run: a fixed shift per row and run, not shared.
                        v *= math.exp(rng.gauss(0, layout_sigma))
                    if side == "new" and scale and (s, l) in scale:
                        v *= scale[(s, l)]
                    if side == "new" and nan and (s, l) == nan:
                        v = float("nan")
                    c = "17" if not (check and side == "new" and (s, l) == check) else "18"
                    rows.append(f"prog\t{s}\t{l}\t5\t{v:.4f}\t{c}\t{v:.4f}")
                if new_section and side == "new":
                    rows.append(f"prog\t{new_section}\tours new\t5\t7.0000\t17\t7.0000")
                if not (partial and side == "new" and r == 2):
                    rows.append("#exit 0")
                with open(os.path.join(d, f"prog_{side}_{r}.tsv"), "w") as f:
                    f.write("\n".join(rows) + "\n")
                with open(os.path.join(d, f"prog_{side}_{r}.txt"), "w") as f:
                    f.write("total 1234 records\n  ours 12.3 ms\n")
                    if new_section and side == "new":
                        f.write(f"{new_section}, 300 regions\n  ours new 7.0 ms\n")
                    if new_section:
                        f.write("done, 6 rows\n" if changed_line and side == "new" else "done, 5 rows\n")
            # The counting run of each build (bench_cycle.sh warm_up).
            os.makedirs(os.path.join(d, "warmup"), exist_ok=True)
            base_w = os.path.join(d, "warmup", f"prog_{side}")
            if instr:
                # Counts that don't depend on the time: 1e6 per row, changed as asked.
                with open(base_w + ".tsv", "w") as f:
                    f.write("program\tsection\tlabel\tn\tmedian_ms\tcheck\ttimes_ms\tinstructions\n")
                    for s, l in true:
                        x = 1e6 * (1 + rng.uniform(-2e-4, 2e-4)) * (instr.get((s, l), 1.0) if side == "new" else 1.0)
                        f.write(f"prog\t{s}\t{l}\t3\t1.0\t17\t1.0\t{x:.0f}\n")
            if clock:
                with open(base_w + ".perf", "w") as f:
                    f.write("# started on Thu Dec 24 00:00:00 2026\n\n"
                            "5000000,,instructions:u,1000000,100.00,2.00,insn per cycle\n"
                            f"{clock[side] * 1e6:.0f},,cycles:u,1000000,100.00,4.000,GHz\n"
                            "1.00,msec,task-clock:u,1000000,100.00,1.000,CPUs utilized\n")
        if fail:
            with open(os.path.join(d, "fail.txt"), "w") as f:
                f.write(fail)

    def run(cmd):
        buf = io.StringIO()
        with redirect_stdout(buf):
            rc = main(cmd)
        return rc, buf.getvalue()

    hist = os.path.join(base, "history.csv")
    ok = True

    def expect(what, cond, out=""):
        nonlocal ok
        print(f"  {'ok  ' if cond else 'FAIL'} {what}")
        if not cond:
            ok = False
            print(out)

    # history: five A/A rounds of the same build
    for i in range(5):
        d = os.path.join(base, f"hist{i}")
        write_round(d)
        rc, out = run(["record", d, "--round", f"h{i}", "--history", hist])
        expect(f"record history round {i}", rc == 0, out)
    rc, out = run(["record", os.path.join(base, "hist0"), "--round", "h0", "--history", hist])
    expect("a round can't be recorded twice", rc == 2, out)

    d = os.path.join(base, "aa")
    write_round(d)
    rc, out = run(["compare", d, "--history", hist, "--controls", cpath])
    expect("A/A: no row moved or past the moved test",
           rc == 0 and not re.search(r"^\s+moved |past the moved test\)", out, re.M), out)

    row_re = re.compile(r"^\s+(\w+(?: rerun)?)\s+prog\s+(\S+ \S+) / (.+?)(  \(.*\))?$", re.M)

    def outcomes(out):
        return {(m.group(2), m.group(3)): (m.group(1), "past the moved test" in (m.group(4) or ""))
                for m in row_re.finditer(out)}

    # The planted and one-off scenarios run with little per-process drift: a drift shared by all
    # rows sends every row to the rerun (the drift scenario below), whatever was planted.
    calm = 0.004
    planted10 = {k: 1.10 for k in list(true)[:10]}
    d = os.path.join(base, "planted")
    write_round(d, scale=planted10, drift_sigma=calm)
    rc, out = run(["compare", d, "--history", hist, "--controls", cpath])
    oc = outcomes(out)
    past = {k for k, (_, p) in oc.items() if p}
    expect("planted +10%: no row is moved before the rerun; each planted row is a rerun, at least 8 "
           "past the moved test and no other row",
           rc == 0 and not re.search(r"^\s+moved ", out, re.M)
           and all(oc.get(k, ("",))[0] == "rerun" for k in planted10) and len(past) >= 8 and past <= set(planted10),
           out)
    expect("the printed rerun command takes the flagged rows and their sections' control rows",
           "bench_cycle.sh rerun <old id> <new id> planted-rerun" in out
           and re.search(r"--rows 'prog:\^\((sec A/ours row \d\|)+sec A/stock control\)\$'", out), out)

    rerun_rows = set(planted10) | {("sec A", "stock control")}
    rr = os.path.join(base, "planted_rerun")
    write_round(rr, scale=planted10, rounds=4, only=rerun_rows, drift_sigma=calm)
    rc, out = run(["compare", d, "--with", rr, "--history", hist, "--controls", cpath])
    oc = outcomes(out)
    moved = {k for k, (o, _) in oc.items() if o == "moved"}
    expect("planted +10% confirmed by the rerun: at least 8 planted rows moved, no other row",
           rc == 0 and len(moved) >= 8 and moved <= set(planted10)
           and all(oc.get(k, ("",))[0] in ("moved", "unresolved") for k in planted10), out)

    rr = os.path.join(base, "planted_rerun_one")
    write_round(rr, scale=planted10, rounds=4, only={("sec A", "ours row 0"), ("sec A", "stock control")},
                drift_sigma=calm)
    rc, out = run(["compare", d, "--with", rr, "--history", hist, "--controls", cpath])
    oc = outcomes(out)
    expect("a flagged row the rerun lacks is 'not rerun', never moved",
           rc == 0 and sum(o == "not rerun" for o, _ in oc.values()) >= 7
           and not any(o == "moved" for k, (o, _) in oc.items() if k != ("sec A", "ours row 0")), out)

    once = {k: 1.06 for k in list(true)[:10]}
    d1 = os.path.join(base, "once")
    write_round(d1, scale=once, drift_sigma=calm)
    rr = os.path.join(base, "once_rerun")
    write_round(rr, rounds=4, only=set(once) | {("sec A", "stock control")}, drift_sigma=calm)
    rc, out = run(["compare", d1, "--with", rr, "--history", hist, "--controls", cpath])
    expect("+6% in the first two rounds only, none in the rerun: no row moved",
           rc == 0 and not re.search(r"^\s+moved ", out, re.M), out)

    drift = {k: 1.15 for k in true}
    d = os.path.join(base, "drift")
    write_round(d, scale=drift)
    rc, out = run(["compare", d, "--history", hist, "--controls", cpath])
    reruns = len(re.findall(r"^\s+rerun ", out, re.M))
    expect("a whole-machine +15% shift: controlled rows go to rerun, not past the moved test",
           rc == 0 and reruns >= 70 and not re.search(r"^\s+rerun\s+prog\s+sec \S / ours.*past the moved", out, re.M),
           out)

    ctl_only = {k: 1.10 for k in true if "control" in k[1]}
    d = os.path.join(base, "ctl_moved")
    write_round(d, scale=ctl_only)
    rc, out = run(["compare", d, "--history", hist, "--controls", cpath])
    expect("only the controls moved: the controls are past the moved test, the other rows noise",
           rc == 0 and len(re.findall(r"control  \(past the moved test", out)) == 2
           and not re.search(r"^\s+(moved|rerun)\s+prog\s+sec \S / ours", out, re.M), out)

    class FixedSigma:
        def __init__(self, raw, norm):
            self.s = {"raw": raw, "norm": norm}

        def get(self, _name, _key, kind):
            return self.s[kind]

    def rule(d_raw, d_norm, s_raw=0.01, s_norm=0.005):
        raw = {"old": [0.0, 0.0], "new": [d_raw, d_raw]}
        norm = {"old": [0.0, 0.0], "new": [d_norm, d_norm]} if d_norm is not None else {"old": [], "new": []}
        return judge(raw, norm, FixedSigma(s_raw, s_norm), "p", ("s", "l"), d_norm is not None)[0]

    # sigma 1%, two runs a side: screen band 2.0% (the 2% floor), moved band 3.0%
    for what, got, want in [
        ("rule: within the 2-sigma band is noise", rule(0.015, 0.015), "noise"),
        ("rule: within 2 sigma is noise even when the control moved", rule(0.0, -0.08), "noise"),
        ("rule: between 2 and 3 sigma is a rerun", rule(0.025, 0.025), "rerun"),
        ("rule: beyond 3 sigma with the control agreeing is moved", rule(0.04, 0.04), "moved"),
        ("rule: beyond 3 sigma, control says no change: rerun", rule(0.04, 0.0), "rerun"),
        ("rule: beyond 3 sigma, control the other way: rerun", rule(0.04, -0.04), "rerun"),
        ("rule: a control noisier than the row is not used", rule(0.04, 0.0, s_norm=0.02), "moved"),
        ("rule: beyond 3 sigma without a control is moved", rule(0.04, None), "moved"),
    ]:
        expect(what, got == want, f"got {got}")

    for what, kw, pat in [
        ("NaN is an error", {"nan": ("sec A", "ours row 3")}, "NaN"),
        ("a missing row is an error", {"drop": ("sec A", "ours row 4")}, "missing"),
        ("a different check value is an error", {"check": ("sec B", "ours b 2")}, "check differs"),
        ("a partial output is an error", {"partial": True}, "partial output"),
        ("a failed run is an error", {"fail": "FAIL prog new 2 exit 101\n"}, "FAIL prog"),
    ]:
        d = os.path.join(base, "err_" + pat.replace(" ", "_"))
        write_round(d, **kw)
        rc, out = run(["compare", d, "--history", hist, "--controls", cpath])
        expect(what, rc == 2 and pat in out, out)

    d = os.path.join(base, "text")
    write_round(d)
    with open(os.path.join(d, "prog_new_2.txt"), "w") as f:
        f.write("total 1235 records\n  ours 12.9 ms\n")
    rc, out = run(["compare", d, "--history", hist, "--controls", cpath])
    expect("a different integer in the human output is an error", rc == 2 and "line 1 differs" in out, out)

    rows = legacy_rows("  ours fast.records()   305.7 ms [302.6-317.6] \n"
                       "    -> x: 0.91x noodles\n        bai | 300 x 1 |   102.3 [101.9-106.1] | 3293\n"
                       "  [A-par] par (2000 tasks) :     11.8 ms | 1.61x vs best hts\n")
    vals = sorted(rows.values())
    expect("legacy rows: timings only (no ranges, ratios or counts)", vals == [11.8, 102.3, 305.7], str(rows))

    # Code layouts. Each run of a round with layouts has its own link order, which moves each row
    # by its own amount (here 4 times the spread within one layout). The history holds five
    # rounds of one layout per build and five with layouts.
    calm_hist = os.path.join(base, "history_layouts.csv")
    for i in range(5):
        d = os.path.join(base, f"hist_one_layout{i}")
        write_round(d, drift_sigma=calm)
        run(["record", d, "--round", f"one{i}", "--history", calm_hist])
        d = os.path.join(base, f"hist_layouts{i}")
        write_round(d, drift_sigma=calm, layout_sigma=0.02, layouts=True)
        run(["record", d, "--round", f"lay{i}", "--history", calm_hist])
    with open(calm_hist, newline="") as f:
        rows_l = list(csv.DictReader(f))
    expect("record writes each run's layout; rounds of one layout get none",
           rows_l and "layout" in rows_l[0]
           and all(h["layout"] for h in rows_l if h["round"].startswith("lay"))
           and not any(h["layout"] for h in rows_l if h["round"].startswith("one"))
           and {h["layout"] for h in rows_l if h["round"] == "lay0" and h["run"] == "new2"} == {"4"},
           str(rows_l[:1]))
    d = os.path.join(base, "aa_layouts")
    write_round(d, drift_sigma=calm, layout_sigma=0.02, layouts=True)
    rc, out = run(["compare", d, "--history", calm_hist, "--controls", cpath])
    oc = outcomes(out)
    past = [k for k, (_, p) in oc.items() if p]
    flagged = [k for k, (o, _) in oc.items() if o != "noise"]
    # By chance, 82 rows give about 4 rows past 2 sigma and 0.2 past 3 sigma. Pooling the history
    # of one layout (the band without the layout spread) flagged 23 and put 12 past the moved test.
    expect("A/A with layouts: the band includes the layout spread (history of one layout not pooled), "
           "at most 8 rows flagged and 1 past the moved test",
           rc == 0 and len(flagged) <= 8 and len(past) <= 1, out)

    d = os.path.join(base, "planted_layouts")
    write_round(d, scale=planted10, drift_sigma=calm, layouts=True)
    rc, out = run(["compare", d, "--history", calm_hist, "--controls", cpath])
    expect("the rerun command of a round with layouts continues its seeds (--layout-offset 2)",
           "bench_cycle.sh rerun <old id> <new id> planted_layouts-rerun --layout-offset 2" in out, out)

    old_hist = os.path.join(base, "history_old_format.csv")
    with open(old_hist, "w", newline="") as f:
        f.write("round,commit,build,program,section,label,run,median_ms,instructions\n"
                "old,abc,abc,prog,sec A,ours row 0,old1,20.1,\n"
                "old,abc,abc,prog,#perf,instructions:u,old1,,12345\n")
    rc, out = run(["record", os.path.join(base, "hist_layouts0"), "--round", "next", "--history", old_hist])
    with open(old_hist, newline="") as f:
        rows_o = list(csv.DictReader(f))
    expect("record adds the layout column to an older history and keeps its rows",
           rc == 0 and rows_o and list(rows_o[0]) == HISTORY_COLS
           and [(h["round"], h["label"], h["median_ms"], h["instructions"], h.get("layout")) for h in rows_o[:2]]
           == [("old", "ours row 0", "20.1", "", ""), ("old", "instructions:u", "", "12345", "")]
           and all(h.get("layout") for h in rows_o[2:]) and len(rows_o) > 2, out + str(rows_o[:3]))

    # Thread counts (bench_cycle.sh BENCH_THREADS). A noisy history at 12 threads: three rounds
    # recorded before the count was (an empty `threads`), two at an explicit 12.
    thr_hist = os.path.join(base, "history_threads.csv")
    for i in range(5):
        d = os.path.join(base, f"hist_noisy{i}")
        write_round(d, sigma=0.08, drift_sigma=calm, threads=None if i < 3 else 12)
        run(["record", d, "--round", f"noisy{i}", "--history", thr_hist])
    d = os.path.join(base, "planted_8t")
    write_round(d, scale=planted10, drift_sigma=calm, threads=8)
    rc, out = run(["compare", d, "--history", thr_hist, "--controls", cpath])
    oc = outcomes(out)
    expect("history at another thread count is not pooled: a noisy 12-thread history doesn't hide "
           "+10% in an 8-thread round (every planted row is a rerun)",
           rc == 0 and all(oc.get(k, ("",))[0] == "rerun" for k in planted10), out)
    expect("the rerun command of an 8-thread round runs at 8 threads",
           re.search(r"BENCH_THREADS=8 \S*bench_cycle\.sh rerun <old id> <new id> planted_8t-rerun", out), out)

    d = os.path.join(base, "planted_12t")
    write_round(d, scale=planted10, drift_sigma=calm, threads=12)
    rc, out = run(["compare", d, "--history", thr_hist, "--controls", cpath])
    oc = outcomes(out)  # flagged rows only: a row not listed is noise
    expect("history rows without a thread count are 12-thread rows: pooled into a 12-thread round, "
           "where the noisy history hides +10% (no planted row past the moved test, at least 8 noise)",
           rc == 0 and not any(oc.get(k, ("", False))[1] for k in planted10)
           and sum(k not in oc for k in planted10) >= 8, out)

    d = os.path.join(base, "round_12t")
    write_round(d, drift_sigma=calm, threads=12)
    rr = os.path.join(base, "rerun_8t")
    write_round(rr, rounds=4, only={("sec A", "ours row 0"), ("sec A", "stock control")}, drift_sigma=calm,
                threads=8)
    rc, out = run(["compare", d, "--with", rr, "--history", hist, "--controls", cpath])
    expect("a rerun at another thread count than its round is a hard error",
           rc == 2 and "ran at 8 threads" in out and "can't be pooled" in out, out)

    rr = os.path.join(base, "rerun_plain")
    write_round(rr, rounds=4, only={("sec A", "ours row 0"), ("sec A", "stock control")}, drift_sigma=calm,
                threads=12, perf_stat=False)
    rc, out = run(["compare", d, "--with", rr, "--history", hist, "--controls", cpath])
    expect("a rerun timed without perf stat is not pooled with a round from before round 31, timed under it",
           rc == 2 and "was timed without perf stat" in out and "can't be pooled" in out, out)
    d = os.path.join(base, "round_plain")
    write_round(d, drift_sigma=calm, threads=12, perf_stat=False)
    rc, out = run(["compare", d, "--with", rr, "--history", hist, "--controls", cpath])
    expect("a round and a rerun that were both timed without perf stat are pooled", rc == 0, out)

    rec_hist = os.path.join(base, "history_record_threads.csv")
    rc8, out8 = run(["record", os.path.join(base, "planted_8t"), "--round", "t8", "--history", rec_hist])
    rc0, out0 = run(["record", os.path.join(base, "hist0"), "--round", "t0", "--history", rec_hist])
    with open(rec_hist, newline="") as f:
        rows_t = list(csv.DictReader(f))
    expect("record writes the round's thread count (empty for a round that didn't record one)",
           rc8 == 0 and rc0 == 0 and rows_t
           and {h.get("threads") for h in rows_t if h["round"] == "t8"} == {"8"}
           and {h.get("threads") for h in rows_t if h["round"] == "t0"} == {""}, out8 + out0 + str(rows_t[:1]))

    # A round's own noise. The history: 15 calm rounds (as many as history.csv pools for a
    # 12-thread round), then a round several times noisier.
    quiet_hist = os.path.join(base, "history_quiet.csv")
    for i in range(15):
        d = os.path.join(base, f"hist_quiet{i}")
        write_round(d, drift_sigma=calm)
        run(["record", d, "--round", f"q{i}", "--history", quiet_hist])
    noisy = {"sigma": 0.02, "drift_sigma": 0.012}
    d = os.path.join(base, "aa_noisy")
    write_round(d, **noisy)
    rc, out = run(["compare", d, "--history", quiet_hist, "--controls", cpath])
    oc = outcomes(out)
    flagged = [k for k, (o, _) in oc.items() if o != "noise"]
    past = [k for k, (_, p) in oc.items() if p]
    # By chance 82 rows give about 4 rows past 2 sigma and 0.2 past 3 sigma.
    expect(f"A/A in a round noisier than its history: at most 8 of 82 rows flagged and 1 past the moved test "
           f"(got {len(flagged)} and {len(past)})", rc == 0 and len(flagged) <= 8 and len(past) <= 1, out)

    planted30 = {k: 1.30 for k in list(true)[:10]}
    d = os.path.join(base, "planted_noisy")
    write_round(d, scale=planted30, **noisy)
    rr = os.path.join(base, "planted_noisy_rerun")
    write_round(rr, scale=planted30, rounds=4, only=set(planted30) | {("sec A", "ours row 30"), ("sec A", "stock control")},
                **noisy)
    rc, out = run(["compare", d, "--with", rr, "--history", quiet_hist, "--controls", cpath])
    moved = {k for k, (o, _) in outcomes(out).items() if o == "moved"}
    expect("+30% in a noisy round is still found: every planted row moved, no other row",
           rc == 0 and moved == set(planted30), out)

    # The rerun is calm but the round was not: each has its own factor.
    d = os.path.join(base, "aa_noisy_then_calm")
    write_round(d, **noisy)
    rr = os.path.join(base, "aa_noisy_then_calm_rerun")
    write_round(rr, rounds=4, drift_sigma=calm)
    rc, out = run(["compare", d, "--with", rr, "--history", quiet_hist, "--controls", cpath])
    expect("a noisy A/A round with a calm rerun: no row moved",
           rc == 0 and not re.search(r"^\s+moved ", out, re.M), out)

    # Instruction counts per row (the 8th column; older builds have 7).
    more = {("sec A", "ours row 5"): 1.05, ("sec A", "ours row 6"): 1.005}
    d = os.path.join(base, "instr")
    write_round(d, scale={("sec A", "ours row 7"): 1.2}, drift_sigma=calm, instr=more | {("sec B", "x"): 1.0})
    rc, out = run(["compare", d, "--history", quiet_hist, "--controls", cpath])
    lst = "\n".join(re.findall(r"^ +[+-]\d+\.\d+%  .*$", out, re.M))
    expect("rows whose instruction count changed by more than 1% are listed, also when their time is noise",
           rc == 0 and re.search(r"\+5\.0\d%\s+prog\s+sec A / ours row 5\b", lst) and "ours row 6" not in lst
           and "ours row 7" not in lst, out)
    expect("a flagged row shows its instruction count",
           re.search(r"ours row 7 .*\n.*\n.*\n?.*instructions per sample .* \([+-]0\.0\d%\)", out), out)
    rec_i = os.path.join(base, "history_instr.csv")
    rc, out = run(["record", d, "--round", "i", "--history", rec_i])
    got = [h for h in load_history(rec_i) if h["label"] == "ours row 5"]
    expect("record writes each row's instruction count once per build, with its first run",
           rc == 0 and len(got) == 4
           and {h["run"]: h["instructions"] and round(float(h["instructions"]) / 1e6, 3) for h in got}
           == {"old1": 1.0, "old2": "", "new1": 1.05, "new2": ""}, out + str(got))

    # A section that only the new build has.
    d = os.path.join(base, "new_section")
    write_round(d, drift_sigma=calm, new_section="sec new")
    rc, out = run(["compare", d, "--history", quiet_hist, "--controls", cpath])
    expect("rows of only one build are an error by default", rc == 2 and "missing" in out, out)
    rc, out = run(["compare", d, "--history", quiet_hist, "--controls", cpath, "--allow-rows", "^sec new/"])
    expect("--allow-rows accepts a new section, its text lines too, and lists them",
           rc == 0 and "only in the new build" in out and "sec new, 300 regions" in out, out)
    d = os.path.join(base, "new_section_changed")
    write_round(d, drift_sigma=calm, new_section="sec new", changed_line=True)
    rc, out = run(["compare", d, "--history", quiet_hist, "--controls", cpath, "--allow-rows", "^sec new/"])
    expect("--allow-rows: a changed line next to a new section stays an error", rc == 2 and "done, 5 rows" in out, out)

    d = os.path.join(base, "clock")
    write_round(d, drift_sigma=calm, clock={"old": 4.1, "new": 3.5})
    rc, out = run(["compare", d, "--history", quiet_hist, "--controls", cpath])
    expect("the clock speed of a program's counting runs is shown", rc == 0 and "clock 4.10/3.50 GHz" in out, out)

    d = os.path.join(base, "planted")
    cwd = os.getcwd()
    os.chdir(base)  # as from the repository root: not the script's own directory
    rc, out = run(["compare", d, "--history", hist, "--controls", cpath])
    m = re.search(r"^\s+(\S*bench_cycle\.sh) rerun", out, re.M)
    expect("the printed rerun command names an existing script", m and os.path.exists(m.group(1)), out)
    os.chdir(cwd)

    shutil.rmtree(base)
    print("self-test " + ("passed" if ok else "FAILED"))
    return 0 if ok else 1


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    sub = ap.add_subparsers(dest="cmd", required=True)
    c = sub.add_parser("compare")
    c.add_argument("dir")
    c.add_argument("--with", dest="with_", action="append", help="a rerun dir to pool with this round")
    c.add_argument("--history", default=DEFAULT_HISTORY)
    c.add_argument("--controls", default=DEFAULT_CONTROLS)
    c.add_argument("--legacy", action="store_true", help="read old text outputs")
    c.add_argument("--legacy-pool", action="append", help="more legacy dirs for the noise estimate")
    c.add_argument("--allow-rows", help="regex on section/label: rows allowed to be missing")
    c.add_argument("--all", action="store_true", help="also list noise rows")
    c.add_argument("--ignore-errors", action="store_true", help="report the statistics despite hard errors")
    r = sub.add_parser("record")
    r.add_argument("dir")
    r.add_argument("--round", required=True)
    r.add_argument("--history", default=DEFAULT_HISTORY)
    p = sub.add_parser("planted")
    p.add_argument("dir")
    p.add_argument("--factors", default="1.03,1.05,1.10")
    p.add_argument("--history", default=DEFAULT_HISTORY)
    p.add_argument("--controls", default=DEFAULT_CONTROLS)
    p.add_argument("--legacy", action="store_true")
    sub.add_parser("self-test")
    a = ap.parse_args(argv)
    return {"compare": compare, "record": record, "planted": planted, "self-test": self_test}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
