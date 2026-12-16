//! Real-htslib cross-check of every `noodles-bam-par` pileup API (`max_depth` admission, CG long
//! CIGARs, ...).  Not part of the repository.
//!
//! htslib side: ALWAYS whole-contig (sequential read of the whole file; optionally `fetch(tid)`),
//! `bam_plp_auto` with `set_max_depth(d)`, no overlap handling, no flag filtering besides the
//! built-in `BAM_FUNMAP` skip.  Columns are restricted to the requested ones afterwards.
//!
//! Comparison is streaming: each column is reduced to `(tid, pos, depth, hash(entries in order))`.
//! Entry = `(qname, flag, start, qpos, is_del, is_refskip, indel)`.
//!
//! usage: htslib_admission_diff [synthetic|real|all] --dir DIR [--bam BAM] [--keep] [--quick] [--whole-contig] [--detail]
//!
//! Default mode is FETCH: the htslib side is `fetch(region)` + `pileup()` (fresh iterator,
//! `set_max_depth(d)`) once per merged region, columns kept only inside that region.  The region
//! sets are merged like this: overlapping and identical regions become their union, touching regions stay
//! separate fetches; with no regions every contig is one fetch.  Sets: random windows (1 bp..50 kb),
//! touching pairs, overlapping pairs, sparse 1 bp sites, dense 1 bp sites (adjacent positions, repeats),
//! whole contigs.  `--whole-contig` selects the previous mode (everything above this paragraph).
//! `--detail` also prints the per-input table in fetch mode (the default prints per API x max_depth).

use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs::{self, File},
    io::{self, Write as _},
    path::{Path, PathBuf},
    sync::Arc,
    time::Instant,
};

use noodles_bam_par::{
    Indel, IoMode, MultiBamReader, ParallelReader, PileupColumn, PileupConfig, PlanConfig,
    RecordFilter,
};
use noodles_core::Region;
use noodles_sam::{
    self as sam,
    alignment::{Record as _, record::Flags},
    header::record::value::{
        Map,
        map::{
            ReferenceSequence,
            header::{Header as SamHeaderRecord, sort_order::COORDINATE, tag::SORT_ORDER},
        },
    },
};
use rust_htslib::bam::{self as hts_bam, Read as HtsRead, pileup::Indel as HtsIndel};

// ------------------------------------------------------------------------------------------
// hashing, per-column fingerprints
// ------------------------------------------------------------------------------------------

const BUCKET_SHIFT: u32 = 16;

#[inline(always)]
fn mix(h: u64, v: u64) -> u64 {
    let x = (h.rotate_left(23) ^ v).wrapping_mul(0x9E37_79B9_7F4A_7C15);
    x ^ (x >> 32)
}

#[inline]
fn hash_bytes(b: &[u8]) -> u64 {
    let mut h = 0xcbf2_9ce4_8422_2325u64 ^ b.len() as u64;
    let (chunks, r) = b.as_chunks::<8>();
    for c in chunks {
        h = mix(h, u64::from_le_bytes(*c));
    }
    if !r.is_empty() {
        let mut buf = [0u8; 8];
        buf[..r.len()].copy_from_slice(r);
        h = mix(h, u64::from_le_bytes(buf));
    }
    h
}

#[derive(Clone, Debug, PartialEq, Eq)]
struct OwnedEnt {
    name: Vec<u8>,
    flag: u16,
    start0: i64,
    qpos: Option<usize>,
    del: bool,
    skip: bool,
    indel: (u8, u32), // 0 none, 1 ins, 2 del
}

struct EntRef<'a> {
    name: &'a [u8],
    flag: u16,
    start0: i64,
    qpos: Option<usize>,
    del: bool,
    skip: bool,
    indel: (u8, u32),
}

impl EntRef<'_> {
    #[inline]
    fn hash(&self) -> u64 {
        let a = hash_bytes(self.name);
        let b = u64::from(self.flag) | ((self.start0 as u64) << 16);
        let c = self.qpos.map_or(0, |q| q as u64 + 1)
            | (u64::from(self.del) << 40)
            | (u64::from(self.skip) << 41)
            | (u64::from(self.indel.0) << 42)
            | (u64::from(self.indel.1) << 44);
        mix(mix(a, b), c)
    }
    fn owned(&self) -> OwnedEnt {
        OwnedEnt {
            name: self.name.to_vec(),
            flag: self.flag,
            start0: self.start0,
            qpos: self.qpos,
            del: self.del,
            skip: self.skip,
            indel: self.indel,
        }
    }
}

// ------------------------------------------------------------------------------------------
// interval sets
// ------------------------------------------------------------------------------------------

/// Half-open 0-based intervals per tid, sorted and merged.
#[derive(Clone, Debug, Default)]
struct Intervals {
    per_tid: Vec<Vec<(u32, u32)>>,
}

impl Intervals {
    fn from_list(ntid: usize, list: &[(usize, u32, u32)]) -> Self {
        let mut per_tid = vec![Vec::new(); ntid];
        for &(t, s, e) in list {
            if s < e {
                per_tid[t].push((s, e));
            }
        }
        for v in &mut per_tid {
            v.sort_unstable();
            let mut m: Vec<(u32, u32)> = Vec::with_capacity(v.len());
            for &(s, e) in v.iter() {
                if let Some(l) = m.last_mut()
                    && s <= l.1
                {
                    l.1 = l.1.max(e);
                    continue;
                }
                m.push((s, e));
            }
            *v = m;
        }
        Self { per_tid }
    }

    #[inline]
    fn contains(&self, tid: u32, pos0: u32) -> bool {
        let Some(v) = self.per_tid.get(tid as usize) else {
            return false;
        };
        let i = v.partition_point(|&(s, _)| s <= pos0);
        i > 0 && pos0 < v[i - 1].1
    }

    fn total(&self) -> u64 {
        self.per_tid
            .iter()
            .flatten()
            .map(|&(s, e)| u64::from(e - s))
            .sum()
    }
}

// ------------------------------------------------------------------------------------------
// column recorder
// ------------------------------------------------------------------------------------------

enum Keep {
    None,
    All,
    Wanted(Intervals),
}

struct RecCfg {
    keep: Keep,
    watch_keys: HashSet<u64>,
    watch_buckets: HashSet<u64>,
}

impl RecCfg {
    fn new(keep: Keep) -> Arc<Self> {
        Arc::new(Self {
            keep,
            watch_keys: HashSet::new(),
            watch_buckets: HashSet::new(),
        })
    }
    fn watch(keys: HashSet<u64>, buckets: HashSet<u64>) -> Arc<Self> {
        Arc::new(Self {
            keep: Keep::None,
            watch_keys: keys,
            watch_buckets: buckets,
        })
    }
}

#[derive(Clone, Copy, Default)]
struct Bucket {
    n: u64,
    sum: u64,
    ents: u64,
}

struct Rec {
    cfg: Arc<RecCfg>,
    buckets: Vec<Vec<Bucket>>,
    ncols: u64,
    nents: u64,
    bad_depth: u64,
    max_depth_seen: u32,
    cols: Vec<(u64, u32, u64)>,
    detail: HashMap<u64, Vec<OwnedEnt>>,
    // builder state
    cur_tid: u32,
    cur_pos: u32,
    cur_h: u64,
    cur_n: u32,
    cur_keep: bool,
    cur_det: Option<Vec<OwnedEnt>>,
}

#[inline]
fn key_of(tid: u32, pos0: u32) -> u64 {
    (u64::from(tid) << 32) | u64::from(pos0)
}

impl Rec {
    fn new(cfg: &Arc<RecCfg>) -> Self {
        Self {
            cfg: cfg.clone(),
            buckets: Vec::new(),
            ncols: 0,
            nents: 0,
            bad_depth: 0,
            max_depth_seen: 0,
            cols: Vec::new(),
            detail: HashMap::new(),
            cur_tid: 0,
            cur_pos: 0,
            cur_h: 0,
            cur_n: 0,
            cur_keep: false,
            cur_det: None,
        }
    }

    #[inline]
    fn begin(&mut self, tid: u32, pos0: u32) {
        self.cur_tid = tid;
        self.cur_pos = pos0;
        self.cur_h = 0;
        self.cur_n = 0;
        let mut watch = false;
        if !self.cfg.watch_keys.is_empty() || !self.cfg.watch_buckets.is_empty() {
            watch = self.cfg.watch_keys.contains(&key_of(tid, pos0))
                || self
                    .cfg
                    .watch_buckets
                    .contains(&key_of(tid, pos0 >> BUCKET_SHIFT));
        }
        self.cur_keep = watch
            || match &self.cfg.keep {
                Keep::All => true,
                Keep::None => false,
                Keep::Wanted(iv) => iv.contains(tid, pos0),
            };
        self.cur_det = watch.then(Vec::new);
    }

    #[inline]
    fn ent(&mut self, e: &EntRef<'_>) {
        self.cur_h = mix(self.cur_h, e.hash());
        self.cur_n += 1;
        if let Some(d) = &mut self.cur_det {
            d.push(e.owned());
        }
    }

    /// Finishes the column.  `discard_empty`: drop it silently if it has no entries.
    #[inline]
    fn end(&mut self, depth: u32, discard_empty: bool) {
        if self.cur_n == 0 && discard_empty {
            return;
        }
        let (tid, pos0) = (self.cur_tid, self.cur_pos);
        if depth != self.cur_n {
            self.bad_depth += 1;
        }
        let fp = mix(mix(mix(u64::from(tid), u64::from(pos0)), u64::from(self.cur_n)), self.cur_h);
        let (t, b) = (tid as usize, (pos0 >> BUCKET_SHIFT) as usize);
        if self.buckets.len() <= t {
            self.buckets.resize_with(t + 1, Vec::new);
        }
        let bt = &mut self.buckets[t];
        if bt.len() <= b {
            bt.resize(b + 1, Bucket::default());
        }
        let bk = &mut bt[b];
        bk.n += 1;
        bk.sum = bk.sum.wrapping_add(fp);
        bk.ents += u64::from(self.cur_n);
        self.ncols += 1;
        self.nents += u64::from(self.cur_n);
        self.max_depth_seen = self.max_depth_seen.max(self.cur_n);
        if self.cur_keep {
            self.cols.push((key_of(tid, pos0), self.cur_n, self.cur_h));
        }
        if let Some(d) = self.cur_det.take() {
            self.detail.insert(key_of(tid, pos0), d);
        }
    }

    fn merge(&mut self, o: Rec) {
        if self.buckets.len() < o.buckets.len() {
            self.buckets.resize_with(o.buckets.len(), Vec::new);
        }
        for (t, ob) in o.buckets.into_iter().enumerate() {
            let sb = &mut self.buckets[t];
            if sb.len() < ob.len() {
                sb.resize(ob.len(), Bucket::default());
            }
            for (i, b) in ob.into_iter().enumerate() {
                sb[i].n += b.n;
                sb[i].sum = sb[i].sum.wrapping_add(b.sum);
                sb[i].ents += b.ents;
            }
        }
        self.ncols += o.ncols;
        self.nents += o.nents;
        self.bad_depth += o.bad_depth;
        self.max_depth_seen = self.max_depth_seen.max(o.max_depth_seen);
        self.cols.extend(o.cols);
        self.detail.extend(o.detail);
    }

    fn merge_all(cfg: &Arc<RecCfg>, parts: impl IntoIterator<Item = Rec>) -> Rec {
        let mut r = Rec::new(cfg);
        for p in parts {
            r.merge(p);
        }
        r
    }
}

// ------------------------------------------------------------------------------------------
// comparison
// ------------------------------------------------------------------------------------------

#[derive(Default)]
struct Outcome {
    compared: u64,
    bad: u64,
    first: Vec<(u64, &'static str)>,
    bad_buckets: Vec<u64>,
    note: String,
}

fn cmp_cols(ours: &mut Rec, hts: &Rec, requested: Option<&Intervals>) -> Outcome {
    ours.cols.sort_unstable();
    let h: Vec<(u64, u32, u64)> = hts
        .cols
        .iter()
        .copied()
        .filter(|&(k, _, _)| requested.is_none_or(|iv| iv.contains((k >> 32) as u32, k as u32)))
        .collect();
    let o = &ours.cols;
    let mut out = Outcome::default();
    let (mut i, mut j) = (0, 0);
    let push = |out: &mut Outcome, k: u64, why: &'static str| {
        out.bad += 1;
        if out.first.len() < 6 {
            out.first.push((k, why));
        }
    };
    while i < o.len() || j < h.len() {
        match (o.get(i), h.get(j)) {
            (Some(a), Some(b)) if a.0 == b.0 => {
                out.compared += 1;
                if a.1 != b.1 {
                    push(&mut out, a.0, "depth differs");
                } else if a.2 != b.2 {
                    push(&mut out, a.0, "entries differ");
                }
                i += 1;
                j += 1;
                // duplicate emission of the same column by ours
                while o.get(i).is_some_and(|x| x.0 == a.0) {
                    push(&mut out, a.0, "column emitted twice");
                    i += 1;
                }
            }
            (Some(a), Some(b)) if a.0 < b.0 => {
                out.compared += 1;
                push(&mut out, a.0, "extra column in ours");
                i += 1;
            }
            (Some(_), Some(b)) => {
                out.compared += 1;
                push(&mut out, b.0, "column missing in ours");
                j += 1;
            }
            (Some(a), None) => {
                out.compared += 1;
                push(&mut out, a.0, "extra column in ours");
                i += 1;
            }
            (None, Some(b)) => {
                out.compared += 1;
                push(&mut out, b.0, "column missing in ours");
                j += 1;
            }
            (None, None) => unreachable!(),
        }
    }
    if ours.bad_depth > 0 {
        out.bad += ours.bad_depth;
        out.note += &format!(" ours: depth() != #segments in {} columns;", ours.bad_depth);
    }
    if hts.bad_depth > 0 {
        out.bad += hts.bad_depth;
        out.note += &format!(" htslib: depth != #entries in {} columns;", hts.bad_depth);
    }
    out
}

fn cmp_buckets(ours: &Rec, hts: &Rec) -> Outcome {
    let mut out = Outcome {
        compared: hts.ncols,
        ..Outcome::default()
    };
    let nt = ours.buckets.len().max(hts.buckets.len());
    for t in 0..nt {
        let (a, b) = (
            ours.buckets.get(t).map_or(&[][..], |v| &v[..]),
            hts.buckets.get(t).map_or(&[][..], |v| &v[..]),
        );
        for i in 0..a.len().max(b.len()) {
            let x = a.get(i).copied().unwrap_or_default();
            let y = b.get(i).copied().unwrap_or_default();
            if (x.n, x.sum, x.ents) != (y.n, y.sum, y.ents) {
                out.bad_buckets.push(key_of(t as u32, i as u32));
            }
        }
    }
    out.bad = out.bad_buckets.len() as u64;
    if ours.ncols != hts.ncols {
        out.note += &format!(" ncols ours {} htslib {};", ours.ncols, hts.ncols);
    }
    if ours.bad_depth > 0 {
        out.bad += ours.bad_depth;
        out.note += &format!(" ours: depth() != #segments in {} columns;", ours.bad_depth);
    }
    out
}

fn fmt_ent(e: &OwnedEnt) -> String {
    format!(
        "{}/f{}/s{} q{:?}{}{} i{:?}",
        String::from_utf8_lossy(&e.name),
        e.flag,
        e.start0,
        e.qpos,
        if e.del { " DEL" } else { "" },
        if e.skip { " SKIP" } else { "" },
        e.indel
    )
}

fn explain(key: u64, why: &str, ours: &Rec, hts: &Rec) {
    let (tid, pos0) = ((key >> 32) as u32, key as u32);
    println!("      -> tid {tid} pos0 {pos0} (1-based {}): {why}", pos0 + 1);
    let o = ours.cols.iter().find(|c| c.0 == key);
    let h = hts.cols.iter().find(|c| c.0 == key);
    println!("         ours  : {:?}", o.map(|c| (c.1, c.2)));
    println!("         htslib: {:?}", h.map(|c| (c.1, c.2)));
    if let (Some(od), Some(hd)) = (ours.detail.get(&key), hts.detail.get(&key)) {
        let n = od.len().max(hd.len());
        let mut shown = 0;
        for i in 0..n {
            if od.get(i) != hd.get(i) {
                println!(
                    "         entry {i}: ours {:?} | htslib {:?}",
                    od.get(i).map(fmt_ent),
                    hd.get(i).map(fmt_ent)
                );
                shown += 1;
                if shown >= 4 {
                    break;
                }
            }
        }
        println!("         (ours depth {} htslib depth {})", od.len(), hd.len());
    }
}

// ------------------------------------------------------------------------------------------
// results
// ------------------------------------------------------------------------------------------

#[derive(Default)]
struct Results {
    rows: BTreeMap<(String, String, i64), (u64, u64, u64)>, // (columns, mismatches, runs)
    printed: usize,
    shown: usize,
}

impl Results {
    fn add(&mut self, input: &str, api: &str, depth: i64, cols: u64, bad: u64) {
        let e = self
            .rows
            .entry((input.to_string(), api.to_string(), depth))
            .or_default();
        e.0 += cols;
        e.1 += bad;
        e.2 += 1;
    }
    fn total_bad(&self) -> u64 {
        self.rows.values().map(|r| r.1).sum()
    }
    /// Compact table: API x max_depth over all inputs, then per max_depth, then TOTAL.
    fn print_by_api(&self) {
        let mut by: BTreeMap<(String, i64), (u64, u64, u64)> = BTreeMap::new();
        let mut per_depth: BTreeMap<i64, (u64, u64)> = BTreeMap::new();
        for ((_, a, d), (cols, bad, runs)) in &self.rows {
            let e = by.entry((a.clone(), *d)).or_default();
            e.0 += cols;
            e.1 += bad;
            e.2 += runs;
            let p = per_depth.entry(*d).or_default();
            p.0 += cols;
            p.1 += bad;
        }
        let dstr = |d: i64| {
            if d == i64::from(i32::MAX) {
                "unlimited".to_string()
            } else if d < 0 {
                "-".to_string()
            } else {
                d.to_string()
            }
        };
        println!("\n==== summary: API x max_depth over all inputs -> columns compared, mismatches ====");
        println!("{:<60} {:>10} {:>6} {:>13} {:>10}", "api [region set] [threads]", "max_depth", "runs", "columns", "mismatches");
        let (mut c, mut b, mut r) = (0u64, 0u64, 0u64);
        for ((a, d), (cols, bad, runs)) in &by {
            println!("{a:<60} {:>10} {runs:>6} {cols:>13} {bad:>10}", dstr(*d));
            c += cols;
            b += bad;
            r += runs;
        }
        println!("{:<60} {:>10} {r:>6} {c:>13} {b:>10}", "TOTAL", "");
        for (d, (cols, bad)) in per_depth {
            println!("  max_depth {:<10} columns {cols:>13} mismatches {bad:>10}", dstr(d));
        }
    }
    fn print(&self) {
        println!("\n==== summary: input x API x max_depth -> columns compared, mismatches ====");
        println!(
            "{:<34} {:<30} {:>11} {:>6} {:>14} {:>10}",
            "input", "api", "max_depth", "runs", "columns", "mismatches"
        );
        let (mut c, mut b, mut r) = (0u64, 0u64, 0u64);
        for ((i, a, d), (cols, bad, runs)) in &self.rows {
            let ds = if *d == i64::from(i32::MAX) {
                "i32::MAX".to_string()
            } else if *d < 0 {
                "-".to_string()
            } else {
                d.to_string()
            };
            println!("{i:<34} {a:<30} {ds:>11} {runs:>6} {cols:>14} {bad:>10}");
            c += cols;
            b += bad;
            r += runs;
        }
        println!("{:<34} {:<30} {:>11} {r:>6} {c:>14} {b:>10}", "TOTAL", "", "");
    }
}

type RunFn<'a> = &'a dyn Fn(&Arc<RecCfg>) -> io::Result<Rec>;

enum Mode {
    Cols,
    Buckets,
}

/// Runs `ours`, compares with `hts`, drills down and prints on mismatch.
#[allow(clippy::too_many_arguments)]
fn check(
    res: &mut Results,
    input: &str,
    api: &str,
    depth: i64,
    label: &str,
    mode: Mode,
    ours_fn: RunFn<'_>,
    hts_fn: RunFn<'_>,
    hts: &Rec,
    requested: Option<&Intervals>,
) {
    let keep = match mode {
        Mode::Cols => Keep::All,
        Mode::Buckets => Keep::None,
    };
    let ours_cfg = RecCfg::new(keep);
    let mut ours = match ours_fn(&ours_cfg) {
        Ok(r) => r,
        Err(e) => {
            println!("  ERROR [{input}] [{api}] d={depth} {label}: {e}");
            res.add(input, api, depth, 0, 1);
            return;
        }
    };
    let out = match mode {
        Mode::Cols => cmp_cols(&mut ours, hts, requested),
        Mode::Buckets => cmp_buckets(&ours, hts),
    };
    res.add(input, api, depth, out.compared, out.bad);
    if out.bad == 0 {
        return;
    }
    res.shown += 1;
    if res.shown <= 60 {
        println!(
            "  MISMATCH [{input}] [{api}] d={depth} {label}: {} bad of {} compared;{}",
            out.bad, out.compared, out.note
        );
    } else if res.shown == 61 {
        println!("  (further MISMATCH lines suppressed; see the summary)");
    }
    if res.printed >= 6 {
        return;
    }
    res.printed += 1;
    // drill down with entry details (rerun both sides watching the offending columns / buckets)
    let (keys, buckets): (HashSet<u64>, HashSet<u64>) = match mode {
        Mode::Cols => (out.first.iter().map(|f| f.0).collect(), HashSet::new()),
        Mode::Buckets => (HashSet::new(), out.bad_buckets.iter().take(1).copied().collect()),
    };
    let wcfg = RecCfg::watch(keys, buckets);
    let (mut o2, h2) = match (ours_fn(&wcfg), hts_fn(&wcfg)) {
        (Ok(a), Ok(b)) => (a, b),
        _ => {
            println!("      (drill-down rerun failed)");
            return;
        }
    };
    let first = if matches!(mode, Mode::Buckets) {
        let d = cmp_cols(&mut o2, &h2, None);
        println!("      bucket drill-down: {} column mismatches", d.bad);
        d.first
    } else {
        out.first.clone()
    };
    for &(k, why) in first.iter().take(3) {
        explain(k, why, &o2, &h2);
    }
    let _ = io::stdout().flush();
}

// ------------------------------------------------------------------------------------------
// htslib side
// ------------------------------------------------------------------------------------------

fn hts_walk<R: HtsRead>(
    reader: &mut R,
    max_depth: u32,
    min_bq: u8,
    rec: &mut Rec,
) -> io::Result<()> {
    hts_walk_range(reader, max_depth, min_bq, rec, None)
}

/// `range`: 0-based half-open positions; columns outside it are skipped (and the walk ends at its end).
fn hts_walk_range<R: HtsRead>(
    reader: &mut R,
    max_depth: u32,
    min_bq: u8,
    rec: &mut Rec,
    range: Option<(u32, u32)>,
) -> io::Result<()> {
    let mut pl = reader.pileup();
    pl.set_max_depth(max_depth);
    for p in pl {
        let p = p.map_err(|e| io::Error::other(format!("htslib pileup: {e:?}")))?;
        if let Some((s0, e0)) = range {
            if p.pos() < s0 {
                continue;
            }
            if p.pos() >= e0 {
                break;
            }
        }
        rec.begin(p.tid(), p.pos());
        for aln in p.alignments() {
            let r = aln.record();
            let skip = aln.is_refskip();
            let del = aln.is_del() && !skip;
            let qpos = if del || skip { None } else { aln.qpos() };
            if min_bq > 0
                && let Some(q) = qpos
            {
                let qs = r.qual();
                if !(q >= qs.len() || qs[q] == 0xFF || qs[q] >= min_bq) {
                    continue;
                }
            }
            let indel = match aln.indel() {
                HtsIndel::None => (0u8, 0u32),
                HtsIndel::Ins(n) => (1, n),
                HtsIndel::Del(n) => (2, n),
            };
            rec.ent(&EntRef {
                name: r.qname(),
                flag: r.flags(),
                start0: r.pos(),
                qpos,
                del,
                skip,
                indel,
            });
        }
        let depth = if min_bq == 0 { p.depth() } else { rec.cur_n };
        rec.end(depth, true);
    }
    Ok(())
}

#[derive(Clone)]
enum HtsSrc {
    /// Sequential read of the whole file.
    Seq,
    /// `fetch(tid)` for every tid of the header, via the index next to the file.
    FetchTid,
}

fn hts_pass(
    path: &Path,
    src: &HtsSrc,
    max_depth: u32,
    min_bq: u8,
    cfg: &Arc<RecCfg>,
) -> io::Result<Rec> {
    let mut rec = Rec::new(cfg);
    match src {
        HtsSrc::Seq => {
            let mut r = hts_bam::Reader::from_path(path).map_err(io::Error::other)?;
            r.set_threads(2).ok();
            hts_walk(&mut r, max_depth, min_bq, &mut rec)?;
        }
        HtsSrc::FetchTid => {
            let n = hts_bam::Reader::from_path(path)
                .map_err(io::Error::other)?
                .header()
                .target_count();
            for tid in 0..n {
                let mut r = hts_bam::IndexedReader::from_path(path).map_err(io::Error::other)?;
                r.fetch(tid).map_err(io::Error::other)?;
                hts_walk(&mut r, max_depth, min_bq, &mut rec)?;
            }
        }
    }
    Ok(rec)
}

/// htslib-derived aligned depth (`!is_del && !is_refskip`), unlimited `max_depth`, per tid dense.
fn hts_depth(path: &Path, lens: &[usize]) -> io::Result<Vec<Vec<u32>>> {
    let mut out: Vec<Vec<u32>> = lens.iter().map(|&l| vec![0; l]).collect();
    let mut r = hts_bam::Reader::from_path(path).map_err(io::Error::other)?;
    let mut pl = r.pileup();
    pl.set_max_depth(i32::MAX as u32);
    for p in pl {
        let p = p.map_err(|e| io::Error::other(format!("{e:?}")))?;
        let n = p
            .alignments()
            .filter(|a| !a.is_del() && !a.is_refskip())
            .count() as u32;
        out[p.tid() as usize][p.pos() as usize] = n;
    }
    Ok(out)
}

// ------------------------------------------------------------------------------------------
// our side
// ------------------------------------------------------------------------------------------

fn add_col(rec: &mut Rec, col: &PileupColumn<'_>, tid: usize) {
    rec.begin(tid as u32, (col.pos() - 1) as u32);
    for s in col.segments() {
        let del = s.is_del();
        let skip = s.is_refskip();
        let qpos = if del || skip { None } else { s.query_pos() };
        let indel = match s.indel() {
            Indel::None => (0u8, 0u32),
            Indel::Insertion(n) => (1, n as u32),
            Indel::Deletion(n) => (2, n as u32),
        };
        rec.ent(&EntRef {
            name: s.raw_name_bytes(),
            flag: s.flags().bits(),
            start0: s.alignment_start().map_or(-1, |p| p.get() as i64 - 1),
            qpos,
            del: del && !skip,
            skip,
            indel,
        });
    }
    rec.end(col.depth() as u32, false);
}

fn ours_windows_fold(
    r: &ParallelReader,
    regions: Option<&[Region]>,
    cfg: PileupConfig,
    rc: &Arc<RecCfg>,
) -> io::Result<Rec> {
    let parts = r.par_pileup_windows_fold(regions, cfg, || Rec::new(rc), |rec, _t, col| {
        add_col(rec, &col, col.reference_sequence_id());
        Ok(())
    })?;
    Ok(Rec::merge_all(rc, parts))
}

fn ours_windows(
    r: &ParallelReader,
    regions: Option<&[Region]>,
    cfg: PileupConfig,
    rc: &Arc<RecCfg>,
) -> io::Result<Rec> {
    let parts = r.par_pileup_windows(regions, cfg, || Rec::new(rc), |rec, _t, col| {
        add_col(rec, &col, col.reference_sequence_id());
        Ok(())
    })?;
    Ok(Rec::merge_all(rc, parts))
}

fn ours_pileup_regions(
    r: &ParallelReader,
    regions: &[Region],
    cfg: PileupConfig,
    rc: &Arc<RecCfg>,
) -> io::Result<Rec> {
    let parts = r
        .pileup_regions(regions)
        .config(cfg)
        .windows(|| Rec::new(rc), |rec, _t, col| {
            add_col(rec, &col, col.reference_sequence_id());
            Ok(())
        })?;
    Ok(Rec::merge_all(rc, parts))
}

fn ours_pileup_one(
    r: &ParallelReader,
    region: &Region,
    cfg: PileupConfig,
    rc: &Arc<RecCfg>,
) -> io::Result<Rec> {
    let parts = r
        .pileup(region)
        .config(cfg)
        .windows(|| Rec::new(rc), |rec, _t, col| {
            add_col(rec, &col, col.reference_sequence_id());
            Ok(())
        })?;
    Ok(Rec::merge_all(rc, parts))
}

fn ours_sites_fold(
    r: &ParallelReader,
    sites: &[Region],
    cfg: PileupConfig,
    rc: &Arc<RecCfg>,
) -> io::Result<Rec> {
    let parts = r.par_pileup_sites_fold(sites, cfg, || Rec::new(rc), |rec, col| {
        add_col(rec, &col, col.reference_sequence_id());
        Ok(())
    })?;
    Ok(Rec::merge_all(rc, parts))
}

fn ours_sites(
    r: &ParallelReader,
    sites: &[Region],
    cfg: PileupConfig,
    rc: &Arc<RecCfg>,
) -> io::Result<Rec> {
    let parts = r.par_pileup_sites(sites, cfg, || Rec::new(rc), |rec, col| {
        add_col(rec, &col, col.reference_sequence_id());
        Ok(())
    })?;
    Ok(Rec::merge_all(rc, parts))
}

fn multi_add(accs: &mut [Rec], col: &noodles_bam_par::MultiPileupColumn<'_>, name2tid: &HashMap<String, usize>) {
    let tid = name2tid[&col.reference_name().to_string()];
    for (b, acc) in accs.iter_mut().enumerate() {
        let c = col.sample(b);
        if c.depth() > 0 {
            add_col(acc, &c, tid);
        }
    }
}

fn merge_samples(rc: &Arc<RecCfg>, ns: usize, parts: Vec<Vec<Rec>>) -> Vec<Rec> {
    let mut out: Vec<Rec> = (0..ns).map(|_| Rec::new(rc)).collect();
    for p in parts {
        for (b, r) in p.into_iter().enumerate() {
            out[b].merge(r);
        }
    }
    out
}

fn multi_windows(
    m: &MultiBamReader,
    ns: usize,
    regions: Option<&[Region]>,
    cfg: PileupConfig,
    rc: &Arc<RecCfg>,
    fold: bool,
    name2tid: &HashMap<String, usize>,
) -> io::Result<Vec<Rec>> {
    let init = || (0..ns).map(|_| Rec::new(rc)).collect::<Vec<_>>();
    let parts = if fold {
        m.par_pileup_windows_fold(regions, cfg, init, |a, _t, col| {
            multi_add(a, &col, name2tid);
            Ok(())
        })?
    } else {
        m.par_pileup_windows(regions, cfg, init, |a, _t, col| {
            multi_add(a, &col, name2tid);
            Ok(())
        })?
    };
    Ok(merge_samples(rc, ns, parts))
}

fn multi_sites(
    m: &MultiBamReader,
    ns: usize,
    sites: &[Region],
    cfg: PileupConfig,
    rc: &Arc<RecCfg>,
    fold: bool,
    name2tid: &HashMap<String, usize>,
) -> io::Result<Vec<Rec>> {
    let init = || (0..ns).map(|_| Rec::new(rc)).collect::<Vec<_>>();
    let parts = if fold {
        m.par_pileup_sites_fold(sites, cfg, init, |a, col| {
            multi_add(a, &col, name2tid);
            Ok(())
        })?
    } else {
        m.par_pileup_sites(sites, cfg, init, |a, col| {
            multi_add(a, &col, name2tid);
            Ok(())
        })?
    };
    Ok(merge_samples(rc, ns, parts))
}

// ------------------------------------------------------------------------------------------
// rng
// ------------------------------------------------------------------------------------------

struct Rng(u64);
impl Rng {
    fn new(seed: u64) -> Self {
        Self(seed.wrapping_mul(0x9E37_79B9_7F4A_7C15).max(1))
    }
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x.wrapping_mul(0x2545_F491_4F6C_DD1D) >> 11
    }
    fn below(&mut self, n: usize) -> usize {
        (self.next() % n.max(1) as u64) as usize
    }
    fn range(&mut self, lo: usize, hi: usize) -> usize {
        lo + self.below(hi - lo + 1)
    }
    fn chance(&mut self, num: usize, den: usize) -> bool {
        self.below(den) < num
    }
}

// ------------------------------------------------------------------------------------------
// synthetic BAM generation (raw records, written through the noodles BGZF/BAM writer)
// ------------------------------------------------------------------------------------------

const OP_M: u32 = 0;
const OP_I: u32 = 1;
const OP_D: u32 = 2;
const OP_N: u32 = 3;
const OP_S: u32 = 4;
const OP_P: u32 = 6;
const OP_EQ: u32 = 7;
const OP_X: u32 = 8;

fn op(code: u32, len: u32) -> u32 {
    (len << 4) | code
}

#[derive(Clone, Debug)]
struct Rd {
    tid: i32,
    pos: i32,
    flag: u16,
    mapq: u8,
    name: String,
    cigar: Vec<u32>,
    cg: bool,
    qmode: u8,
}

impl Rd {
    fn l_seq(&self) -> u32 {
        self.cigar
            .iter()
            .filter(|&&o| matches!(o & 15, OP_M | OP_I | OP_S | OP_EQ | OP_X))
            .map(|&o| o >> 4)
            .sum()
    }
    fn span(&self) -> u32 {
        self.cigar
            .iter()
            .filter(|&&o| matches!(o & 15, OP_M | OP_D | OP_N | OP_EQ | OP_X))
            .map(|&o| o >> 4)
            .sum()
    }
    fn encode(&self, serial: u32, out: &mut Vec<u8>) {
        let l_seq = self.l_seq();
        let span = self.span();
        let stored: Vec<u32> = if self.cg {
            vec![op(OP_S, l_seq), op(OP_N, span)]
        } else {
            assert!(self.cigar.len() <= 65535);
            self.cigar.clone()
        };
        out.clear();
        out.extend(self.tid.to_le_bytes());
        out.extend(self.pos.to_le_bytes());
        out.push(self.name.len() as u8 + 1);
        out.push(self.mapq);
        let end = i64::from(self.pos.max(0)) + i64::from(span.max(1));
        out.extend(reg2bin(i64::from(self.pos.max(0)), end).to_le_bytes());
        out.extend((stored.len() as u16).to_le_bytes());
        out.extend(self.flag.to_le_bytes());
        out.extend(l_seq.to_le_bytes());
        out.extend((-1i32).to_le_bytes());
        out.extend((-1i32).to_le_bytes());
        out.extend(0i32.to_le_bytes());
        out.extend(self.name.as_bytes());
        out.push(0);
        for c in &stored {
            out.extend(c.to_le_bytes());
        }
        for j in 0..l_seq.div_ceil(2) {
            let nib = |k: u32| [1u8, 2, 4, 8][(k & 3) as usize];
            let hi = nib(2 * j);
            let lo = if 2 * j + 1 < l_seq { nib(2 * j + 1) } else { 0 };
            out.push((hi << 4) | lo);
        }
        for j in 0..l_seq {
            out.push(match self.qmode {
                1 => 0xFF,
                2 => 30,
                3 if j % 3 == 0 => 0xFF,
                _ => 5 + ((j as u64 * 7 + u64::from(serial)) % 35) as u8,
            });
        }
        if self.cg {
            out.extend(b"CGBI");
            out.extend((self.cigar.len() as u32).to_le_bytes());
            for c in &self.cigar {
                out.extend(c.to_le_bytes());
            }
        }
    }
}

fn reg2bin(beg: i64, end: i64) -> u16 {
    let end = end - 1;
    if beg >> 14 == end >> 14 {
        return (((1 << 15) - 1) / 7 + (beg >> 14)) as u16;
    }
    if beg >> 17 == end >> 17 {
        return (((1 << 12) - 1) / 7 + (beg >> 17)) as u16;
    }
    if beg >> 20 == end >> 20 {
        return (((1 << 9) - 1) / 7 + (beg >> 20)) as u16;
    }
    if beg >> 23 == end >> 23 {
        return (((1 << 6) - 1) / 7 + (beg >> 23)) as u16;
    }
    if beg >> 26 == end >> 26 {
        return (1 + (beg >> 26)) as u16; // the offset of the 8 bins of level 1 is ((1 << 3) - 1) / 7
    }
    0
}

struct Gen {
    rng: Rng,
    reads: Vec<Rd>,
}

impl Gen {
    fn push(&mut self, tid: i32, pos: usize, flag: u16, cigar: Vec<u32>) {
        let serial = self.reads.len();
        let mapq = [60u8, 60, 60, 60, 42, 20, 19, 5, 0][self.rng.below(9)];
        let qmode = if self.rng.chance(1, 40) { 1 } else if self.rng.chance(1, 10) { 2 } else if self.rng.chance(1, 6) { 3 } else { 0 };
        self.reads.push(Rd {
            tid,
            pos: pos as i32,
            flag,
            mapq,
            name: format!("r{serial}"),
            cigar,
            cg: false,
            qmode,
        });
    }

    fn rand_flag(&mut self) -> u16 {
        match self.rng.below(100) {
            0..=69 => 0,
            70..=84 => 0x10,
            85..=88 => 0x100,
            89..=92 => 0x400,
            93..=95 => 0x200,
            96..=97 => 0x800,
            _ => 0x1 | 0x2 | 0x40,
        }
    }

    fn plain(&mut self, tid: i32, pos: usize, len: usize) {
        let f = self.rand_flag();
        self.push(tid, pos, f, vec![op(OP_M, len as u32)]);
    }

    /// A read with a random CIGAR variant of reference span about `len`.
    fn varied(&mut self, tid: i32, pos: usize, len: usize) {
        let f = self.rand_flag();
        if len < 12 {
            return self.push(tid, pos, f, vec![op(OP_M, len as u32)]);
        }
        let a = self.rng.range(1, len - 1) as u32;
        let b = len as u32 - a;
        let c = match self.rng.below(14) {
            0..=2 => vec![op(OP_M, len as u32)],
            3 => vec![op(OP_S, 3), op(OP_M, len as u32), op(OP_S, 2)],
            4 => vec![op(OP_M, a), op(OP_I, 2), op(OP_M, b)],
            5 => vec![op(OP_M, a), op(OP_D, 3), op(OP_M, b)],
            6 => vec![op(OP_M, a), op(OP_N, 7), op(OP_M, b)],
            7 => vec![op(OP_M, a), op(OP_D, 1), op(OP_D, 2), op(OP_M, b)],
            8 => vec![op(OP_M, a), op(OP_I, 1), op(OP_P, 2), op(OP_I, 2), op(OP_M, b)],
            // Zero-length ops (htslib `resolve_cigar2` quirks).
            10 => vec![op(OP_M, a), op(OP_D, 0), op(OP_M, b)],
            11 => vec![op(OP_M, a), op(OP_N, 0), op(OP_M, b), op(OP_I, 0)],
            12 => vec![op(OP_D, 0), op(OP_M, a), op(OP_I, 0), op(OP_S, 0), op(OP_M, b), op(OP_D, 0)],
            13 => vec![op(OP_M, a), op(OP_I, 0), op(OP_D, 2), op(OP_EQ, 0), op(OP_M, b)],
            _ => vec![
                op(OP_S, 2),
                op(OP_EQ, a),
                op(OP_X, 1),
                op(OP_M, b),
                op(OP_I, 3),
            ],
        };
        self.push(tid, pos, f, c);
    }

    fn rand_len(&mut self) -> usize {
        match self.rng.below(100) {
            0..=59 => self.rng.range(20, 160),
            60..=84 => self.rng.range(160, 1200),
            85..=96 => self.rng.range(1200, 6000),
            _ => self.rng.range(6000, 22000),
        }
    }

    fn pile(&mut self, tid: i32, pos: usize, n: usize, len: usize) {
        for _ in 0..n {
            if self.rng.chance(1, 8) {
                self.varied(tid, pos, len);
            } else {
                self.plain(tid, pos, len);
            }
        }
    }

    fn zero_span(&mut self, tid: i32, pos: usize) {
        let f = self.rand_flag();
        let c = match self.rng.below(5) {
            0 => vec![op(OP_S, 5)],
            1 => vec![op(OP_I, 4)],
            2 => vec![op(OP_S, 2), op(OP_I, 3)],
            3 => vec![],
            _ => vec![op(OP_H_, 6), op(OP_S, 1)],
        };
        self.push(tid, pos, f, c);
    }

    fn unmapped(&mut self, tid: i32, pos: usize) {
        let c = if self.rng.chance(1, 2) { vec![op(OP_M, 50)] } else { vec![] };
        let f = 0x4 | if self.rng.chance(1, 4) { 0x10 } else { 0 };
        self.push(tid, pos, f, c);
    }

    /// Mixed pile: normal, unmapped, zero-span reads and odd flags, in random order.
    fn mixed(&mut self, tid: i32, pos: usize, n: usize, len: usize) {
        for _ in 0..n {
            match self.rng.below(12) {
                0 => self.zero_span(tid, pos),
                1 => self.unmapped(tid, pos),
                _ => {
                    if self.rng.chance(1, 6) {
                        self.varied(tid, pos, len)
                    } else {
                        self.plain(tid, pos, len)
                    }
                }
            }
        }
    }

    /// Reads around the htslib `maxcnt` threshold `d`.
    fn threshold(&mut self, tid: i32, s: usize, d: usize, len: usize) {
        for (i, adj) in [d.saturating_sub(1), d, d + 1].into_iter().enumerate() {
            let base = s + i * 1000;
            // `adj` reads of length `len` at `base`, then later reads at the same / near starts
            for _ in 0..adj {
                self.plain(tid, base, len);
            }
            for (off, n) in [(10usize, 2usize), (len - 1, 3), (len, 3), (len + 1, 3), (len + 2, 2)] {
                for _ in 0..n {
                    self.plain(tid, base + off, len);
                }
            }
        }
    }

    /// A read with a `CG:B,I` long CIGAR (> 65,535 ops).
    fn cg_read(&mut self, tid: i32, pos: usize, nops: usize, kind: usize) {
        let mut cig = Vec::with_capacity(nops + 2);
        let lead_s = kind % 2 == 1;
        if lead_s {
            cig.push(op(OP_S, 4));
        }
        let mut i = 0usize;
        while cig.len() < nops {
            let code = match (i + kind) % 8 {
                0 | 2 | 4 => OP_M,
                1 => OP_I,
                3 => OP_D,
                5 => OP_M,
                6 => OP_N,
                _ => {
                    if (i / 8).is_multiple_of(97) { OP_P } else { OP_EQ }
                }
            };
            let len = match code {
                OP_N => 1 + (i % 3) as u32,
                OP_D => 1 + (i % 2) as u32,
                _ => 1 + ((i / 8) % 3) as u32,
            };
            cig.push(op(code, len));
            i += 1;
        }
        // end on an aligned op so the read is well formed
        cig.push(op(OP_M, 5));
        let f = if self.rng.chance(1, 5) { 0x10 } else { 0 };
        let serial = self.reads.len();
        self.reads.push(Rd {
            tid,
            pos: pos as i32,
            flag: f,
            mapq: 60,
            name: format!("cg{serial}"),
            cigar: cig,
            cg: true,
            qmode: 2,
        });
    }
}

#[allow(non_upper_case_globals)]
const OP_H_: u32 = 5;

const CONTIGS: [(&str, usize); 7] = [
    ("c0", 600_000),
    ("c1", 500_000),
    ("c2", 500_000),
    ("c3", 300_000),
    ("c4", 500_000),
    ("c5", 100_000),
    ("c6", 130_000),
];

/// Builds the reads of one synthetic BAM (variants differ in content, not in structure).
fn build_reads(variant: u64, scale: usize) -> Vec<Rd> {
    let mut g = Gen {
        rng: Rng::new(0xA11CE + variant * 7919),
        reads: Vec::new(),
    };
    let v = variant as usize;

    // ---- c0: chr0:0 stack, leaf-boundary piles ------------------------------------------
    match v % 3 {
        0 => {}
        1 => g.push(0, 0, 0, vec![op(OP_S, 10)]), // zero-span first read at 0:0
        _ => {
            g.push(0, 0, 0x4, vec![]); // placed unmapped first read at 0:0
            g.push(0, 0, 0, vec![op(OP_I, 3)]);
        }
    }
    for _ in 0..30 {
        let l = g.rng.range(20, 200);
        g.plain(0, 0, l);
    }
    for p in 1..4 {
        g.pile(0, p, 4, 60);
    }
    for k in [1usize, 2, 3, 5, 8, 13, 21, 30] {
        let b = 16384 * k;
        for off in [-1024i64, -2, -1, 0, 1, 50, 1023, 1024, 1025] {
            let pos = (b as i64 + off) as usize;
            let n = [1usize, 3, 24, 25, 26, 27, 40][g.rng.below(7)] ;
            for _ in 0..n.max(1) {
                let l = [36usize, 100, 151, 500, 1000, 3000, 16384, 20000][g.rng.below(8)];
                if g.rng.chance(1, 7) {
                    g.varied(0, pos, l)
                } else {
                    g.plain(0, pos, l)
                }
            }
        }
    }
    for x in 0..400 {
        g.plain(0, 16384 * 7 + x, 2000); // staircase: depth grows beyond max_depth, no same-start drops
    }

    // ---- c1: max_depth thresholds, > 8000 piles ----------------------------------------
    for d in [1usize, 25] {
        for rep in 0..3 {
            g.threshold(1, 10_000 + d * 4000 + rep * 100_000, d, 40);
        }
    }
    let n8000 = 8000 / scale;
    for (i, adj) in [n8000 - 1, n8000, n8000 + 1].into_iter().enumerate() {
        let base = 30_000 + i * 20_000;
        for _ in 0..adj {
            g.plain(1, base, 30);
        }
        for (off, n) in [(10usize, 2usize), (29, 3), (30, 3), (31, 3), (32, 2)] {
            for _ in 0..n {
                g.plain(1, base + off, 30);
            }
        }
    }
    for _ in 0..(9000 / scale) {
        g.plain(1, 150_000, 100);
    }
    for _ in 0..(9000 / scale) {
        g.plain(1, 163_840, 60);
    }
    for _ in 0..(3000 / scale) {
        g.plain(1, 163_841, 60);
    }
    for _ in 0..(8100 / scale) {
        g.plain(1, 16384 * 20 + 1023, 500);
    }
    for _ in 0..40 {
        g.plain(1, 16384 * 20 + 1024, 300);
    }

    // ---- c2: long reads (20-60 kb) -------------------------------------------------------
    for _ in 0..140 {
        let pos = g.rng.range(0, 400_000);
        let l = g.rng.range(20_000, 60_000);
        if g.rng.chance(1, 3) {
            g.varied(2, pos, l)
        } else {
            g.plain(2, pos, l)
        }
        if g.rng.chance(1, 2) {
            let (p2, l2) = (pos + g.rng.range(0, 3000), g.rng.range(50, 2000));
            g.plain(2, p2, l2);
        }
    }
    for base in [16384 * 5usize, 16384 * 12 + 1024, 16384 * 18 + 1] {
        for _ in 0..30 {
            let l = g.rng.range(20_000, 60_000);
            g.plain(2, base, l);
        }
    }

    // ---- c3: CG long CIGAR reads ----------------------------------------------------------
    for i in 0..(48 / scale.min(3)) {
        let pos = 5_000 + i * 3_000 + g.rng.below(700);
        let nops = [65_536usize, 70_000, 66_000, 80_000][i % 4];
        g.cg_read(3, pos, nops, i);
    }
    for base in [16384usize * 3, 16384 * 8 + 1023] {
        for i in 0..(30 / scale.min(3)) {
            g.cg_read(3, base, 66_000 + i, i);
        }
    }
    for _ in 0..300 {
        let pos = g.rng.range(0, 280_000);
        let l = g.rng.range(30, 3000);
        g.varied(3, pos, l);
    }

    // ---- c4: placed-unmapped, zero-span, odd flags -----------------------------------------
    for k in [1usize, 4, 9, 17, 23] {
        let b = 16384 * k;
        for off in [0usize, 1, 50, 1023, 1024] {
            let n = [3usize, 24, 25, 26, 40][g.rng.below(5)];
            let l = [40usize, 150, 2000][g.rng.below(3)];
            g.mixed(4, b + off, n, l);
        }
    }
    for d in [1usize, 25] {
        let s = 300_000 + d * 5000;
        for _ in 0..d {
            g.plain(4, s, 100);
        }
        g.zero_span(4, s);
        g.unmapped(4, s);
        g.zero_span(4, s + 1);
        for _ in 0..3 {
            g.plain(4, s, 100);
        }
        for _ in 0..3 {
            g.plain(4, s + 100, 100);
        }
        for _ in 0..3 {
            g.plain(4, s + 101, 100);
        }
    }
    for i in 0..300 {
        let pos = 200_000 + i * 7;
        let n = 1 + g.rng.below(6);
        g.mixed(4, pos, n, 60);
    }
    // zero-span first reads at the start of the contig and of leaves
    g.zero_span(4, 0);
    g.unmapped(4, 0);
    g.plain(4, 0, 50);
    for k in 1..6 {
        let b = 16384 * k * 5;
        g.zero_span(4, b);
        for _ in 0..30 {
            g.plain(4, b, 80);
        }
    }

    // ---- c5: empty contig; c6: random dense contig -----------------------------------------
    let mut pos = 0usize;
    while pos < 118_000 {
        let n = if g.rng.chance(2, 100) {
            g.rng.range(20, 60)
        } else {
            1 + g.rng.below(3)
        };
        let l = g.rand_len().min(6000);
        for _ in 0..n {
            let ll = if g.rng.chance(1, 4) { g.rand_len().min(6000) } else { l };
            if g.rng.chance(1, 5) {
                g.varied(6, pos, ll.max(12))
            } else {
                g.plain(6, pos, ll)
            }
        }
        if g.rng.chance(1, 30) {
            g.zero_span(6, pos);
        }
        if g.rng.chance(1, 40) {
            g.unmapped(6, pos);
        }
        pos += 1 + g.rng.below(18);
    }

    // ---- unplaced unmapped ------------------------------------------------------------------
    for _ in 0..5 {
        g.push(-1, 0, 0x4, vec![]);
    }
    // names must be unique and stable: rename by serial
    let mut reads = g.reads;
    for (i, r) in reads.iter_mut().enumerate() {
        r.name = format!("{}{i}", if r.cg { "cg" } else { "r" });
    }
    reads.sort_by_key(|r| (if r.tid < 0 { i32::MAX } else { r.tid }, r.pos));
    reads
}

fn make_header() -> sam::Header {
    let mut hdr_map = Map::<SamHeaderRecord>::default();
    hdr_map
        .other_fields_mut()
        .insert(SORT_ORDER, COORDINATE.into());
    let mut b = sam::Header::builder().set_header(hdr_map);
    for (n, l) in CONTIGS {
        b = b.add_reference_sequence(
            n,
            Map::<ReferenceSequence>::new(std::num::NonZero::new(l).unwrap()),
        );
    }
    b.build()
}

fn write_bam(path: &Path, reads: &[Rd]) -> io::Result<()> {
    let header = make_header();
    let mut w = noodles_bam::io::Writer::new(File::create(path)?);
    w.write_header(&header)?;
    let mut buf = Vec::new();
    for (i, r) in reads.iter().enumerate() {
        r.encode(i as u32, &mut buf);
        let bgzf = w.get_mut();
        bgzf.write_all(&(buf.len() as u32).to_le_bytes())?;
        bgzf.write_all(&buf)?;
    }
    w.try_finish()?;
    Ok(())
}

// ------------------------------------------------------------------------------------------
// index variants
// ------------------------------------------------------------------------------------------

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Ix {
    HtsBai,
    HtsCsi14,
    HtsCsi12,
    NoodlesBai,
    NoodlesCsi,
}

impl Ix {
    fn tag(self) -> &'static str {
        match self {
            Ix::HtsBai => "bai",
            Ix::HtsCsi14 => "csi14",
            Ix::HtsCsi12 => "csi12",
            Ix::NoodlesBai => "nbai",
            Ix::NoodlesCsi => "ncsi",
        }
    }
    fn is_htslib(self) -> bool {
        matches!(self, Ix::HtsBai | Ix::HtsCsi14 | Ix::HtsCsi12)
    }
}

const ALL_IX: [Ix; 5] = [Ix::HtsBai, Ix::HtsCsi14, Ix::HtsCsi12, Ix::NoodlesBai, Ix::NoodlesCsi];

fn build_noodles_index(bam: &Path, csi: bool) -> io::Result<noodles_bam::Index> {
    use noodles_bam::index::{Format, Indexer};
    use noodles_csi::binning_index::index::reference_sequence::bin::Chunk;
    let mut reader = noodles_bam::io::Reader::new(File::open(bam)?);
    let hdr = reader.read_header()?;
    let mut ix = Indexer::builder()
        .set_format(if csi { Format::Csi } else { Format::Bai })
        .build()
        .map_err(io::Error::other)?;
    let mut start = reader.get_ref().virtual_position();
    let mut rec = noodles_bam::Record::default();
    while reader.read_record(&mut rec)? != 0 {
        let end = reader.get_ref().virtual_position();
        let ctx = match (
            rec.reference_sequence_id().transpose()?,
            rec.alignment_start().transpose()?,
            rec.alignment_end().transpose()?,
        ) {
            (Some(id), Some(s), Some(e)) => Some((id, s, e, !rec.flags().is_unmapped())),
            _ => None,
        };
        ix.add_record(ctx, Chunk::new(start, end))
            .map_err(io::Error::other)?;
        start = end;
    }
    Ok(ix.build(hdr.reference_sequences().len()))
}

/// Creates `dir/<name>` (a symlink to `bam`) with an index of the given kind next to it.
fn make_variant(bam: &Path, dir: &Path, name: &str, ix: Ix) -> io::Result<PathBuf> {
    fs::create_dir_all(dir)?;
    let link = dir.join(name);
    let _ = fs::remove_file(&link);
    std::os::unix::fs::symlink(fs::canonicalize(bam)?, &link)?;
    match ix {
        Ix::HtsBai => hts_bam::index::build(&link, Some(&link.with_added_extension("bai")), hts_bam::index::Type::Bai, 1),
        Ix::HtsCsi14 => hts_bam::index::build(&link, Some(&link.with_added_extension("csi")), hts_bam::index::Type::Csi(14), 1),
        Ix::HtsCsi12 => hts_bam::index::build(&link, Some(&link.with_added_extension("csi")), hts_bam::index::Type::Csi(12), 1),
        Ix::NoodlesBai | Ix::NoodlesCsi => {
            let csi = ix == Ix::NoodlesCsi;
            match build_noodles_index(bam, csi)? {
                noodles_bam::Index::Bai(i) => noodles_bam::bai::fs::write(link.with_added_extension("bai"), &i)?,
                noodles_bam::Index::Csi(i) => noodles_csi::fs::write(link.with_added_extension("csi"), &i)?,
            }
            Ok(())
        }
    }
    .map_err(|e| io::Error::other(format!("index {ix:?}: {e}")))?;
    Ok(link)
}

// ------------------------------------------------------------------------------------------
// reader construction
// ------------------------------------------------------------------------------------------

struct Pools {
    p12: Arc<rayon::ThreadPool>,
    p1: Arc<rayon::ThreadPool>,
}

impl Pools {
    fn new() -> Self {
        let mk = |n| Arc::new(rayon::ThreadPoolBuilder::new().num_threads(n).build().unwrap());
        Self { p12: mk(12), p1: mk(1) }
    }
    fn get(&self, threads: usize) -> &Arc<rayon::ThreadPool> {
        if threads == 1 { &self.p1 } else { &self.p12 }
    }
}

fn plan_cfg(i: usize) -> (PlanConfig, &'static str) {
    match i % 6 {
        0 => (PlanConfig::default(), "default"),
        1 => (PlanConfig::default().with_target_chunk_bytes(512).with_max_targets_per_task(1), "chunk512/t1"),
        2 => (PlanConfig::default().with_target_chunk_bytes(4096).with_max_targets_per_task(3), "chunk4k/t3"),
        3 => (PlanConfig::default().with_target_chunk_bytes(4 << 20), "chunk4M"),
        4 => (PlanConfig::default().with_target_chunk_bytes(64 << 10).with_max_window_bp(5000), "chunk64k/win5k"),
        _ => (PlanConfig::default().with_target_chunk_bytes(1024).with_max_targets_per_task(8), "chunk1k/t8"),
    }
}

fn build_reader(
    path: &Path,
    pools: &Pools,
    threads: usize,
    filter: RecordFilter,
    plan_i: usize,
) -> io::Result<ParallelReader> {
    let (pc, _) = plan_cfg(plan_i);
    ParallelReader::builder(path)
        .thread_pool(pools.get(threads).clone())
        .io_mode(if plan_i.is_multiple_of(2) { IoMode::Pread } else { IoMode::Mmap })
        .filter(filter)
        .plan_config(pc)
        .build()
}

// ------------------------------------------------------------------------------------------
// region / site generation
// ------------------------------------------------------------------------------------------

fn name_of(tid: usize) -> &'static str {
    CONTIGS[tid].0
}

fn reg_str(tid: usize, s0: u32, e0: u32) -> String {
    format!("{}:{}-{}", name_of(tid), s0 + 1, e0)
}

/// Random region list biased towards read starts and leaf boundaries (0-based half-open).
fn random_regions(rng: &mut Rng, reads: &[Rd], n: usize) -> Vec<(usize, u32, u32)> {
    let mut v = Vec::new();
    for _ in 0..n {
        let r = &reads[rng.below(reads.len())];
        if r.tid < 0 {
            continue;
        }
        let tid = r.tid as usize;
        let len = CONTIGS[tid].1 as u32;
        let s = (r.pos as u32).saturating_sub(rng.below(2000) as u32);
        let l = match rng.below(5) {
            0 => 1,
            1 => rng.range(1, 100),
            2 => rng.range(100, 5000),
            3 => rng.range(5000, 40000),
            _ => rng.range(20000, 80000),
        } as u32;
        let e = (s + l).min(len);
        if s < e {
            v.push((tid, s, e));
        }
    }
    // a few whole-contig-ish and empty-contig regions
    v.push((5, 0, 100_000));
    v.push((6, 0, 130_000));
    v.push((1, 0, 3));
    // shuffle
    for i in (1..v.len()).rev() {
        let j = rng.below(i + 1);
        v.swap(i, j);
    }
    v
}

/// Sites at leaf starts + {0, 1, 50, 1023, 1024} for both 16 kb and 4 kb leaves, plus random sites.
fn site_list(rng: &mut Rng, reads: &[Rd], n_random: usize) -> Vec<(usize, u32, u32)> {
    let mut v = Vec::new();
    for (tid, contig) in CONTIGS.iter().enumerate() {
        let len = contig.1 as u32;
        for leaf in [16384u32, 4096] {
            let mut m = 0;
            while m * leaf < len {
                for off in [0u32, 1, 50, 1023, 1024] {
                    let p = m * leaf + off;
                    if p < len {
                        v.push((tid, p, p + 1));
                    }
                }
                m += 1;
            }
        }
    }
    for _ in 0..n_random {
        let r = &reads[rng.below(reads.len())];
        if r.tid < 0 {
            continue;
        }
        let tid = r.tid as usize;
        let p = (r.pos as u32 + rng.below(3000) as u32).min(CONTIGS[tid].1 as u32 - 1);
        v.push((tid, p, p + 1));
    }
    for i in (1..v.len()).rev() {
        let j = rng.below(i + 1);
        v.swap(i, j);
    }
    v
}

fn to_regions(list: &[(usize, u32, u32)]) -> Vec<Region> {
    list.iter()
        .map(|&(t, s, e)| reg_str(t, s, e).parse().unwrap())
        .collect()
}

// ------------------------------------------------------------------------------------------
// synthetic suite
// ------------------------------------------------------------------------------------------

const ALL_DEPTHS: [usize; 5] = [0, 1, 25, 8000, i32::MAX as usize];

fn arg_val(name: &str) -> Option<String> {
    let a: Vec<String> = std::env::args().collect();
    a.iter().position(|x| x == name).and_then(|i| a.get(i + 1).cloned())
}

fn depths() -> Vec<usize> {
    match arg_val("--depths") {
        Some(v) => v.split(',').map(|x| x.parse().unwrap()).collect(),
        None => ALL_DEPTHS.to_vec(),
    }
}


fn cfg_for(d: usize, min_bq: u8, unlimited_as_usize_max: bool) -> PileupConfig {
    let d_ours = if d == i32::MAX as usize && unlimited_as_usize_max { usize::MAX } else { d };
    PileupConfig::default()
        .with_max_depth(d_ours)
        .with_min_base_quality(min_bq)
        .with_skip_empty(true)
}

struct Variant {
    ix: Ix,
    path: PathBuf,
}

struct Sample {
    v: u64,
    reads: Vec<Rd>,
    bam: PathBuf,
    variants: Vec<Variant>,
}

fn run_synthetic(res: &mut Results, dir: &Path, quick: bool) -> io::Result<()> {
    let scale = if quick { 4 } else { 1 };
    let pools = Pools::new();
    let t0 = Instant::now();
    let name2tid: HashMap<String, usize> = CONTIGS.iter().enumerate().map(|(i, c)| (c.0.to_string(), i)).collect();
    let lens: Vec<usize> = CONTIGS.iter().map(|c| c.1).collect();

    // ---- generate ---------------------------------------------------------------------------
    let mut samples = Vec::new();
    for v in 0..3u64 {
        let reads = build_reads(v, scale);
        let bam = dir.join(format!("s{v}.bam"));
        write_bam(&bam, &reads)?;
        let mut variants = Vec::new();
        for ix in ALL_IX {
            if let Some(only) = arg_val("--ix")
                && !only.split(',').any(|t| t == ix.tag())
            {
                continue;
            }
            match make_variant(&bam, &dir.join(format!("ix_{}", ix.tag())), &format!("s{v}.bam"), ix) {
                Ok(path) => variants.push(Variant { ix, path }),
                Err(e) => println!("  note: s{v} index variant {ix:?} skipped: {e}"),
            }
        }
        println!(
            "sample s{v}: {} reads, {:.1} MiB, {} index variants",
            reads.len(),
            fs::metadata(&bam)?.len() as f64 / 1048576.0,
            variants.len()
        );
        samples.push(Sample { v, reads, bam, variants });
    }

    // pre-filtered BAMs (independent predicate, applied to our side through RecordFilter)
    let f1 = RecordFilter::mapped_primary().min_mapq(20);
    let f1_pred = |r: &Rd| r.flag & (0x4 | 0x100 | 0x800 | 0x400 | 0x200) == 0 && r.mapq >= 20;
    let f2 = RecordFilter::all().exclude_flags(Flags::DUPLICATE | Flags::SECONDARY);
    let f2_pred = |r: &Rd| r.flag & (0x400 | 0x100) == 0;
    let mut filtered: Vec<(String, RecordFilter, PathBuf)> = Vec::new();
    {
        let s = &samples[0];
        for (name, pred) in [("f1", &f1_pred as &dyn Fn(&Rd) -> bool), ("f2", &f2_pred)] {
            let kept: Vec<Rd> = s.reads.iter().filter(|r| pred(r)).cloned().collect();
            let p = dir.join(format!("s0_{name}.bam"));
            write_bam(&p, &kept)?;
            println!("prefiltered {name}: {} of {} reads", kept.len(), s.reads.len());
            filtered.push((name.to_string(), if name == "f1" { f1 } else { f2 }, p));
        }
    }

    // ---- htslib passes (whole-contig; cached per sample x depth) ---------------------------
    let mut run_counter = 0usize;
    let mut hts_cache: HashMap<(u64, usize, u8), Rec> = HashMap::new();
    let all_cfg = RecCfg::new(Keep::All);
    for s in &samples {
        for d in depths() {
            for min_bq in [0u8, 15] {
                if min_bq > 0 && (s.v != 0 || d == 0 || d == i32::MAX as usize) {
                    continue;
                }
                let rec = hts_pass(&s.bam, &HtsSrc::Seq, d as u32, min_bq, &all_cfg)?;
                if min_bq == 0 {
                    // oracle self-check: htslib fetch(tid) over every htslib-built index == sequential
                    for var in s.variants.iter().filter(|v| v.ix.is_htslib()) {
                        let mut f = hts_pass(&var.path, &HtsSrc::FetchTid, d as u32, 0, &all_cfg)?;
                        let o = cmp_cols(&mut f, &rec, None);
                        res.add(&format!("s{} (htslib seq vs fetch(tid) {})", s.v, var.ix.tag()), "oracle self-check", d as i64, o.compared, o.bad);
                    }
                }
                println!("  htslib s{} d={} bq={}: {} columns, max depth seen {}", s.v, d, min_bq, rec.ncols, rec.max_depth_seen);
                hts_cache.insert((s.v, d, min_bq), rec);
            }
        }
    }
    println!("htslib passes done in {:.1}s", t0.elapsed().as_secs_f64());

    // ---- per-sample API matrix ---------------------------------------------------------------
    let mut rng = Rng::new(0xFEED);
    let region_lists: Vec<Vec<(usize, u32, u32)>> = samples.iter().map(|s| random_regions(&mut rng, &s.reads, 40)).collect();
    let site_lists: Vec<Vec<(usize, u32, u32)>> = samples.iter().map(|s| site_list(&mut rng, &s.reads, 1500)).collect();
    let ntid = CONTIGS.len();

    for (si, s) in samples.iter().enumerate() {
        let regs = &region_lists[si];
        let regions = to_regions(regs);
        let req_regs = Intervals::from_list(ntid, regs);
        let sites_l = &site_lists[si];
        let sites = to_regions(sites_l);
        let req_sites = Intervals::from_list(ntid, sites_l);
        // random-only sites (the tail of the list is shuffled, so take a subset)
        let sites_rand: Vec<(usize, u32, u32)> = sites_l.iter().copied().step_by(5).collect();
        let sites_rand_r = to_regions(&sites_rand);
        let req_sites_rand = Intervals::from_list(ntid, &sites_rand);
        let contig_regs: Vec<Region> = (0..ntid).map(|t| name_of(t).parse().unwrap()).collect();

        for var in &s.variants {
            for d in depths() {
                let hts = &hts_cache[&(s.v, d, 0)];
                let hts_fn = |c: &Arc<RecCfg>| hts_pass(&s.bam, &HtsSrc::Seq, d as u32, 0, c);
                let input = format!("synthetic s{} idx={}", s.v, var.ix.tag());
                let dl = d as i64;
                // thread counts: all APIs at 12 threads, a subset also at 1
                for threads in [12usize, 1] {
                    if threads == 1 && !(var.ix == Ix::HtsBai || var.ix == Ix::NoodlesCsi) {
                        continue;
                    }
                    run_counter += 1;
                    let plan_i = run_counter;
                    let reader = build_reader(&var.path, &pools, threads, RecordFilter::all(), plan_i)?;
                    let cfg = cfg_for(d, 0, threads == 12);
                    let tl = format!("{threads}T plan={}", plan_cfg(plan_i).1);
                    let api = |a: &str| format!("{a} [{threads}T]");

                    check(res, &input, &api("windows_fold whole-file"), dl, &tl, Mode::Cols,
                        &|rc| ours_windows_fold(&reader, None, cfg, rc), &hts_fn, hts, None);
                    if threads == 12 {
                        check(res, &input, &api("windows (non-fold) whole-file"), dl, &tl, Mode::Cols,
                            &|rc| ours_windows(&reader, None, cfg, rc), &hts_fn, hts, None);
                        check(res, &input, &api("windows_fold contig list"), dl, &tl, Mode::Cols,
                            &|rc| ours_windows_fold(&reader, Some(&contig_regs[..5]), cfg, rc), &hts_fn, hts,
                            Some(&Intervals::from_list(ntid, &(0..5).map(|t| (t, 0, CONTIGS[t].1 as u32)).collect::<Vec<_>>())));
                    }
                    check(res, &input, &api("windows_fold random regions"), dl, &tl, Mode::Cols,
                        &|rc| ours_windows_fold(&reader, Some(&regions), cfg, rc), &hts_fn, hts, Some(&req_regs));
                    check(res, &input, &api("pileup_regions random regions"), dl, &tl, Mode::Cols,
                        &|rc| ours_pileup_regions(&reader, &regions, cfg, rc), &hts_fn, hts, Some(&req_regs));
                    check(res, &input, &api("pileup() one region"), dl, &tl, Mode::Cols,
                        &|rc| ours_pileup_one(&reader, &regions[0], cfg, rc), &hts_fn, hts,
                        Some(&Intervals::from_list(ntid, &regs[..1])));
                    check(res, &input, &api("sites_fold leaf grid+random"), dl, &tl, Mode::Cols,
                        &|rc| ours_sites_fold(&reader, &sites, cfg, rc), &hts_fn, hts, Some(&req_sites));
                    check(res, &input, &api("sites (non-fold) random"), dl, &tl, Mode::Cols,
                        &|rc| ours_sites(&reader, &sites_rand_r, cfg, rc), &hts_fn, hts, Some(&req_sites_rand));
                }
            }
        }
    }
    println!("single-BAM matrix done in {:.1}s", t0.elapsed().as_secs_f64());

    // ---- min_base_quality = 15 (ours drops low-quality aligned entries; htslib side filters) -----
    {
        let s = &samples[0];
        let regs = &region_lists[0];
        let sites_l = &site_lists[0];
        let sites = to_regions(sites_l);
        let req_sites = Intervals::from_list(ntid, sites_l);
        for var in s.variants.iter().filter(|v| matches!(v.ix, Ix::HtsBai | Ix::HtsCsi14)) {
            for d in depths().into_iter().filter(|d| *d == 25 || *d == 8000 || *d == 1) {
                let hts = &hts_cache[&(s.v, d, 15)];
                let hts_fn = |c: &Arc<RecCfg>| hts_pass(&s.bam, &HtsSrc::Seq, d as u32, 15, c);
                run_counter += 1;
                let reader = build_reader(&var.path, &pools, 12, RecordFilter::all(), run_counter)?;
                let cfg = cfg_for(d, 15, true);
                let input = format!("synthetic s0 idx={} min_bq=15", var.ix.tag());
                let regions = to_regions(regs);
                let _ = &regions;
                check(res, &input, "windows_fold whole-file [12T]", d as i64, "", Mode::Cols,
                    &|rc| ours_windows_fold(&reader, None, cfg, rc), &hts_fn, hts, None);
                check(res, &input, "sites_fold leaf grid+random [12T]", d as i64, "", Mode::Cols,
                    &|rc| ours_sites_fold(&reader, &sites, cfg, rc), &hts_fn, hts, Some(&req_sites));
            }
        }
    }

    // ---- RecordFilter vs htslib on the pre-filtered BAM ------------------------------------------
    {
        let s = &samples[0];
        let sites_l = &site_lists[0];
        let sites = to_regions(sites_l);
        let req_sites = Intervals::from_list(ntid, sites_l);
        let regions = to_regions(&region_lists[0]);
        let req_regs = Intervals::from_list(ntid, &region_lists[0]);
        for (fname, filt, fpath) in &filtered {
            for d in depths() {
                let hts = hts_pass(fpath, &HtsSrc::Seq, d as u32, 0, &all_cfg)?;
                let hts_fn = |c: &Arc<RecCfg>| hts_pass(fpath, &HtsSrc::Seq, d as u32, 0, c);
                for var in s.variants.iter().filter(|v| matches!(v.ix, Ix::HtsBai | Ix::HtsCsi14 | Ix::NoodlesBai)) {
                    run_counter += 1;
                    let reader = build_reader(&var.path, &pools, 12, *filt, run_counter)?;
                    let cfg = cfg_for(d, 0, true);
                    let input = format!("synthetic s0 filter={fname} idx={}", var.ix.tag());
                    check(res, &input, "windows_fold whole-file [12T]", d as i64, "", Mode::Cols,
                        &|rc| ours_windows_fold(&reader, None, cfg, rc), &hts_fn, &hts, None);
                    check(res, &input, "windows_fold random regions [12T]", d as i64, "", Mode::Cols,
                        &|rc| ours_windows_fold(&reader, Some(&regions), cfg, rc), &hts_fn, &hts, Some(&req_regs));
                    check(res, &input, "sites_fold leaf grid+random [12T]", d as i64, "", Mode::Cols,
                        &|rc| ours_sites_fold(&reader, &sites, cfg, rc), &hts_fn, &hts, Some(&req_sites));
                }
            }
        }
    }

    // ---- MultiBamReader: 3 different BAMs, each compared with its own htslib run -------------------
    {
        let combos: [[Ix; 3]; 3] = [
            [Ix::HtsBai, Ix::HtsCsi14, Ix::HtsCsi12],
            [Ix::HtsCsi12, Ix::HtsBai, Ix::NoodlesBai],
            [Ix::NoodlesBai, Ix::HtsCsi14, Ix::HtsBai],
        ];
        let mut rng = Rng::new(0xBEEF);
        let regs = random_regions(&mut rng, &samples[1].reads, 30);
        let regions = to_regions(&regs);
        let req_regs = Intervals::from_list(ntid, &regs);
        let sl = site_list(&mut rng, &samples[2].reads, 800);
        let sites = to_regions(&sl);
        let req_sites = Intervals::from_list(ntid, &sl);
        for (ci, combo) in combos.iter().enumerate() {
            for ns in [2usize, 3] {
                for d in depths() {
                    for (threads, fold) in [(12usize, false), (1, true)] {
                        run_counter += 1;
                        let mut readers = Vec::new();
                        let mut skip = false;
                        for b in 0..ns {
                            let ix = combo[b];
                            let Some(var) = samples[b].variants.iter().find(|v| v.ix == ix) else {
                                skip = true;
                                break;
                            };
                            readers.push(build_reader(&var.path, &pools, threads, RecordFilter::all(), run_counter + b)?);
                        }
                        if skip {
                            continue;
                        }
                        let multi = MultiBamReader::new(readers)?;
                        let cfg = cfg_for(d, 0, threads == 12);
                        let input = format!("synthetic multi x{ns} {}", combo[..ns].iter().map(|i| i.tag()).collect::<Vec<_>>().join("+"));
                        let _ = ci;
                        for (api, is_sites) in [("multi par_pileup_windows", false), ("multi par_pileup_sites", true)] {
                            let api_n = format!("{api}{} [{threads}T]", if fold { "_fold" } else { "" });
                            // run once, compare sample by sample (each with its own htslib run)
                            let rc = RecCfg::new(Keep::All);
                            let got = if is_sites {
                                multi_sites(&multi, ns, &sites, cfg, &rc, fold, &name2tid)
                            } else {
                                multi_windows(&multi, ns, Some(&regions), cfg, &rc, fold, &name2tid)
                            };
                            let mut got = match got {
                                Ok(g) => g,
                                Err(e) => {
                                    println!("  ERROR [{input}] [{api_n}] d={d}: {e}");
                                    res.add(&input, &api_n, d as i64, 0, 1);
                                    continue;
                                }
                            };
                            let req = if is_sites { &req_sites } else { &req_regs };
                            for b in 0..ns {
                                let hts = &hts_cache[&(b as u64, d, 0)];
                                let o = cmp_cols(&mut got[b], hts, Some(req));
                                res.add(&input, &api_n, d as i64, o.compared, o.bad);
                                if o.bad > 0 {
                                    println!("  MISMATCH [{input}] [{api_n}] d={d} sample {b}: {} bad of {};{}", o.bad, o.compared, o.note);
                                    let keys: HashSet<u64> = o.first.iter().map(|f| f.0).collect();
                                    let wcfg = RecCfg::watch(keys, HashSet::new());
                                    let ours2 = if is_sites {
                                        multi_sites(&multi, ns, &sites, cfg, &wcfg, fold, &name2tid)
                                    } else {
                                        multi_windows(&multi, ns, Some(&regions), cfg, &wcfg, fold, &name2tid)
                                    };
                                    if let (Ok(mut ours2), Ok(h2)) = (ours2, hts_pass(&samples[b].bam, &HtsSrc::Seq, d as u32, 0, &wcfg))
                                        && let Some(&(k, why)) = o.first.first()
                                    {
                                        explain(k, why, &ours2.remove(b), &h2);
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    println!("multi-BAM done in {:.1}s", t0.elapsed().as_secs_f64());

    // ---- par_depth vs htslib-derived aligned depth -----------------------------------------------------
    {
        for s in &samples {
            let hd = hts_depth(&s.bam, &lens)?;
            for var in s.variants.iter().filter(|v| matches!(v.ix, Ix::HtsBai | Ix::HtsCsi12 | Ix::NoodlesBai)) {
                for threads in [12usize, 1] {
                    run_counter += 1;
                    // par_depth honours the reader's RecordFilter (placed-unmapped reads are counted unless
                    // UNMAPPED is excluded); htslib's pileup always skips them: compare like for like.
                    let reader = build_reader(&var.path, &pools, threads, RecordFilter::all().exclude_flags(Flags::UNMAPPED), run_counter)?;
                    let input = format!("synthetic s{} idx={}", s.v, var.ix.tag());
                    let (mut cols, mut bad) = (0u64, 0u64);
                    let mut first = None;
                    for (t, c) in CONTIGS.iter().enumerate() {
                        let region: Region = c.0.parse().unwrap();
                        match reader.par_depth(&region) {
                            Ok(v) => {
                                cols += hd[t].len() as u64;
                                if v.len() != hd[t].len() {
                                    bad += 1;
                                    first.get_or_insert(format!("{}: length {} vs {}", c.0, v.len(), hd[t].len()));
                                    continue;
                                }
                                for (i, (&a, &b)) in v.iter().zip(&hd[t]).enumerate() {
                                    if a != b {
                                        bad += 1;
                                        first.get_or_insert(format!("{} pos0 {i}: par_depth {a} vs htslib {b}", c.0));
                                    }
                                }
                            }
                            Err(e) => {
                                bad += 1;
                                first.get_or_insert(format!("{}: error {e}", c.0));
                            }
                        }
                    }
                    res.add(&input, &format!("par_depth [{threads}T]"), -1, cols, bad);
                    if bad > 0 {
                        println!("  MISMATCH [{input}] par_depth [{threads}T]: {bad} bad of {cols}: {}", first.unwrap_or_default());
                    }
                }
            }
        }
    }
    println!("synthetic suite done in {:.1}s", t0.elapsed().as_secs_f64());
    Ok(())
}


/// htslib region fetch over a noodles-built index vs the htslib-built BAI: windows where the
/// noodles-built index (htslib reading it!) misses reads that overlap the window.
fn run_index_probe(res: &mut Results, dir: &Path) -> io::Result<()> {
    let reads = build_reads(0, 4);
    let bam = dir.join("probe.bam");
    write_bam(&bam, &reads)?;
    let mut rng = Rng::new(77);
    let wins: Vec<(u32, i64, i64)> = (0..400)
        .map(|_| {
            let r = &reads[rng.below(reads.len())];
            let t = r.tid.max(0) as u32;
            let a = (r.pos as i64 + rng.below(30000) as i64).min(CONTIGS[t as usize].1 as i64 - 2);
            (t, a, a + 1 + rng.below(3000) as i64)
        })
        .collect();
    type NamedReads = Vec<Vec<(Vec<u8>, i64)>>;
    let names = |path: &Path| -> io::Result<NamedReads> {
        let mut r = hts_bam::IndexedReader::from_path(path).map_err(io::Error::other)?;
        let mut out = Vec::new();
        for &(t, a, b) in &wins {
            r.fetch((t, a, b)).map_err(io::Error::other)?;
            let mut v: Vec<(Vec<u8>, i64)> = Vec::new();
            for rec in r.records() {
                let rec = rec.map_err(io::Error::other)?;
                v.push((rec.qname().to_vec(), rec.pos()));
            }
            v.sort();
            out.push(v);
        }
        Ok(out)
    };
    let base = make_variant(&bam, &dir.join("probe_bai"), "probe.bam", Ix::HtsBai)?;
    let want = names(&base)?;
    for ix in [Ix::HtsCsi14, Ix::HtsCsi12, Ix::NoodlesBai, Ix::NoodlesCsi] {
        let p = make_variant(&bam, &dir.join(format!("probe_{}", ix.tag())), "probe.bam", ix)?;
        let got = names(&p)?;
        let bad = want.iter().zip(&got).filter(|(a, b)| a != b).count() as u64;
        let lost: usize = want.iter().zip(&got).map(|(a, b)| a.len().saturating_sub(b.len())).sum();
        println!("  index probe {}: {bad} of {} windows differ from htslib BAI (reads lost: {lost})", ix.tag(), wins.len());
        res.add(&format!("htslib region fetch idx={} vs bai", ix.tag()), "index probe (windows)", -1, wins.len() as u64, bad);
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------
// real file
// ------------------------------------------------------------------------------------------

/// The real BAM for the `real` suites, from `--bam`.
static REAL_BAM: std::sync::OnceLock<PathBuf> = std::sync::OnceLock::new();

fn real_bam() -> io::Result<PathBuf> {
    REAL_BAM.get().cloned().ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "--bam <indexed BAM> is required for the real suites"))
}

fn run_real(res: &mut Results, quick: bool) -> io::Result<()> {
    let path = real_bam()?;
    let pools = Pools::new();
    let t0 = Instant::now();
    let probe = build_reader(&path, &pools, 12, RecordFilter::all(), 0)?;
    let refs: Vec<(String, usize)> = probe
        .header()
        .reference_sequences()
        .iter()
        .map(|(n, m)| (n.to_string(), m.length().get()))
        .collect();
    println!("real file contigs: {}", refs.len());
    for (n, l) in refs.iter().take(8) {
        println!("  {n} len {l}");
    }
    let name2tid: HashMap<String, usize> = refs.iter().enumerate().map(|(i, c)| (c.0.clone(), i)).collect();
    let _ = name2tid;
    let ntid = refs.len();

    // Which contigs have reads: probe through the index via a depth-free hts pass later; sample
    // regions/sites uniformly over the covered span of the largest contigs using htslib's own
    // sequential pass is expensive, so use the first pass' columns (below) to choose.
    // Step 1: htslib pass at d=25 collecting nothing but buckets, to learn covered buckets.
    let none_cfg = RecCfg::new(Keep::None);
    let t = Instant::now();
    let probe_rec = hts_pass(&path, &HtsSrc::Seq, 25, 0, &none_cfg)?;
    println!("htslib d=25 probe pass: {} columns in {:.1}s", probe_rec.ncols, t.elapsed().as_secs_f64());
    let mut covered: Vec<(usize, u32)> = Vec::new(); // (tid, bucket) with columns
    for (t, bs) in probe_rec.buckets.iter().enumerate() {
        for (i, b) in bs.iter().enumerate() {
            if b.n > 0 {
                covered.push((t, i as u32));
            }
        }
    }
    println!("covered 64 kb buckets: {}", covered.len());
    let mut rng = Rng::new(0xC0FFEE);
    let nreg = if quick { 12 } else { 40 };
    let mut regs: Vec<(usize, u32, u32)> = Vec::new();
    for _ in 0..nreg {
        let (t, b) = covered[rng.below(covered.len())];
        let s = (b << BUCKET_SHIFT) + rng.below(1 << BUCKET_SHIFT) as u32;
        let l = [1usize, 50, 1000, 20_000, 120_000][rng.below(5)] as u32;
        regs.push((t, s, (s + l).min(refs[t].1 as u32)));
    }
    let mut sites_l: Vec<(usize, u32, u32)> = Vec::new();
    for _ in 0..(if quick { 3000 } else { 20_000 }) {
        let (t, b) = covered[rng.below(covered.len())];
        let p = ((b << BUCKET_SHIFT) + rng.below(1 << BUCKET_SHIFT) as u32).min(refs[t].1 as u32 - 1);
        sites_l.push((t, p, p + 1));
    }
    for _ in 0..(if quick { 30 } else { 200 }) {
        let (t, b) = covered[rng.below(covered.len())];
        let leaf = (b << BUCKET_SHIFT) + (rng.below(4) as u32) * 16384;
        for off in [0u32, 1, 50, 1023, 1024] {
            let p = leaf + off;
            if (p as usize) < refs[t].1 {
                sites_l.push((t, p, p + 1));
            }
        }
    }
    let reg_str2 = |&(t, s, e): &(usize, u32, u32)| -> Region { format!("{}:{}-{}", refs[t].0, s + 1, e).parse().unwrap() };
    let regions: Vec<Region> = regs.iter().map(reg_str2).collect();
    let sites: Vec<Region> = sites_l.iter().map(reg_str2).collect();
    let req_regs = Intervals::from_list(ntid, &regs);
    let req_sites = Intervals::from_list(ntid, &sites_l);
    let mut union: Vec<(usize, u32, u32)> = regs.clone();
    union.extend(sites_l.iter().copied());
    let wanted = Intervals::from_list(ntid, &union);
    println!("regions: {} ({} bp), sites: {}", regs.len(), req_regs.total(), sites_l.len());
    let first_contig: Region = refs.iter().find(|_| true).map(|c| c.0.parse().unwrap()).unwrap();
    let _ = first_contig;

    for d in [25usize, 8000] {
        let wcfg = Arc::new(RecCfg { keep: Keep::Wanted(wanted.clone()), watch_keys: HashSet::new(), watch_buckets: HashSet::new() });
        let t = Instant::now();
        let hts = hts_pass(&path, &HtsSrc::Seq, d as u32, 0, &wcfg)?;
        println!("htslib d={d}: {} columns, max depth {} in {:.1}s", hts.ncols, hts.max_depth_seen, t.elapsed().as_secs_f64());
        let hts_fn = |c: &Arc<RecCfg>| hts_pass(&path, &HtsSrc::Seq, d as u32, 0, c);
        let input = "real chr20_slice.bam";
        for (threads, plan_i) in [(12usize, 0usize), (12, 3)] {
            if plan_i == 3 && d != 25 {
                continue;
            }
            let reader = build_reader(&path, &pools, threads, RecordFilter::all(), plan_i)?;
            let cfg = cfg_for(d, 0, true);
            let tl = format!("{threads}T plan={}", plan_cfg(plan_i).1);
            let t = Instant::now();
            check(res, input, &format!("windows_fold all contigs [{threads}T]"), d as i64, &tl, Mode::Buckets,
                &|rc| ours_windows_fold(&reader, None, cfg, rc), &hts_fn, &hts, None);
            println!("  windows_fold whole-file d={d} {tl}: {:.1}s", t.elapsed().as_secs_f64());
            check(res, input, &format!("windows_fold random regions [{threads}T]"), d as i64, &tl, Mode::Cols,
                &|rc| ours_windows_fold(&reader, Some(&regions), cfg, rc), &hts_fn, &hts, Some(&req_regs));
            check(res, input, &format!("pileup_regions random regions [{threads}T]"), d as i64, &tl, Mode::Cols,
                &|rc| ours_pileup_regions(&reader, &regions, cfg, rc), &hts_fn, &hts, Some(&req_regs));
            check(res, input, &format!("sites_fold random+leaf grid [{threads}T]"), d as i64, &tl, Mode::Cols,
                &|rc| ours_sites_fold(&reader, &sites, cfg, rc), &hts_fn, &hts, Some(&req_sites));
        }
        // 1 thread, regions and sites only
        let reader1 = build_reader(&path, &pools, 1, RecordFilter::all(), 1)?;
        let cfg1 = cfg_for(d, 0, false);
        check(res, input, "windows_fold random regions [1T]", d as i64, "", Mode::Cols,
            &|rc| ours_windows_fold(&reader1, Some(&regions), cfg1, rc), &hts_fn, &hts, Some(&req_regs));
        check(res, input, "sites_fold random+leaf grid [1T]", d as i64, "", Mode::Cols,
            &|rc| ours_sites_fold(&reader1, &sites, cfg1, rc), &hts_fn, &hts, Some(&req_sites));
        // multi-BAM: the same file twice (two readers with different plan configs) -> 2 samples
        {
            let r1 = build_reader(&path, &pools, 12, RecordFilter::all(), 2)?;
            let r2 = build_reader(&path, &pools, 12, RecordFilter::all(), 3)?;
            let multi = MultiBamReader::new(vec![r1, r2])?;
            let cfg = cfg_for(d, 0, true);
            let n2t: HashMap<String, usize> = refs.iter().enumerate().map(|(i, c)| (c.0.clone(), i)).collect();
            for (api, is_sites) in [("multi par_pileup_windows", false), ("multi par_pileup_sites", true)] {
                let rc = RecCfg::new(Keep::All);
                let got = if is_sites {
                    multi_sites(&multi, 2, &sites, cfg, &rc, false, &n2t)
                } else {
                    multi_windows(&multi, 2, Some(&regions), cfg, &rc, false, &n2t)
                };
                let req = if is_sites { &req_sites } else { &req_regs };
                match got {
                    Ok(mut g) => {
                        for (b, gb) in g.iter_mut().enumerate().take(2) {
                            let o = cmp_cols(gb, &hts, Some(req));
                            res.add("real chr20_slice.bam x2 (multi)", &format!("{api} [12T]"), d as i64, o.compared, o.bad);
                            if o.bad > 0 {
                                println!("  MISMATCH multi real {api} d={d} sample {b}: {} bad of {}: first {:?}", o.bad, o.compared, o.first);
                            }
                        }
                    }
                    Err(e) => {
                        println!("  ERROR multi real {api} d={d}: {e}");
                        res.add("real chr20_slice.bam x2 (multi)", api, d as i64, 0, 1);
                    }
                }
            }
        }
        println!("real d={d} done at {:.1}s", t0.elapsed().as_secs_f64());
    }
    Ok(())
}

// ------------------------------------------------------------------------------------------
// FETCH mode: htslib `fetch(region)` + `pileup()` once per merged region
// ------------------------------------------------------------------------------------------

type Unit = (usize, u32, u32); // (tid, start0, end0), 0-based half-open

/// Overlapping and identical regions are merged into their union; touching regions stay separate.
fn merge_units(list: &[Unit]) -> Vec<Unit> {
    let mut v: Vec<Unit> = list.iter().copied().filter(|u| u.1 < u.2).collect();
    v.sort_unstable();
    let mut out: Vec<Unit> = Vec::new();
    for u in v {
        if let Some(l) = out.last_mut()
            && l.0 == u.0
            && u.1 < l.2
        {
            l.2 = l.2.max(u.2);
            continue;
        }
        out.push(u);
    }
    out
}

/// Expected columns: per merged unit a fresh `fetch` + `pileup()`, columns kept inside the unit only.
fn hts_fetch_pass(
    path: &Path,
    units: &[Unit],
    max_depth: u32,
    min_bq: u8,
    cfg: &Arc<RecCfg>,
) -> io::Result<Rec> {
    let mut rec = Rec::new(cfg);
    let mut r = hts_bam::IndexedReader::from_path(path).map_err(io::Error::other)?;
    for &(tid, s, e) in units {
        r.fetch((tid as u32, u64::from(s), u64::from(e))).map_err(io::Error::other)?;
        hts_walk_range(&mut r, max_depth, min_bq, &mut rec, Some((s, e)))?;
    }
    Ok(rec)
}

/// One region set as the user passes it (not merged).
struct FSet {
    name: &'static str,
    sites: bool,
    whole: bool,
    units: Vec<Unit>,
}

struct SetCounts {
    windows: usize,
    pairs: usize,
    dense_runs: usize,
    dense_len: usize,
}

const WIN_SIZES: [usize; 10] = [1, 1, 2, 10, 100, 1000, 5000, 20_000, 50_000, 3];

fn shuffle<T>(rng: &mut Rng, v: &mut [T]) {
    for i in (1..v.len()).rev() {
        let j = rng.below(i + 1);
        v.swap(i, j);
    }
}

/// Region sets over contigs of lengths `lens`; `anchor` picks `(tid, pos0)` (biased to where reads are).
fn make_sets(
    rng: &mut Rng,
    lens: &[usize],
    anchor: &mut dyn FnMut(&mut Rng) -> (usize, u32),
    n: &SetCounts,
    sparse_sites: Vec<Unit>,
) -> Vec<FSet> {
    let len = |t: usize| lens[t] as u32;
    let mut random = Vec::new();
    for _ in 0..n.windows {
        let (t, s) = anchor(rng);
        let l = WIN_SIZES[rng.below(WIN_SIZES.len())] as u32;
        random.push((t, s, (s + l).min(len(t))));
    }
    let mut touching = Vec::new();
    for _ in 0..n.pairs {
        let (t, s) = anchor(rng);
        let l1 = WIN_SIZES[rng.below(WIN_SIZES.len())] as u32;
        let l2 = WIN_SIZES[rng.below(WIN_SIZES.len())] as u32;
        let m = (s + l1).min(len(t) - 1);
        let m2 = (m + l2).min(len(t));
        if s < m && m < m2 {
            touching.push((t, s, m));
            touching.push((t, m, m2));
        }
    }
    shuffle(rng, &mut touching);
    let mut overlapping = Vec::new();
    for k in 0..n.pairs {
        let (t, s) = anchor(rng);
        let l1 = (WIN_SIZES[rng.below(WIN_SIZES.len())] as u32).max(2);
        let l2 = WIN_SIZES[rng.below(WIN_SIZES.len())] as u32;
        let e1 = (s + l1).min(len(t));
        if e1 <= s {
            continue;
        }
        let s2 = s + rng.below((e1 - s) as usize) as u32; // starts inside the first region
        overlapping.push((t, s, e1));
        overlapping.push((t, s2, (s2 + l2).min(len(t)).max(s2 + 1).min(len(t))));
        if k % 5 == 0 {
            overlapping.push((t, s, e1)); // identical copy
        }
    }
    shuffle(rng, &mut overlapping);
    let whole: Vec<Unit> = (0..lens.len()).filter(|&t| lens[t] > 0).map(|t| (t, 0, len(t))).collect();
    let mut dense = Vec::new();
    for _ in 0..n.dense_runs {
        let (t, s) = anchor(rng);
        for p in s..(s + n.dense_len as u32).min(len(t)) {
            dense.push((t, p, p + 1));
            if p % 7 == 0 {
                dense.push((t, p, p + 1));
            }
        }
    }
    shuffle(rng, &mut dense);
    vec![
        FSet { name: "random windows", sites: false, whole: false, units: random },
        FSet { name: "touching pairs", sites: false, whole: false, units: touching },
        FSet { name: "overlapping pairs", sites: false, whole: false, units: overlapping },
        FSet { name: "sparse 1bp sites", sites: true, whole: false, units: sparse_sites },
        FSet { name: "dense 1bp sites", sites: true, whole: false, units: dense },
        FSet { name: "whole contigs", sites: false, whole: true, units: whole },
    ]
}

/// All APIs of the crate on one region set, against the expected `hts` columns (`hts_fn` reruns the
/// expectation with a watching recorder for the drill-down).
#[allow(clippy::too_many_arguments)]
fn fetch_apis(
    res: &mut Results,
    input: &str,
    reader: &ParallelReader,
    threads: usize,
    d: usize,
    cfg: PileupConfig,
    tl: &str,
    fs: &FSet,
    regions: &[Region],
    hts: &Rec,
    hts_fn: RunFn<'_>,
    cols_mode: bool,
) {
    let api = |a: &str| format!("{a} [{}] [{threads}T]", fs.name);
    let dl = d as i64;
    let mode = || if cols_mode { Mode::Cols } else { Mode::Buckets };
    if fs.sites {
        check(res, input, &api("sites_fold"), dl, tl, mode(), &|rc| ours_sites_fold(reader, regions, cfg, rc), hts_fn, hts, None);
        if threads == 12 {
            check(res, input, &api("sites (non-fold)"), dl, tl, mode(), &|rc| ours_sites(reader, regions, cfg, rc), hts_fn, hts, None);
        }
        check(res, input, &api("pileup_regions"), dl, tl, mode(), &|rc| ours_pileup_regions(reader, regions, cfg, rc), hts_fn, hts, None);
        check(res, input, &api("windows_fold"), dl, tl, mode(), &|rc| ours_windows_fold(reader, Some(regions), cfg, rc), hts_fn, hts, None);
    } else {
        check(res, input, &api("windows_fold"), dl, tl, mode(), &|rc| ours_windows_fold(reader, Some(regions), cfg, rc), hts_fn, hts, None);
        if threads == 12 {
            check(res, input, &api("windows (non-fold)"), dl, tl, mode(), &|rc| ours_windows(reader, Some(regions), cfg, rc), hts_fn, hts, None);
        }
        check(res, input, &api("pileup_regions"), dl, tl, mode(), &|rc| ours_pileup_regions(reader, regions, cfg, rc), hts_fn, hts, None);
        if fs.whole && threads == 12 {
            check(res, input, &api("windows_fold (regions=None)"), dl, tl, mode(), &|rc| ours_windows_fold(reader, None, cfg, rc), hts_fn, hts, None);
        }
    }
}

fn to_regions_with(list: &[Unit], name: impl Fn(usize) -> String) -> Vec<Region> {
    list.iter()
        .map(|&(t, s, e)| format!("{}:{}-{}", name(t), s + 1, e).parse().unwrap())
        .collect()
}

fn run_synthetic_fetch(res: &mut Results, dir: &Path, quick: bool) -> io::Result<()> {
    let scale = if quick { 4 } else { 1 };
    let pools = Pools::new();
    let t0 = Instant::now();
    let name2tid: HashMap<String, usize> = CONTIGS.iter().enumerate().map(|(i, c)| (c.0.to_string(), i)).collect();
    let lens: Vec<usize> = CONTIGS.iter().map(|c| c.1).collect();
    let cname = |t: usize| name_of(t).to_string();

    // ---- generate (same samples as the whole-contig mode) ------------------------------------
    struct FSample {
        v: u64,
        reads: Vec<Rd>,
        oracle: PathBuf, // htslib-built BAI next to a symlink of the BAM
        variants: Vec<Variant>,
    }
    let mut samples = Vec::new();
    for v in 0..3u64 {
        let reads = build_reads(v, scale);
        let bam = dir.join(format!("s{v}.bam"));
        write_bam(&bam, &reads)?;
        let oracle = make_variant(&bam, &dir.join("ix_oracle"), &format!("s{v}.bam"), Ix::HtsBai)?;
        let mut variants = Vec::new();
        for ix in ALL_IX {
            if let Some(only) = arg_val("--ix")
                && !only.split(',').any(|t| t == ix.tag())
            {
                continue;
            }
            match make_variant(&bam, &dir.join(format!("ix_{}", ix.tag())), &format!("s{v}.bam"), ix) {
                Ok(path) => variants.push(Variant { ix, path }),
                Err(e) => println!("  note: s{v} index variant {ix:?} skipped: {e}"),
            }
        }
        println!("sample s{v}: {} reads, {} index variants", reads.len(), variants.len());
        samples.push(FSample { v, reads, oracle, variants });
    }

    // pre-filtered BAMs (independent predicate, applied to our side through RecordFilter)
    let f1 = RecordFilter::mapped_primary().min_mapq(20);
    let f1_pred = |r: &Rd| r.flag & (0x4 | 0x100 | 0x800 | 0x400 | 0x200) == 0 && r.mapq >= 20;
    let f2 = RecordFilter::all().exclude_flags(Flags::DUPLICATE | Flags::SECONDARY);
    let f2_pred = |r: &Rd| r.flag & (0x400 | 0x100) == 0;
    let mut filtered: Vec<(String, RecordFilter, PathBuf)> = Vec::new();
    for (name, pred) in [("f1", &f1_pred as &dyn Fn(&Rd) -> bool), ("f2", &f2_pred)] {
        let kept: Vec<Rd> = samples[0].reads.iter().filter(|r| pred(r)).cloned().collect();
        let p = dir.join(format!("s0_{name}.bam"));
        write_bam(&p, &kept)?;
        let oracle = make_variant(&p, &dir.join(format!("ix_oracle_{name}")), &format!("s0_{name}.bam"), Ix::HtsBai)?;
        filtered.push((name.to_string(), if name == "f1" { f1 } else { f2 }, oracle));
    }

    // ---- region sets per sample ----------------------------------------------------------------
    let mut rng = Rng::new(0xFEED);
    let counts = SetCounts {
        windows: if quick { 25 } else { 40 },
        pairs: if quick { 12 } else { 25 },
        dense_runs: if quick { 4 } else { 6 },
        dense_len: if quick { 40 } else { 80 },
    };
    let mut sets: Vec<Vec<FSet>> = Vec::new();
    for s in &samples {
        let mut sparse: Vec<Unit> = site_list(&mut rng, &s.reads, 1500).into_iter().step_by(if quick { 12 } else { 6 }).collect();
        sparse.truncate(if quick { 300 } else { 900 });
        let reads = &s.reads;
        let mut anchor = |r: &mut Rng| -> (usize, u32) {
            loop {
                let rd = &reads[r.below(reads.len())];
                if rd.tid >= 0 {
                    let t = rd.tid as usize;
                    let p = (rd.pos as u32 + r.below(3000) as u32).saturating_sub(r.below(1500) as u32);
                    return (t, p.min(CONTIGS[t].1 as u32 - 1));
                }
            }
        };
        sets.push(make_sets(&mut rng, &lens, &mut anchor, &counts, sparse));
    }
    for (si, st) in sets.iter().enumerate() {
        let d: Vec<String> = st.iter().map(|f| format!("{}={}->{}", f.name, f.units.len(), merge_units(&f.units).len())).collect();
        println!("s{si} region sets (given->merged fetches): {}", d.join(", "));
    }

    // ---- single-BAM matrix --------------------------------------------------------------------
    let mut run_counter = 0usize;
    let all_cfg = RecCfg::new(Keep::All);
    for (si, s) in samples.iter().enumerate() {
        let regions: Vec<Vec<Region>> = sets[si].iter().map(|f| to_regions_with(&f.units, cname)).collect();
        for d in depths() {
            let hts: Vec<Rec> = sets[si]
                .iter()
                .map(|f| hts_fetch_pass(&s.oracle, &merge_units(&f.units), d as u32, 0, &all_cfg))
                .collect::<io::Result<_>>()?;
            println!("  htslib fetch s{} d={d}: {}", s.v, sets[si].iter().zip(&hts).map(|(f, h)| format!("{}:{}", f.name, h.ncols)).collect::<Vec<_>>().join(" "));
            for var in &s.variants {
                for threads in [12usize, 1] {
                    if threads == 1 && !(var.ix == Ix::HtsBai || var.ix == Ix::NoodlesCsi) {
                        continue;
                    }
                    run_counter += 1;
                    let reader = build_reader(&var.path, &pools, threads, RecordFilter::all(), run_counter)?;
                    let cfg = cfg_for(d, 0, threads == 12);
                    let tl = format!("{threads}T plan={}", plan_cfg(run_counter).1);
                    let input = format!("synthetic s{} idx={}", s.v, var.ix.tag());
                    for (fi, f) in sets[si].iter().enumerate() {
                        // whole contigs (millions of columns per run, unaffected by the cap rule): two index kinds, 12T only
                        if f.whole && !(threads == 12 && matches!(var.ix, Ix::HtsBai | Ix::NoodlesCsi)) {
                            continue;
                        }
                        let units = merge_units(&f.units);
                        let hts_fn = |c: &Arc<RecCfg>| hts_fetch_pass(&s.oracle, &units, d as u32, 0, c);
                        fetch_apis(res, &input, &reader, threads, d, cfg, &tl, f, &regions[fi], &hts[fi], &hts_fn, true);
                    }
                }
            }
        }
    }
    println!("single-BAM matrix done in {:.1}s", t0.elapsed().as_secs_f64());

    // ---- min_base_quality = 15 ------------------------------------------------------------------
    {
        let s = &samples[0];
        for var in s.variants.iter().filter(|v| matches!(v.ix, Ix::HtsBai | Ix::HtsCsi14)) {
            for d in depths().into_iter().filter(|d| *d == 25 || *d == 8000 || *d == 1) {
                run_counter += 1;
                let reader = build_reader(&var.path, &pools, 12, RecordFilter::all(), run_counter)?;
                let cfg = cfg_for(d, 15, true);
                let input = format!("synthetic s0 idx={} min_bq=15", var.ix.tag());
                for f in sets[0].iter().filter(|f| matches!(f.name, "random windows" | "sparse 1bp sites")) {
                    let units = merge_units(&f.units);
                    let hts = hts_fetch_pass(&s.oracle, &units, d as u32, 15, &all_cfg)?;
                    let hts_fn = |c: &Arc<RecCfg>| hts_fetch_pass(&s.oracle, &units, d as u32, 15, c);
                    fetch_apis(res, &input, &reader, 12, d, cfg, "", f, &to_regions_with(&f.units, cname), &hts, &hts_fn, true);
                }
            }
        }
    }

    // ---- RecordFilter vs htslib on the pre-filtered BAM ---------------------------------------------
    {
        let s = &samples[0];
        for (fname, filt, oracle) in &filtered {
            for d in depths() {
                let hts: Vec<Rec> = sets[0]
                    .iter()
                    .map(|f| hts_fetch_pass(oracle, &merge_units(&f.units), d as u32, 0, &all_cfg))
                    .collect::<io::Result<_>>()?;
                for var in s.variants.iter().filter(|v| matches!(v.ix, Ix::HtsBai | Ix::HtsCsi14 | Ix::NoodlesBai)) {
                    run_counter += 1;
                    let reader = build_reader(&var.path, &pools, 12, *filt, run_counter)?;
                    let cfg = cfg_for(d, 0, true);
                    let input = format!("synthetic s0 filter={fname} idx={}", var.ix.tag());
                    for (fi, f) in sets[0].iter().enumerate() {
                        if f.whole && var.ix != Ix::HtsBai {
                            continue;
                        }
                        let units = merge_units(&f.units);
                        let hts_fn = |c: &Arc<RecCfg>| hts_fetch_pass(oracle, &units, d as u32, 0, c);
                        fetch_apis(res, &input, &reader, 12, d, cfg, "", f, &to_regions_with(&f.units, cname), &hts[fi], &hts_fn, true);
                    }
                }
            }
        }
    }
    println!("filter section done in {:.1}s", t0.elapsed().as_secs_f64());

    // ---- MultiBamReader: 3 different BAMs, each compared with its own htslib fetch run ----------------
    {
        let combos: [[Ix; 3]; 3] = [
            [Ix::HtsBai, Ix::HtsCsi14, Ix::HtsCsi12],
            [Ix::HtsCsi12, Ix::HtsBai, Ix::NoodlesBai],
            [Ix::NoodlesBai, Ix::HtsCsi14, Ix::HtsBai],
        ];
        // regions of mixed kinds (random + touching + overlapping), and sparse + dense sites
        let mut mrng = Rng::new(0xBEEF);
        let reads1 = &samples[1].reads;
        let mut anchor = |r: &mut Rng| -> (usize, u32) {
            loop {
                let rd = &reads1[r.below(reads1.len())];
                if rd.tid >= 0 {
                    let t = rd.tid as usize;
                    return (t, (rd.pos as u32 + r.below(2000) as u32).min(CONTIGS[t].1 as u32 - 1));
                }
            }
        };
        let msparse: Vec<Unit> = site_list(&mut mrng, &samples[2].reads, 400).into_iter().step_by(4).take(400).collect();
        let msets = make_sets(&mut mrng, &lens, &mut anchor, &SetCounts { windows: 20, pairs: 12, dense_runs: 3, dense_len: 40 }, msparse);
        let mut mixed: Vec<Unit> = Vec::new();
        for f in msets.iter().filter(|f| matches!(f.name, "random windows" | "touching pairs" | "overlapping pairs")) {
            mixed.extend(&f.units);
        }
        let mut sitesets: Vec<Unit> = Vec::new();
        for f in msets.iter().filter(|f| f.sites) {
            sitesets.extend(&f.units);
        }
        shuffle(&mut mrng, &mut sitesets);
        let regions = to_regions_with(&mixed, cname);
        let sites = to_regions_with(&sitesets, cname);
        let (mixed_u, sites_u) = (merge_units(&mixed), merge_units(&sitesets));
        let mut exp: HashMap<(usize, bool, usize), Rec> = HashMap::new();
        for (ci, combo) in combos.iter().enumerate() {
            for ns in [2usize, 3] {
                for d in depths() {
                    for (threads, fold) in [(12usize, false), (1, true)] {
                        run_counter += 1;
                        let mut readers = Vec::new();
                        let mut skip = false;
                        for b in 0..ns {
                            let Some(var) = samples[b].variants.iter().find(|v| v.ix == combo[b]) else {
                                skip = true;
                                break;
                            };
                            readers.push(build_reader(&var.path, &pools, threads, RecordFilter::all(), run_counter + b)?);
                        }
                        if skip {
                            continue;
                        }
                        let multi = MultiBamReader::new(readers)?;
                        let cfg = cfg_for(d, 0, threads == 12);
                        let input = format!("synthetic multi x{ns} {}", combo[..ns].iter().map(|i| i.tag()).collect::<Vec<_>>().join("+"));
                        let _ = ci;
                        for (api, is_sites) in [("multi par_pileup_windows [mixed regions]", false), ("multi par_pileup_sites [1bp sites]", true)] {
                            let api_n = format!("{api}{} [{threads}T]", if fold { "_fold" } else { "" });
                            let rc = RecCfg::new(Keep::All);
                            let got = if is_sites {
                                multi_sites(&multi, ns, &sites, cfg, &rc, fold, &name2tid)
                            } else {
                                multi_windows(&multi, ns, Some(&regions), cfg, &rc, fold, &name2tid)
                            };
                            let mut got = match got {
                                Ok(g) => g,
                                Err(e) => {
                                    println!("  ERROR [{input}] [{api_n}] d={d}: {e}");
                                    res.add(&input, &api_n, d as i64, 0, 1);
                                    continue;
                                }
                            };
                            for b in 0..ns {
                                if let std::collections::hash_map::Entry::Vacant(e) = exp.entry((b, is_sites, d)) {
                                    let u = if is_sites { &sites_u } else { &mixed_u };
                                    let r = hts_fetch_pass(&samples[b].oracle, u, d as u32, 0, &all_cfg)?;
                                    e.insert(r);
                                }
                                let hts = &exp[&(b, is_sites, d)];
                                let o = cmp_cols(&mut got[b], hts, None);
                                res.add(&input, &api_n, d as i64, o.compared, o.bad);
                                if o.bad > 0 {
                                    res.shown += 1;
                                    if res.shown <= 60 {
                                        println!("  MISMATCH [{input}] [{api_n}] d={d} sample {b}: {} bad of {};{} first {:?}", o.bad, o.compared, o.note, o.first.iter().take(2).collect::<Vec<_>>());
                                    }
                                }
                            }
                        }
                    }
                }
            }
        }
    }
    println!("synthetic fetch suite done in {:.1}s", t0.elapsed().as_secs_f64());
    Ok(())
}

fn run_real_fetch(res: &mut Results, quick: bool) -> io::Result<()> {
    let path = real_bam()?;
    let pools = Pools::new();
    let t0 = Instant::now();
    let probe = build_reader(&path, &pools, 12, RecordFilter::all(), 0)?;
    let refs: Vec<(String, usize)> = probe
        .header()
        .reference_sequences()
        .iter()
        .map(|(n, m)| (n.to_string(), m.length().get()))
        .collect();
    let lens: Vec<usize> = refs.iter().map(|r| r.1).collect();
    println!("real file contigs: {}", refs.len());

    // covered 64 kb buckets, learned from our own whole-file pileup (12 threads)
    let none_cfg = RecCfg::new(Keep::None);
    let probe_rec = ours_windows_fold(&probe, None, cfg_for(8000, 0, true), &none_cfg)?;
    let mut covered: Vec<(usize, u32)> = Vec::new();
    for (t, bs) in probe_rec.buckets.iter().enumerate() {
        for (i, b) in bs.iter().enumerate() {
            if b.n > 0 {
                covered.push((t, i as u32));
            }
        }
    }
    println!("covered 64 kb buckets: {} ({:.1}s)", covered.len(), t0.elapsed().as_secs_f64());
    let mut rng = Rng::new(0xC0FFEE);
    let mut anchor = |r: &mut Rng| -> (usize, u32) {
        let (t, b) = covered[r.below(covered.len())];
        (t, ((b << BUCKET_SHIFT) + r.below(1 << BUCKET_SHIFT) as u32).min(lens[t] as u32 - 1))
    };
    let mut sparse: Vec<Unit> = Vec::new();
    for _ in 0..(if quick { 1000 } else { 5000 }) {
        let (t, p) = anchor(&mut rng);
        sparse.push((t, p, p + 1));
    }
    for _ in 0..(if quick { 20 } else { 100 }) {
        let (t, b) = covered[rng.below(covered.len())];
        let leaf = (b << BUCKET_SHIFT) + (rng.below(4) as u32) * 16384;
        for off in [0u32, 1, 50, 1023, 1024] {
            let p = leaf + off;
            if (p as usize) < lens[t] {
                sparse.push((t, p, p + 1));
            }
        }
    }
    shuffle(&mut rng, &mut sparse);
    let counts = SetCounts {
        windows: if quick { 15 } else { 40 },
        pairs: if quick { 8 } else { 20 },
        dense_runs: if quick { 8 } else { 20 },
        dense_len: if quick { 60 } else { 100 },
    };
    let sets = make_sets(&mut rng, &lens, &mut anchor, &counts, sparse);
    for f in &sets {
        println!("  real set {}: {} regions -> {} fetches", f.name, f.units.len(), merge_units(&f.units).len());
    }
    let rname = |t: usize| refs[t].0.clone();
    let regions: Vec<Vec<Region>> = sets.iter().map(|f| to_regions_with(&f.units, rname)).collect();
    let name2tid: HashMap<String, usize> = refs.iter().enumerate().map(|(i, c)| (c.0.clone(), i)).collect();
    let all_cfg = RecCfg::new(Keep::All);
    let bk_cfg = RecCfg::new(Keep::None);
    let input = "real chr20_slice.bam";

    for d in [25usize, 8000] {
        // expected per set: Cols for everything but the whole contigs (Buckets: it is the whole file)
        let mut hts: Vec<Rec> = Vec::new();
        for f in &sets {
            let t = Instant::now();
            let r = hts_fetch_pass(&path, &merge_units(&f.units), d as u32, 0, if f.whole { &bk_cfg } else { &all_cfg })?;
            println!("  htslib fetch d={d} {}: {} columns, max depth {} in {:.1}s", f.name, r.ncols, r.max_depth_seen, t.elapsed().as_secs_f64());
            hts.push(r);
        }
        for (threads, plan_i) in [(12usize, 0usize), (12, 3), (1, 1)] {
            if plan_i == 3 && d != 25 {
                continue;
            }
            let reader = build_reader(&path, &pools, threads, RecordFilter::all(), plan_i)?;
            let cfg = cfg_for(d, 0, threads == 12);
            let tl = format!("{threads}T plan={}", plan_cfg(plan_i).1);
            for (fi, f) in sets.iter().enumerate() {
                if f.whole && threads == 1 {
                    continue;
                }
                let units = merge_units(&f.units);
                let hts_fn = |c: &Arc<RecCfg>| hts_fetch_pass(&path, &units, d as u32, 0, c);
                let t = Instant::now();
                fetch_apis(res, input, &reader, threads, d, cfg, &tl, f, &regions[fi], &hts[fi], &hts_fn, !f.whole);
                println!("  real d={d} {tl} {}: {:.1}s", f.name, t.elapsed().as_secs_f64());
            }
        }
        // multi-BAM: the same file twice (two readers with different plan configs) -> 2 samples
        {
            let r1 = build_reader(&path, &pools, 12, RecordFilter::all(), 2)?;
            let r2 = build_reader(&path, &pools, 12, RecordFilter::all(), 3)?;
            let multi = MultiBamReader::new(vec![r1, r2])?;
            let cfg = cfg_for(d, 0, true);
            for (api, is_sites, set) in [("multi par_pileup_windows [random windows]", false, "random windows"), ("multi par_pileup_sites [sparse 1bp sites]", true, "sparse 1bp sites")] {
                let fi = sets.iter().position(|f| f.name == set).unwrap();
                let rc = RecCfg::new(Keep::All);
                let got = if is_sites {
                    multi_sites(&multi, 2, &regions[fi], cfg, &rc, false, &name2tid)
                } else {
                    multi_windows(&multi, 2, Some(&regions[fi]), cfg, &rc, false, &name2tid)
                };
                match got {
                    Ok(mut g) => {
                        for (b, gb) in g.iter_mut().enumerate().take(2) {
                            let o = cmp_cols(gb, &hts[fi], None);
                            res.add("real chr20_slice.bam x2 (multi)", &format!("{api} [12T]"), d as i64, o.compared, o.bad);
                            if o.bad > 0 {
                                res.shown += 1;
                                if res.shown <= 60 {
                                    println!("  MISMATCH multi real {api} d={d} sample {b}: {} bad of {}: first {:?}", o.bad, o.compared, o.first.iter().take(2).collect::<Vec<_>>());
                                }
                            }
                        }
                    }
                    Err(e) => {
                        println!("  ERROR multi real {api} d={d}: {e}");
                        res.add("real chr20_slice.bam x2 (multi)", api, d as i64, 0, 1);
                    }
                }
            }
        }
        println!("real fetch d={d} done at {:.1}s", t0.elapsed().as_secs_f64());
    }
    Ok(())
}

fn main() -> io::Result<()> {
    let args: Vec<String> = std::env::args().skip(1).collect();
    // The first argument that is neither a flag nor the value of `--dir` / `--bam`.
    let what = args
        .iter()
        .enumerate()
        .find(|(i, a)| !a.starts_with("--") && (*i == 0 || !matches!(args[i - 1].as_str(), "--dir" | "--bam")))
        .map_or("all", |(_, s)| s.as_str());
    let keep = args.iter().any(|a| a == "--keep");
    let whole_contig = args.iter().any(|a| a == "--whole-contig");
    let detail = args.iter().any(|a| a == "--detail");
    let quick = args.iter().any(|a| a == "--quick");
    let flag = |name: &str| args.iter().position(|a| a == name).and_then(|i| args.get(i + 1)).map(PathBuf::from);
    let dir = flag("--dir").ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "--dir <scratch dir> is required"))?;
    if let Some(bam) = flag("--bam") {
        REAL_BAM.set(bam).expect("set once");
    }
    fs::create_dir_all(&dir)?;
    let mut res = Results::default();
    let t0 = Instant::now();
    if matches!(what, "synthetic" | "all") {
        if whole_contig {
            run_synthetic(&mut res, &dir, quick)?;
        } else {
            run_synthetic_fetch(&mut res, &dir, quick)?;
        }
    }
    if what == "probe" {
        run_index_probe(&mut res, &dir)?;
    }
    if matches!(what, "real" | "all") {
        if whole_contig {
            run_real(&mut res, quick)?;
        } else {
            run_real_fetch(&mut res, quick)?;
        }
    }
    if whole_contig || detail {
        res.print();
    }
    if !whole_contig {
        res.print_by_api();
    }
    println!("mode: {}", if whole_contig { "--whole-contig (htslib over the whole contig)" } else { "fetch (htslib fetch(region) + pileup per merged region)" });
    if !keep {
        let _ = fs::remove_dir_all(&dir);
    }
    println!("total {:.1}s, mismatches {}", t0.elapsed().as_secs_f64(), res.total_bad());
    std::process::exit(i32::from(res.total_bad() > 0));
}
