//! `bgzf::Reader` is a drop-in for stock `noodles_bgzf::io::Reader`: the same bytes, positions
//! and error kinds for any sequence of calls.
//!
//! The fuzz input describes the file (payload, BGZF block sizes, compression level, one kind of
//! damage), the reader's settings (threads, read-ahead) and a sequence of calls: `read`,
//! `fill_buf` + `consume`, `seek` (to a position seen before or another one) and `read_to_end`.
//! Both readers make each call on the same bytes, and after it the results, `virtual_position()`
//! and `position()` must be equal. After an error only a seek is made, as the reader reports the
//! end until then. The three documented differences are allowed: where the file ends inside a
//! block header, stock reports a clean end and ours `UnexpectedEof` (`common::cut_header_at`);
//! bytes without the BGZF magic whose size field runs past the end are `UnexpectedEof` for stock
//! and `InvalidData` for ours (`common::bad_header_past_end`); a block that inflates to fewer
//! bytes than its size field says always fails in ours, but not in stock (`common::for_stock`).

#![no_main]

#[path = "common.rs"]
mod common;

use std::io::{self, BufRead, Cursor, Read};

use libfuzzer_sys::{
    arbitrary::{Result, Unstructured},
    fuzz_target,
};
use noodles_bam_par::bgzf as pbgzf;
use noodles_bgzf::{self as bgzf, VirtualPosition};

type Stock = bgzf::io::Reader<Cursor<Vec<u8>>>;
type Ours = pbgzf::Reader<Cursor<Vec<u8>>>;

/// The outcome of one call, to compare: the data it gave (for `read_to_end`, also the data
/// before an error) and the error kind, if any.
type Outcome = (Vec<u8>, Option<io::ErrorKind>);

fn outcome<T>(r: io::Result<T>, data: impl FnOnce(T) -> Vec<u8>) -> Outcome {
    match r {
        Ok(t) => (data(t), None),
        Err(e) => (Vec::new(), Some(e.kind())),
    }
}

fn read(r: &mut impl Read, n: usize) -> Outcome {
    let mut buf = vec![0; n];
    outcome(r.read(&mut buf), |k| buf[..k].to_vec())
}

fn fill_buf(r: &mut impl BufRead) -> Outcome {
    outcome(r.fill_buf(), <[u8]>::to_vec)
}

fn read_to_end(r: &mut impl Read) -> Outcome {
    let mut buf = Vec::new();
    let err = r.read_to_end(&mut buf).err().map(|e| e.kind());
    (buf, err)
}

fn seek_stock(r: &mut Stock, pos: VirtualPosition) -> Outcome {
    outcome(r.seek(pos), |p| u64::from(p).to_le_bytes().to_vec())
}

fn seek_ours(r: &mut Ours, pos: VirtualPosition) -> Outcome {
    outcome(r.seek(pos), |p| u64::from(p).to_le_bytes().to_vec())
}

/// Whether `got` is the documented difference from `want` (`common::cut_header_at`): stock
/// stopped at a cut block header and reported a clean end (for a seek, also `InvalidInput` for
/// an offset into the empty block), where ours reports `UnexpectedEof`.
fn cut_header_difference(what: &str, want: &Outcome, got: &Outcome, cut: bool) -> bool {
    if !cut || got.1 != Some(io::ErrorKind::UnexpectedEof) {
        return false;
    }
    match what {
        "seek" => matches!(want.1, None | Some(io::ErrorKind::InvalidInput)),
        "read_to_end" => want.1.is_none() && got.0 == want.0,
        _ => want.1.is_none() && want.0.is_empty() && got.0.is_empty(),
    }
}

/// A payload of random bytes and runs of one byte (blocks that compress well and badly).
fn payload(rng: &mut common::Rng, len: usize) -> Vec<u8> {
    let mut data = Vec::with_capacity(len);
    while data.len() < len {
        let run = 1 + rng.below(4_096);
        if rng.below(4) == 0 {
            let b = rng.next() as u8;
            data.extend(std::iter::repeat_n(b, run));
        } else {
            data.extend((0..run).map(|_| rng.next() as u8));
        }
    }
    data.truncate(len);
    data
}

fn run(data: &[u8]) -> Result<()> {
    let mut u = Unstructured::new(data);
    let (sizes, level) = common::block_plan(&mut u)?;
    let threads = u.int_in_range(1..=3)?;
    let read_ahead = u.int_in_range(1..=8)?;
    let len = u.int_in_range(0..=300_000)?;
    let mut rng = common::Rng(u.arbitrary::<u64>()? | 1);
    let mut bytes = common::bgzf_blocks(&payload(&mut rng, len), &sizes, level);
    let filler = rng.filler(1_024);
    if u.is_empty() {
        u = Unstructured::new(&filler);
    }
    let damage = common::damage(&mut u, &mut bytes)?;
    let file_len = bytes.len();
    let file = bytes.clone();

    let mut stock: Stock = bgzf::io::Reader::new(Cursor::new(common::for_stock(&bytes, damage)));
    let mut ours: Ours = pbgzf::Builder::default()
        .threads(threads)
        .read_ahead_batches(read_ahead)
        .build_from_reader(Cursor::new(bytes))
        .expect("build the reader");

    let mut seen = vec![VirtualPosition::MIN];
    let mut failed = false;
    let n_calls = u.int_in_range(1..=48)?;
    for call in 0..n_calls {
        if u.is_empty() {
            u = Unstructured::new(&filler);
        }
        let op = u.int_in_range(0..=5)?;
        if failed && op != 3 {
            continue;
        }
        let (what, want, got) = match op {
            0 | 1 => {
                let n = if u.ratio(1, 2)? {
                    u.int_in_range(0..=64)?
                } else {
                    u.int_in_range(0..=140_000)?
                };
                ("read", read(&mut stock, n), read(&mut ours, n))
            }
            2 => {
                let want = fill_buf(&mut stock);
                let got = fill_buf(&mut ours);
                if want.1.is_none() && want == got {
                    let k = u.int_in_range(0..=want.0.len())?;
                    stock.consume(k);
                    ours.consume(k);
                }
                ("fill_buf", want, got)
            }
            3 => {
                let pos = if u.ratio(3, 4)? {
                    seen[u.choose_index(seen.len())?]
                } else {
                    let c = u.int_in_range(0..=file_len as u64 + 64)?;
                    let o = u.int_in_range(0..=u16::MAX)?;
                    VirtualPosition::new(c, o).unwrap_or(VirtualPosition::MIN)
                };
                (
                    "seek",
                    seek_stock(&mut stock, pos),
                    seek_ours(&mut ours, pos),
                )
            }
            4 => (
                "read_to_end",
                read_to_end(&mut stock),
                read_to_end(&mut ours),
            ),
            _ => {
                let n = u.int_in_range(1..=8)?;
                ("read", read(&mut stock, n), read(&mut ours, n))
            }
        };
        let cut = common::cut_header_at(file_len, stock.position());
        let bad_header = want.1 == Some(io::ErrorKind::UnexpectedEof)
            && got == (want.0.clone(), Some(io::ErrorKind::InvalidData))
            && common::bad_header_past_end(&file, stock.position());
        if want != got && (cut_header_difference(what, &want, &got, cut) || bad_header) {
            // A documented difference; only a seek may follow, as after any error.
            failed = true;
            continue;
        }
        assert!(
            want == got,
            "call {call} ({what}), damage {damage}, {threads} threads, read-ahead {read_ahead}: \
             stock gave {} bytes, error {:?}; ours {} bytes, error {:?}",
            want.0.len(),
            want.1,
            got.0.len(),
            got.1,
        );
        if want.1.is_some() {
            failed = true;
            continue;
        }
        if what == "seek" {
            failed = false;
        }
        assert_eq!(
            (ours.virtual_position(), ours.position()),
            (stock.virtual_position(), stock.position()),
            "call {call} ({what}), damage {damage}: virtual position and position"
        );
        seen.push(stock.virtual_position());
    }
    Ok(())
}

fuzz_target!(|data: &[u8]| {
    // Inputs too short to describe a file end early (`Unstructured` errors); nothing to check.
    let _ = run(data);
});
