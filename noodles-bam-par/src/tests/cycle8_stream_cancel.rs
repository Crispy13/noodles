//! Cycle 8, batch C2: a cancelled `StreamReader` is an error, not an end of file.
//!
//! `read_record`, `read_raw_record`, the deprecated forwards and every `for_each_*` return
//! `Interrupted` for as long as the token is cancelled. An iterator returns it once and then ends.
//! After `CancelToken::reset` nothing is lost or repeated. A cancel after the last record was
//! delivered is a clean end.
//!
//! Expected records are the stock `noodles-bam` reads of the small fixture of `cycle8_query`.

use super::cycle8_query::{assert_same, bgzf_blocks, records_before_block, small};
use super::*;

type Stream = StreamReader<Cursor<Vec<u8>>>;

fn stream_of(bytes: &[u8], token: &CancelToken, batch_blocks: usize, read_ahead: usize) -> Stream {
    StreamReader::builder()
        .threads(2)
        .cancel_token(token.clone())
        .batch_blocks(batch_blocks)
        .read_ahead_batches(read_ahead)
        .build(Cursor::new(bytes.to_vec()))
        .unwrap()
}

/// `(batch_blocks, read_ahead)` of the streams under test: one block per batch (records are
/// stitched across batches), a few blocks, and the whole file in one batch.
const SHAPES: [(usize, usize); 4] = [(1, 1), (1, 4), (3, 2), (64, 3)];

fn pull(sr: &mut Stream, rec: &mut Record) -> io::Result<bool> {
    Ok(sr.read_record(rec)? != 0)
}

fn pull_raw(sr: &mut Stream, rec: &mut RawRecord) -> io::Result<bool> {
    Ok(sr.read_raw_record(rec)? != 0)
}

/// Pulls records until the end; the first error is returned.
fn pull_rest(sr: &mut Stream) -> io::Result<Vec<Record>> {
    let mut out = Vec::new();
    let mut rec = Record::default();
    while pull(sr, &mut rec)? {
        out.push(rec.clone());
    }
    Ok(out)
}

fn pull_n(sr: &mut Stream, n: usize) -> Vec<Record> {
    let mut rec = Record::default();
    (0..n)
        .map(|_| {
            assert!(pull(sr, &mut rec).unwrap());
            rec.clone()
        })
        .collect()
}

#[track_caller]
fn assert_interrupted<T: std::fmt::Debug>(label: &str, r: io::Result<T>) {
    match r {
        Err(e) => assert_eq!(e.kind(), io::ErrorKind::Interrupted, "{label}: {e}"),
        Ok(v) => panic!("{label}: expected Interrupted, got Ok({v:?})"),
    }
}

/// Raw record bytes (without the length prefix) of stock records.
fn raw_of(records: &[Record]) -> Vec<Vec<u8>> {
    let s = small();
    records
        .iter()
        .map(|r| {
            RawRecord::from_alignment_record(&s.header, r)
                .unwrap()
                .into_vec()
        })
        .collect()
}

#[test]
fn every_pull_call_returns_interrupted_while_the_token_is_cancelled() {
    let s = small();
    for (batch_blocks, read_ahead) in SHAPES {
        for k in [0, 1, 7, 150] {
            let token = CancelToken::new();
            let mut sr = stream_of(&s.bytes, &token, batch_blocks, read_ahead);
            let mut got = pull_n(&mut sr, k);
            token.cancel();
            let (mut rec, mut raw) = (Record::default(), RawRecord::default());
            for round in 0..3 {
                let label = format!("shape {batch_blocks}/{read_ahead}, after {k}, call {round}");
                assert_interrupted(&label, pull(&mut sr, &mut rec));
                assert_interrupted(&label, pull_raw(&mut sr, &mut raw));
            }
            token.reset();
            got.extend(pull_rest(&mut sr).unwrap());
            assert_same(
                &format!("shape {batch_blocks}/{read_ahead}, after {k}"),
                &got,
                &s.all,
            );
        }
    }
}

#[test]
fn a_cancel_at_every_record_loses_and_repeats_nothing() {
    let s = small();
    // One block per batch: records that span blocks are stitched, and the cancel hits every state.
    for k in 0..s.all.len() {
        let token = CancelToken::new();
        let mut sr = stream_of(&s.bytes, &token, 1, 2);
        let mut got = pull_n(&mut sr, k);
        token.cancel();
        assert_interrupted(&format!("after {k}"), pull(&mut sr, &mut Record::default()));
        token.reset();
        got.extend(pull_rest(&mut sr).unwrap());
        assert_same(&format!("after {k}"), &got, &s.all);
    }
}

#[test]
fn for_each_record_returns_interrupted_while_cancelled_and_resumes_after_reset() {
    let s = small();
    let want = raw_of(&s.all);
    for (batch_blocks, read_ahead) in SHAPES {
        let label = format!("shape {batch_blocks}/{read_ahead}");
        // Cancelled before the first record.
        let token = CancelToken::new();
        let mut sr = stream_of(&s.bytes, &token, batch_blocks, read_ahead);
        token.cancel();
        assert_interrupted(&label, sr.for_each_record(|_| Ok(())));
        assert_interrupted(&label, sr.for_each_raw_record(|_, _| Ok(())));
        token.reset();
        let mut got = Vec::new();
        sr.for_each_raw_record(|raw, _| {
            got.push(raw.to_vec());
            Ok(())
        })
        .unwrap();
        assert!(
            got == want,
            "{label}: records after a cancel before the first"
        );

        // Cancelled by the callback of the 5th record.
        let token = CancelToken::new();
        let mut sr = stream_of(&s.bytes, &token, batch_blocks, read_ahead);
        let mut got = Vec::new();
        let r = sr.for_each_raw_record(|raw, _| {
            got.push(raw.to_vec());
            if got.len() == 5 {
                token.cancel();
            }
            Ok(())
        });
        assert_interrupted(&label, r);
        assert_eq!(got.len(), 5, "{label}");
        assert_interrupted(&label, sr.for_each_record(|_| Ok(())));
        token.reset();
        sr.for_each_raw_record(|raw, _| {
            got.push(raw.to_vec());
            Ok(())
        })
        .unwrap();
        assert!(
            got == want,
            "{label}: records after a cancel in the callback"
        );
    }
}

#[test]
fn an_iterator_gives_interrupted_once_then_ends_and_a_new_one_continues() {
    let s = small();
    for (batch_blocks, read_ahead) in SHAPES {
        let label = format!("shape {batch_blocks}/{read_ahead}");
        let token = CancelToken::new();
        let mut sr = stream_of(&s.bytes, &token, batch_blocks, read_ahead);
        let mut got: Vec<Record> = sr.records().take(5).collect::<io::Result<_>>().unwrap();
        token.cancel();
        let mut it = sr.records();
        assert_interrupted(&label, it.next().unwrap());
        assert!(it.next().is_none(), "{label}");
        assert!(it.next().is_none(), "{label}");
        token.reset();
        // The iterator that reported the cancellation stays ended.
        assert!(it.next().is_none(), "{label}: ended iterator");
        got.extend(sr.records().collect::<io::Result<Vec<_>>>().unwrap());
        assert_same(&label, &got, &s.all);

        // The raw iterator does the same.
        let token = CancelToken::new();
        let mut sr = stream_of(&s.bytes, &token, batch_blocks, read_ahead);
        let mut got: Vec<RawRecord> = sr.raw_records().take(5).collect::<io::Result<_>>().unwrap();
        token.cancel();
        let mut it = sr.raw_records();
        assert_interrupted(&label, it.next().unwrap());
        assert!(it.next().is_none(), "{label}");
        token.reset();
        assert!(it.next().is_none(), "{label}: ended raw iterator");
        got.extend(sr.raw_records().collect::<io::Result<Vec<_>>>().unwrap());
        let got: Vec<Vec<u8>> = got.into_iter().map(RawRecord::into_vec).collect();
        assert!(got == raw_of(&s.all), "{label}: raw records");
    }
}

#[test]
fn a_cancel_before_the_first_record_gives_one_interrupted_item() {
    let s = small();
    let token = CancelToken::new();
    let mut sr = stream_of(&s.bytes, &token, 3, 2);
    token.cancel();
    let items: Vec<io::Result<Record>> = sr.records().collect();
    assert_eq!(items.len(), 1);
    assert_interrupted("records", items.into_iter().next().unwrap());
    token.reset();
    assert_same(
        "after",
        &sr.records().collect::<io::Result<Vec<_>>>().unwrap(),
        &s.all,
    );
}

/// A copy of the small file with the CRC32 of the middle block damaged, and the number of records
/// that end before that block.
fn damaged() -> (Vec<u8>, usize) {
    let s = small();
    let blocks = bgzf_blocks(&s.bytes);
    let (start, len) = blocks[blocks.len() / 2];
    let mut bad = s.bytes.clone();
    bad[start + len - 8] ^= 0xFF;
    (bad, records_before_block(&s.bytes, start))
}

#[test]
fn a_cancel_between_a_deferred_error_and_its_records_loses_nothing() {
    let s = small();
    let (bad, n_before) = damaged();
    // One batch holds the intact blocks and the damaged one: the error waits for the records
    // that precede it.
    let token = CancelToken::new();
    let mut sr = stream_of(&bad, &token, 64, 2);
    let mut got = pull_n(&mut sr, 1);
    token.cancel();
    assert_interrupted("deferred", pull(&mut sr, &mut Record::default()));
    assert_interrupted("deferred, again", pull(&mut sr, &mut Record::default()));
    token.reset();
    let mut rec = Record::default();
    let err = loop {
        match pull(&mut sr, &mut rec) {
            Ok(true) => got.push(rec.clone()),
            Ok(false) => panic!("the end came before the error"),
            Err(e) => break e,
        }
    };
    assert_eq!(err.kind(), io::ErrorKind::InvalidData);
    assert_same("prefix", &got, &s.all[..n_before]);
    // The error is reported once, then the reader has ended.
    assert!(!pull(&mut sr, &mut rec).unwrap());
}

/// The shapes whose reader has seen the end of the stream when the last record is delivered
/// (with one block per batch and one batch in flight, the reader has not read past the final
/// block yet).
const SHAPES_SEEING_THE_END: [(usize, usize); 3] = [(1, 4), (3, 2), (64, 3)];

#[test]
fn a_cancel_after_the_last_record_is_a_clean_end() {
    let s = small();
    for (batch_blocks, read_ahead) in SHAPES_SEEING_THE_END {
        let label = format!("shape {batch_blocks}/{read_ahead}");
        // Cancelled right after the last record, before the call that finds the end.
        let token = CancelToken::new();
        let mut sr = stream_of(&s.bytes, &token, batch_blocks, read_ahead);
        let got = pull_n(&mut sr, s.all.len());
        assert_same(&label, &got, &s.all);
        token.cancel();
        let (mut rec, mut raw) = (Record::default(), RawRecord::default());
        assert!(!pull(&mut sr, &mut rec).unwrap(), "{label}");
        assert!(!pull_raw(&mut sr, &mut raw).unwrap(), "{label}");
        sr.for_each_record(|_| panic!("a record after the end"))
            .unwrap();
        assert!(sr.records().next().is_none(), "{label}");
        assert!(sr.raw_records().next().is_none(), "{label}");

        // Cancelled by the callback of the last record.
        let token = CancelToken::new();
        let mut sr = stream_of(&s.bytes, &token, batch_blocks, read_ahead);
        let mut n = 0;
        sr.for_each_record(|_| {
            n += 1;
            if n == s.all.len() {
                token.cancel();
            }
            Ok(())
        })
        .unwrap();
        assert_eq!(n, s.all.len(), "{label}");
    }
}

#[test]
fn a_cancel_before_the_end_was_seen_loses_nothing_and_the_end_comes_after_a_reset() {
    let s = small();
    // One block per batch and one batch in flight: after the last record the reader has not read
    // past the final block, so it cannot know that nothing follows.
    let token = CancelToken::new();
    let mut sr = stream_of(&s.bytes, &token, 1, 1);
    let got = pull_n(&mut sr, s.all.len());
    assert_same("records", &got, &s.all);
    token.cancel();
    let mut rec = Record::default();
    match pull(&mut sr, &mut rec) {
        Ok(more) => assert!(!more),
        Err(e) => assert_eq!(e.kind(), io::ErrorKind::Interrupted),
    }
    token.reset();
    assert!(!pull(&mut sr, &mut rec).unwrap());
    assert!(!pull(&mut sr, &mut rec).unwrap());
}

/// A source that cancels the token when it is first read at or after `at` bytes. No read before
/// that goes past `at`, so that the reader comes back when it needs the data from there on.
struct CancelAt {
    inner: Cursor<Vec<u8>>,
    token: CancelToken,
    at: u64,
    fired: bool,
}

impl io::Read for CancelAt {
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        let before = self.at.saturating_sub(self.inner.position());
        if !self.fired && before > 0 {
            let n = buf.len().min(before as usize);
            return self.inner.read(&mut buf[..n]);
        }
        if !self.fired {
            self.fired = true;
            self.token.cancel();
        }
        self.inner.read(buf)
    }
}

#[test]
fn a_cancel_with_a_stitched_record_pending_loses_nothing() {
    let s = small();
    let want = raw_of(&s.all);
    let mut stitched_seen = false;
    // The source cancels while the reader fetches the batch that completes a record cut off at the
    // end of the previous one: the completed record waits, stitched, when the call returns.
    for (n, (start, _)) in bgzf_blocks(&s.bytes).into_iter().enumerate() {
        let token = CancelToken::new();
        let source = CancelAt {
            inner: Cursor::new(s.bytes.clone()),
            token: token.clone(),
            at: start as u64,
            fired: false,
        };
        let mut sr = StreamReader::builder()
            .threads(2)
            .cancel_token(token.clone())
            .batch_blocks(1)
            .read_ahead_batches(1)
            .build(source)
            .unwrap();
        let mut got = Vec::new();
        let label = format!("cancel at block {n}");
        let first = sr.for_each_raw_record(|raw, _| {
            got.push(raw.to_vec());
            Ok(())
        });
        if first.is_ok() {
            // The cancel came too late to be seen: everything was delivered.
            assert!(got == want, "{label}");
            continue;
        }
        assert_interrupted(&label, first);
        stitched_seen |= sr.stitch_pending();
        assert_interrupted(&label, sr.for_each_record(|_| Ok(())));
        assert_interrupted(&label, pull_raw_stream(&mut sr));
        token.reset();
        sr.for_each_raw_record(|raw, _| {
            got.push(raw.to_vec());
            Ok(())
        })
        .unwrap();
        assert!(got == want, "{label}: lost or repeated records");
    }
    assert!(stitched_seen, "no cancel left a stitched record pending");
}

fn pull_raw_stream<R: io::Read>(sr: &mut StreamReader<R>) -> io::Result<usize> {
    sr.read_raw_record(&mut RawRecord::default())
}
