//! Record parsing and the BGZF block stream must not panic or read out of bounds on any input.
//!
//! 1. The input as one raw BAM record (`RawRecord` and the `RecordRefExt` accessors).
//! 2. `BlockStream::stream_range` with the record filter, over one of two files chosen by the
//!    first byte:
//!    - even: the rest of the input compressed into valid BGZF blocks of fuzz-chosen sizes (stock
//!      `noodles-bgzf`), optionally with one block's CRC32 flipped, so that records are parsed
//!      across block edges and the filter sees real record heads;
//!    - odd: the input bytes as they are, for BGZF framing errors.
//!
//! The payload is arbitrary, so there is no expected output: the target checks for panics, hangs
//! and (under ASan) memory errors.

#![no_main]

#[path = "common.rs"]
mod common;

use std::{fs::File, io::Write, sync::Arc};

use libfuzzer_sys::{arbitrary::Unstructured, fuzz_target};
use noodles_bam_par::{BlockStream, IoMode, RawRecord, RecordFilter, RecordRefExt};
use noodles_bgzf::VirtualPosition;

/// A BGZF file made of valid blocks holding the rest of the input; `None` if the input is too
/// short to describe one.
fn framed(data: &[u8]) -> Option<Vec<u8>> {
    let mut u = Unstructured::new(data);
    let (sizes, level) = common::block_plan(&mut u).ok()?;
    let flip = u
        .ratio(1, 4)
        .ok()?
        .then(|| u.arbitrary::<u8>())
        .transpose()
        .ok()?;
    let payload = u.take_rest();
    let mut bgzf = common::bgzf_blocks(payload, &sizes, level);
    if let Some(k) = flip {
        // Flip a bit of one block's CRC32 (the 8 bytes before a block's end are CRC32, ISIZE).
        let ranges = common::block_ranges(&bgzf);
        if !ranges.is_empty() {
            let (_, end) = ranges[usize::from(k) % ranges.len()];
            bgzf[end - 8] ^= 1;
        }
    }
    Some(bgzf)
}

fuzz_target!(|data: &[u8]| {
    // 1. Direct raw BAM record parsing & zero-copy extension validation.
    if let Ok(rr) = RawRecord::from_raw_bytes(data) {
        let rec = rr.as_record_ref();
        let _ = rec.alignment_span_fast();
        let _ = rec.alignment_end_fast();
        let _ = rec.matches_filter(RecordFilter::mapped_primary().min_mapq(10));
        let _ = rec.aux_raw(*b"NM");
        let _ = rec.aux_int(*b"NM");
        let _ = rec.aux_str(*b"RG");
        let _ = rec.aux_float(*b"XF");
    }

    // 2. BGZF block framing + CRC32 + RecordFilter pushdown through BlockStream.
    let file_bytes = match data.first() {
        Some(b) if b % 2 == 0 => match framed(&data[1..]) {
            Some(bytes) => bytes,
            None => return,
        },
        Some(_) if data.len() >= 18 => data.to_vec(),
        _ => return,
    };
    let tmp = std::env::temp_dir().join(format!(
        "noodles_bam_par_fuzz_bgzf_{}.bam",
        std::process::id()
    ));
    if let Ok(mut f) = File::create(&tmp)
        && f.write_all(&file_bytes).is_ok()
        && f.flush().is_ok()
        && let Ok(rf) = File::open(&tmp)
    {
        let arc = Arc::new(rf);
        for mode in [IoMode::Pread, IoMode::Mmap] {
            if let Ok(mut stream) = BlockStream::with_options(
                Arc::clone(&arc),
                file_bytes.len() as u64,
                mode,
                true,
                RecordFilter::mapped_primary(),
            ) {
                let end = VirtualPosition::new((file_bytes.len() as u64).min((1u64 << 48) - 1), 0)
                    .unwrap_or(VirtualPosition::MAX);
                let _ = stream.stream_range(VirtualPosition::MIN, end, |_rec| Ok(()));
            }
        }
    }
});
