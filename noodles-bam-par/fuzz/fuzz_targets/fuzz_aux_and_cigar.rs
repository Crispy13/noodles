#![no_main]

use libfuzzer_sys::fuzz_target;
use noodles_bam_par::{
    RawRecord, RecordRefExt, find_aux_float, find_aux_int, find_aux_raw, find_aux_str,
};

fuzz_target!(|data: &[u8]| {
    let _ = find_aux_raw(data, *b"NM");
    let _ = find_aux_int(data, *b"NM");
    let _ = find_aux_str(data, *b"RG");
    let _ = find_aux_float(data, *b"XF");

    // If data >= 32 bytes, exercise raw CIGAR + aux paths on validated BAM record slices.
    if let Ok(rr) = RawRecord::from_raw_bytes(data) {
        let rec = rr.as_record_ref();
        let _ = rec.alignment_span_fast();
        let _ = rec.alignment_end_fast();
        let _ = rec.aux_raw(*b"XA");
    }
});
