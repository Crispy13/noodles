#![no_main]

use std::{fs::File, io::Write, sync::Arc};

use libfuzzer_sys::fuzz_target;
use noodles_bam_par::{BlockStream, IoMode, RawRecord, RecordFilter, RecordRefExt};
use noodles_bgzf::VirtualPosition;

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
    if data.len() >= 18 {
        let tmp = std::env::temp_dir().join(format!(
            "noodles_bam_par_fuzz_bgzf_{}.bam",
            std::process::id()
        ));
        if let Ok(mut f) = File::create(&tmp)
            && f.write_all(data).is_ok()
            && f.flush().is_ok()
            && let Ok(rf) = File::open(&tmp)
        {
            let arc = Arc::new(rf);
            for mode in [IoMode::Pread, IoMode::Mmap] {
                if let Ok(mut stream) = BlockStream::with_options(
                    Arc::clone(&arc),
                    data.len() as u64,
                    mode,
                    true,
                    RecordFilter::mapped_primary(),
                ) {
                    let end = VirtualPosition::new((data.len() as u64).min((1u64 << 48) - 1), 0)
                        .unwrap_or(VirtualPosition::MAX);
                    let _ = stream.stream_range(VirtualPosition::MIN, end, |_rec| Ok(()));
                }
            }
        }
    }
});
