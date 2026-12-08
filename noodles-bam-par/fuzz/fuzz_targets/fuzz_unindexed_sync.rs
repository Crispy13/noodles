#![no_main]

use std::{fs, io::Write};

use libfuzzer_sys::fuzz_target;
use noodles_bam_par::{IoMode, ParallelReader, PlanConfig};

fuzz_target!(|data: &[u8]| {
    if data.len() < 32 {
        return;
    }
    let tmp = std::env::temp_dir().join(format!(
        "noodles_bam_par_fuzz_sync_{}.bam",
        std::process::id()
    ));
    if let Ok(mut f) = fs::File::create(&tmp)
        && f.write_all(data).is_ok()
        && f.flush().is_ok()
    {
        for mode in [IoMode::Pread, IoMode::Mmap] {
            if let Ok(r) = ParallelReader::builder(&tmp)
                .allow_unindexed(true)
                .io_mode(mode)
                .threads(2)
                .plan_config(PlanConfig::default().with_target_chunk_bytes(256))
                .build()
            {
                let _ = r.par_for_each_record(|_| Ok(()));
            }
        }
    }
});
