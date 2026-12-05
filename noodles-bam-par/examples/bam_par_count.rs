//! Counts BAM records in parallel (works on indexed, unindexed, and unsorted BAMs).
//!
//! Run with: `cargo run --release -p noodles-bam-par --example bam_par_count <src.bam>`

use std::{env, io};

use noodles_bam_par::ParallelReader;

fn main() -> io::Result<()> {
    let src = env::args().nth(1).expect("usage: bam_par_count <src.bam>");
    let reader = ParallelReader::from_path_unindexed(src)?;

    let count = reader.par_reduce_records(
        || 0u64,
        |acc, _rec| {
            *acc += 1;
            Ok(())
        },
        |a, b| a + b,
    )?;

    println!("{count}");
    Ok(())
}
