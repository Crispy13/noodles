//! Streams per-base pileup columns (`pysam.pileup` style) in parallel over a region.
//!
//! Run with: `cargo run --release -p noodles-bam-par --example bam_par_pileup <src.bam> <region>`

use std::env;

use noodles_bam_par::{ParallelReader, RecordFilter};
use noodles_core::Region;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let src = args
        .next()
        .expect("usage: bam_par_pileup <src.bam> <region>");
    let region: Region = args.next().expect("missing <region>").parse()?;

    let reader = ParallelReader::builder(src)
        .filter(RecordFilter::mapped_primary())
        .build()?;

    let (covered_cols, total_bases, total_dels) =
        reader.pileup(&region).min_base_quality(20).reduce(
            || (0u64, 0u64, 0u64),
            |(cols, bases, dels), col| {
                *cols += 1;
                for seg in col.segments() {
                    if seg.is_del() {
                        *dels += 1;
                    } else if seg.base().is_some() {
                        *bases += 1;
                    }
                }
                Ok(())
            },
            |a, b| (a.0 + b.0, a.1 + b.1, a.2 + b.2),
        )?;

    println!("{region}\tcols={covered_cols}\tbases={total_bases}\tdels={total_dels}");
    Ok(())
}
