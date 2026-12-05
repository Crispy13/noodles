//! Calculates parallel per-base read depth over a genomic region (`samtools depth` semantics).
//!
//! Run with: `cargo run --release -p noodles-bam-par --example bam_par_depth <src.bam> <region>`

use std::{
    env,
    io::{self, BufWriter, Write},
};

use noodles_bam_par::{ParallelReader, RecordFilter};
use noodles_core::Region;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let src = args
        .next()
        .expect("usage: bam_par_depth <src.bam> <region>");
    let region: Region = args.next().expect("missing <region>").parse()?;

    let reader = ParallelReader::builder(src)
        .filter(RecordFilter::mapped_primary())
        .build()?;
    let depths = reader.par_depth(&region)?;
    let start = region.interval().start().map(usize::from).unwrap_or(1);

    let stdout = io::stdout().lock();
    let mut writer = BufWriter::new(stdout);
    let chrom = region.name();
    for (i, &depth) in depths.iter().enumerate() {
        if depth > 0 {
            writeln!(writer, "{chrom}\t{}\t{depth}", start + i)?;
        }
    }

    Ok(())
}
