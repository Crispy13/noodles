//! The noodles API: read a whole BAM, query a region and write the region to a new BAM.
//!
//! Only the `use` line differs from code written for `noodles-bam`.
//!
//! Run with:
//! `cargo run --release -p noodles-bam-par --example noodles_api <in.bam> <out.bam> <region>`
//! The input needs a `.bai` or `.csi` index next to it.

use std::{env, fs::File};

use noodles_bam_par as bam;
use noodles_core::Region;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let usage = "usage: noodles_api <in.bam> <out.bam> <region>";
    let src = args.next().ok_or(usage)?;
    let dst = args.next().ok_or(usage)?;
    let region: Region = args.next().ok_or(usage)?.parse()?;

    let mut reader = bam::io::indexed_reader::Builder::default().build_from_path(&src)?;
    let header = reader.read_header()?;

    // The whole file, in file order.
    let mut total = 0u64;
    for result in reader.records() {
        result?;
        total += 1;
    }

    // One region, written to a new file.
    let mut writer = bam::io::Writer::new(File::create(&dst)?);
    writer.write_header(&header)?;
    let mut written = 0u64;
    for result in reader.query(&header, &region)?.records() {
        writer.write_record(&header, &result?)?;
        written += 1;
    }
    writer.try_finish()?;

    println!("{src}: {total} records, {written} written to {dst} from {region}");
    Ok(())
}
