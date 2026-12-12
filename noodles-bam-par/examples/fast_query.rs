//! The fast API: `ParallelReader` has the names of `noodles-bam` and reads ahead on a thread pool.
//!
//! Run with: `cargo run --release -p noodles-bam-par --example fast_query <in.bam> <region>`
//! The input needs a `.bai` or `.csi` index next to it.

use std::{env, io};

use noodles_bam_par::{ParallelReader, bam, rayon::prelude::*};
use noodles_core::Region;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let mut args = env::args().skip(1);
    let usage = "usage: fast_query <in.bam> <region>";
    let src = args.next().ok_or(usage)?;
    let region: Region = args.next().ok_or(usage)?.parse()?;

    // Or `bam::io::IndexedReader::...build_from_path(..)?.parallel()?` from a noodles reader.
    let fast = ParallelReader::open(&src)?;

    // 1. An iterator, as `query(..).records()` in noodles-bam. Records come in file order.
    let mut records = 0u64;
    for result in fast.query(&region)?.records() {
        result?;
        records += 1;
    }

    // 2. `read_record` reuses one record. It returns 0 at the end of the region.
    let mut query = fast.query(&region)?;
    let mut record = bam::Record::default();
    let mut bases = 0usize;
    while query.read_record(&mut record)? != 0 {
        bases += record.sequence().len();
    }

    // 3. `par_records` is a rayon iterator, for heavy work per record. `collect` keeps file
    // order, and an error is an item, so `collect::<io::Result<_>>` returns it.
    let lengths: Vec<usize> = fast
        .query(&region)?
        .par_records()
        .map(|result| Ok(result?.sequence().len()))
        .collect::<io::Result<_>>()?;
    assert_eq!(lengths.iter().sum::<usize>(), bases);

    println!("{region}: {records} records, {bases} bases");
    Ok(())
}
