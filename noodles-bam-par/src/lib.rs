//! **noodles-bam-par** reads and writes BAM files on all cores. It sits next to [`noodles_bam`]
//! (which it does not change), has its API, and returns the same records. It has two layers:
//!
//! - the **noodles API**: [`io::Reader`], [`io::IndexedReader`] and [`io::Writer`] are drop-ins for
//!   the types of `noodles_bam::io`, with the same methods and the same records;
//! - the **fast API**: [`ParallelReader`] reads, queries, writes and piles up on a thread pool,
//!   with methods that the noodles types do not have.
//!
//! # I want to ...
//!
//! | I want to | Use |
//! |---|---|
//! | Read a whole file | [`ParallelReader::records`] (a loop), [`ParallelReader::par_records`] (rayon), [`ParallelReader::par_fold_records`] (light work) |
//! | Query one region | [`ParallelReader::query`] (a loop), [`ParallelReader::par_query_fold`] (light work) |
//! | Query many regions | [`ParallelReader::par_fetch_regions`], [`ParallelReader::par_fetch_regions_fold`] |
//! | Filter records | [`ParallelReaderBuilder::filter`] with a [`RecordFilter`] |
//! | Write or convert | [`io::Writer`], [`ParallelWriter`], [`ParallelReader::par_filter_to_writer`], [`ParallelReader::par_query_to_writer`] |
//! | Read `stdin` or a pipe | [`StreamReader`] |
//! | Depth per base | [`ParallelReader::par_depth`] (one region), [`ParallelReader::par_depth_windows`] (many windows or regions) |
//! | Pileup columns | [`ParallelReader::pileup`] (see [`PileupQuery`]) |
//! | Tumor and normal, cohorts | [`MultiBamReader::par_pileup`] (a region), [`MultiBamReader::par_pileup_sites`] (sites); independent BAMs: see the cohort example below |
//! | Pileup at VCF sites | [`ParallelReader::par_pileup_sites`] |
//! | Cancel a run, show progress | [`CancelToken`], [`Progress`] |
//!
//! Examples of each are below.
//!
//! # The noodles API
//!
//! Write `use noodles_bam_par as bam;` where you wrote `use noodles_bam as bam;`.
//! [`io::Reader`], [`io::IndexedReader`], [`io::Writer`] and [`bgzf::Reader`] have the methods of the
//! types of the same names in `noodles_bam::io` and `noodles_bgzf::io`. They inflate and deflate on a
//! thread pool (the global rayon pool, unless you choose another).
//!
//! Read a whole file:
//!
//! ```no_run
//! use std::fs::File;
//! use noodles_bam_par as bam;
//!
//! let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
//! let header = reader.read_header()?;
//!
//! for result in reader.records() {
//!     let record = result?;
//!     // ...
//! }
//! # Ok::<_, std::io::Error>(())
//! ```
//!
//! Read a region (needs a `.bai` or `.csi` next to the file) and write it to a new file:
//!
//! ```no_run
//! use std::fs::File;
//! use noodles_bam_par as bam;
//!
//! let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("in.bam")?;
//! let header = reader.read_header()?;
//! let region = "chr20:100000-200000".parse()?;
//!
//! let mut writer = bam::io::Writer::new(File::create("out.bam")?);
//! writer.write_header(&header)?;
//! for result in reader.query(&header, &region)?.records() {
//!     writer.write_record(&header, &result?)?;
//! }
//! writer.try_finish()?;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! # Going faster
//!
//! [`ParallelReader`] has the same names (`records`, `query`, `read_record`). It reads and decodes
//! ahead on the pool. Open it from a path, or call `parallel()` on an `io`
//! reader of a file (Unix). It needs no index to open; calls that need one return `NotFound`.
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, bam};
//!
//! let fast = ParallelReader::open("sample.bam")?;
//!
//! // The whole file, in file order. Always starts at the first record.
//! for result in fast.records() {
//!     let record = result?;
//!     // ...
//! }
//!
//! // A region, in file order. Reuse one record with `read_record`, as in noodles-bam.
//! let region = "chr20:100000-200000".parse()?;
//! let mut query = fast.query(&region)?;
//! let mut record = bam::Record::default();
//! while query.read_record(&mut record)? != 0 {
//!     // ...
//! }
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! `records()` hands records to one thread, so heavy work per record does not speed up. For that, use
//! [`ParallelReader::par_records`]: a rayon `ParallelIterator` over `io::Result<bam::Record>` (rayon
//! is re-exported as `noodles_bam_par::rayon`). `collect` returns the records in file order, and `any`,
//! `try_for_each` and an error stop the reading early. Errors are items: collect into
//! `io::Result<_>` or use `try_for_each`, and do not `filter` or `flatten` them away.
//!
//! ```no_run
//! use std::io;
//! use noodles_bam_par::{ParallelReader, rayon::prelude::*};
//!
//! let fast = ParallelReader::open("sample.bam")?;
//! let lengths: Vec<usize> = fast
//!     .par_records()
//!     .map(|result| Ok(result?.sequence().len()))
//!     .collect::<io::Result<_>>()?;
//! # Ok::<_, io::Error>(())
//! ```
//!
//! For light work per record, the closures are usually the fastest: they get a zero-copy [`RecordRef`] and
//! copy nothing. They return one value per chunk, task or thread, which you merge.
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RecordFilter};
//!
//! let reader = ParallelReader::builder("sample.bam")
//!     .filter(RecordFilter::mapped_primary().min_mapq(20))
//!     .build()?;
//!
//! let per_chunk = reader.par_fold_records(
//!     || (0u64, 0u64),
//!     |(reads, bases), rec| {
//!         *reads += 1;
//!         *bases += rec.sequence().len() as u64;
//!         Ok(())
//!     },
//! )?;
//! let (reads, bases) = per_chunk.iter().fold((0u64, 0u64), |a, b| (a.0 + b.0, a.1 + b.1));
//! # let _ = (reads, bases);
//! # Ok::<_, std::io::Error>(())
//! ```
//!
//! ## Which to use
//!
//! | You want | Use | Order of the results |
//! |---|---|---|
//! | A loop, as in `noodles-bam` | [`ParallelReader::records`], [`ParallelReader::query`] (`.records()`, `read_record`) | file order |
//! | Heavy work per record, with rayon | [`ParallelReader::par_records`], [`Query::par_records`] | `collect` keeps file order; closures run in no fixed order |
//! | Light work, whole file (usually fastest) | [`ParallelReader::par_fold_records`] | one value per chunk, in file order |
//! | Light work, one region (usually fastest) | [`ParallelReader::par_query_fold`] | one value per task, in genomic order |
//! | Light work, many regions (usually fastest) | [`ParallelReader::par_fetch_regions`] | one value per task, sorted by contig and start (not in the order of your slice; [`TargetRegion::original_index`] is the index in it) |
//! | The same, one accumulator per thread | [`ParallelReader::par_fetch_regions_fold`] | one value per worker thread; which records each holds is not fixed, so merge in any order |
//! | A loop, raw fields only (no decode into `bam::Record`; the fastest loop) | [`ParallelReader::raw_records`] with [`ParallelRawRecords::read_raw_record`], reusing one [`RawRecord`] | file order |
//! | Many independent BAMs (a cohort, no lockstep) | one shared pool ([`ParallelReaderBuilder::thread_pool`]) and `readers.par_iter()` calling [`ParallelReader::par_pileup_sites_fold`], [`ParallelReader::par_fold_records`] or [`ParallelReader::par_fetch_regions_fold`] per reader (example below) | the order of that call, per reader |
//!
//! The number of chunks and tasks depends on the file, the region and the thread count: merge the
//! values, do not index them. `par_query_fold` and `par_fetch_regions` take zero-copy closures like
//! `par_fold_records`.
//!
//! Common mistakes:
//!
//! 1. Open one [`ParallelReader`] and reuse it: opening reads the index. `.threads(n)` makes a
//!    private pool for that reader; to read many BAMs, share one pool with
//!    [`ParallelReaderBuilder::thread_pool`].
//! 2. Do not call `par_query` or `par_pileup` in a loop over many small regions. Pass all regions
//!    once to [`ParallelReader::par_fetch_regions`] or [`ParallelReader::par_pileup_sites`].
//! 3. Keep the CRC32 check on (`verify_crc(true)` is the default).
//!
//! # Other tasks
//!
//! Filter to a new BAM without decoding the records ([`ParallelWriter`] is the parallel writer; use
//! `par_query_to_writer` for regions, and `write_raw_record` to copy records yourself). Input blocks
//! that are kept whole are copied without deflating again:
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, ParallelWriter, RecordFilter};
//!
//! let reader = ParallelReader::builder("in.bam")
//!     .filter(RecordFilter::mapped_primary().min_mapq(20))
//!     .build()?;
//! let mut writer = ParallelWriter::from_path("out.bam")?;
//! writer.write_header(reader.header())?;
//! let kept = reader.par_filter_to_writer(&mut writer, |_rec| Ok(true))?; // your test instead of `true`
//! writer.finish()?;
//! # let _ = kept;
//! # Ok::<_, std::io::Error>(())
//! ```
//!
//! Read from `stdin`, a pipe or a socket ([`StreamReader`], any `std::io::Read`):
//!
//! ```no_run
//! use noodles_bam_par::StreamReader;
//!
//! let mut stream = StreamReader::new(std::io::stdin().lock())?;
//! let mut n = 0u64;
//! stream.for_each_record(|_rec| {
//!     n += 1;
//!     Ok(())
//! })?;
//! # Ok::<_, std::io::Error>(())
//! ```
//!
//! Many regions (a BED file, batched VCF sites) in one call, so shared BGZF blocks inflate once:
//!
//! ```no_run
//! use noodles_bam_par::ParallelReader;
//! use noodles_core::Region;
//!
//! let reader = ParallelReader::open("sample.bam")?;
//! let regions: Vec<Region> = vec!["chr20:100000-101000".parse()?, "chr20:101500-102000".parse()?];
//! let per_thread = reader.par_fetch_regions_fold(&regions, || 0u64, |n, _task, stream| {
//!     stream.for_each_record(|_region_index, _rec| {
//!         *n += 1;
//!         Ok(())
//!     })
//! })?;
//! let total: u64 = per_thread.iter().sum();
//! # let _ = total;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! Depth and `pysam`-style pileup columns. The filter below is the default set of `samtools depth`,
//! `samtools mpileup` and `pysam`: they drop `UNMAP`, `SECONDARY`, `QCFAIL` and `DUP` reads, but not
//! `SUPPLEMENTARY` ones, which [`RecordFilter::mapped_primary`] also drops.
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, RecordFilter};
//! use noodles_core::Region;
//! use noodles_sam::alignment::record::Flags;
//!
//! let region: Region = "chr20:1-1000000".parse()?;
//! let reader = ParallelReader::builder("sample.bam")
//!     .filter(RecordFilter::all().exclude_flags(
//!         Flags::UNMAPPED | Flags::SECONDARY | Flags::QC_FAIL | Flags::DUPLICATE,
//!     ))
//!     .build()?;
//!
//! let depths: Vec<u32> = reader.par_depth(&region)?; // one value per base of the region
//!
//! let columns = reader
//!     .pileup(&region)
//!     .min_base_quality(20)
//!     .skip_empty(true)
//!     .map(|col| Ok((col.pos(), col.depth())))?;
//! # let _ = (depths, columns);
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! `PileupConfig::max_depth` follows `rust-htslib` and `pysam` (`fetch(region)` + `pileup()`
//! with `set_max_depth`) for each region or site, so a column can be deeper than `max_depth`
//! (see [`PileupConfig`]). `par_depth` applies no `max_depth` and no base-quality filter.
//!
//! Which pileup API:
//!
//! | You want | Use |
//! |---|---|
//! | Columns of one region | `reader.pileup(&region).map(..)` / `.for_each(..)` / `.reduce(..)` |
//! | Many regions | [`reader.pileup_regions(&regions)`](ParallelReader::pileup_regions) |
//! | Only some sites (VCF) | [`par_pileup_sites`](ParallelReader::par_pileup_sites) / [`par_pileup_sites_fold`](ParallelReader::par_pileup_sites_fold) |
//! | Your own windows, per-window state | [`par_pileup_windows`](ParallelReader::par_pileup_windows) / [`par_pileup_windows_fold`](ParallelReader::par_pileup_windows_fold) |
//! | Depth only | [`par_depth`](ParallelReader::par_depth) (one region) / [`par_depth_windows`](ParallelReader::par_depth_windows) (many windows or regions) |
//! | Tumor/normal, cohorts | [`MultiBamReader::par_pileup`] (a region), [`MultiBamReader::par_pileup_sites`] (sites) and its siblings; independent BAMs: one pool and a `_fold` call per reader (see the cohort example below) |
//!
//! Columns at the sites of a VCF only (nearby sites share BGZF blocks, so pass them all at once).
//! Write a site as `chr20:100000-100000`: `chr20:100000` alone is the region from that position to
//! the end of the contig in noodles.
//!
//! ```no_run
//! use noodles_bam_par::{ParallelReader, PileupConfig};
//! use noodles_core::Region;
//!
//! let reader = ParallelReader::open("sample.bam")?;
//! let sites: Vec<Region> = vec!["chr20:100000-100000".parse()?, "chr20:250000-250000".parse()?];
//!
//! // One `Vec` per task, in genomic order.
//! let per_task = reader.par_pileup_sites(&sites, PileupConfig::default(), Vec::new, |acc, col| {
//!     acc.push((col.pos(), col.depth()));
//!     Ok(())
//! })?;
//! let columns: Vec<(usize, usize)> = per_task.into_iter().flatten().collect();
//! # let _ = columns;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! Tumor and normal, or any cohort, in lockstep ([`MultiBamReader`]):
//!
//! ```no_run
//! use noodles_bam_par::{MultiBamReader, ParallelReader, PileupConfig, RecordFilter};
//! use noodles_core::Region;
//!
//! let region: Region = "chr20:1-1000000".parse()?;
//! let filter = RecordFilter::mapped_primary();
//! let tumor = ParallelReader::builder("tumor.bam").filter(filter).build()?;
//! let normal = ParallelReader::builder("normal.bam").filter(filter).build()?;
//! let multi = MultiBamReader::new(vec![tumor, normal])?; // sample 0 = tumor, 1 = normal
//!
//! multi.par_pileup(&region, PileupConfig::default().with_min_base_quality(20), |col| {
//!     let _tumor_depth = col.sample(0).depth();
//!     let _normal_depth = col.sample(1).depth();
//!     Ok(())
//! })?;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! Many independent BAMs (a cohort whose samples do not need to meet in one column): open every
//! reader on one shared pool and run one `_fold` call per reader inside it. Use [`MultiBamReader`]
//! only when the columns of all samples must meet:
//!
//! ```no_run
//! use std::{io, sync::Arc};
//! use noodles_bam_par::{ParallelReader, PileupConfig, rayon::{ThreadPoolBuilder, prelude::*}};
//! use noodles_core::Region;
//!
//! let pool = Arc::new(ThreadPoolBuilder::new().num_threads(12).build()?);
//! let readers = ["a.bam", "b.bam", "c.bam"]
//!     .iter()
//!     .map(|path| ParallelReader::builder(path).thread_pool(Arc::clone(&pool)).build())
//!     .collect::<io::Result<Vec<_>>>()?;
//! let sites: Vec<Region> = vec!["chr20:100000-100000".parse()?, "chr20:250000-250000".parse()?];
//!
//! // One total per BAM, in the order of `readers`.
//! let totals: Vec<u64> = pool.install(|| {
//!     readers
//!         .par_iter()
//!         .map(|reader| {
//!             let per_thread = reader.par_pileup_sites_fold(&sites, PileupConfig::default(), || 0u64, |n, col| {
//!                 *n += col.depth() as u64;
//!                 Ok(())
//!             })?;
//!             Ok(per_thread.iter().sum())
//!         })
//!         .collect::<io::Result<_>>()
//! })?;
//! # let _ = totals;
//! # Ok::<_, Box<dyn std::error::Error>>(())
//! ```
//!
//! Cancel a run from another thread and watch its progress:
//!
//! ```no_run
//! use std::{io, thread, time::Duration};
//! use noodles_bam_par::{CancelToken, ParallelReader, Progress};
//!
//! let token = CancelToken::new();
//! let progress = Progress::new();
//! let reader = ParallelReader::builder("sample.bam")
//!     .cancel_token(token.clone())
//!     .progress(progress.clone())
//!     .build()?;
//!
//! let watcher = thread::spawn({
//!     let progress = progress.clone();
//!     move || {
//!         thread::sleep(Duration::from_secs(10));
//!         println!("{} records so far", progress.snapshot().records_passed);
//!         token.cancel();
//!     }
//! });
//!
//! for result in reader.records() {
//!     match result {
//!         Ok(_record) => {}
//!         Err(e) if e.kind() == io::ErrorKind::Interrupted => break, // cancelled
//!         Err(e) => return Err(e),
//!     }
//! }
//! # watcher.join().unwrap();
//! # Ok::<_, io::Error>(())
//! ```
//!
//! # Coming from noodles-bam
//!
//! The `io` readers and writer are the same in these things: the method names and signatures, the
//! records and their order, and the iterator types (`Query`, `Records` and `RecordBufs` are
//! `noodles-bam`'s own). What differs:
//!
//! | | `noodles-bam` | `noodles-bam-par` |
//! |---|---|---|
//! | File ends inside a BGZF block header (1 to 17 bytes) | clean end | `UnexpectedEof` |
//! | Random bytes that are not BGZF | `InvalidData` or `UnexpectedEof` | `InvalidData` |
//! | Damaged block that inflates to fewer bytes than its size field says | CRC32 also over the leftover bytes of its buffer, so it can pass | `InvalidData` |
//! | Reading after a read error | may keep returning errors | reports the end until the next seek |
//! | `seek_with_index` with a `SeekFrom` other than `Start` | panics | `Unsupported` |
//! | `io::Writer<W>` | generic over the BGZF writer | generic over the sink `W`; `get_ref`, `get_mut` and `into_inner` return a [`ParallelWriter`], and `into_inner().finish()` returns the sink |
//! | `Writer::finish` of `sam::alignment::io::Write` | does nothing | seals the file |
//! | A writer that failed, then dropped | n/a | never writes the EOF marker |
//! | `io::writer::Builder::build_from_path` | wraps the file in a `BufWriter` | `Writer<File>` without one |
//! | Threads | no setting in the `io` builders | none either: build a [`bgzf::Reader`] with [`bgzf::Builder`] and use `Reader::from_bgzf` (`Reader::from` works too, but its region queries read ahead past the region), or call inside `ThreadPool::install` |
//! | Query of a damaged file | fails if a block of its index chunks is damaged | `IndexedReader::query` reads other byte ranges: it ends cleanly, with all records of the region, where stock fails on damage behind it, and it can fail on damage just before the region that stock does not read. A file cut exactly between two records ends cleanly in both |
//! | Query over a CSI built by `noodles-csi` | can lose reads | `IndexedReader::query` finds them; `Reader::query` takes any `BinningIndex` and loses them like stock |
//! | `parallel()` (new) | none | Unix only; `Unsupported` for an index that is not a BAI, a CSI or a `noodles_bam::Index` |
//! | `bgzf::Builder::build_from_reader` | n/a | returns `io::Result` |
//!
//! `ParallelReader` is not a stream with a position, so:
//!
//! | | `noodles-bam` | `noodles-bam-par` |
//! |---|---|---|
//! | `records()` | continues from the current position | always starts at the first record |
//! | `query_unmapped()` | records flagged unmapped from the last index position | the same records ([`ParallelReader::query_unmapped`]); `UnexpectedEof` if the file ends before that position |
//! | `par_unmapped*` | n/a | only records with no reference sequence |
//! | Broken record in an undamaged block | too short for its own fields: `UnexpectedEof`; contig number not in the header: `query` leaves it out; invalid CIGAR operation: `query` of a region with bounds fails | too short: `InvalidData`, unless the reader's filter or `query_unmapped` leaves the record out; contig number not in the header: `InvalidData` in `query` and every other region call, as in htslib; invalid CIGAR operation: `query` can return the record if it starts in the region |
//! | Open without an index | `IndexedReader` needs one | opens; calls that need an index return `NotFound` |
//! | Cancelled run | n/a | `Interrupted` |
//! | `RecordFilter` of the reader | n/a | limits `records`, `query`, `par_records` and every `par_*` |
//!
//! Old names still work (they are deprecated, and forward to the new ones):
//!
//! | Old | New |
//! |---|---|
//! | `ParallelReader::bam_records()?` | [`ParallelReader::records`] (no `?`: a setup error is the first item) |
//! | `ParallelBamRecords::next_into(&mut rec)` (`bool`) | `read_record(&mut rec)` (block size, 0 at the end) |
//! | `ParallelRawRecords::next_into(&mut rec)` (`bool`) | `read_raw_record(&mut rec)` |
//! | `StreamReader::next_bam_record(&mut rec)` (`bool`) | [`StreamReader::read_record`] |
//! | `StreamReader::next_raw_record_into(&mut rec)` (`bool`) | [`StreamReader::read_raw_record`] |
//!
//! # Errors and cancellation
//!
//! Every call returns `io::Result`. A damaged BGZF block or a bad CRC32 is `InvalidData`, a missing
//! index is `NotFound`. A region with an unknown contig name, or with start after end, is
//! `InvalidInput`; a region that starts past the end of its contig selects nothing (as in
//! `noodles-bam` and htslib), and an end past the contig is clamped.
//!
//! A file that was cut inside a block is `UnexpectedEof`. So is one that ends before a position that
//! the index gives for a region or for the unmapped reads (`query_unmapped`, `par_unmapped*`). A read
//! of the whole file can't tell that a file was cut exactly between two blocks, as in `noodles-bam`.
//!
//! These broken records are `InvalidData`:
//!
//! - A record that is too short for its own fields.
//! - In the region calls, a record whose contig number the header does not have: the rest of the
//!   region may follow it.
//! - In the calls that read the whole file or the unmapped reads, a record that runs past the start
//!   of the next chunk, because its size field is too large: the reads that it covers would be lost.
//!   Without an index, and inside long parts of the file that the index does not divide, the chunk
//!   starts are found by looking for records that follow each other. If a read carries whole BAM
//!   records in an array, such a start can be wrong, and the call fails with this error on a valid
//!   file: use [`StreamReader`], which reads in file order.
//!
//! The first two are not checked in records that the reader's filter drops, nor in the mapped records
//! that `query_unmapped` passes over.
//!
//! The iterators (`records`, `query(..).records()`, `raw_records`) deliver every record before a
//! failure, then the error once, then end. [`ParallelReader::par_records`] cannot fail up front:
//! a planning error is its first item, and a failing part of the file is one `Err` item.
//!
//! A [`CancelToken`] (give it to the builder with [`ParallelReaderBuilder::cancel_token`]) stops a
//! run at the next BGZF block.
//!
//! - The iterators, [`StreamReader`] and the writer APIs return [`std::io::ErrorKind::Interrupted`]
//!   (the iterators first deliver the exact records before it). `par_records` yields
//!   `Interrupted` items.
//! - The ordered APIs (`par_chunks_ordered`, ...) deliver a strict prefix and return `Ok`.
//! - The other `par_*` closure APIs only stop early and may return `Ok` with an incomplete
//!   result, so check [`CancelToken::is_cancelled`] afterwards.
//! - The pileup and depth APIs ([`PileupQuery`], the `par_pileup*` methods, `par_depth_windows`)
//!   return `Ok` with the windows or tasks that were complete, which are not always a prefix; a
//!   window cut short is left out, never returned partly filled (see
//!   [`ParallelReader::par_pileup_windows`]). [`ParallelReader::par_depth`] zeroes such windows.
//! - Do not [`reset`](CancelToken::reset) a token while a call that uses it is running.
//!
//! A panic in your closure is re-raised in the thread that made the call; the reader stays usable.
//!
//! # Advanced
//!
//! - Planning: [`ParallelReader::plan_regions`], [`ParallelReader::plan_sites`],
//!   [`ParallelReader::plan_windows`] show the tasks, and [`PlanConfig`] tunes chunk sizes.
//! - Windows: [`ParallelReader::par_windows`] and [`ParallelReader::par_windows_with`] give you
//!   byte-balanced windows ([`WindowTask`]) with disjoint emit intervals.
//! - Ordered streaming: [`ParallelReader::par_chunks_ordered`],
//!   [`ParallelReader::par_fetch_regions_ordered`], [`ParallelReader::par_query_ordered`] and
//!   [`ParallelReader::par_windows_ordered`] give results to your consumer in order, with at most
//!   `max_in_flight` buffered.
//! - Your own byte source (S3, HTTP ranges, memory): implement [`ReadAt`] and use
//!   [`ParallelReader::from_source`].
//! - [`IoMode`]: `Pread` (the default) or `Mmap`.
//! - [`Progress`]: counters of a run (blocks inflated, records passed and filtered, pileup restarts).
//! - Pileup: [`ParallelReader::par_pileup_sites`] and [`ParallelReader::par_pileup_windows`] return one
//!   value per task or window, in genomic order; their `_fold` versions (also on [`MultiBamReader`])
//!   return one value per worker thread, in no fixed order. See [`PileupConfig`].
//! - Records: [`RecordRefExt`] (alignment end, aux tags, sequence and quality decoding; on
//!   [`RecordRef`], [`Record`] and [`RawRecord`]). Its fast methods are `alignment_end_fast`,
//!   `decode_sequence_into` and `decode_quality_ascii_into`: they allocate nothing per record (the
//!   decoders fill a buffer that you reuse). [`RecordFilter`] is checked on the raw record header.
//! - Writing: [`ParallelWriterBuilder`] (compression level, threads, pool, `recompress`).
//! - BGZF: [`bgzf::Reader`] and [`bgzf::Builder`] (threads, pool, CRC check, read-ahead).
//! - Tails: [`ParallelReader::par_unmapped`] reads the records with no reference sequence.
//!
//! Speed numbers, with their sources, are in `BENCHMARKS.md` next to this crate's `Cargo.toml`.

#![warn(missing_debug_implementations)]

mod admission;
// `aux.rs` is a reserved file name on Windows, so the file is `aux_tags.rs`; the path of the module
// stays `noodles_bam_par::aux`.
#[path = "aux_tags.rs"]
pub mod aux;
pub mod bgzf;
pub mod block_stream;
pub mod ext;
pub mod filter;
pub mod io;
pub mod multi;
pub mod ordered;
pub mod par_records;
mod passthrough;
pub mod pileup;
pub mod planner;
pub mod progress;
pub mod query;
pub mod raw_record;
pub mod reader;
pub mod stream_reader;
pub mod sync;
mod unindexed_jobs;
pub mod writer;

#[cfg(test)]
mod tests;

pub use noodles_bam as bam;
/// The `rayon` that the parallel iterators and the pool arguments of this crate use (the `par_*`
/// iterators implement its `ParallelIterator`), so that the version never has to be matched.
pub use rayon;
// What `use noodles_bam_par as bam;` needs next to `io`: the types and modules of `noodles_bam`.
pub use noodles_bam::{Index, Record, RecordRef, bai, fs, index, record};

pub use self::{
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    block_stream::{BlockStream, IoMode, ReadAt},
    ext::RecordRefExt,
    filter::RecordFilter,
    multi::{MultiBamReader, MultiPileupColumn, MultiWindowStreams, MultiWindowTask, PerBamWindow},
    par_records::ParRecords,
    pileup::{Indel, PileupColumn, PileupConfig, PileupSegment, PileupSegments},
    planner::{
        ByteChunk, PlanConfig, PlanStats, RegionTask, TargetRegion, WindowTask, merge_bgzf_chunks,
        plan_regions, plan_regions_for_sites, plan_whole_file, plan_windows,
    },
    progress::{CancelToken, Progress, ProgressSnapshot},
    query::Query,
    raw_record::RawRecord,
    reader::{
        ChunkStream, ParallelBamRecords, ParallelRawRecords, ParallelReader, ParallelReaderBuilder,
        PileupQuery, RegionRecordStream, WindowRecordStream, discover_associated_index,
    },
    stream_reader::{StreamBamRecords, StreamRawRecords, StreamReader, StreamReaderBuilder},
    sync::plan_unindexed_file,
    writer::{ParallelWriter, ParallelWriterBuilder},
};
