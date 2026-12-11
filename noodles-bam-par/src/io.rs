//! BAM I/O with the API of [`noodles_bam::io`].
//!
//! [`Reader`], [`IndexedReader`] and [`Writer`] have the methods of the types of the same name in
//! `noodles_bam::io`, so `use noodles_bam_par as bam;` can replace `use noodles_bam as bam;`. They
//! inflate and deflate on a thread pool and return the same records. The one method that
//! `noodles-bam` does not have is `parallel()` on the readers of a [`File`]: it
//! returns a [`ParallelReader`] over the same file, with the extra
//! parallel methods.
//!
//! # Examples
//!
//! ```
//! use noodles_bam_par as bam;
//! use noodles_sam::{self as sam, alignment::io::Write as _};
//!
//! let header = sam::Header::default();
//!
//! let mut writer = bam::io::Writer::new(Vec::new());
//! writer.write_header(&header)?;
//! writer.write_record(&header, &bam::Record::default())?;
//! let data = writer.into_inner().finish()?;
//!
//! let mut reader = bam::io::Reader::new(&data[..]);
//! reader.read_header()?;
//! assert_eq!(reader.records().count(), 1);
//! # Ok::<_, std::io::Error>(())
//! ```

pub mod indexed_reader;
pub mod reader;
pub mod writer;

#[cfg(unix)]
use std::sync::Arc;
use std::{fs::File, io};

pub use self::{indexed_reader::IndexedReader, reader::Reader, writer::Writer};
#[cfg(unix)]
use crate::ParallelReaderBuilder;
use crate::{ParallelReader, bgzf};
use noodles_bam::Index as BamIndex;

/// Builds the [`ParallelReader`] behind `parallel()`.
///
/// It reads the file by position (the file offset that `reader` reads from is never moved),
/// uses the pool and CRC setting of `reader`, and the index if there is one.
#[cfg(unix)]
pub(crate) fn parallel_reader(
    reader: &bgzf::Reader<File>,
    index: Option<std::sync::Arc<BamIndex>>,
) -> io::Result<ParallelReader> {
    let file = Arc::new(reader.get_ref().try_clone()?);
    let mut builder = ParallelReaderBuilder::from_file(file).verify_crc(reader.verifies_crc());
    if let Some(pool) = reader.pool() {
        builder = builder.thread_pool(Arc::clone(pool));
    }
    builder = match index {
        Some(index) => builder.index(index),
        None => builder.allow_unindexed(true),
    };
    builder.build()
}

/// `parallel()` is not available off Unix: reading by position there moves the file offset that
/// the reader shares with its clones.
#[cfg(not(unix))]
pub(crate) fn parallel_reader(
    _reader: &bgzf::Reader<File>,
    _index: Option<std::sync::Arc<BamIndex>>,
) -> io::Result<ParallelReader> {
    Err(io::Error::new(
        io::ErrorKind::Unsupported,
        "parallel() is only available on Unix",
    ))
}
