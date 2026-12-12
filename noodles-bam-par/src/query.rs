//! Region queries with the names of `noodles-bam`: [`ParallelReader::query`] returns a [`Query`].

use std::{fmt, io};

use noodles_bam as bam;
use noodles_core::Region;

use crate::{
    ParRecords, ParallelReader,
    planner::RegionTask,
    reader::{ParallelBamRecords, ParallelRawRecords},
};

/// The records of a region, in file order, as `noodles_bam::io::reader::Query` returns them.
///
/// It is created by [`ParallelReader::query`]. The records are the ones of the stock query,
/// limited by the filter of the reader, and in the same order. Inflating, checking and decoding
/// run on the pool of the reader, ahead of the consumer, with bounded memory. A region that is
/// one small task is read on the calling thread, so tiny queries do not pay for the pool.
///
/// There are three ways to read it, and they do not mix: [`Self::read_record`] reads one record
/// at a time into a record that you reuse, [`Self::records`] and [`Self::raw_records`] go on
/// from where [`Self::read_record`] stopped, and [`Self::par_records`] always starts at the first
/// record.
///
/// A region of a whole reference sequence (no start and no end) also returns the records that
/// have the reference sequence but no position, as stock `noodles-bam` does. Which of them are
/// found depends on the chunks of the index, as it does in stock. In a coordinate-sorted file
/// they come first on their reference sequence, and they are only looked for in the first task
/// of the region.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::{ParallelReader, bam};
///
/// let fast = ParallelReader::open("sample.bam")?;
/// let region = "sq0:8-13".parse()?;
///
/// let mut query = fast.query(&region)?;
/// let mut record = bam::Record::default();
///
/// while query.read_record(&mut record)? != 0 {
///     // ...
/// }
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
#[must_use = "a query reads nothing until its records are pulled"]
pub struct Query<'a> {
    reader: &'a ParallelReader,
    tasks: Vec<RegionTask>,
    unplaced: bool,
    /// The records, once the first one was asked for.
    started: Option<ParallelBamRecords<'a>>,
}

impl fmt::Debug for Query<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Query")
            .field("tasks", &self.tasks.len())
            .field("unplaced", &self.unplaced)
            .field("started", &self.started.is_some())
            .finish_non_exhaustive()
    }
}

impl<'a> Query<'a> {
    pub(crate) fn new(reader: &'a ParallelReader, region: &Region) -> io::Result<Self> {
        let (tasks, unplaced) = reader.plan_query(region)?;
        Ok(Self {
            reader,
            tasks,
            unplaced,
            started: None,
        })
    }

    /// The records, started if they were not (the tasks are copied, so that
    /// [`Self::par_records`] still has them).
    fn start(&mut self) -> &mut ParallelBamRecords<'a> {
        let (reader, unplaced) = (self.reader, self.unplaced);
        let tasks = &self.tasks;
        self.started.get_or_insert_with(|| {
            ParallelBamRecords::new(ParallelRawRecords::for_tasks(
                reader,
                tasks.clone(),
                unplaced,
            ))
        })
    }

    /// The records, started if they were not, moving the tasks.
    fn into_started(self) -> ParallelBamRecords<'a> {
        match self.started {
            Some(started) => started,
            None => ParallelBamRecords::new(ParallelRawRecords::for_tasks(
                self.reader,
                self.tasks,
                self.unplaced,
            )),
        }
    }

    /// Reads the next record into `record` (its buffer is reused, so nothing is allocated per
    /// record once it has grown to the largest record) and returns the block size of the
    /// record, like `read_record` of `noodles-bam`. It returns 0 at the end of the region.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, bam};
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    /// let region = "sq0:8-13".parse()?;
    /// let mut query = fast.query(&region)?;
    /// let mut record = bam::Record::default();
    ///
    /// while query.read_record(&mut record)? != 0 {
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The errors of [`ParallelRawRecords`] (a damaged BGZF block, a malformed record, a failing
    /// source, a cancelled [`CancelToken`](crate::CancelToken) as `Interrupted`). The records
    /// before the failure are returned first, then the error once, then 0.
    pub fn read_record(&mut self, record: &mut bam::Record) -> io::Result<usize> {
        self.start().read_record(record)
    }

    /// Reads the next record into `record` as a [`RawRecord`](crate::RawRecord), which is cheaper
    /// to fill than a [`bam::Record`], and returns the block size of the record. It returns 0 at
    /// the end of the region. It goes on from where [`Self::read_record`] stopped.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RawRecord};
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    /// let region = "sq0:8-13".parse()?;
    /// let mut query = fast.query(&region)?;
    /// let mut record = RawRecord::default();
    ///
    /// while query.read_raw_record(&mut record)? != 0 {
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The same as [`Self::read_record`].
    pub fn read_raw_record(&mut self, record: &mut crate::RawRecord) -> io::Result<usize> {
        self.start().read_raw_record(record)
    }

    /// Returns an iterator over the records, in file order.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::ParallelReader;
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    /// let region = "sq0:8-13".parse()?;
    ///
    /// for result in fast.query(&region)?.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The iterator yields the errors described at [`ParallelRawRecords`].
    pub fn records(self) -> ParallelBamRecords<'a> {
        self.into_started()
    }

    /// Returns an iterator over the records as [`RawRecord`](crate::RawRecord)s, which are cheaper
    /// to make than a [`bam::Record`], in file order.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::{ParallelReader, RecordRefExt};
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    /// let region = "sq0:8-13".parse()?;
    ///
    /// for result in fast.query(&region)?.raw_records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The iterator yields the errors described at [`ParallelRawRecords`].
    pub fn raw_records(self) -> ParallelRawRecords<'a> {
        self.into_started().into_raw()
    }

    /// Returns a rayon [`ParallelIterator`](rayon::iter::ParallelIterator) over the records, for
    /// work that costs more than reading the record. It always starts at the first record of the
    /// region, whatever was read before.
    ///
    /// `collect` returns the records in file order, and `any`, `find_any`, `try_for_each` and an
    /// error stop the reading early. See [`ParRecords`].
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use std::io;
    /// use noodles_bam_par::ParallelReader;
    /// use rayon::prelude::*;
    ///
    /// let fast = ParallelReader::open("sample.bam")?;
    /// let region = "sq0:8-13".parse()?;
    ///
    /// let lengths: Vec<usize> = fast
    ///     .query(&region)?
    ///     .par_records()
    ///     .map(|result| Ok(result?.sequence().len()))
    ///     .collect::<io::Result<_>>()?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// This does not fail up front. See [`ParallelReader::par_records`] for what the items are
    /// when the reader is cancelled.
    pub fn par_records(self) -> ParRecords<'a> {
        ParRecords::tasks(self.reader, self.tasks, self.unplaced)
    }
}
