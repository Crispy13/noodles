//! [`ParRecords`]: a rayon [`ParallelIterator`] over BAM records.

use std::{fmt, io};

use noodles_bam as bam;
use rayon::iter::{
    ParallelIterator,
    plumbing::{Folder, UnindexedConsumer, UnindexedProducer, bridge_unindexed},
};

use crate::{
    ParallelReader,
    bgzf::INLINE_SPAN_BYTES,
    planner::RegionTask,
    progress::CancelToken,
    raw_record::raw_bytes_to_bam_record_owned,
    reader::{FileJobsFor, PullFactory, PullJob, ScanEnd, plan_pull_file, scan_job},
};

/// What a [`ParRecords`] reads.
#[derive(Clone, Debug)]
enum Source {
    /// Every record of the file (planned when the iterator is driven).
    WholeFile,
    /// The hits of region tasks.
    Tasks {
        tasks: Vec<RegionTask>,
        unplaced: bool,
    },
}

/// A rayon [`ParallelIterator`] over the [`bam::Record`]s of a file or a region.
///
/// It is created by [`ParallelReader::par_records`] and [`Query::par_records`](crate::Query::par_records).
/// Use it when each record needs real work. It runs on the pool of the reader (on the pool of
/// the calling context if the reader has none), applies the filter of the reader, and works with
/// the usual adaptors:
///
/// - `collect` returns the records in file order, and so does `collect::<io::Result<Vec<_>>>()`.
/// - `any`, `find_any`, `try_for_each` and similar stop the reading early.
/// - Work is split in file chunks (or region tasks) of about 512 KiB compressed, so records are
///   decoded, and your closures run, on every thread of the pool. A file without an index is split
///   in about 8 parts per thread, of 512 KiB to 4 MiB (up to 8 MiB in a file over 2 GiB).
///
/// For work that is lighter than reading a record, use [`ParallelReader::par_fold_records`] or
/// [`ParallelReader::par_query_fold`], which never copy a record. For plain loops use
/// [`ParallelReader::records`].
///
/// # Items and errors
///
/// The items are `io::Result<bam::Record>`: this iterator cannot fail up front. An error while
/// planning the chunks of the index is the first item. A damaged block, a malformed record or a failing source
/// is one `Err` item for each part of the file that failed (the records of that part before the
/// failure are items too). If the [`CancelToken`] of the reader is cancelled, every part that
/// cannot finish gives an `Interrupted` item: a cancelled run is never a short result without an
/// error. A panic in your closure goes to the caller of `collect`, `for_each` and the like, as
/// with any rayon iterator, and the reader stays usable.
///
/// Do not drop the `Err` items: code like `.filter(|result| ...)` or `.flatten()` that discards
/// an `Err` hides a failure and may return a short result as if it were whole. Use
/// `collect::<io::Result<_>>()`, `try_for_each`, `try_fold` or `?` inside `map`.
///
/// # Examples
///
/// ```no_run
/// use std::io;
/// use noodles_bam_par::ParallelReader;
/// use rayon::prelude::*;
///
/// let fast = ParallelReader::open("sample.bam")?;
///
/// fast.par_records().try_for_each(|result| {
///     let record = result?;
///     // heavy work on `record`
///     # let _ = record;
///     Ok::<_, io::Error>(())
/// })?;
/// # Ok::<_, io::Error>(())
/// ```
#[must_use = "a parallel iterator does nothing until it is driven"]
#[derive(Clone)]
pub struct ParRecords<'a> {
    reader: &'a ParallelReader,
    source: Source,
}

impl fmt::Debug for ParRecords<'_> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("ParRecords")
            .field("source", &self.source)
            .finish_non_exhaustive()
    }
}

impl<'a> ParRecords<'a> {
    pub(crate) fn whole_file(reader: &'a ParallelReader) -> Self {
        Self {
            reader,
            source: Source::WholeFile,
        }
    }

    pub(crate) fn tasks(
        reader: &'a ParallelReader,
        tasks: Vec<RegionTask>,
        unplaced: bool,
    ) -> Self {
        let tasks = tasks
            .into_iter()
            .filter(|t| !t.targets.is_empty() && !t.bgzf_chunks.is_empty())
            .collect();
        Self {
            reader,
            source: Source::Tasks { tasks, unplaced },
        }
    }
}

#[cfg(test)]
impl ParRecords<'_> {
    /// The number of jobs of a read of the whole file.
    pub(crate) fn file_jobs(&self) -> usize {
        plan_pull_file(self.reader, FileJobsFor::ParRecords, &CancelToken::new())
            .unwrap()
            .into_pull_jobs()
            .len()
    }
}

/// The jobs of one run, and what every part needs to run them.
struct Run {
    factory: PullFactory,
    jobs: Vec<PullJob>,
}

/// A slice of the jobs of a run.
struct JobProducer<'r> {
    run: &'r Run,
    jobs: &'r [PullJob],
}

impl UnindexedProducer for JobProducer<'_> {
    type Item = io::Result<bam::Record>;

    fn split(self) -> (Self, Option<Self>) {
        if self.jobs.len() < 2 {
            return (self, None);
        }
        let (left, right) = self.jobs.split_at(self.jobs.len() / 2);
        (
            JobProducer {
                run: self.run,
                jobs: left,
            },
            Some(JobProducer {
                run: self.run,
                jobs: right,
            }),
        )
    }

    fn fold_with<F>(self, folder: F) -> F
    where
        F: Folder<Self::Item>,
    {
        let factory = &self.run.factory;
        // The folder moves into `consume` and back, so it lives in an `Option` the closure of
        // the scan can reach.
        let mut folder = Some(folder);
        let mut stream = None;

        for job in self.jobs {
            let current = folder.take().unwrap_or_else(|| unreachable!("put back"));
            if current.full() {
                folder = Some(current);
                break;
            }
            if factory.is_cancelled() {
                folder = Some(current.consume(Err(cancelled())));
                break;
            }
            folder = Some(current);

            if stream.is_none() {
                match factory.stream() {
                    Ok(s) => stream = Some(s),
                    Err(e) => {
                        folder = folder.take().map(|f| f.consume(Err(e)));
                        break;
                    }
                }
            }
            let Some(stream) = stream.as_mut() else {
                break;
            };

            let end = scan_job(stream, job, factory.unplaced(), |raw| {
                let item = raw_bytes_to_bam_record_owned(raw);
                let failed = item.is_err();
                let f = folder
                    .take()
                    .unwrap_or_else(|| unreachable!("put back"))
                    .consume(item);
                let go = !failed && !f.full();
                folder = Some(f);
                Ok(go)
            });
            let current = folder.take().unwrap_or_else(|| unreachable!("put back"));
            match end {
                Ok(ScanEnd::Done) => folder = Some(current),
                Ok(ScanEnd::Stopped) => {
                    // The folder is full, or a record could not be decoded (and was passed on).
                    folder = Some(current);
                    break;
                }
                Ok(ScanEnd::Cancelled) => {
                    folder = Some(if current.full() {
                        current
                    } else {
                        current.consume(Err(cancelled()))
                    });
                    break;
                }
                Err(e) => {
                    folder = Some(if current.full() {
                        current
                    } else {
                        current.consume(Err(e))
                    });
                    break;
                }
            }
        }

        folder.unwrap_or_else(|| unreachable!("put back"))
    }
}

fn cancelled() -> io::Error {
    io::Error::new(
        io::ErrorKind::Interrupted,
        "operation cancelled; the records read so far are incomplete",
    )
}

impl ParallelIterator for ParRecords<'_> {
    type Item = io::Result<bam::Record>;

    fn drive_unindexed<C>(self, consumer: C) -> C::Result
    where
        C: UnindexedConsumer<Self::Item>,
    {
        let Self { reader, source } = self;

        let (jobs, unplaced, inline) = match source {
            Source::WholeFile => (None, false, false),
            Source::Tasks { tasks, unplaced } => {
                // One small task: a pool round trip would cost more than the read.
                let inline = tasks.len() == 1
                    && tasks
                        .iter()
                        .all(|t| t.estimated_comp_bytes <= INLINE_SPAN_BYTES);
                let jobs: Vec<PullJob> = tasks.into_iter().map(PullJob::Region).collect();
                (Some(jobs), unplaced, inline)
            }
        };
        if jobs.as_ref().is_some_and(Vec::is_empty) {
            return consumer.into_folder().complete();
        }

        let work = move || {
            let call_cancel = CancelToken::new();
            let jobs = match jobs {
                Some(jobs) => jobs,
                None => {
                    // Planning is the first item if it fails.
                    reader.source_ref().advise_sequential();
                    match plan_pull_file(reader, FileJobsFor::ParRecords, &call_cancel) {
                        Ok(file) => file.into_pull_jobs(),
                        Err(e) => return consumer.into_folder().consume(Err(e)).complete(),
                    }
                }
            };
            let run = Run {
                factory: reader.pull_factory(unplaced, call_cancel),
                jobs,
            };
            match run.jobs.len() {
                0 => consumer.into_folder().complete(),
                _ => bridge_unindexed(
                    JobProducer {
                        run: &run,
                        jobs: &run.jobs,
                    },
                    consumer,
                ),
            }
        };

        if inline {
            work()
        } else {
            reader.install_pool(work)
        }
    }
}
