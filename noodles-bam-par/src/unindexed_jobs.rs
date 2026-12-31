//! Jobs that read a file, or its end, without an index.
//!
//! The file is cut into ranges at compressed offsets, without reading it. A job reads one range or
//! several neighbouring ones. It searches for its first record itself ([`find_record_start`]) and
//! then reads on from the blocks that the search inflated, so these blocks are not inflated twice.
//!
//! A job reads until the first record that starts at or after the offset of the next job's first
//! range. That should be the record that the next job found. The job that comes second to the
//! border of the two compares them:
//!
//! - The same place: nothing is left to do.
//! - The next job's start is further on, or it found none: the job that came second reads the
//!   records in between.
//! - The next job's start is before it, inside a record: `InvalidData`, as for the chunks of a
//!   plan ([`BlockStream::check_chunk_end`]).
//!
//! Every job searches for its start, also if the end of the job before it is known by then.
//! The records, their order and the first error therefore don't depend on which job is first. No
//! job waits for another one: a source of the caller may itself run on the pool.
//!
//! # The size of the jobs
//!
//! The blocks between the offset of a job and its first record are inflated twice: by the job, and
//! by the one before, whose last record they belong to. With reads of 280-300 kb that is a fifth of
//! the file in jobs of 512 KiB. With short reads it is next to nothing, and larger jobs only need
//! more memory. So a pull iterator starts with jobs of one range, and [`JobSizer`] gives the next
//! ones as many as the records need. The length of the file plays no part.

use std::{
    fmt, io,
    sync::{Arc, Mutex, MutexGuard, PoisonError},
};

use noodles_bgzf::VirtualPosition;
use noodles_sam as sam;

use crate::{
    block_stream::{BlockStream, chunk_overrun},
    reader::ScanEnd,
    sync::{SyncScratch, contig_lens, effective_unindexed_target, find_record_start, search_range},
};

/// Most ranges of one read (128 GiB in ranges of 512 KiB); beyond it the ranges get larger.
const MAX_RANGES: u64 = 1 << 18;

/// Records that a job should read at least, as far as its size limit allows. With 16, a file of
/// 10-30 kb reads took 3-8% longer; with 128 it took as long as with 64, but more memory.
const MIN_JOB_RECORDS: u64 = 64;

/// The size of a range of a read of `span` bytes: `target`, or a 512th of the read if that is more,
/// but not above `max` for that reason.
pub(crate) fn range_bytes(span: u64, target: u64, max: u64) -> u64 {
    effective_unindexed_target(span, target)
        .min(max)
        .max(target)
}

/// Chooses how many ranges the next job of a read covers, from the size of the records so far.
#[derive(Debug, Default)]
pub(crate) struct JobSizer {
    /// The ranges of the finished jobs, and the records read in them.
    ranges: u64,
    records: u64,
}

impl JobSizer {
    /// Adds a finished job of `ranges` ranges, in which `records` records were read.
    pub(crate) fn add(&mut self, ranges: usize, records: u64) {
        self.ranges += ranges as u64;
        self.records += records;
    }

    /// The ranges that [`MIN_JOB_RECORDS`] records take, one at least and `max` at most. One as long
    /// as no job has finished.
    pub(crate) fn next(&self, max: usize) -> usize {
        let ranges = (MIN_JOB_RECORDS * self.ranges).div_ceil(self.records.max(1));
        usize::try_from(ranges).map_or(max, |n| n.min(max)).max(1)
    }
}

/// What the jobs know about the border between two ranges.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Border {
    /// No job has come to it.
    Open,
    /// Every record that starts before the border was read; the next one starts here.
    Reached(VirtualPosition),
    /// The first record that the search found after the border.
    Found(VirtualPosition),
    /// The search found no record after the border. The job covers the ranges up to this one, which
    /// the job before it reads too.
    NotFound(usize),
}

/// The ranges of one read from a position to the end of the file (see the module docs).
pub(crate) struct UnindexedJobs {
    contig_lens: Vec<usize>,
    start: VirtualPosition,
    end: VirtualPosition,
    /// The smaller one of `end`'s compressed offset and the file length.
    end_c: u64,
    /// Compressed size of a range.
    size: u64,
    /// Most ranges of a job.
    max_ranges: usize,
    /// `borders[k - 1]` is the one between the ranges `k - 1` and `k`.
    borders: Vec<Mutex<Border>>,
    /// Buffers of finished jobs, for the next ones.
    scratch: Mutex<Vec<SyncScratch>>,
}

impl fmt::Debug for UnindexedJobs {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("UnindexedJobs")
            .field("start", &self.start)
            .field("end", &self.end)
            .field("size", &self.size)
            .finish_non_exhaustive()
    }
}

impl UnindexedJobs {
    /// The ranges of `start..end`, of `size` compressed bytes each, for jobs of `max_job` bytes at
    /// most (but of one range at least). Reads nothing.
    pub(crate) fn new(
        header: &sam::Header,
        start: VirtualPosition,
        end: VirtualPosition,
        file_len: u64,
        size: u64,
        max_job: u64,
    ) -> Self {
        let end_c = end.compressed().min(file_len);
        Self::with_size(contig_lens(header), start, end, end_c, size, max_job)
    }

    fn with_size(
        contig_lens: Vec<usize>,
        start: VirtualPosition,
        end: VirtualPosition,
        end_c: u64,
        size: u64,
        max_job: u64,
    ) -> Self {
        let span = end_c.saturating_sub(start.compressed());
        let size = size.max(span.div_ceil(MAX_RANGES)).max(1);
        Self {
            contig_lens,
            start,
            end,
            end_c,
            size,
            max_ranges: usize::try_from(max_job / size).unwrap_or(usize::MAX).max(1),
            borders: (0..span.saturating_sub(1) / size)
                .map(|_| Mutex::new(Border::Open))
                .collect(),
            scratch: Mutex::new(Vec::new()),
        }
    }

    /// The same read in ranges and jobs of at most `max_size` bytes.
    #[cfg(test)]
    pub(crate) fn with_max_size(&self, max_size: u64) -> Self {
        Self::with_size(
            self.contig_lens.clone(),
            self.start,
            self.end,
            self.end_c,
            self.size.min(max_size),
            max_size,
        )
    }

    /// The number of ranges.
    pub(crate) fn len(&self) -> usize {
        if self.start < self.end {
            self.borders.len() + 1
        } else {
            0
        }
    }

    /// The most ranges that a job of a pull iterator covers.
    pub(crate) fn max_ranges(&self) -> usize {
        self.max_ranges
    }

    /// The compressed offset from which range `k` is searched (for `k >= 1`).
    fn border_offset(&self, k: usize) -> u64 {
        self.start.compressed() + k as u64 * self.size
    }

    /// Notes what a job knows about the border before range `k`, and returns what the job that
    /// was there before it had noted.
    fn meet(&self, k: usize, border: Border) -> Border {
        let mut b = self.borders[k - 1]
            .lock()
            .unwrap_or_else(PoisonError::into_inner);
        std::mem::replace(&mut *b, border)
    }

    /// The first record that the search finds from the start of range `k` on, for a job that ends
    /// before range `next`.
    ///
    /// An error counts as no record found: then the job before reads this range, and gets the
    /// error in file order.
    fn search(
        &self,
        k: usize,
        next: usize,
        stream: &BlockStream,
        scratch: &mut SyncScratch,
    ) -> Option<VirtualPosition> {
        // A block after the next border is for the next job to find.
        let next = if next < self.len() {
            self.border_offset(next)
        } else {
            self.end_c
        };
        find_record_start(
            stream.source(),
            &self.contig_lens,
            &|| stream.is_cancelled(),
            search_range(self.border_offset(k), next),
            self.end,
            scratch,
        )
        .unwrap_or_default()
    }

    /// Runs the job of the ranges `k..next`: streams their records to `f` (`Ok(false)` from `f`
    /// stops it), and those that it reads for its neighbours. Each job must run once, and the jobs
    /// must cover every range once.
    fn run<F>(&self, k: usize, next: usize, stream: &mut BlockStream, f: F) -> io::Result<ScanEnd>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        if k == 0 {
            return self.read_from(self.start, next, &mut RangeReader { stream, f });
        }
        let pooled = self.lock_scratch().pop();
        let mut scratch = pooled.unwrap_or_else(SyncScratch::new);
        let found = self.search(k, next, stream, &mut scratch);
        stream.swap_inflated(&mut scratch.lookahead);
        let mut reader = RangeReader { stream, f };
        let end = self.read_found(k, next, found, &mut reader);
        reader.stream.swap_inflated(&mut scratch.lookahead);
        self.lock_scratch().push(scratch);
        end
    }

    fn lock_scratch(&self) -> MutexGuard<'_, Vec<SyncScratch>> {
        self.scratch.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Reads the ranges `k..next`, where the search found `found`.
    fn read_found<F>(
        &self,
        k: usize,
        next: usize,
        found: Option<VirtualPosition>,
        reader: &mut RangeReader<'_, F>,
    ) -> io::Result<ScanEnd>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        let border = found.map_or(Border::NotFound(next), Border::Found);
        let start = match (self.meet(k, border), found) {
            (Border::Reached(end), Some(start)) => match reader.read_up_to(end, start)? {
                ScanEnd::Done => start,
                stopped => return Ok(stopped),
            },
            (Border::Reached(end), None) => end,
            (_, Some(start)) => start,
            // The job before this one reads these ranges too.
            (_, None) => return Ok(ScanEnd::Done),
        };
        self.read_from(start, next, reader)
    }

    /// Reads the records from `pos`, a record start, up to range `next`, and the ranges from there
    /// on whose jobs found no start.
    fn read_from<F>(
        &self,
        mut pos: VirtualPosition,
        mut next: usize,
        reader: &mut RangeReader<'_, F>,
    ) -> io::Result<ScanEnd>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        while next < self.len() {
            let border = VirtualPosition::new(self.border_offset(next), 0).unwrap_or(self.end);
            if pos < border {
                match reader.read(pos, border)? {
                    ScanEnd::Done => pos = reader.stream.position(),
                    stopped => return Ok(stopped),
                }
            }
            match self.meet(next, Border::Reached(pos)) {
                Border::Found(start) => return reader.read_up_to(pos, start),
                Border::NotFound(end) => next = end,
                Border::Open | Border::Reached(_) => return Ok(ScanEnd::Done),
            }
        }
        reader.read_up_to(pos, self.end)
    }
}

/// Streams records to the callback `f` of a job.
struct RangeReader<'s, F> {
    stream: &'s mut BlockStream,
    f: F,
}

impl<F> RangeReader<'_, F>
where
    F: FnMut(&[u8]) -> io::Result<bool>,
{
    /// Streams the records that start in `start..end`.
    fn read(&mut self, start: VirtualPosition, end: VirtualPosition) -> io::Result<ScanEnd> {
        let done = self.stream.stream_raw_bytes_while_with_hint(
            start,
            end,
            end.compressed(),
            &mut self.f,
        )?;
        Ok(if done {
            ScanEnd::Done
        } else if self.stream.last_scan_cancelled() {
            ScanEnd::Cancelled
        } else {
            ScanEnd::Stopped
        })
    }

    /// Streams the records in `start..end`, where `end` must be a record start, or the end.
    fn read_up_to(&mut self, start: VirtualPosition, end: VirtualPosition) -> io::Result<ScanEnd> {
        if start > end {
            return Err(chunk_overrun(end));
        }
        let done = self.read(start, end)?;
        self.stream.check_chunk_end(end)?;
        Ok(done)
    }
}

/// The job of one range or more of [`UnindexedJobs`].
#[derive(Clone, Debug)]
pub(crate) struct UnindexedJob {
    jobs: Arc<UnindexedJobs>,
    /// The first range of the job, and the first one after it.
    k: usize,
    next: usize,
}

impl UnindexedJob {
    /// The job of up to `n` ranges from range `k` on, which must exist.
    pub(crate) fn new(jobs: &Arc<UnindexedJobs>, k: usize, n: usize) -> Self {
        Self {
            jobs: Arc::clone(jobs),
            k,
            next: k.saturating_add(n).min(jobs.len()),
        }
    }

    /// The number of ranges of the job.
    pub(crate) fn ranges(&self) -> usize {
        self.next - self.k
    }

    pub(crate) fn estimated_comp_bytes(&self) -> u64 {
        self.ranges() as u64 * self.jobs.size
    }

    /// Runs the job (see [`UnindexedJobs::run`]).
    pub(crate) fn run<F>(&self, stream: &mut BlockStream, f: F) -> io::Result<ScanEnd>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        self.jobs.run(self.k, self.next, stream, f)
    }
}
