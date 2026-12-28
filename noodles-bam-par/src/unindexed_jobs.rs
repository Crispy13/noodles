//! Jobs that read a file, or its end, without an index.
//!
//! The file is cut into ranges at compressed offsets, without reading it. The job of a range
//! searches for its first record itself ([`find_record_start`]) and then reads on from the blocks
//! that the search inflated, so these blocks are not inflated twice.
//!
//! A job reads until the first record that starts at or after the offset of the next range. That
//! should be the record that the next job found. The job that comes second to the border of the
//! two ranges compares them:
//!
//! - The same place: nothing is left to do.
//! - The next job's start is further on, or it found none: the job that came second reads the
//!   records in between.
//! - The next job's start is before it, inside a record: `InvalidData`, as for the chunks of a
//!   plan ([`BlockStream::check_chunk_end`]).
//!
//! Every job searches for its start, also if the end of the range before it is known by then.
//! The records, their order and the first error therefore don't depend on which job is first. No
//! job waits for another one: a source of the caller may itself run on the pool.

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

/// Most ranges of one read (2 TiB in ranges of 8 MiB); beyond it the ranges get larger.
const MAX_RANGES: u64 = 1 << 18;

/// What the jobs know about the border between two ranges.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
enum Border {
    /// No job has come to it.
    Open,
    /// Every record that starts before the border was read; the next one starts here.
    Reached(VirtualPosition),
    /// The first record that the search found after the border.
    Found(Option<VirtualPosition>),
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
    /// The ranges of `start..end`, of about `target` compressed bytes, or more for a large file
    /// (`max_size` at most). Reads nothing.
    pub(crate) fn new(
        header: &sam::Header,
        start: VirtualPosition,
        end: VirtualPosition,
        file_len: u64,
        target: u64,
        max_size: u64,
    ) -> Self {
        let end_c = end.compressed().min(file_len);
        let span = end_c.saturating_sub(start.compressed());
        let size = effective_unindexed_target(span, target).min(max_size);
        Self::with_size(contig_lens(header), start, end, end_c, size)
    }

    fn with_size(
        contig_lens: Vec<usize>,
        start: VirtualPosition,
        end: VirtualPosition,
        end_c: u64,
        size: u64,
    ) -> Self {
        let span = end_c.saturating_sub(start.compressed());
        let size = size.max(span.div_ceil(MAX_RANGES)).max(1);
        Self {
            contig_lens,
            start,
            end,
            end_c,
            size,
            borders: (0..span.saturating_sub(1) / size)
                .map(|_| Mutex::new(Border::Open))
                .collect(),
            scratch: Mutex::new(Vec::new()),
        }
    }

    /// The same read in ranges of at most `max_size` bytes.
    #[cfg(test)]
    pub(crate) fn with_max_size(&self, max_size: u64) -> Self {
        Self::with_size(
            self.contig_lens.clone(),
            self.start,
            self.end,
            self.end_c,
            self.size.min(max_size),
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

    /// The first record that the search finds from the start of range `k` on.
    ///
    /// An error counts as no record found: then the job before reads this range, and gets the
    /// error in file order.
    fn search(
        &self,
        k: usize,
        stream: &BlockStream,
        scratch: &mut SyncScratch,
    ) -> Option<VirtualPosition> {
        // A block after the next border is for the next job to find.
        let next = if k < self.borders.len() {
            self.border_offset(k + 1)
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

    /// Runs the job of range `k`: streams its records to `f` (`Ok(false)` from `f` stops it), and
    /// those that it reads for its neighbours. Each job must run once.
    fn run<F>(&self, k: usize, stream: &mut BlockStream, f: F) -> io::Result<ScanEnd>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        if k == 0 {
            return self.read_from(0, self.start, &mut RangeReader { stream, f });
        }
        let pooled = self.lock_scratch().pop();
        let mut scratch = pooled.unwrap_or_else(SyncScratch::new);
        let found = self.search(k, stream, &mut scratch);
        stream.swap_inflated(&mut scratch.lookahead);
        let mut reader = RangeReader { stream, f };
        let end = self.read_found(k, found, &mut reader);
        reader.stream.swap_inflated(&mut scratch.lookahead);
        self.lock_scratch().push(scratch);
        end
    }

    fn lock_scratch(&self) -> MutexGuard<'_, Vec<SyncScratch>> {
        self.scratch.lock().unwrap_or_else(PoisonError::into_inner)
    }

    /// Reads range `k`, where the search found `found`.
    fn read_found<F>(
        &self,
        k: usize,
        found: Option<VirtualPosition>,
        reader: &mut RangeReader<'_, F>,
    ) -> io::Result<ScanEnd>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        let start = match (self.meet(k, Border::Found(found)), found) {
            (Border::Reached(end), Some(start)) => match reader.read_up_to(end, start)? {
                ScanEnd::Done => start,
                stopped => return Ok(stopped),
            },
            (Border::Reached(end), None) => end,
            (_, Some(start)) => start,
            // The job before this one reads this range too.
            (_, None) => return Ok(ScanEnd::Done),
        };
        self.read_from(k, start, reader)
    }

    /// Reads the records from `pos`, a record start, to the end of range `k`, and the ranges
    /// after it whose jobs found no start.
    fn read_from<F>(
        &self,
        mut k: usize,
        mut pos: VirtualPosition,
        reader: &mut RangeReader<'_, F>,
    ) -> io::Result<ScanEnd>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        while k < self.borders.len() {
            k += 1;
            let border = VirtualPosition::new(self.border_offset(k), 0).unwrap_or(self.end);
            if pos < border {
                match reader.read(pos, border)? {
                    ScanEnd::Done => pos = reader.stream.position(),
                    stopped => return Ok(stopped),
                }
            }
            match self.meet(k, Border::Reached(pos)) {
                Border::Found(Some(start)) => return reader.read_up_to(pos, start),
                Border::Found(None) => {}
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

/// The job of one range of [`UnindexedJobs`].
#[derive(Clone, Debug)]
pub(crate) struct UnindexedJob {
    jobs: Arc<UnindexedJobs>,
    k: usize,
}

impl UnindexedJob {
    pub(crate) fn new(jobs: &Arc<UnindexedJobs>, k: usize) -> Self {
        Self {
            jobs: Arc::clone(jobs),
            k,
        }
    }

    pub(crate) fn estimated_comp_bytes(&self) -> u64 {
        self.jobs.size
    }

    /// Runs the job (see [`UnindexedJobs::run`]).
    pub(crate) fn run<F>(&self, stream: &mut BlockStream, f: F) -> io::Result<ScanEnd>
    where
        F: FnMut(&[u8]) -> io::Result<bool>,
    {
        self.jobs.run(self.k, stream, f)
    }
}
