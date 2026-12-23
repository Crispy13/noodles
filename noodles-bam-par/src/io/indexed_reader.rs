//! Indexed BAM reader.

use std::{
    any::Any,
    fmt,
    fs::File,
    io::{self, Read},
    path::Path,
    sync::Arc,
};

use noodles_bam::{self as bam, Index as BamIndex, bai};
use noodles_bgzf as stock_bgzf;
use noodles_core::{Position, Region, region::Interval};
use noodles_csi::{
    self as csi, BinningIndex,
    binning_index::index::{Header as IndexHeader, reference_sequence::bin::Chunk},
};
use noodles_sam::{self as sam, alignment::RecordBuf};

use super::reader::{Query, RecordBufs, Records, header};
use super::{Reader, parallel_reader};
use crate::{
    ParallelReader,
    bgzf::{self, Hints},
    planner::{IndexRef, query_index_ref},
};

/// The index of an [`IndexedReader`].
enum Held {
    /// A BAI or CSI, which the chunk planner can use.
    Bam(Arc<BamIndex>),
    /// Any other index: only its own `query` is used.
    Other(Box<dyn BinningIndex>),
}

impl Held {
    /// Takes `index`, recognising a BAI, a CSI or a [`noodles_bam::Index`] (also boxed) by type.
    fn new<I>(index: I) -> Self
    where
        I: BinningIndex + 'static,
    {
        let mut slot = Some(index);
        let any: &mut dyn Any = &mut slot;

        if let Some(found) = any.downcast_mut::<Option<BamIndex>>() {
            return Self::Bam(Arc::new(found.take().expect("the slot was just filled")));
        }
        if let Some(found) = any.downcast_mut::<Option<bai::Index>>() {
            return Self::Bam(Arc::new(BamIndex::Bai(
                found.take().expect("the slot was just filled"),
            )));
        }
        if let Some(found) = any.downcast_mut::<Option<csi::Index>>() {
            return Self::Bam(Arc::new(BamIndex::Csi(
                found.take().expect("the slot was just filled"),
            )));
        }
        if let Some(found) = any.downcast_mut::<Option<Box<BamIndex>>>() {
            return Self::Bam(Arc::new(*found.take().expect("the slot was just filled")));
        }
        if let Some(found) = any.downcast_mut::<Option<Box<bai::Index>>>() {
            return Self::Bam(Arc::new(BamIndex::Bai(
                *found.take().expect("the slot was just filled"),
            )));
        }
        if let Some(found) = any.downcast_mut::<Option<Box<csi::Index>>>() {
            return Self::Bam(Arc::new(BamIndex::Csi(
                *found.take().expect("the slot was just filled"),
            )));
        }

        Self::Other(Box::new(slot.expect("the slot was just filled")))
    }

    fn as_binning(&self) -> &dyn BinningIndex {
        match self {
            Self::Bam(index) => &**index,
            Self::Other(index) => &**index,
        }
    }
}

/// An indexed BAM reader builder.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::{bai, io::indexed_reader::Builder};
/// let index = bai::Index::default();
/// let builder = Builder::default().set_index(index);
/// ```
#[must_use = "a builder does nothing until it is built"]
#[derive(Default)]
pub struct Builder {
    index: Option<Held>,
}

impl fmt::Debug for Builder {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Builder")
            .field("index", &self.index.is_some())
            .finish()
    }
}

impl Builder {
    /// Sets an index.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{bai, io::indexed_reader::Builder};
    /// let index = bai::Index::default();
    /// let builder = Builder::default().set_index(index);
    /// ```
    pub fn set_index<I>(mut self, index: I) -> Self
    where
        I: BinningIndex + 'static,
    {
        self.index = Some(Held::new(index));
        self
    }

    /// Builds an indexed BAM reader from a path.
    ///
    /// If no index is set, this will attempt to read an associated index at `<src>.bai` or
    /// `<src>.csi`, in that order.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::io::indexed_reader::Builder;
    /// let reader = Builder::default().build_from_path("sample.bam")?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The error of reading the index or of opening the file.
    pub fn build_from_path<P>(self, src: P) -> io::Result<IndexedReader<bgzf::Reader<File>>>
    where
        P: AsRef<Path>,
    {
        let src = src.as_ref();

        let index = match self.index {
            Some(index) => index,
            None => Held::Bam(Arc::new(bam::fs::read_associated_index(src)?)),
        };

        let file = File::open(src)?;

        Ok(IndexedReader::with_held(file, index))
    }

    /// Builds an indexed BAM reader from a reader.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{bai, io::indexed_reader::Builder};
    /// let index = bai::Index::default();
    /// let data = [];
    /// let reader = Builder::default().set_index(index).build_from_reader(&data[..])?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `InvalidInput` if no index was set.
    pub fn build_from_reader<R>(self, reader: R) -> io::Result<IndexedReader<bgzf::Reader<R>>>
    where
        R: Read,
    {
        let index = self
            .index
            .ok_or_else(|| io::Error::new(io::ErrorKind::InvalidInput, "missing index"))?;

        Ok(IndexedReader::with_held(reader, index))
    }
}

/// An indexed BAM reader.
///
/// This has the methods of [`noodles_bam::io::IndexedReader`]. Its [`query`](Self::query) asks the
/// chunk planner of this crate for the byte ranges of a BAI, a CSI or a
/// [`noodles_bam::Index`], so it also finds the reads that `noodles-csi` loses with its own
/// `query` over a CSI that `noodles-csi` built. Any other index type answers with its own `query`.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par as bam;
///
/// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
/// let header = reader.read_header()?;
///
/// let region = "sq0:8-13".parse()?;
/// for result in reader.query(&header, &region)?.records() {
///     let record = result?;
///     // ...
/// }
/// # Ok::<_, Box<dyn std::error::Error>>(())
/// ```
pub struct IndexedReader<R> {
    inner: Reader<R>,
    index: Held,
}

impl<R> fmt::Debug for IndexedReader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("IndexedReader").finish_non_exhaustive()
    }
}

impl<R> IndexedReader<R> {
    /// Returns a reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{bai, io::IndexedReader};
    ///
    /// let reader = IndexedReader::new(&[][..], bai::Index::default());
    /// let _inner = reader.get_ref();
    /// ```
    pub fn get_ref(&self) -> &R {
        self.inner.get_ref()
    }

    /// Returns a mutable reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{bai, io::IndexedReader};
    ///
    /// let mut reader = IndexedReader::new(&[][..], bai::Index::default());
    /// let _inner = reader.get_mut();
    /// ```
    pub fn get_mut(&mut self) -> &mut R {
        self.inner.get_mut()
    }

    /// Returns the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{bai, io::IndexedReader};
    ///
    /// let reader = IndexedReader::new(&[][..], bai::Index::default());
    /// let _inner = reader.into_inner();
    /// ```
    pub fn into_inner(self) -> R {
        self.inner.into_inner()
    }
}

impl<R> IndexedReader<R>
where
    R: Read,
{
    /// Returns a BAM header reader.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::io::Read;
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    ///
    /// let mut header_reader = reader.header_reader();
    /// header_reader.read_magic_number()?;
    ///
    /// let mut raw_sam_header_reader = header_reader.raw_sam_header_reader()?;
    /// let mut raw_header = String::new();
    /// raw_sam_header_reader.read_to_string(&mut raw_header)?;
    /// raw_sam_header_reader.discard_to_end()?;
    ///
    /// header_reader.read_reference_sequences()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn header_reader(&mut self) -> header::Reader<&mut R> {
        self.inner.header_reader()
    }

    /// Reads the SAM header.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// let header = reader.read_header()?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `UnexpectedEof` if the file ends inside the header, `InvalidData` if it is not a valid BAM
    /// header, or the error of reading the file.
    pub fn read_header(&mut self) -> io::Result<sam::Header> {
        self.inner.read_header()
    }

    /// Reads a record into an alignment record buffer.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    /// use noodles_sam::alignment::RecordBuf;
    ///
    /// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// let header = reader.read_header()?;
    ///
    /// let mut record = RecordBuf::default();
    /// reader.read_record_buf(&header, &mut record)?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_record_buf(
        &mut self,
        header: &sam::Header,
        record: &mut RecordBuf,
    ) -> io::Result<usize> {
        self.inner.read_record_buf(header, record)
    }

    /// Reads a record.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// reader.read_header()?;
    ///
    /// let mut record = bam::Record::default();
    /// reader.read_record(&mut record)?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_record(&mut self, record: &mut bam::Record) -> io::Result<usize> {
        self.inner.read_record(record)
    }

    /// Returns an iterator over alignment record buffers starting from the current stream
    /// position.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// let header = reader.read_header()?;
    ///
    /// for result in reader.record_bufs(&header) {
    ///     let record = result?;
    ///     println!("{:?}", record);
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn record_bufs<'r, 'h: 'r>(&'r mut self, header: &'h sam::Header) -> RecordBufs<'r, 'h, R> {
        self.inner.record_bufs(header)
    }

    /// Returns an iterator over records.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// reader.read_header()?;
    ///
    /// for result in reader.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn records(&mut self) -> Records<'_, R> {
        self.inner.records()
    }

    /// Returns the associated index.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// let _index = reader.index(); // a `&dyn BinningIndex`
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn index(&self) -> &dyn BinningIndex {
        self.index.as_binning()
    }
}

impl<R> IndexedReader<bgzf::Reader<R>>
where
    R: Read,
{
    /// Creates an indexed BAM reader.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{bai, io::IndexedReader};
    /// let reader = IndexedReader::new(&[][..], bai::Index::default());
    /// ```
    pub fn new<I>(inner: R, index: I) -> Self
    where
        I: BinningIndex + 'static,
    {
        Self::with_held(inner, Held::new(index))
    }

    fn with_held(inner: R, index: Held) -> Self {
        Self {
            inner: Reader::new(inner),
            index,
        }
    }
}

impl<R> IndexedReader<R>
where
    R: stock_bgzf::io::BufRead + stock_bgzf::io::Seek,
{
    /// Returns an iterator over records that intersect the given region.
    ///
    /// The iterator continues in the file from where it stopped, like the one of
    /// `noodles-bam`. A [`bgzf::Reader`] reads ahead only as far as the byte ranges of the
    /// region reach.
    ///
    /// # Errors
    ///
    /// `InvalidInput` if the region names a reference sequence that is not in the header, or if
    /// its interval is past the largest position of the index. An interval that starts past the
    /// end of its reference sequence selects nothing. The errors of seeking and reading the file
    /// are returned by the iterator.
    ///
    /// The byte ranges come from the chunk planner of this crate and differ from those of
    /// `noodles-bam`. They end earlier, so damage behind the region is not reported when all of
    /// its records were read. On a reference sequence with placed unmapped reads they can start
    /// earlier, so damage just before the region can be an error here only. As in `noodles-bam`,
    /// a file that was cut exactly between two records ends without an error.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// let header = reader.read_header()?;
    /// let region = "sq0:8-13".parse()?;
    ///
    /// for result in reader.query(&header, &region)?.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    pub fn query<'r, 'h: 'r>(
        &'r mut self,
        header: &'h sam::Header,
        region: &Region,
    ) -> io::Result<Query<'r, R>> {
        let hints = self.inner.hints().cloned();
        match (&self.index, &hints) {
            (Held::Bam(index), Some(hints)) => {
                let fast = FastIndex {
                    index: IndexRef::from(&**index),
                    held: &**index,
                    hints,
                };
                self.inner.stock_mut().query(header, &fast, region)
            }
            (index, _) => self
                .inner
                .query(header, &Delegate(index.as_binning()), region),
        }
    }

    /// Returns an iterator of unmapped records after querying for the unmapped region.
    ///
    /// # Errors
    ///
    /// The error of seeking to the first record or to the unmapped region.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// reader.read_header()?;
    ///
    /// for result in reader.query_unmapped()? {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn query_unmapped(&mut self) -> io::Result<impl Iterator<Item = io::Result<bam::Record>>> {
        self.inner
            .query_unmapped(&Delegate(self.index.as_binning()))
    }
}

impl IndexedReader<bgzf::Reader<File>> {
    /// Returns a [`ParallelReader`] over the same file and index.
    ///
    /// The file is read by position and the reader here is not touched: it can go on reading
    /// where it was, before and after. The new reader uses the thread pool and CRC32 setting of
    /// this one.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let reader = bam::io::indexed_reader::Builder::default().build_from_path("sample.bam")?;
    /// let fast = reader.parallel()?;
    /// let region = "sq0:8-13".parse()?;
    /// fast.par_query(&region, |_record| Ok(()))?;
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `Unsupported` if the index is not a BAI, a CSI or a [`noodles_bam::Index`], and off Unix
    /// (there, reading by position moves the file offset that this reader uses). Otherwise the
    /// error of cloning the file handle or of reading the header.
    pub fn parallel(&self) -> io::Result<ParallelReader> {
        match &self.index {
            Held::Bam(index) => parallel_reader(self.inner.get_ref(), Some(Arc::clone(index))),
            Held::Other(_) => Err(io::Error::new(
                io::ErrorKind::Unsupported,
                "parallel() needs a BAI or CSI index; this reader holds another kind of index",
            )),
        }
    }
}

/// A [`BinningIndex`] that forwards to a trait object.
struct Delegate<'a>(&'a dyn BinningIndex);

impl BinningIndex for Delegate<'_> {
    fn min_shift(&self) -> u8 {
        self.0.min_shift()
    }

    fn depth(&self) -> u8 {
        self.0.depth()
    }

    fn header(&self) -> Option<&IndexHeader> {
        self.0.header()
    }

    fn reference_sequences(
        &self,
    ) -> Box<dyn Iterator<Item = &dyn csi::binning_index::ReferenceSequence> + '_> {
        self.0.reference_sequences()
    }

    fn unplaced_unmapped_record_count(&self) -> Option<u64> {
        self.0.unplaced_unmapped_record_count()
    }

    fn query(&self, reference_sequence_id: usize, interval: Interval) -> io::Result<Vec<Chunk>> {
        self.0.query(reference_sequence_id, interval)
    }

    fn last_first_record_start_position(&self) -> Option<stock_bgzf::VirtualPosition> {
        self.0.last_first_record_start_position()
    }
}

/// The index that `noodles-bam` queries: the chunks come from the chunk planner of this crate.
struct FastIndex<'a> {
    index: IndexRef<'a>,
    /// The same index as a trait object, for everything but the chunks.
    held: &'a dyn BinningIndex,
    hints: &'a Hints,
}

impl FastIndex<'_> {
    /// What `noodles-csi` checks before it looks at the bins, with the same errors: the start
    /// and the end of the interval must not pass the largest position of the index. Returns
    /// the start, the end (if bounded) and that largest position.
    fn bounds(&self, interval: Interval) -> io::Result<(Position, Option<Position>, Position)> {
        let max_position = 1usize
            .checked_shl(u32::from(self.held.min_shift()) + 3 * u32::from(self.held.depth()))
            .and_then(Position::new)
            .ok_or_else(|| {
                io::Error::new(io::ErrorKind::InvalidInput, "unsupported max position")
            })?;

        let start = interval.start().unwrap_or(Position::MIN);
        if start > max_position {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid start bound",
            ));
        }

        let end = interval.end();
        if end.is_some_and(|end| end > max_position) {
            return Err(io::Error::new(
                io::ErrorKind::InvalidInput,
                "invalid end bound",
            ));
        }

        Ok((start, end, max_position))
    }
}

impl BinningIndex for FastIndex<'_> {
    fn min_shift(&self) -> u8 {
        self.held.min_shift()
    }

    fn depth(&self) -> u8 {
        self.held.depth()
    }

    fn header(&self) -> Option<&IndexHeader> {
        self.held.header()
    }

    fn reference_sequences(
        &self,
    ) -> Box<dyn Iterator<Item = &dyn csi::binning_index::ReferenceSequence> + '_> {
        self.held.reference_sequences()
    }

    fn unplaced_unmapped_record_count(&self) -> Option<u64> {
        self.held.unplaced_unmapped_record_count()
    }

    fn query(&self, reference_sequence_id: usize, interval: Interval) -> io::Result<Vec<Chunk>> {
        let (start, end, max_position) = self.bounds(interval)?;

        let chunks = match end {
            // A reversed interval: `noodles` does not reject it, so its own answer is kept.
            Some(end) if start > end => self.held.query(reference_sequence_id, interval)?,
            _ => query_index_ref(
                self.index,
                reference_sequence_id,
                start,
                end.unwrap_or(max_position),
                false,
            )?,
        };

        self.hints.set(chunks.clone());
        Ok(chunks)
    }

    fn last_first_record_start_position(&self) -> Option<stock_bgzf::VirtualPosition> {
        self.held.last_first_record_start_position()
    }
}
