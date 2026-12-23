//! BAM reader.

use std::{
    fmt,
    fs::File,
    io::{self, Read},
    path::Path,
    sync::Arc,
};

use noodles_bam as bam;
use noodles_core::{Region, region::Interval};
use noodles_csi::{
    BinningIndex,
    binning_index::index::{Header as IndexHeader, reference_sequence::bin::Chunk},
};
use noodles_sam::{self as sam, alignment::RecordBuf};

pub use noodles_bam::io::reader::{Query, RecordBufs, Records, header};

use crate::{
    ParallelReader,
    bgzf::{self, Hints},
};
use noodles_bgzf as stock_bgzf;

/// A BAM reader builder.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::io::reader::Builder;
/// let reader = Builder::default().build_from_path("sample.bam")?;
/// # Ok::<_, std::io::Error>(())
/// ```
#[must_use = "a builder does nothing until it is built"]
#[derive(Debug, Default)]
pub struct Builder;

impl Builder {
    /// Builds a BAM reader from a path.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par::io::reader::Builder;
    /// let reader = Builder::default().build_from_path("sample.bam")?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns the error of opening the file.
    pub fn build_from_path<P>(self, src: P) -> io::Result<Reader<bgzf::Reader<File>>>
    where
        P: AsRef<Path>,
    {
        File::open(src).map(|file| self.build_from_reader(file))
    }

    /// Builds a BAM reader from a reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::io::reader::Builder;
    /// let reader = Builder::default().build_from_reader(io::empty());
    /// ```
    pub fn build_from_reader<R>(self, reader: R) -> Reader<bgzf::Reader<R>>
    where
        R: Read,
    {
        Reader::new(reader)
    }
}

/// A BAM reader.
///
/// This has the methods of [`noodles_bam::io::Reader`] and returns its iterators. [`Reader::new`]
/// wraps the input in a [`bgzf::Reader`], which inflates the blocks on a thread pool while the
/// records are parsed. Use [`Reader::from_bgzf`] with a [`bgzf::Builder`] to choose the threads.
///
/// Reading is sequential, in file order, and continues where it stopped, like in `noodles-bam`.
/// For readers of a [`File`], [`Reader::parallel`] gives the methods that process the records on
/// several threads.
///
/// # Examples
///
/// ## Read from a file
///
/// ```no_run
/// # use std::{fs::File, io};
/// use noodles_bam_par as bam;
///
/// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
/// let header = reader.read_header()?;
///
/// for result in reader.records() {
///     let record = result?;
///     // ...
/// }
/// # Ok::<_, io::Error>(())
/// ```
///
/// ## Choose the threads
///
/// ```no_run
/// use noodles_bam_par::{self as bam, bgzf};
///
/// let decoder = bgzf::Builder::default().threads(4).build_from_path("sample.bam")?;
/// let mut reader = bam::io::Reader::from_bgzf(decoder);
/// let header = reader.read_header()?;
/// # Ok::<_, std::io::Error>(())
/// ```
pub struct Reader<R> {
    inner: bam::io::Reader<R>,
    hints: Option<Arc<Hints>>,
}

impl<R> fmt::Debug for Reader<R> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Reader")
            .field("hints", &self.hints.is_some())
            .finish_non_exhaustive()
    }
}

impl<R> Reader<R> {
    /// Returns a reference to the underlying reader.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par as bam;
    /// let reader = bam::io::Reader::from(io::empty());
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
    /// # use std::io;
    /// use noodles_bam_par as bam;
    /// let mut reader = bam::io::Reader::from(io::empty());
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
    /// # use std::io;
    /// use noodles_bam_par as bam;
    /// let reader = bam::io::Reader::from(io::empty());
    /// let _inner = reader.into_inner();
    /// ```
    pub fn into_inner(self) -> R {
        self.inner.into_inner()
    }

    /// The stock reader, for code in this crate that needs `noodles-bam`'s own methods.
    pub(crate) fn stock_mut(&mut self) -> &mut bam::io::Reader<R> {
        &mut self.inner
    }

    pub(crate) fn hints(&self) -> Option<&Arc<Hints>> {
        self.hints.as_ref()
    }
}

impl<R> Reader<R>
where
    R: Read,
{
    /// Returns a BAM header reader.
    ///
    /// This creates an adapter that reads at most the length of the header, i.e., the BAM magic
    /// number, the SAM header, and reference sequences.
    ///
    /// The position of the stream is expected to be at the start.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io::Read};
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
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
    /// This verifies the BAM magic number, reads and parses the raw SAM header, and reads the
    /// binary reference sequences. If the SAM header has a reference sequence dictionary, it must
    /// match the binary reference sequences; otherwise, the binary reference sequences are added
    /// to the SAM header.
    ///
    /// The position of the stream is expected to be at the start.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_bam_par as bam;
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    /// # Ok::<(), io::Error>(())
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
    /// If successful, the record block size is returned. If a block size of 0 is returned, the
    /// stream reached EOF.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_bam_par as bam;
    /// use noodles_sam::alignment::RecordBuf;
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// let mut record = RecordBuf::default();
    /// reader.read_record_buf(&header, &mut record)?;
    /// # Ok::<_, io::Error>(())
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
    /// If successful, the record block size is returned. If a block size of 0 is returned, the
    /// stream reached EOF.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// reader.read_header()?;
    ///
    /// let mut record = bam::Record::default();
    /// reader.read_record(&mut record)?;
    /// # Ok::<(), io::Error>(())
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
    /// # use std::{fs::File, io};
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// for result in reader.record_bufs(&header) {
    ///     let record = result?;
    ///     println!("{:?}", record);
    /// }
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn record_bufs<'r, 'h: 'r>(&'r mut self, header: &'h sam::Header) -> RecordBufs<'r, 'h, R> {
        self.inner.record_bufs(header)
    }

    /// Returns an iterator over records.
    ///
    /// The stream is expected to be directly after the reference sequences or at the start of
    /// another record. It continues where the last read stopped.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_bam_par as bam;
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// reader.read_header()?;
    ///
    /// for result in reader.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn records(&mut self) -> Records<'_, R> {
        self.inner.records()
    }
}

impl<R> Reader<bgzf::Reader<R>>
where
    R: Read,
{
    /// Creates a BAM reader.
    ///
    /// The given reader must be a raw BGZF stream, as the underlying reader wraps it in a
    /// [`bgzf::Reader`] (current Rayon pool, CRC32 checks on).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par as bam;
    /// let data = [];
    /// let reader = bam::io::Reader::new(&data[..]);
    /// ```
    pub fn new(reader: R) -> Self {
        Self::from_bgzf(bgzf::Reader::new(reader))
    }
}

impl<R> Reader<bgzf::Reader<R>> {
    /// Creates a BAM reader over a [`bgzf::Reader`], for example one with its own threads.
    ///
    /// This is [`Reader::new`] with the settings of a [`bgzf::Builder`]. Unlike with
    /// [`Reader::from`], which takes any reader and knows nothing about it, a region query tells
    /// `decoder` where its chunks end, so it does not read ahead past them (see [`Reader::query`]).
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par::{self as bam, bgzf};
    ///
    /// let decoder = bgzf::Builder::default()
    ///     .threads(2)
    ///     .build_from_reader(io::empty())?;
    /// let reader = bam::io::Reader::from_bgzf(decoder);
    /// # Ok::<_, io::Error>(())
    /// ```
    pub fn from_bgzf(decoder: bgzf::Reader<R>) -> Self {
        Self {
            hints: Some(decoder.hints()),
            inner: bam::io::Reader::from(decoder),
        }
    }
}

impl<R> Reader<R>
where
    R: stock_bgzf::io::BufRead + stock_bgzf::io::Seek,
{
    /// Returns a reader over records that intersect the given region.
    ///
    /// To query for unmapped records, use [`Self::query_unmapped`].
    ///
    /// The chunks come from `index`, which is used as it is, like in `noodles-bam`. A CSI that
    /// `noodles-csi` built can therefore lose reads here, as it does in `noodles-bam`.
    /// [`IndexedReader::query`](super::IndexedReader::query) does not: it plans the chunks of a
    /// BAI or a CSI itself and repairs them. A reader made by [`Reader::new`] or
    /// [`Reader::from_bgzf`] reads ahead only as far as the chunks reach.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::fs::File;
    /// use noodles_bam_par::{self as bam, bai};
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// let header = reader.read_header()?;
    ///
    /// let index = bai::fs::read("sample.bam.bai")?;
    /// let region = "sq0:8-13".parse()?;
    /// let query = reader.query(&header, &index, &region)?;
    ///
    /// for result in query.records() {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<_, Box<dyn std::error::Error>>(())
    /// ```
    ///
    /// # Errors
    ///
    /// `InvalidInput` if the region names a reference sequence that is not in the header, or if
    /// the index rejects the interval. The errors of seeking and reading the file are returned
    /// by the iterator.
    pub fn query<'r, I>(
        &'r mut self,
        header: &sam::Header,
        index: &I,
        region: &Region,
    ) -> io::Result<Query<'r, R>>
    where
        I: BinningIndex,
    {
        match &self.hints {
            Some(hints) => {
                let spy = ChunkSpy { index, hints };
                self.inner.query(header, &spy, region)
            }
            None => self.inner.query(header, index, region),
        }
    }

    /// Returns an iterator of unmapped records after querying for the unmapped region.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// # use std::{fs::File, io};
    /// use noodles_bam_par::{self as bam, bai};
    ///
    /// let mut reader = File::open("sample.bam").map(bam::io::Reader::new)?;
    /// reader.read_header()?;
    ///
    /// let index = bai::fs::read("sample.bam.bai")?;
    /// let query = reader.query_unmapped(&index)?;
    ///
    /// for result in query {
    ///     let record = result?;
    ///     // ...
    /// }
    /// # Ok::<(), io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The error of seeking to the first record or to the unmapped region.
    pub fn query_unmapped<'r, I>(
        &'r mut self,
        index: &I,
    ) -> io::Result<impl Iterator<Item = io::Result<bam::Record>> + use<'r, I, R>>
    where
        I: BinningIndex,
    {
        self.inner.query_unmapped(index)
    }
}

impl Reader<bgzf::Reader<File>> {
    /// Returns a [`ParallelReader`] over the same file.
    ///
    /// The file is read by position and the reader here is not touched: it can go on reading
    /// where it was, before and after. The new reader uses the thread pool and CRC32 setting of
    /// this one. It has no index (use
    /// [`IndexedReader::parallel`](super::IndexedReader::parallel) to keep the index), so
    /// region queries return `NotFound`.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    ///
    /// let reader = bam::io::Reader::new(std::fs::File::open("sample.bam")?);
    /// let fast = reader.parallel()?;
    /// let totals = fast.par_fold_records(|| 0u64, |n, _record| { *n += 1; Ok(()) })?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The error of cloning the file handle or of reading the header, and `Unsupported` off
    /// Unix: there, reading by position moves the file offset that this reader uses.
    pub fn parallel(&self) -> io::Result<ParallelReader> {
        super::parallel_reader(self.inner.get_ref(), None)
    }
}

impl<R> From<R> for Reader<R> {
    /// Creates a BAM reader over any reader of uncompressed BAM data, like `noodles-bam`'s.
    ///
    /// For a [`bgzf::Reader`], use [`Reader::from_bgzf`]: with `from`, each region query reads
    /// and inflates data after its last chunk too.
    fn from(inner: R) -> Self {
        Self {
            inner: bam::io::Reader::from(inner),
            hints: None,
        }
    }
}

impl<R> sam::alignment::io::Read<R> for Reader<R>
where
    R: Read,
{
    fn read_alignment_header(&mut self) -> io::Result<sam::Header> {
        self.read_header()
    }

    fn alignment_records<'a>(
        &'a mut self,
        header: &'a sam::Header,
    ) -> Box<dyn Iterator<Item = io::Result<Box<dyn sam::alignment::Record>>> + 'a> {
        sam::alignment::io::Read::alignment_records(&mut self.inner, header)
    }
}

/// An index that asks `index` for the chunks and tells the reader where they end.
struct ChunkSpy<'a, I> {
    index: &'a I,
    hints: &'a Hints,
}

impl<I> BinningIndex for ChunkSpy<'_, I>
where
    I: BinningIndex,
{
    fn min_shift(&self) -> u8 {
        self.index.min_shift()
    }

    fn depth(&self) -> u8 {
        self.index.depth()
    }

    fn header(&self) -> Option<&IndexHeader> {
        self.index.header()
    }

    fn reference_sequences(
        &self,
    ) -> Box<dyn Iterator<Item = &dyn noodles_csi::binning_index::ReferenceSequence> + '_> {
        self.index.reference_sequences()
    }

    fn unplaced_unmapped_record_count(&self) -> Option<u64> {
        self.index.unplaced_unmapped_record_count()
    }

    fn query(&self, reference_sequence_id: usize, interval: Interval) -> io::Result<Vec<Chunk>> {
        let chunks = self.index.query(reference_sequence_id, interval)?;
        self.hints.set(chunks.clone());
        Ok(chunks)
    }

    fn last_first_record_start_position(&self) -> Option<stock_bgzf::VirtualPosition> {
        self.index.last_first_record_start_position()
    }
}
