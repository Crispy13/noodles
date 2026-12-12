//! BAM writer.

use std::{
    fmt,
    fs::File,
    io::{self, Write},
    path::Path,
};

use noodles_bam as bam;
use noodles_sam as sam;

use crate::writer::ParallelWriter;

/// A BAM writer builder.
///
/// # Examples
///
/// ```no_run
/// use noodles_bam_par::io::writer::Builder;
/// let writer = Builder::default().build_from_path("out.bam")?;
/// # Ok::<_, std::io::Error>(())
/// ```
#[must_use = "a builder does nothing until it is built"]
#[derive(Debug, Default)]
pub struct Builder;

impl Builder {
    /// Builds a BAM writer from a path.
    ///
    /// # Examples
    ///
    /// ```no_run
    /// use noodles_bam_par as bam;
    /// let writer = bam::io::writer::Builder::default().build_from_path("out.bam")?;
    /// # Ok::<_, std::io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Returns the error of creating the file.
    pub fn build_from_path<P>(self, dst: P) -> io::Result<Writer<File>>
    where
        P: AsRef<Path>,
    {
        File::create(dst).map(Writer::new)
    }

    /// Builds a BAM writer from a writer.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par as bam;
    /// let writer = bam::io::writer::Builder::default().build_from_writer(io::sink());
    /// ```
    pub fn build_from_writer<W>(self, writer: W) -> Writer<W>
    where
        W: Write,
    {
        Writer::new(writer)
    }
}

/// A BAM writer.
///
/// This has the methods of [`noodles_bam::io::Writer`]. The records are encoded on the calling
/// thread and compressed on a Rayon pool, with a few batches in flight. Its inner writer is a
/// [`ParallelWriter`]: [`Writer::into_inner`] returns it, and its `finish` writes the BGZF EOF
/// marker and returns `W`.
///
/// A failed write is reported by the call that notices it, which can be a later call, and the
/// output is then never sealed with an EOF marker. Dropping the writer without
/// [`Writer::try_finish`] or `into_inner().finish()` writes the EOF marker as far as possible
/// and ignores errors, like `noodles-bam` does.
///
/// # Examples
///
/// ```
/// # use std::io;
/// use noodles_bam_par as bam;
/// use noodles_sam as sam;
///
/// let mut writer = bam::io::Writer::new(io::sink());
///
/// let header = sam::Header::default();
/// writer.write_header(&header)?;
///
/// let record = bam::Record::default();
/// writer.write_record(&header, &record)?;
/// # Ok::<(), io::Error>(())
/// ```
pub struct Writer<W: Write> {
    inner: ParallelWriter<W>,
}

impl<W: Write> fmt::Debug for Writer<W> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.debug_struct("Writer").finish_non_exhaustive()
    }
}

impl<W> Writer<W>
where
    W: Write,
{
    /// Creates a BAM writer with a default compression level.
    ///
    /// The given stream is wrapped in a [`ParallelWriter`] (level 6, current Rayon pool).
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par as bam;
    /// let writer = bam::io::Writer::new(io::sink());
    /// ```
    pub fn new(writer: W) -> Self {
        Self::from(ParallelWriter::new(writer))
    }

    /// Returns a reference to the underlying writer.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par as bam;
    /// let writer = bam::io::Writer::new(Vec::new());
    /// assert!(writer.get_ref().get_ref().is_empty());
    /// ```
    pub fn get_ref(&self) -> &ParallelWriter<W> {
        &self.inner
    }

    /// Returns a mutable reference to the underlying writer.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par as bam;
    /// let mut writer = bam::io::Writer::new(Vec::new());
    /// assert!(writer.get_mut().get_ref().is_empty());
    /// ```
    pub fn get_mut(&mut self) -> &mut ParallelWriter<W> {
        &mut self.inner
    }

    /// Returns the underlying writer.
    ///
    /// Call `finish` on it to write the EOF marker and get back `W`.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par as bam;
    /// let writer = bam::io::Writer::new(Vec::new());
    /// let bytes = writer.into_inner().finish()?;
    /// assert_eq!(bytes.len(), 28);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn into_inner(self) -> ParallelWriter<W> {
        self.inner
    }

    /// Writes a SAM header.
    ///
    /// This writes the BAM magic number, the raw SAM header, and a copy of the reference sequence
    /// dictionary as binary reference sequences.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par as bam;
    /// use noodles_sam as sam;
    ///
    /// let mut writer = bam::io::Writer::new(io::sink());
    ///
    /// let header = sam::Header::builder().add_comment("noodles-bam").build();
    /// writer.write_header(&header)?;
    /// # Ok::<(), io::Error>(())
    /// ```
    pub fn write_header(&mut self, header: &sam::Header) -> io::Result<()> {
        self.inner.write_header(header)
    }

    /// Writes a BAM record.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par as bam;
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    ///
    /// let mut writer = bam::io::Writer::new(io::sink());
    /// writer.write_header(&header)?;
    ///
    /// let record = bam::Record::default();
    /// writer.write_record(&header, &record)?;
    /// # Ok::<(), io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The error of encoding the record, or of an earlier write that failed in the background.
    pub fn write_record(&mut self, header: &sam::Header, record: &bam::Record) -> io::Result<()> {
        self.inner.write_record(header, record)
    }

    /// Attempts to finish the output stream.
    ///
    /// This writes everything that is staged and the EOF marker, and waits for it. It is
    /// typically only manually called if the underlying stream is needed before the writer is
    /// dropped.
    ///
    /// # Examples
    ///
    /// ```
    /// # use std::io;
    /// use noodles_bam_par as bam;
    /// let mut writer = bam::io::Writer::new(io::sink());
    /// writer.try_finish()?;
    /// # Ok::<(), io::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// The first error of writing to the stream. A writer that failed is never sealed.
    pub fn try_finish(&mut self) -> io::Result<()> {
        self.inner.try_finish()
    }
}

impl<W> From<ParallelWriter<W>> for Writer<W>
where
    W: Write,
{
    /// Wraps a [`ParallelWriter`], which can be configured with its builder.
    fn from(inner: ParallelWriter<W>) -> Self {
        Self { inner }
    }
}

impl<W> sam::alignment::io::Write for Writer<W>
where
    W: Write,
{
    fn write_alignment_header(&mut self, header: &sam::Header) -> io::Result<()> {
        self.write_header(header)
    }

    fn write_alignment_record(
        &mut self,
        header: &sam::Header,
        record: &dyn sam::alignment::Record,
    ) -> io::Result<()> {
        self.inner.write_alignment_record(header, record)
    }

    fn finish(&mut self, _: &sam::Header) -> io::Result<()> {
        self.try_finish()
    }
}
