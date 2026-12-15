//! Single-copy owned BAM record ([`RawRecord`]) with zero-decode [`RecordRef`] and [`bam::Record`] conversions.

use std::io::{self, Read};

use bstr::BStr;
use noodles_bam::{self as bam, Record, RecordRef};
use noodles_core::Position;
use noodles_sam::{
    self as sam,
    alignment::record::{Flags, MappingQuality},
};

use crate::{
    RecordRefExt,
    aux::{AuxValueRef, find_aux_float, find_aux_int, find_aux_raw, find_aux_str},
    block_stream::validate_bam_record_bounds,
    ext::{
        alignment_end_from_parts, alignment_span_fast_raw, decode_bam_quality_ascii_into,
        decode_bam_quality_ascii_string_into, decode_bam_sequence_into,
        decode_bam_sequence_string_into, effective_cigar_bytes, query_alignment_span_fast_raw,
    },
    filter::RecordFilter,
};

static FALLBACK_EMPTY_RECORD: [u8; 34] = [
    0xff, 0xff, 0xff, 0xff, // ref_id = -1
    0xff, 0xff, 0xff, 0xff, // pos = -1
    0x02, // l_read_name = 2
    0xff, // mapq = 255
    0x48, 0x12, // bin
    0x00, 0x00, // n_cigar_op = 0
    0x04, 0x00, // flag = UNMAPPED
    0x00, 0x00, 0x00, 0x00, // l_seq = 0
    0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
    0xff, 0xff, 0xff, 0xff, // next_pos = -1
    0x00, 0x00, 0x00, 0x00, // tlen = 0
    b'*', 0x00, // read_name
];

/// Single-copy owned BAM binary record (`block_size` omitted, matching [`RecordRef`] framing).
///
/// # Examples
///
/// ```
/// use noodles_bam_par::RawRecord;
///
/// let raw = [
///     0xff, 0xff, 0xff, 0xff, // ref_id = -1
///     0xff, 0xff, 0xff, 0xff, // pos = -1
///     0x02, // l_read_name = 2
///     0xff, // mapq = 255
///     0x48, 0x12, // bin
///     0x00, 0x00, // n_cigar_op = 0
///     0x04, 0x00, // flag = UNMAPPED
///     0x00, 0x00, 0x00, 0x00, // l_seq = 0
///     0xff, 0xff, 0xff, 0xff, // next_ref_id = -1
///     0xff, 0xff, 0xff, 0xff, // next_pos = -1
///     0x00, 0x00, 0x00, 0x00, // tlen = 0
///     b'*', 0x00, // read_name
/// ];
///
/// let owned = RawRecord::from_raw_bytes(&raw)?;
/// assert!(owned.as_record_ref().flags().is_unmapped());
///
/// let bam_rec = owned.to_bam_record()?;
/// assert!(bam_rec.flags().is_unmapped());
/// # Ok::<_, std::io::Error>(())
/// ```
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RawRecord(Vec<u8>);

impl RawRecord {
    #[inline(always)]
    fn raw_aux_slice(&self) -> &[u8] {
        if self.0.len() < 32 {
            return &[];
        }
        let l_read_name = usize::from(self.0[8]);
        let n_cigar_op = usize::from(u16::from_le_bytes([self.0[12], self.0[13]]));
        let l_seq = i32::from_le_bytes([self.0[16], self.0[17], self.0[18], self.0[19]]);
        if l_seq < 0 {
            return &[];
        }
        let l_seq = l_seq as usize;
        let aux_start = 32 + l_read_name + n_cigar_op * 4 + l_seq.div_ceil(2) + l_seq;
        self.0.get(aux_start..).unwrap_or(&[])
    }

    #[inline(always)]
    fn raw_packed_sequence(&self) -> (&[u8], usize) {
        if self.0.len() < 32 {
            return (&[], 0);
        }
        let l_read_name = usize::from(self.0[8]);
        let n_cigar_op = usize::from(u16::from_le_bytes([self.0[12], self.0[13]]));
        let l_seq = i32::from_le_bytes([self.0[16], self.0[17], self.0[18], self.0[19]]);
        if l_seq <= 0 {
            return (&[], 0);
        }
        let l_seq = l_seq as usize;
        let seq_start = 32 + l_read_name + n_cigar_op * 4;
        let packed = self
            .0
            .get(seq_start..seq_start + l_seq.div_ceil(2))
            .unwrap_or(&[]);
        (packed, l_seq)
    }

    #[inline(always)]
    fn raw_quality_scores(&self) -> &[u8] {
        if self.0.len() < 32 {
            return &[];
        }
        let l_read_name = usize::from(self.0[8]);
        let n_cigar_op = usize::from(u16::from_le_bytes([self.0[12], self.0[13]]));
        let l_seq = i32::from_le_bytes([self.0[16], self.0[17], self.0[18], self.0[19]]);
        if l_seq <= 0 {
            return &[];
        }
        let l_seq = l_seq as usize;
        let qual_start = 32 + l_read_name + n_cigar_op * 4 + l_seq.div_ceil(2);
        let qual = self.0.get(qual_start..qual_start + l_seq).unwrap_or(&[]);
        if qual.iter().all(|&b| b == 0xff) {
            &[]
        } else {
            qual
        }
    }

    /// Validates and clones raw BAM record bytes into an owned [`RawRecord`].
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RawRecord;
    ///
    /// let bytes = RawRecord::default().into_vec();
    /// let record = RawRecord::from_raw_bytes(&bytes)?;
    /// assert_eq!(record.as_bytes(), &bytes[..]);
    ///
    /// assert!(RawRecord::from_raw_bytes(&bytes[..10]).is_err()); // shorter than the fixed fields
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_raw_bytes(bytes: &[u8]) -> io::Result<Self> {
        validate_bam_record_bounds(bytes)?;
        Ok(Self(bytes.to_vec()))
    }

    /// Encodes any [`noodles_sam::alignment::Record`] into a validated [`RawRecord`].
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RawRecord;
    /// use noodles_sam as sam;
    ///
    /// let header = sam::Header::default();
    /// let source = noodles_bam::Record::default();
    /// let record = RawRecord::from_alignment_record(&header, &source)?;
    /// assert_eq!(record.to_bam_record()?, source);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn from_alignment_record(
        header: &sam::Header,
        record: &dyn sam::alignment::Record,
    ) -> io::Result<Self> {
        use sam::alignment::io::Write as _;

        let mut framed = Vec::with_capacity(128);
        let mut writer = bam::io::Writer::from(&mut framed);
        writer.write_alignment_record(header, record)?;
        if framed.len() < 4 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "encoded BAM record missing block_size",
            ));
        }
        let block_size = u32::from_le_bytes([framed[0], framed[1], framed[2], framed[3]]) as usize;
        if framed.len() != 4 + block_size {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "encoded BAM record block_size mismatch",
            ));
        }
        let payload = framed.split_off(4);
        validate_bam_record_bounds(&payload)?;
        Ok(Self(payload))
    }

    /// Reuses an existing buffer to store a copy of validated raw BAM record bytes.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RawRecord;
    ///
    /// let bytes = RawRecord::default().into_vec();
    /// let mut record = RawRecord::default();
    /// record.copy_from_slice(&bytes)?; // reuses the buffer of `record`
    /// assert_eq!(record.as_bytes(), &bytes[..]);
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn copy_from_slice(&mut self, bytes: &[u8]) -> io::Result<()> {
        validate_bam_record_bounds(bytes)?;
        self.copy_from_validated_slice(bytes);
        Ok(())
    }

    #[inline]
    pub(crate) fn from_validated_slice(bytes: &[u8]) -> Self {
        Self(bytes.to_vec())
    }

    #[inline]
    pub(crate) fn copy_from_validated_slice(&mut self, bytes: &[u8]) {
        self.0.clear();
        self.0.extend_from_slice(bytes);
    }

    #[inline]
    pub(crate) fn fallback_record_ref<'a>() -> RecordRef<'a> {
        RecordRef::new(&FALLBACK_EMPTY_RECORD).unwrap_or_else(|| unreachable!())
    }

    /// Returns the raw BAM binary payload (`refID..aux`).
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RawRecord;
    ///
    /// let record = RawRecord::default();
    /// assert_eq!(record.as_bytes().len(), 34); // 32 fixed bytes and the name `*\0`
    /// ```
    #[inline(always)]
    pub fn as_bytes(&self) -> &[u8] {
        &self.0
    }

    /// Borrows this owned record as a zero-copy [`RecordRef`].
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RawRecord;
    ///
    /// let record = RawRecord::default();
    /// assert!(record.as_record_ref().flags().is_unmapped());
    /// ```
    #[inline]
    pub fn as_record_ref(&self) -> RecordRef<'_> {
        RecordRef::new(&self.0).unwrap_or_else(Self::fallback_record_ref)
    }

    /// Decodes this raw record into an existing [`noodles_bam::Record`], reusing its buffer.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::{RawRecord, bam};
    ///
    /// let raw = RawRecord::default();
    /// let mut record = bam::Record::default(); // reuse one `record` for many raw records
    /// raw.read_into_bam_record(&mut record)?;
    /// assert!(record.flags().is_unmapped());
    /// # Ok::<_, std::io::Error>(())
    /// ```
    pub fn read_into_bam_record(&self, dst: &mut Record) -> io::Result<()> {
        raw_bytes_into_bam_record(&self.0, dst)
    }

    /// Converts into an owned [`noodles_bam::Record`] via single binary framing read (no field decode/re-encode).
    ///
    /// See the example on [`RawRecord`].
    pub fn to_bam_record(&self) -> io::Result<Record> {
        raw_bytes_to_bam_record_owned(&self.0)
    }

    /// Consumes this wrapper and returns the inner binary vector.
    ///
    /// # Examples
    ///
    /// ```
    /// use noodles_bam_par::RawRecord;
    ///
    /// let bytes: Vec<u8> = RawRecord::default().into_vec();
    /// assert_eq!(bytes.len(), 34);
    /// ```
    pub fn into_vec(self) -> Vec<u8> {
        self.0
    }
}

impl Default for RawRecord {
    fn default() -> Self {
        Self(FALLBACK_EMPTY_RECORD.to_vec())
    }
}

impl sam::alignment::Record for RawRecord {
    fn name(&self) -> Option<&BStr> {
        self.as_record_ref().name()
    }

    fn flags(&self) -> io::Result<Flags> {
        Ok(self.as_record_ref().flags())
    }

    fn reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        _: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        self.as_record_ref().reference_sequence_id()
    }

    fn alignment_start(&self) -> Option<io::Result<Position>> {
        self.as_record_ref().alignment_start()
    }

    fn mapping_quality(&self) -> Option<io::Result<MappingQuality>> {
        self.as_record_ref().mapping_quality().map(Ok)
    }

    fn cigar(&self) -> Box<dyn sam::alignment::record::Cigar + '_> {
        Box::new(self.as_record_ref().cigar())
    }

    fn mate_reference_sequence_id<'r, 'h: 'r>(
        &'r self,
        _: &'h sam::Header,
    ) -> Option<io::Result<usize>> {
        self.as_record_ref().mate_reference_sequence_id()
    }

    fn mate_alignment_start(&self) -> Option<io::Result<Position>> {
        self.as_record_ref().mate_alignment_start()
    }

    fn template_length(&self) -> io::Result<i32> {
        Ok(self.as_record_ref().template_length())
    }

    fn sequence(&self) -> Box<dyn sam::alignment::record::Sequence + '_> {
        Box::new(self.as_record_ref().sequence())
    }

    fn quality_scores(&self) -> Box<dyn sam::alignment::record::QualityScores + '_> {
        Box::new(self.as_record_ref().quality_scores())
    }

    fn data(&self) -> Box<dyn sam::alignment::record::Data<'_> + '_> {
        Box::new(self.as_record_ref().data())
    }
}

impl RecordRefExt for RawRecord {
    #[inline]
    fn alignment_span_fast(&self) -> io::Result<Option<usize>> {
        if self.0.len() < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32 bytes",
            ));
        }
        alignment_span_fast_raw(&self.0)
    }

    #[inline]
    fn query_alignment_span_fast(&self) -> io::Result<Option<usize>> {
        if self.0.len() < 32 {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "BAM record shorter than 32 bytes",
            ));
        }
        query_alignment_span_fast_raw(&self.0)
    }

    #[inline]
    fn alignment_end_fast(&self) -> Option<io::Result<Position>> {
        if self.0.len() < 32 {
            return self.as_record_ref().alignment_end_fast();
        }
        // Exact `htslib` CG resolution (the raw bytes are at hand, unlike for a `RecordRef`).
        match effective_cigar_bytes(&self.0) {
            Ok(cigar) => alignment_end_from_parts(self.as_record_ref().alignment_start(), cigar),
            Err(e) => Some(Err(e)),
        }
    }

    #[inline(always)]
    fn matches_filter(&self, filter: RecordFilter) -> bool {
        filter.matches_raw_head(&self.0)
    }

    #[inline]
    fn aux_raw(&self, tag: [u8; 2]) -> io::Result<Option<AuxValueRef<'_>>> {
        find_aux_raw(self.raw_aux_slice(), tag)
    }

    #[inline]
    fn aux_int(&self, tag: [u8; 2]) -> io::Result<Option<i64>> {
        find_aux_int(self.raw_aux_slice(), tag)
    }

    #[inline]
    fn aux_str(&self, tag: [u8; 2]) -> io::Result<Option<&[u8]>> {
        find_aux_str(self.raw_aux_slice(), tag)
    }

    #[inline]
    fn aux_float(&self, tag: [u8; 2]) -> io::Result<Option<f32>> {
        find_aux_float(self.raw_aux_slice(), tag)
    }

    #[inline]
    fn decode_sequence_into(&self, dst: &mut Vec<u8>) {
        let (packed, l_seq) = self.raw_packed_sequence();
        decode_bam_sequence_into(packed, l_seq, dst);
    }

    #[inline]
    fn decode_sequence_string_into(&self, dst: &mut String) {
        let (packed, l_seq) = self.raw_packed_sequence();
        decode_bam_sequence_string_into(packed, l_seq, dst);
    }

    #[inline]
    fn decode_quality_ascii_into(&self, dst: &mut Vec<u8>) {
        decode_bam_quality_ascii_into(self.raw_quality_scores(), dst);
    }

    #[inline]
    fn decode_quality_ascii_string_into(&self, dst: &mut String) {
        decode_bam_quality_ascii_string_into(self.raw_quality_scores(), dst);
    }
}

/// `Read` over one framed BAM record: the 4-byte `block_size`, then the payload, read straight
/// from the caller's slice (no copy of its own).
///
/// It points at the slice only while [`read_framed`] runs: `read_framed` sets the pointer, runs
/// the stock `read_record` and clears it again (also on a panic). Outside that call the feeder is
/// empty and reads nothing.
pub(crate) struct Feeder {
    /// `block_size`, little-endian.
    len: [u8; 4],
    /// Start of the payload slice, or null when no record is loaded.
    src: *const u8,
    /// Length of the payload slice.
    src_len: usize,
    /// Bytes served so far: the 4 length bytes first, then the payload.
    pos: usize,
}

// SAFETY: `src` is only dereferenced inside `read_framed`, on the thread that runs it, while the
// slice it points into is borrowed by that call; between calls it is null. Moving the feeder to
// another thread therefore never moves a live borrow.
unsafe impl Send for Feeder {}

impl Default for Feeder {
    fn default() -> Self {
        Self {
            len: [0; 4],
            src: std::ptr::null(),
            src_len: 0,
            pos: 0,
        }
    }
}

impl Feeder {
    #[inline]
    fn load(&mut self, raw: &[u8], len: u32) {
        self.len = len.to_le_bytes();
        self.src = raw.as_ptr();
        self.src_len = raw.len();
        self.pos = 0;
    }

    #[inline]
    fn unload(&mut self) {
        self.src = std::ptr::null();
        self.src_len = 0;
        self.pos = 0;
    }
}

impl Read for Feeder {
    #[inline]
    fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
        if self.src.is_null() {
            return Ok(0);
        }
        if self.pos < 4 {
            let rest = &self.len[self.pos..];
            let n = rest.len().min(buf.len());
            buf[..n].copy_from_slice(&rest[..n]);
            self.pos += n;
            return Ok(n);
        }
        // SAFETY: `src` is non-null, so `load` set it from a live `&[u8]` of `src_len` bytes that
        // `read_framed` borrows for the whole time the pointer is set (see `Feeder`).
        let src = unsafe { std::slice::from_raw_parts(self.src, self.src_len) };
        let rest = &src[self.pos - 4..];
        let n = rest.len().min(buf.len());
        buf[..n].copy_from_slice(&rest[..n]);
        self.pos += n;
        Ok(n)
    }
}

/// Clears the feeder when `read_framed` returns or unwinds.
struct Unload<'a>(&'a mut bam::io::Reader<Feeder>);

impl Drop for Unload<'_> {
    fn drop(&mut self) {
        self.0.get_mut().unload();
    }
}

/// Allocation-free decoder from validated raw BAM payload bytes into [`noodles_bam::Record`].
///
/// It owns one persistent [`bam::io::Reader`] over a [`Feeder`] that reads the payload in place.
/// Each decode runs the stock `read_record` (so validation and errors are exactly those of
/// noodles), which copies the payload once into the reader's own buffer and then swaps it with the
/// destination record's buffer. The two buffers therefore ping-pong between the reader and the
/// caller's record: once both have grown to the largest record, no allocation or zero-fill happens
/// per record.
pub(crate) struct BamRecordDecoder {
    reader: bam::io::Reader<Feeder>,
    /// Scratch record used by [`Self::decode_owned`].
    scratch: Record,
}

impl Default for BamRecordDecoder {
    fn default() -> Self {
        Self {
            reader: bam::io::Reader::from(Feeder::default()),
            scratch: Record::default(),
        }
    }
}

/// Points the feeder at `raw` (after its `block_size`) and runs the stock `read_record`, which
/// validates the record. The feeder is cleared again before this returns.
#[inline]
fn read_framed(
    reader: &mut bam::io::Reader<Feeder>,
    raw: &[u8],
    dst: &mut Record,
) -> io::Result<()> {
    let len_u32 = u32::try_from(raw.len())
        .map_err(|_| io::Error::new(io::ErrorKind::InvalidData, "BAM record exceeds u32::MAX"))?;
    reader.get_mut().load(raw, len_u32);
    let guard = Unload(reader);
    let n = guard.0.read_record(dst);
    drop(guard);
    let n = n?;
    if n == 0 {
        return Err(io::Error::new(
            io::ErrorKind::UnexpectedEof,
            "empty BAM raw record",
        ));
    }
    Ok(())
}

impl BamRecordDecoder {
    /// Decodes `raw` (`refID..aux`, no `block_size`) into `dst`, reusing `dst`'s buffer.
    #[inline]
    pub(crate) fn decode_into(&mut self, raw: &[u8], dst: &mut Record) -> io::Result<()> {
        read_framed(&mut self.reader, raw, dst)
    }

    /// Decodes `raw` into a freshly owned [`Record`].
    ///
    /// The record is first decoded into a recycled scratch record and then cloned out: one
    /// exact-size allocation plus one copy per record, with no zero-fill and no temporary
    /// `Record::default()`.
    #[inline]
    pub(crate) fn decode_owned(&mut self, raw: &[u8]) -> io::Result<Record> {
        read_framed(&mut self.reader, raw, &mut self.scratch)?;
        Ok(self.scratch.clone())
    }
}

thread_local! {
    static TLS_DECODER: std::cell::RefCell<BamRecordDecoder> =
        std::cell::RefCell::new(BamRecordDecoder::default());
}

/// Decodes `raw` into `dst` through a thread-local [`BamRecordDecoder`] (no per-call allocation
/// after warm-up).
#[inline]
pub(crate) fn raw_bytes_into_bam_record(raw: &[u8], dst: &mut Record) -> io::Result<()> {
    TLS_DECODER.with(|d| match d.try_borrow_mut() {
        Ok(mut d) => d.decode_into(raw, dst),
        // Re-entrancy is impossible today; fall back to a throwaway decoder rather than panic.
        Err(_) => BamRecordDecoder::default().decode_into(raw, dst),
    })
}

/// Decodes `raw` into a freshly owned, exactly sized [`Record`] through the thread-local decoder.
#[inline]
pub(crate) fn raw_bytes_to_bam_record_owned(raw: &[u8]) -> io::Result<Record> {
    TLS_DECODER.with(|d| match d.try_borrow_mut() {
        Ok(mut d) => d.decode_owned(raw),
        Err(_) => BamRecordDecoder::default().decode_owned(raw),
    })
}
