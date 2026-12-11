//! `use noodles_bam_par as bam;` must give the results of `use noodles_bam as bam;`.
//!
//! The scenarios are written once, in the `scenarios!` macro, and compiled twice: against
//! `noodles_bam` (the expected values) and against `noodles_bam_par`. Each test runs both and
//! compares what they return. Where stock `noodles` is known to lose reads (a CSI built by
//! `noodles-csi`), the test compares with a linear scan of the file instead.

mod common;

use std::{
    io::{self, Cursor, Read},
    sync::OnceLock,
};

use noodles_bam::{Index as BamIndex, Record, bai, index::Format};
use noodles_bgzf::{self as stock_bgzf, VirtualPosition, gzi};
use noodles_core::{Position, Region};
use noodles_csi::{self as csi};
use noodles_sam::{
    self as sam,
    alignment::{Record as _, RecordBuf},
};

// ---------------------------------------------------------------------------------------------
// Fixture: one BAM, built once with stock `noodles-bam`, with its indexes.
// ---------------------------------------------------------------------------------------------

struct Fixture {
    header: sam::Header,
    records: Vec<RecordBuf>,
    bytes: Vec<u8>,
    bai: bai::Index,
    noodles_csi: csi::Index,
    /// Start of every BGZF block after the first: `(compressed, uncompressed)` offsets, found by
    /// walking the frame headers and trailers of the file.
    gzi_entries: Vec<(u64, u64)>,
}

fn frame_walk(bytes: &[u8]) -> Vec<(u64, u64)> {
    let (mut c, mut u) = (0usize, 0u64);
    let mut starts = Vec::new();
    while c + 18 <= bytes.len() {
        let size = usize::from(u16::from_le_bytes([bytes[c + 16], bytes[c + 17]])) + 1;
        let isize = u32::from_le_bytes(bytes[c + size - 4..c + size].try_into().unwrap());
        c += size;
        u += u64::from(isize);
        if c < bytes.len() {
            starts.push((c as u64, u));
        }
    }
    starts
}

fn fixture() -> &'static Fixture {
    static FIXTURE: OnceLock<Fixture> = OnceLock::new();
    FIXTURE.get_or_init(|| {
        let header = common::make_multi_contig_header();
        let records = common::generate_rich_sorted_records(0x10C0_FFEE, 24_000);
        let bytes = common::stock_bam_bytes(&header, &records).unwrap();
        let BamIndex::Bai(bai) = common::stock_index_of(&bytes, Format::Bai).unwrap() else {
            panic!("expected a BAI");
        };
        let BamIndex::Csi(noodles_csi) = common::stock_index_of(&bytes, Format::Csi).unwrap()
        else {
            panic!("expected a CSI");
        };
        let gzi_entries = frame_walk(&bytes);
        assert!(
            gzi_entries.len() > 50,
            "the fixture must span many BGZF blocks"
        );
        Fixture {
            header,
            records,
            bytes,
            bai,
            noodles_csi,
            gzi_entries,
        }
    })
}

fn region(name: &str, start: usize, end: usize) -> Region {
    Region::new(
        name,
        Position::try_from(start).unwrap()..=Position::try_from(end).unwrap(),
    )
}

/// Fixed regions around the edges, plus random ones from a fixed seed.
fn regions() -> Vec<Region> {
    let mut regions = vec![
        "chr1".parse().unwrap(),
        "chr2".parse().unwrap(),
        "chr3".parse().unwrap(),
        "chr1:1-1".parse().unwrap(),
        "chr1:500-1500".parse().unwrap(),
        "chr1:18500-19500".parse().unwrap(),
        "chr1:16384-16385".parse().unwrap(),
        Region::new("chr2", Position::try_from(30_000).unwrap()..),
        "chr3:100000-120000".parse().unwrap(),
        // Past the end of the contig (an end past it, and a start past it).
        region("chr3", 119_000, 900_000),
        region("chr3", 500_000, 600_000),
        // Nothing there.
        region("chr1", 200_000, 210_000),
    ];
    let mut rng = common::ExtRng::new(0x5EED_0001);
    for _ in 0..60 {
        let contig = ["chr1", "chr2", "chr3"][rng.gen_range(3)];
        let len = [120_000usize, 180_000, 250_000][usize::from(contig.as_bytes()[3] - b'1')];
        let start = 1 + rng.gen_range(len);
        let width = [1usize, 100, 2_000, 30_000, 150_000][rng.gen_range(5)];
        regions.push(region(contig, start, (start + width).min(len)));
    }
    regions
}

/// A linear scan of the file with the overlap rule of stock `noodles`: what a query must return.
fn scan(bytes: &[u8], region: &Region) -> io::Result<Vec<Record>> {
    let mut reader = noodles_bam::io::Reader::new(bytes);
    let header = reader.read_header()?;
    let id = header
        .reference_sequences()
        .get_index_of(region.name())
        .unwrap();
    let interval = region.interval();
    let mut hits = Vec::new();
    for result in reader.records() {
        let record = result?;
        if record.reference_sequence_id().transpose()? != Some(id) {
            continue;
        }
        let unbounded = interval.start().is_none() && interval.end().is_none();
        let hit = unbounded
            || match (
                record.alignment_start().transpose()?,
                record.alignment_end().transpose()?,
            ) {
                (Some(start), Some(end)) => interval.intersects((start..=end).into()),
                _ => false,
            };
        if hit {
            hits.push(record);
        }
    }
    Ok(hits)
}

// ---------------------------------------------------------------------------------------------
// The scenarios, compiled once against each crate.
// ---------------------------------------------------------------------------------------------

macro_rules! scenarios {
    ($module:ident, $krate:ident) => {
        mod $module {
            use std::io::{self, Cursor, Read, Write};

            use noodles_bgzf::{self as stock_bgzf, VirtualPosition, gzi, io::Seek as _};
            use noodles_core::Region;
            use noodles_sam::{
                self as sam,
                alignment::{RecordBuf, io::Write as _},
            };
            use $krate as bam;

            pub fn header_text(bytes: &[u8]) -> io::Result<String> {
                let mut reader = bam::io::Reader::new(bytes);
                let header = reader.read_header()?;
                let mut text = Vec::new();
                sam::io::Writer::new(&mut text).write_header(&header)?;
                Ok(String::from_utf8(text).unwrap())
            }

            pub fn records(bytes: &[u8]) -> io::Result<Vec<bam::Record>> {
                let mut reader = bam::io::Reader::new(bytes);
                reader.read_header()?;
                reader.records().collect()
            }

            /// `read_record`, which returns the block size, with one reused record.
            pub fn read_record_loop(bytes: &[u8]) -> io::Result<(Vec<usize>, Vec<bam::Record>)> {
                let mut reader = bam::io::Reader::new(bytes);
                reader.read_header()?;
                let (mut sizes, mut records) = (Vec::new(), Vec::new());
                let mut record = bam::Record::default();
                loop {
                    match reader.read_record(&mut record)? {
                        0 => break,
                        n => {
                            sizes.push(n);
                            records.push(record.clone());
                        }
                    }
                }
                Ok((sizes, records))
            }

            pub fn record_bufs(bytes: &[u8]) -> io::Result<Vec<RecordBuf>> {
                let mut reader = bam::io::Reader::new(bytes);
                let header = reader.read_header()?;
                reader.record_bufs(&header).collect()
            }

            pub fn read_record_buf_loop(bytes: &[u8]) -> io::Result<Vec<RecordBuf>> {
                let mut reader = bam::io::Reader::new(bytes);
                let header = reader.read_header()?;
                let mut out = Vec::new();
                let mut record = RecordBuf::default();
                while reader.read_record_buf(&header, &mut record)? != 0 {
                    out.push(record.clone());
                }
                Ok(out)
            }

            /// The virtual position after the header and after every record, then at the end.
            pub fn virtual_positions(bytes: &[u8]) -> io::Result<Vec<u64>> {
                let mut reader = bam::io::Reader::new(bytes);
                let mut positions = Vec::new();
                reader.read_header()?;
                positions.push(u64::from(reader.get_ref().virtual_position()));
                let mut record = bam::Record::default();
                while reader.read_record(&mut record)? != 0 {
                    positions.push(u64::from(reader.get_ref().virtual_position()));
                }
                // The end of the data, and once more after another read at the end.
                assert_eq!(reader.read_record(&mut record)?, 0);
                positions.push(u64::from(reader.get_ref().virtual_position()));
                positions.push(reader.get_ref().position());
                Ok(positions)
            }

            /// Reads `n` records, then the rest, with the positions in between.
            pub fn part_then_rest(
                bytes: &[u8],
                n: usize,
            ) -> io::Result<(Vec<bam::Record>, u64, Vec<bam::Record>)> {
                let mut reader = bam::io::Reader::new(bytes);
                reader.read_header()?;
                let first = reader.records().take(n).collect::<io::Result<Vec<_>>>()?;
                let vp = u64::from(reader.get_ref().virtual_position());
                let rest = reader.records().collect::<io::Result<Vec<_>>>()?;
                Ok((first, vp, rest))
            }

            /// Seeks to each position (in the given order) and reads `n` records there.
            pub fn seek_and_read(
                bytes: &[u8],
                positions: &[u64],
                n: usize,
            ) -> io::Result<Vec<(u64, Vec<bam::Record>)>> {
                let mut reader = bam::io::Reader::new(Cursor::new(bytes));
                reader.read_header()?;
                let mut out = Vec::new();
                for &pos in positions {
                    let at = reader
                        .get_mut()
                        .seek_to_virtual_position(VirtualPosition::from(pos))?;
                    assert_eq!(u64::from(at), pos);
                    let records = reader.records().take(n).collect::<io::Result<Vec<_>>>()?;
                    out.push((u64::from(reader.get_ref().virtual_position()), records));
                }
                Ok(out)
            }

            pub fn seek_with_index_and_read(
                bytes: &[u8],
                entries: &[(u64, u64)],
                uncompressed: &[u64],
            ) -> io::Result<Vec<(u64, Vec<u8>)>> {
                let index = gzi::Index::from(entries.to_vec());
                let mut reader = bam::io::Reader::new(Cursor::new(bytes));
                let mut out = Vec::new();
                for &u in uncompressed {
                    let at = reader
                        .get_mut()
                        .seek_with_index(&index, io::SeekFrom::Start(u))?;
                    assert_eq!(at, u);
                    let mut buf = vec![0u8; 100];
                    let n = reader.get_mut().read(&mut buf)?;
                    buf.truncate(n);
                    out.push((u64::from(reader.get_ref().virtual_position()), buf));
                }
                Ok(out)
            }

            /// `IndexedReader::query` for every region, and what the reader does next.
            pub fn indexed_queries<I>(
                bytes: &[u8],
                index: I,
                regions: &[Region],
            ) -> io::Result<Vec<(Vec<bam::Record>, u64)>>
            where
                I: noodles_csi::BinningIndex + Clone + 'static,
            {
                let mut reader = bam::io::indexed_reader::Builder::default()
                    .set_index(index)
                    .build_from_reader(Cursor::new(bytes))?;
                let header = reader.read_header()?;
                let mut out = Vec::new();
                for region in regions {
                    let records = reader
                        .query(&header, region)?
                        .records()
                        .collect::<io::Result<Vec<_>>>()?;
                    out.push((records, u64::from(reader.get_ref().virtual_position())));
                }
                Ok(out)
            }

            /// `Reader::query` with the caller's index, for every region.
            pub fn reader_queries<I>(
                bytes: &[u8],
                index: &I,
                regions: &[Region],
            ) -> io::Result<Vec<Vec<bam::Record>>>
            where
                I: noodles_csi::BinningIndex,
            {
                let mut reader = bam::io::Reader::new(Cursor::new(bytes));
                let header = reader.read_header()?;
                regions
                    .iter()
                    .map(|region| {
                        reader
                            .query(&header, index, region)?
                            .records()
                            .collect::<io::Result<Vec<_>>>()
                    })
                    .collect()
            }

            /// `Query::read_record` (a reused record, the block size) for one region.
            pub fn query_read_record<I>(
                bytes: &[u8],
                index: I,
                region: &Region,
            ) -> io::Result<Vec<(usize, bam::Record)>>
            where
                I: noodles_csi::BinningIndex + 'static,
            {
                let mut reader = bam::io::indexed_reader::Builder::default()
                    .set_index(index)
                    .build_from_reader(Cursor::new(bytes))?;
                let header = reader.read_header()?;
                let mut query = reader.query(&header, region)?;
                let mut out = Vec::new();
                let mut record = bam::Record::default();
                loop {
                    match query.read_record(&mut record)? {
                        0 => break,
                        n => out.push((n, record.clone())),
                    }
                }
                Ok(out)
            }

            /// Takes `n` records of a query, drops it, and carries on with the reader.
            pub fn query_part_then_reader<I>(
                bytes: &[u8],
                index: I,
                region: &Region,
                n: usize,
            ) -> io::Result<(Vec<bam::Record>, u64, Vec<bam::Record>)>
            where
                I: noodles_csi::BinningIndex + 'static,
            {
                let mut reader = bam::io::indexed_reader::Builder::default()
                    .set_index(index)
                    .build_from_reader(Cursor::new(bytes))?;
                let header = reader.read_header()?;
                let first = reader
                    .query(&header, region)?
                    .records()
                    .take(n)
                    .collect::<io::Result<Vec<_>>>()?;
                let vp = u64::from(reader.get_ref().virtual_position());
                let rest = reader.records().take(25).collect::<io::Result<Vec<_>>>()?;
                Ok((first, vp, rest))
            }

            pub fn indexed_unmapped<I>(bytes: &[u8], index: I) -> io::Result<Vec<bam::Record>>
            where
                I: noodles_csi::BinningIndex + 'static,
            {
                let mut reader = bam::io::indexed_reader::Builder::default()
                    .set_index(index)
                    .build_from_reader(Cursor::new(bytes))?;
                reader.read_header()?;
                reader.query_unmapped()?.collect()
            }

            pub fn reader_unmapped<I>(bytes: &[u8], index: &I) -> io::Result<Vec<bam::Record>>
            where
                I: noodles_csi::BinningIndex,
            {
                let mut reader = bam::io::Reader::new(Cursor::new(bytes));
                reader.read_header()?;
                reader.query_unmapped(index)?.collect()
            }

            /// Errors of `query`: the kind of each, for regions that cannot be queried.
            pub fn query_error_kinds<I>(
                bytes: &[u8],
                index: I,
                regions: &[Region],
            ) -> io::Result<Vec<Option<io::ErrorKind>>>
            where
                I: noodles_csi::BinningIndex + 'static,
            {
                let mut reader = bam::io::indexed_reader::Builder::default()
                    .set_index(index)
                    .build_from_reader(Cursor::new(bytes))?;
                let header = reader.read_header()?;
                Ok(regions
                    .iter()
                    .map(|region| match reader.query(&header, region) {
                        Ok(query) => query.records().find_map(Result::err).map(|e| e.kind()),
                        Err(e) => Some(e.kind()),
                    })
                    .collect())
            }

            /// Writes with `bam::io::Writer`, returns the BAM bytes (inflated by stock `noodles`)
            /// and whether the file ends with the BGZF EOF marker.
            pub fn write(
                header: &sam::Header,
                records: &[RecordBuf],
            ) -> io::Result<(Vec<u8>, bool)> {
                let mut writer = bam::io::Writer::new(Vec::new());
                writer.write_header(header)?;
                for record in records {
                    writer.write_alignment_record(header, record)?;
                }
                let compressed = writer.into_inner().finish()?;
                let ends_with_eof = compressed.ends_with(&EOF);
                let mut inflated = Vec::new();
                stock_bgzf::io::Reader::new(&compressed[..]).read_to_end(&mut inflated)?;
                Ok((inflated, ends_with_eof))
            }

            pub fn write_bam_records(
                header: &sam::Header,
                records: &[bam::Record],
            ) -> io::Result<Vec<u8>> {
                let mut writer = bam::io::writer::Builder::default().build_from_writer(Vec::new());
                writer.write_header(header)?;
                for record in records {
                    writer.write_record(header, record)?;
                }
                writer.try_finish()?;
                let compressed = writer.into_inner().finish()?;
                let mut inflated = Vec::new();
                stock_bgzf::io::Reader::new(&compressed[..]).read_to_end(&mut inflated)?;
                Ok(inflated)
            }

            /// Writing without `finish`: what is in the sink after the writer is dropped.
            pub fn dropped_writer_ends_with_eof(header: &sam::Header) -> io::Result<bool> {
                use std::sync::{Arc, Mutex};

                #[derive(Clone, Default)]
                struct Sink(Arc<Mutex<Vec<u8>>>);

                impl Write for Sink {
                    fn write(&mut self, buf: &[u8]) -> io::Result<usize> {
                        self.0.lock().unwrap().extend_from_slice(buf);
                        Ok(buf.len())
                    }

                    fn flush(&mut self) -> io::Result<()> {
                        Ok(())
                    }
                }

                let sink = Sink::default();
                let mut writer = bam::io::Writer::new(sink.clone());
                writer.write_header(header)?;
                writer.write_record(header, &bam::Record::default())?;
                drop(writer);
                let bytes = sink.0.lock().unwrap().clone();
                Ok(bytes.ends_with(&EOF))
            }

            const EOF: [u8; 28] = [
                0x1f, 0x8b, 0x08, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0xff, 0x06, 0x00, 0x42, 0x43,
                0x02, 0x00, 0x1b, 0x00, 0x03, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            ];

            /// Read and write through the `sam::alignment::io` traits only, as `noodles-util` does.
            pub fn via_alignment_traits(bytes: &[u8]) -> io::Result<(Vec<u8>, usize)> {
                let mut reader: Box<dyn sam::alignment::io::Read<_>> =
                    Box::new(bam::io::Reader::new(bytes));
                let header = reader.read_alignment_header()?;

                let mut writer: Box<dyn sam::alignment::io::Write> =
                    Box::new(bam::io::Writer::new(Vec::new()));
                writer.write_alignment_header(&header)?;
                let mut n = 0;
                for result in reader.alignment_records(&header) {
                    let record = result?;
                    writer.write_alignment_record(&header, record.as_ref())?;
                    n += 1;
                }
                writer.finish(&header)?;
                drop(writer);

                // A second pass to get the bytes: the box hides the writer, so write again into
                // a sink that the test can see.
                let mut reader = bam::io::Reader::new(bytes);
                reader.read_header()?;
                let mut out = bam::io::Writer::new(Vec::new());
                out.write_alignment_header(&header)?;
                for result in reader.records() {
                    out.write_alignment_record(&header, &result?)?;
                }
                out.finish(&header)?;
                let compressed = out.into_inner().finish()?;
                let mut inflated = Vec::new();
                stock_bgzf::io::Reader::new(&compressed[..]).read_to_end(&mut inflated)?;
                Ok((inflated, n))
            }
        }
    };
}

scenarios!(stock, noodles_bam);
scenarios!(par, noodles_bam_par);

// ---------------------------------------------------------------------------------------------
// Tests
// ---------------------------------------------------------------------------------------------

#[test]
fn the_header_is_the_same() -> io::Result<()> {
    let bytes = &fixture().bytes;
    assert_eq!(par::header_text(bytes)?, stock::header_text(bytes)?);
    Ok(())
}

#[test]
fn records_of_the_whole_file_are_the_same() -> io::Result<()> {
    let f = fixture();
    let expected = stock::records(&f.bytes)?;
    assert_eq!(expected.len(), f.records.len());
    assert_eq!(par::records(&f.bytes)?, expected);
    Ok(())
}

#[test]
fn read_record_returns_the_same_sizes_and_records() -> io::Result<()> {
    let bytes = &fixture().bytes;
    assert_eq!(
        par::read_record_loop(bytes)?,
        stock::read_record_loop(bytes)?
    );
    Ok(())
}

#[test]
fn record_bufs_are_the_same() -> io::Result<()> {
    let bytes = &fixture().bytes;
    let expected = stock::record_bufs(bytes)?;
    assert_eq!(par::record_bufs(bytes)?, expected);
    assert_eq!(par::read_record_buf_loop(bytes)?, expected);
    assert_eq!(stock::read_record_buf_loop(bytes)?, expected);
    Ok(())
}

#[test]
fn the_virtual_position_is_the_same_after_every_record() -> io::Result<()> {
    let bytes = &fixture().bytes;
    let expected = stock::virtual_positions(bytes)?;
    assert!(expected.len() > 24_000);
    assert_eq!(par::virtual_positions(bytes)?, expected);
    Ok(())
}

#[test]
fn reading_part_of_the_file_then_continuing_gives_the_same_records_and_position() -> io::Result<()>
{
    let bytes = &fixture().bytes;
    for n in [0usize, 1, 7, 1_000, 23_999, 24_016, 30_000] {
        assert_eq!(
            par::part_then_rest(bytes, n)?,
            stock::part_then_rest(bytes, n)?,
            "n = {n}"
        );
    }
    Ok(())
}

#[test]
fn seeking_to_virtual_positions_reads_the_same_records() -> io::Result<()> {
    let f = fixture();
    // Positions that are real record starts, in an order that goes back and forth.
    let all = stock::virtual_positions(&f.bytes)?;
    let mut positions: Vec<u64> = [0usize, 5_000, 100, 20_000, 23_990, 1, 12_345, 7_000]
        .iter()
        .map(|&i| all[i])
        .collect();
    positions.push(all[3_000]);
    positions.push(all[3_000]);
    assert_eq!(
        par::seek_and_read(&f.bytes, &positions, 40)?,
        stock::seek_and_read(&f.bytes, &positions, 40)?
    );
    Ok(())
}

#[test]
fn seeking_with_a_gzi_index_reads_the_same_bytes() -> io::Result<()> {
    let f = fixture();
    let total = f.gzi_entries.last().unwrap().1 + 1_000;
    let mut rng = common::ExtRng::new(0x6212);
    let mut positions: Vec<u64> = (0..40)
        .map(|_| rng.gen_range(total as usize) as u64)
        .collect();
    positions.extend([
        0,
        1,
        f.gzi_entries[0].1,
        f.gzi_entries[0].1 - 1,
        f.gzi_entries[9].1,
    ]);
    assert_eq!(
        par::seek_with_index_and_read(&f.bytes, &f.gzi_entries, &positions)?,
        stock::seek_with_index_and_read(&f.bytes, &f.gzi_entries, &positions)?
    );
    Ok(())
}

#[test]
fn indexed_reader_queries_over_a_bai_return_the_same_records_and_positions() -> io::Result<()> {
    let f = fixture();
    let regions = regions();
    let expected = stock::indexed_queries(&f.bytes, f.bai.clone(), &regions)?;
    assert!(expected.iter().any(|(records, _)| records.len() > 100));
    assert_eq!(
        par::indexed_queries(&f.bytes, f.bai.clone(), &regions)?,
        expected
    );
    Ok(())
}

#[test]
fn indexed_reader_queries_over_a_bai_return_what_a_linear_scan_finds() -> io::Result<()> {
    let f = fixture();
    let regions = regions();
    let got = par::indexed_queries(&f.bytes, f.bai.clone(), &regions)?;
    for (region, (records, _)) in regions.iter().zip(&got) {
        assert_eq!(records, &scan(&f.bytes, region)?, "{region:?}");
    }
    Ok(())
}

#[test]
fn indexed_reader_queries_over_a_noodles_csi_return_what_a_linear_scan_finds() -> io::Result<()> {
    // Stock `noodles` loses reads here (see `csi_loffset`), so the scan is the expected value.
    let f = fixture();
    let regions = regions();
    let got = par::indexed_queries(&f.bytes, f.noodles_csi.clone(), &regions)?;
    for (region, (records, _)) in regions.iter().zip(&got) {
        assert_eq!(records, &scan(&f.bytes, region)?, "{region:?}");
    }
    Ok(())
}

#[test]
fn indexed_reader_queries_over_a_bam_index_enum_return_the_same_as_over_its_bai() -> io::Result<()>
{
    let f = fixture();
    let regions = regions();
    assert_eq!(
        par::indexed_queries(&f.bytes, BamIndex::Bai(f.bai.clone()), &regions)?,
        stock::indexed_queries(&f.bytes, BamIndex::Bai(f.bai.clone()), &regions)?
    );
    Ok(())
}

#[test]
fn reader_query_with_a_bai_returns_the_same_records() -> io::Result<()> {
    let f = fixture();
    let regions = regions();
    assert_eq!(
        par::reader_queries(&f.bytes, &f.bai, &regions)?,
        stock::reader_queries(&f.bytes, &f.bai, &regions)?
    );
    Ok(())
}

#[test]
fn reader_query_with_a_noodles_csi_returns_the_same_records_as_stock() -> io::Result<()> {
    // `Reader::query` uses the index's own `query`, so it loses what stock loses, no more.
    let f = fixture();
    let regions = regions();
    assert_eq!(
        par::reader_queries(&f.bytes, &f.noodles_csi, &regions)?,
        stock::reader_queries(&f.bytes, &f.noodles_csi, &regions)?
    );
    Ok(())
}

#[test]
fn query_read_record_returns_the_same_sizes_and_records() -> io::Result<()> {
    let f = fixture();
    for region in regions().iter().step_by(5) {
        assert_eq!(
            par::query_read_record(&f.bytes, f.bai.clone(), region)?,
            stock::query_read_record(&f.bytes, f.bai.clone(), region)?,
            "{region:?}"
        );
    }
    Ok(())
}

#[test]
fn the_reader_continues_after_a_partly_read_query_as_stock_does() -> io::Result<()> {
    let f = fixture();
    let region: Region = "chr1:18000-60000".parse().unwrap();
    for n in [0usize, 1, 10, 300] {
        assert_eq!(
            par::query_part_then_reader(&f.bytes, f.bai.clone(), &region, n)?,
            stock::query_part_then_reader(&f.bytes, f.bai.clone(), &region, n)?,
            "n = {n}"
        );
    }
    Ok(())
}

#[test]
fn unmapped_records_are_the_same() -> io::Result<()> {
    let f = fixture();
    let expected = stock::indexed_unmapped(&f.bytes, f.bai.clone())?;
    assert!(expected.len() >= 8);
    assert_eq!(par::indexed_unmapped(&f.bytes, f.bai.clone())?, expected);
    assert_eq!(stock::reader_unmapped(&f.bytes, &f.bai)?, expected);
    assert_eq!(par::reader_unmapped(&f.bytes, &f.bai)?, expected);
    Ok(())
}

#[test]
fn unmapped_records_over_a_csi_are_the_same() -> io::Result<()> {
    let f = fixture();
    assert_eq!(
        par::indexed_unmapped(&f.bytes, f.noodles_csi.clone())?,
        stock::indexed_unmapped(&f.bytes, f.noodles_csi.clone())?
    );
    Ok(())
}

#[test]
fn query_errors_have_the_same_kind_as_stock() -> io::Result<()> {
    let f = fixture();
    let reversed = region("chr1", 9_000, 100);
    let reversed_beyond = region("chr3", 900_000, 500_000);
    let max_end = region("chr1", 1, 600_000_000);
    let past_the_largest_start = region("chr1", 600_000_000, 600_000_001);
    let regions = [
        "chr9:1-10".parse().unwrap(),
        reversed,
        reversed_beyond,
        max_end,
        past_the_largest_start,
        region("chr3", 500_000, 600_000),
        "chr1:1-10".parse().unwrap(),
    ];
    for (name, index) in [
        ("bai", BamIndex::Bai(f.bai.clone())),
        ("csi", BamIndex::Csi(f.noodles_csi.clone())),
    ] {
        let expected = stock::query_error_kinds(&f.bytes, index.clone(), &regions)?;
        assert_eq!(expected[0], Some(io::ErrorKind::InvalidInput), "{name}");
        assert_eq!(
            par::query_error_kinds(&f.bytes, index, &regions)?,
            expected,
            "{name}"
        );
    }
    Ok(())
}

#[test]
fn what_the_writer_writes_is_the_same_bam() -> io::Result<()> {
    let f = fixture();
    let slice = &f.records[..3_000];
    let (expected, expected_eof) = stock::write(&f.header, slice)?;
    assert!(expected_eof);
    let (got, eof) = par::write(&f.header, slice)?;
    assert!(eof, "the file must end with the BGZF EOF marker");
    assert_eq!(got, expected);
    Ok(())
}

#[test]
fn write_record_writes_the_same_bam_as_write_alignment_record() -> io::Result<()> {
    let f = fixture();
    let records = stock::records(&f.bytes)?;
    let slice = &records[..2_000];
    assert_eq!(
        par::write_bam_records(&f.header, slice)?,
        stock::write_bam_records(&f.header, slice)?
    );
    Ok(())
}

#[test]
fn a_dropped_writer_seals_the_file_as_stock_does() -> io::Result<()> {
    let header = sam::Header::default();
    assert!(stock::dropped_writer_ends_with_eof(&header)?);
    assert!(par::dropped_writer_ends_with_eof(&header)?);
    Ok(())
}

#[test]
fn what_is_written_can_be_read_back_with_the_same_records() -> io::Result<()> {
    let f = fixture();
    let (inflated, _) = par::write(&f.header, &f.records[..4_000])?;
    let mut reader = noodles_bam::io::Reader::from(&inflated[..]);
    let header = reader.read_header()?;
    let back = reader
        .record_bufs(&header)
        .collect::<io::Result<Vec<_>>>()?;
    assert_eq!(back, f.records[..4_000]);
    Ok(())
}

#[test]
fn the_sam_alignment_io_traits_read_and_write_the_same() -> io::Result<()> {
    let bytes = &fixture().bytes;
    assert_eq!(
        par::via_alignment_traits(bytes)?,
        stock::via_alignment_traits(bytes)?
    );
    Ok(())
}

#[test]
fn a_reader_over_a_pipe_like_source_reads_the_same_records() -> io::Result<()> {
    /// Gives one byte per `read`, like a slow pipe.
    struct OneByte<'a>(&'a [u8]);

    impl Read for OneByte<'_> {
        fn read(&mut self, buf: &mut [u8]) -> io::Result<usize> {
            match (self.0.split_first(), buf.first_mut()) {
                (Some((&b, rest)), Some(slot)) => {
                    *slot = b;
                    self.0 = rest;
                    Ok(1)
                }
                _ => Ok(0),
            }
        }
    }

    let f = fixture();
    // A smaller file: one byte at a time is slow.
    let small = common::stock_bam_bytes(&f.header, &f.records[..400])?;
    let mut reader = noodles_bam_par::io::Reader::new(OneByte(&small));
    reader.read_header()?;
    let got = reader.records().collect::<io::Result<Vec<_>>>()?;
    assert_eq!(got, stock::records(&small)?);
    Ok(())
}

#[test]
fn a_bam_reader_over_a_stock_bgzf_reader_still_works() -> io::Result<()> {
    // `From<R>` takes any reader, also the stock BGZF reader.
    let f = fixture();
    let decoder = stock_bgzf::io::Reader::new(Cursor::new(&f.bytes[..]));
    let mut reader = noodles_bam_par::io::Reader::from(decoder);
    reader.read_header()?;
    let got = reader.records().collect::<io::Result<Vec<_>>>()?;
    assert_eq!(got, stock::records(&f.bytes)?);
    Ok(())
}

#[test]
fn gzi_offsets_of_the_fixture_are_block_starts() {
    // The oracle of the gzi test: check it against a stock walk, so a mistake there shows here.
    let f = fixture();
    let index = gzi::Index::from(f.gzi_entries.clone());
    let mut reader = stock_bgzf::io::Reader::new(Cursor::new(&f.bytes[..]));
    for &(c, u) in f.gzi_entries.iter().step_by(7) {
        let vp = index.query(u).unwrap();
        assert_eq!(vp, VirtualPosition::try_from((c, 0)).unwrap());
        reader.seek(vp).unwrap();
        assert_eq!(reader.virtual_position(), vp);
    }
}
