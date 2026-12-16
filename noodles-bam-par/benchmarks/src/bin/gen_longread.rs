//! Generates a synthetic unaligned ONT-like BAM (flag 4, tid -1, pos -1) with ~300 KB records:
//! random SEQ/QUAL plus MM/ML/RG/qs aux tags. No index is written.
//!
//! Usage: gen_longread <out.bam> [target_compressed_mib=300] [read_len=300000] [short_every=0]
//! `short_every = N > 0` inserts one 150 bp aligned short read after every N long reads.

use std::env;

use noodles_bam_par::ParallelWriter;
use noodles_sam as sam;
use sam::header::record::value::{Map, map::ReferenceSequence};

struct XorShift(u64);
impl XorShift {
    fn next(&mut self) -> u64 {
        let mut x = self.0;
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        self.0 = x;
        x
    }
}

fn record(rng: &mut XorShift, idx: usize, l_seq: usize, aligned: bool) -> Vec<u8> {
    let name = format!("ont_{idx:08}_{}", rng.next() % 1_000_000);
    let l_read_name = name.len() + 1;
    let mut r = Vec::with_capacity(l_seq * 2 + 1024);
    let (ref_id, pos): (i32, i32) = if aligned { (0, (rng.next() % 1_000_000) as i32) } else { (-1, -1) };
    r.extend_from_slice(&ref_id.to_le_bytes());
    r.extend_from_slice(&pos.to_le_bytes());
    r.push(l_read_name as u8);
    r.push(if aligned { 60 } else { 0 });
    r.extend_from_slice(&4680u16.to_le_bytes());
    r.extend_from_slice(&u16::from(aligned).to_le_bytes());
    r.extend_from_slice(&(if aligned { 0u16 } else { 4u16 }).to_le_bytes());
    r.extend_from_slice(&(l_seq as u32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&(-1i32).to_le_bytes());
    r.extend_from_slice(&0i32.to_le_bytes());
    r.extend_from_slice(name.as_bytes());
    r.push(0);
    if aligned {
        r.extend_from_slice(&((l_seq as u32) << 4).to_le_bytes());
    }
    const NIB: [u8; 4] = [1, 2, 4, 8];
    let mut i = 0;
    while i < l_seq.div_ceil(2) {
        let w = rng.next();
        for k in 0..8 {
            if i < l_seq.div_ceil(2) {
                let b = (w >> (k * 8)) as u8;
                r.push((NIB[usize::from(b & 3)] << 4) | NIB[usize::from((b >> 2) & 3)]);
                i += 1;
            }
        }
    }
    for _ in 0..l_seq {
        r.push(5 + (rng.next() % 36) as u8);
    }
    r.extend_from_slice(b"RGZgroup_1\0");
    let mm_len = l_seq / 40;
    r.extend_from_slice(b"MMZC+m?");
    for _ in 0..mm_len {
        r.push(b',');
        r.extend_from_slice((rng.next() % 40).to_string().as_bytes());
    }
    r.push(0);
    r.extend_from_slice(b"MLBC");
    r.extend_from_slice(&(mm_len as u32).to_le_bytes());
    for _ in 0..mm_len {
        r.push((rng.next() & 0xff) as u8);
    }
    r.extend_from_slice(b"qsf");
    r.extend_from_slice(&12.5f32.to_le_bytes());
    r
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let args: Vec<String> = env::args().collect();
    let out = args.get(1).expect("usage: gen_longread <out.bam> [mib] [read_len] [short_every]");
    let target_mib: u64 = args.get(2).and_then(|s| s.parse().ok()).unwrap_or(300);
    let read_len: usize = args.get(3).and_then(|s| s.parse().ok()).unwrap_or(300_000);
    let short_every: usize = args.get(4).and_then(|s| s.parse().ok()).unwrap_or(0);

    let header = sam::Header::builder()
        .add_reference_sequence("chr1", Map::<ReferenceSequence>::new(10_000_000usize.try_into()?))
        .build();
    let mut pw = ParallelWriter::builder().compression_level(6).threads(12).build_from_path(out)?;
    pw.write_header(&header)?;
    let mut rng = XorShift(0x1234_5678_9abc_def1);
    let (mut n, mut longs) = (0usize, 0usize);
    while pw.bytes_written() < target_mib << 20 {
        let l = read_len - (rng.next() % 20_000) as usize;
        pw.write_raw_record(&record(&mut rng, n, l, false))?;
        n += 1;
        longs += 1;
        if short_every > 0 && longs % short_every == 0 {
            pw.write_raw_record(&record(&mut rng, n, 150, true))?;
            n += 1;
        }
    }
    pw.finish()?;
    println!("wrote {n} records to {out}");
    Ok(())
}
