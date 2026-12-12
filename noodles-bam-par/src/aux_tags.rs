//! Zero-copy raw BAM auxiliary tag scanner.

use std::io;

use bstr::ByteSlice;

/// Zero-copy borrowed auxiliary tag value decoded directly from BAM binary `data()` bytes.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::{AuxValueRef, find_aux_raw};
///
/// // Aux data of a record: `NM:C:3` and `RG:Z:grp1`.
/// let aux = b"NMC\x03RGZgrp1\0";
///
/// assert_eq!(find_aux_raw(aux, *b"NM")?, Some(AuxValueRef::Int(3)));
/// assert_eq!(find_aux_raw(aux, *b"RG")?, Some(AuxValueRef::Str(b"grp1")));
/// assert_eq!(find_aux_raw(aux, *b"XX")?, None);
/// # Ok::<_, std::io::Error>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub enum AuxValueRef<'a> {
    /// Printable character (`A`).
    Char(u8),
    /// Signed or unsigned integer (`c`, `C`, `s`, `S`, `i`, `I`) promoted to `i64`.
    Int(i64),
    /// 32-bit IEEE 754 float (`f`).
    Float(f32),
    /// NUL-free ASCII string view (`Z`).
    Str(&'a [u8]),
    /// NUL-free hex string view (`H`).
    Hex(&'a [u8]),
    /// Typed numeric array view (`B`) with subtype char (`c/C/s/S/i/I/f`), element count, and little-endian bytes.
    Array {
        /// Element type tag (`b'c'`, `b'C'`, `b's'`, `b'S'`, `b'i'`, `b'I'`, or `b'f'`).
        subtype: u8,
        /// Number of elements in `bytes`.
        count: usize,
        /// Little-endian raw array payload.
        bytes: &'a [u8],
    },
}

/// Scans `aux` bytes for `target` without allocating or decoding unrelated tags.
///
/// See [`AuxValueRef`] for a runnable example. On a record, use
/// [`RecordRefExt::aux_raw`](crate::RecordRefExt::aux_raw), which passes the aux bytes for you.
///
/// # Errors
///
/// `InvalidData` if the aux bytes are truncated before the tag is found.
pub fn find_aux_raw<'a>(aux: &'a [u8], target: [u8; 2]) -> io::Result<Option<AuxValueRef<'a>>> {
    let mut p = 0usize;
    while p < aux.len() {
        let Some(val_start) = p.checked_add(3) else {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "aux tag offset overflow",
            ));
        };
        if val_start > aux.len() {
            return Err(io::Error::new(
                io::ErrorKind::InvalidData,
                "truncated BAM aux tag header",
            ));
        }

        let tag = [aux[p], aux[p + 1]];
        let ty = aux[p + 2];
        p = val_start;

        match ty {
            b'A' => {
                if p + 1 > aux.len() {
                    return Err(truncated_aux());
                }
                let v = aux[p];
                p += 1;
                if tag == target {
                    return Ok(Some(AuxValueRef::Char(v)));
                }
            }
            b'c' => {
                if p + 1 > aux.len() {
                    return Err(truncated_aux());
                }
                let v = i64::from(aux[p] as i8);
                p += 1;
                if tag == target {
                    return Ok(Some(AuxValueRef::Int(v)));
                }
            }
            b'C' => {
                if p + 1 > aux.len() {
                    return Err(truncated_aux());
                }
                let v = i64::from(aux[p]);
                p += 1;
                if tag == target {
                    return Ok(Some(AuxValueRef::Int(v)));
                }
            }
            b's' => {
                let Some(arr) = aux.get(p..p + 2) else {
                    return Err(truncated_aux());
                };
                let b: [u8; 2] = arr.try_into().map_err(|_| truncated_aux())?;
                p += 2;
                if tag == target {
                    return Ok(Some(AuxValueRef::Int(i64::from(i16::from_le_bytes(b)))));
                }
            }
            b'S' => {
                let Some(arr) = aux.get(p..p + 2) else {
                    return Err(truncated_aux());
                };
                let b: [u8; 2] = arr.try_into().map_err(|_| truncated_aux())?;
                p += 2;
                if tag == target {
                    return Ok(Some(AuxValueRef::Int(i64::from(u16::from_le_bytes(b)))));
                }
            }
            b'i' => {
                let Some(arr) = aux.get(p..p + 4) else {
                    return Err(truncated_aux());
                };
                let b: [u8; 4] = arr.try_into().map_err(|_| truncated_aux())?;
                p += 4;
                if tag == target {
                    return Ok(Some(AuxValueRef::Int(i64::from(i32::from_le_bytes(b)))));
                }
            }
            b'I' => {
                let Some(arr) = aux.get(p..p + 4) else {
                    return Err(truncated_aux());
                };
                let b: [u8; 4] = arr.try_into().map_err(|_| truncated_aux())?;
                p += 4;
                if tag == target {
                    return Ok(Some(AuxValueRef::Int(i64::from(u32::from_le_bytes(b)))));
                }
            }
            b'f' => {
                let Some(arr) = aux.get(p..p + 4) else {
                    return Err(truncated_aux());
                };
                let b: [u8; 4] = arr.try_into().map_err(|_| truncated_aux())?;
                p += 4;
                if tag == target {
                    return Ok(Some(AuxValueRef::Float(f32::from_le_bytes(b))));
                }
            }
            b'Z' | b'H' => {
                let Some(nul_rel) = aux[p..].find_byte(0) else {
                    return Err(io::Error::new(
                        io::ErrorKind::InvalidData,
                        "unterminated BAM aux string tag",
                    ));
                };
                let slice = &aux[p..p + nul_rel];
                p += nul_rel + 1;
                if tag == target {
                    return Ok(Some(if ty == b'Z' {
                        AuxValueRef::Str(slice)
                    } else {
                        AuxValueRef::Hex(slice)
                    }));
                }
            }
            b'B' => {
                let Some(hdr) = aux.get(p..p + 5) else {
                    return Err(truncated_aux());
                };
                let subtype = hdr[0];
                let cnt_bytes: [u8; 4] = hdr[1..5].try_into().map_err(|_| truncated_aux())?;
                let count = u32::from_le_bytes(cnt_bytes) as usize;
                let elem_sz = match subtype {
                    b'c' | b'C' => 1usize,
                    b's' | b'S' => 2usize,
                    b'i' | b'I' | b'f' => 4usize,
                    _ => {
                        return Err(io::Error::new(
                            io::ErrorKind::InvalidData,
                            format!("invalid BAM aux array subtype {}", subtype),
                        ));
                    }
                };
                let payload_bytes = count.checked_mul(elem_sz).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "aux array overflow")
                })?;
                let data_start = p + 5;
                let data_end = data_start.checked_add(payload_bytes).ok_or_else(|| {
                    io::Error::new(io::ErrorKind::InvalidData, "aux array overflow")
                })?;
                if data_end > aux.len() {
                    return Err(truncated_aux());
                }
                let bytes = &aux[data_start..data_end];
                p = data_end;
                if tag == target {
                    return Ok(Some(AuxValueRef::Array {
                        subtype,
                        count,
                        bytes,
                    }));
                }
            }
            other => {
                return Err(io::Error::new(
                    io::ErrorKind::InvalidData,
                    format!("invalid BAM aux tag type {other}"),
                ));
            }
        }
    }

    Ok(None)
}

/// Scans `aux` for an integer tag (`c/C/s/S/i/I`) and returns its `i64` value.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::find_aux_int;
///
/// let aux = b"NMC\x03RGZgrp1\0";
/// assert_eq!(find_aux_int(aux, *b"NM")?, Some(3));
/// assert_eq!(find_aux_int(aux, *b"RG")?, None); // not an integer tag
/// # Ok::<_, std::io::Error>(())
/// ```
#[inline]
pub fn find_aux_int(aux: &[u8], target: [u8; 2]) -> io::Result<Option<i64>> {
    match find_aux_raw(aux, target)? {
        Some(AuxValueRef::Int(v)) => Ok(Some(v)),
        _ => Ok(None),
    }
}

/// Scans `aux` for a string (`Z`) or hex (`H`) tag and returns its borrowed bytes without NUL.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::find_aux_str;
///
/// let aux = b"NMC\x03RGZgrp1\0";
/// assert_eq!(find_aux_str(aux, *b"RG")?, Some(&b"grp1"[..]));
/// assert_eq!(find_aux_str(aux, *b"NM")?, None); // not a string tag
/// # Ok::<_, std::io::Error>(())
/// ```
#[inline]
pub fn find_aux_str(aux: &[u8], target: [u8; 2]) -> io::Result<Option<&[u8]>> {
    match find_aux_raw(aux, target)? {
        Some(AuxValueRef::Str(s) | AuxValueRef::Hex(s)) => Ok(Some(s)),
        _ => Ok(None),
    }
}

/// Scans `aux` for a float (`f`) tag and returns its `f32` value.
///
/// # Examples
///
/// ```
/// use noodles_bam_par::find_aux_float;
///
/// let mut aux = b"XFf".to_vec();
/// aux.extend_from_slice(&1.5f32.to_le_bytes());
/// assert_eq!(find_aux_float(&aux, *b"XF")?, Some(1.5));
/// assert_eq!(find_aux_float(&aux, *b"NM")?, None);
/// # Ok::<_, std::io::Error>(())
/// ```
#[inline]
pub fn find_aux_float(aux: &[u8], target: [u8; 2]) -> io::Result<Option<f32>> {
    match find_aux_raw(aux, target)? {
        Some(AuxValueRef::Float(v)) => Ok(Some(v)),
        _ => Ok(None),
    }
}

#[inline]
fn truncated_aux() -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, "truncated BAM aux tag payload")
}
