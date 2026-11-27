//! Cal file layout (little-endian), reverse-engineered in cal2fastq (docs/cal_format.md):
//!
//!   [0:4]    u32  DNB (read) count
//!   [4:6]    u16  physical cycle count
//!   [6:8]    u16  always 1
//!   [8:1024] phred lookup table 0..=40 at byte 8 (T7) or 10 (G400), zero padded
//!   then per cycle (cycle-major): u32 cycle number (1-based), u8 x DNB count
//!
//! Call byte: 0 = N (quality 0); otherwise base = ACGT[byte >> 6], phred = byte & 63.

use std::fs::File;
use std::io;
use std::os::unix::fs::FileExt;

pub const HEADER_SIZE: usize = 1024;
const BASES: [u8; 4] = *b"ACGT";
pub const PHRED_OFFSET: u8 = 33;

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct CalHeader {
    pub dnbs: u32,
    pub cycles: u16,
}

#[derive(Debug, PartialEq, Eq)]
pub enum CalError {
    TooShort,
    BadMarker(u16),
    /// The phred table isn't the identity 0..=40, so calls can't be decoded as phred.
    BadPhredTable,
    BadLength {
        expected: u64,
        actual: u64,
    },
    BadCycleNumber {
        index: usize,
        found: u32,
    },
}

impl std::fmt::Display for CalError {
    fn fmt(&self, f: &mut std::fmt::Formatter) -> std::fmt::Result {
        match self {
            Self::TooShort => write!(f, "shorter than the {HEADER_SIZE}-byte header"),
            Self::BadMarker(m) => write!(f, "header marker at byte 6 is {m}, expected 1"),
            Self::BadPhredTable => write!(
                f,
                "header phred table isn't the identity 0..=40 (at byte 8 or 10); unsupported"
            ),
            Self::BadLength { expected, actual } => {
                write!(f, "file is {actual} B, header implies {expected} B")
            }
            Self::BadCycleNumber { index, found } => write!(
                f,
                "cycle block {index} is numbered {found}, expected {}",
                index + 1
            ),
        }
    }
}

impl CalHeader {
    pub fn parse(data: &[u8]) -> Result<Self, CalError> {
        if data.len() < HEADER_SIZE {
            return Err(CalError::TooShort);
        }
        let marker = u16::from_le_bytes([data[6], data[7]]);
        if marker != 1 {
            return Err(CalError::BadMarker(marker));
        }
        if !has_identity_phred_table(&data[8..HEADER_SIZE]) {
            return Err(CalError::BadPhredTable);
        }
        Ok(Self {
            dnbs: u32::from_le_bytes([data[0], data[1], data[2], data[3]]),
            cycles: u16::from_le_bytes([data[4], data[5]]),
        })
    }

    /// Byte length of one cycle block: 4-byte cycle number + one call per DNB.
    pub fn block_len(&self) -> u64 {
        4 + self.dnbs as u64
    }

    pub fn file_len(&self) -> u64 {
        HEADER_SIZE as u64 + self.cycles as u64 * self.block_len()
    }

    /// File offset of one cycle's (0-based) first call byte.
    fn calls_offset(&self, cycle: usize) -> u64 {
        HEADER_SIZE as u64 + cycle as u64 * self.block_len() + 4
    }

    /// Read the header of an open cal file and check the file length (one read and a
    /// stat). Each block's cycle number is checked later, by the chunk at DNB 0
    /// (`read_chunk`): one small read per cycle up front is slow on network shares.
    pub fn read_validated(file: &File) -> io::Result<Self> {
        let mut head = [0u8; HEADER_SIZE];
        file.read_exact_at(&mut head, 0)
            .map_err(|_| invalid(CalError::TooShort))?;
        let header = Self::parse(&head).map_err(invalid)?;
        let actual = file.metadata()?.len();
        if actual != header.file_len() {
            let expected = header.file_len();
            return Err(invalid(CalError::BadLength { expected, actual }));
        }
        Ok(header)
    }

    /// Read DNBs `start..start+len` of every cycle into `tile` (cycle-major, stride `len`).
    /// The chunk at DNB 0 starts each cycle's read 4 bytes early, so it gets that cycle's
    /// number in the same read, and checks it.
    pub fn read_chunk(
        &self,
        file: &File,
        start: usize,
        len: usize,
        tile: &mut Vec<u8>,
    ) -> io::Result<()> {
        tile.resize(self.cycles as usize * len, 0);
        let mut numbered = if start == 0 {
            vec![0; 4 + len]
        } else {
            Vec::new()
        };
        for (cycle, row) in tile.chunks_exact_mut(len).enumerate() {
            let at = self.calls_offset(cycle) + start as u64;
            if start == 0 {
                file.read_exact_at(&mut numbered, at - 4)?;
                check_cycle_number(cycle, &numbered[..4])?;
                row.copy_from_slice(&numbered[4..]);
            } else {
                file.read_exact_at(row, at)?;
            }
        }
        Ok(())
    }
}

/// The 4 bytes in front of cycle `index`'s calls must hold its 1-based number.
fn check_cycle_number(index: usize, bytes: &[u8]) -> io::Result<()> {
    let found = u32::from_le_bytes(bytes.try_into().unwrap());
    if found as usize != index + 1 {
        return Err(invalid(CalError::BadCycleNumber { index, found }));
    }
    Ok(())
}

/// True if `table` is zeros except 0..=40 starting at index 0 or 2 (byte 8 or 10).
fn has_identity_phred_table(table: &[u8]) -> bool {
    [0, 2].iter().any(|&at| {
        table
            .iter()
            .enumerate()
            .all(|(i, &b)| match i.checked_sub(at) {
                Some(q) if q <= 40 => b as usize == q,
                _ => b == 0,
            })
    })
}

fn invalid(e: CalError) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, e.to_string())
}

/// Decode one call byte to (base, FASTQ quality char). 0 = N with quality '!'.
#[inline]
pub const fn decode_call(byte: u8) -> (u8, u8) {
    if byte == 0 {
        (b'N', PHRED_OFFSET)
    } else {
        (BASES[(byte >> 6) as usize], (byte & 63) + PHRED_OFFSET)
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture_path(platform: &str) -> String {
        format!(
            "{}/testing_data/cal/{platform}/L01/calFile/C001R001.cal",
            env!("CARGO_MANIFEST_DIR")
        )
    }

    fn temp_cal(name: &str, data: &[u8]) -> File {
        let path =
            std::env::temp_dir().join(format!("mgikit_cal_{}_{name}.cal", std::process::id()));
        std::fs::write(&path, data).unwrap();
        let file = File::open(&path).unwrap();
        std::fs::remove_file(&path).unwrap();
        file
    }

    #[test]
    fn parses_fixture_headers_and_sizes() {
        for (platform, dnbs, cycles) in [("g400", 5, 161), ("t7", 2, 318)] {
            let file = File::open(fixture_path(platform)).unwrap();
            let header = CalHeader::read_validated(&file).unwrap();
            assert_eq!(header, CalHeader { dnbs, cycles });
        }
    }

    #[test]
    fn rejects_short_or_unmarked_header() {
        assert_eq!(CalHeader::parse(&[0; 8]), Err(CalError::TooShort));
        let mut data = vec![0u8; HEADER_SIZE];
        data[6] = 2;
        assert_eq!(CalHeader::parse(&data), Err(CalError::BadMarker(2)));
    }

    #[test]
    fn requires_identity_phred_table_at_byte_8_or_10() {
        let header = |at: usize, table: &[u8]| {
            let mut data = vec![0u8; HEADER_SIZE];
            data[6] = 1;
            data[at..at + table.len()].copy_from_slice(table);
            CalHeader::parse(&data)
        };
        let identity: Vec<u8> = (0..=40).collect();
        assert!(header(8, &identity).is_ok());
        assert!(header(10, &identity).is_ok());
        assert_eq!(header(9, &identity), Err(CalError::BadPhredTable));
        assert_eq!(header(8, &identity[..40]), Err(CalError::BadPhredTable));
        let mut shifted = identity.clone();
        shifted[20] = 21;
        assert_eq!(header(8, &shifted), Err(CalError::BadPhredTable));
        let mut padded = identity;
        padded.push(41);
        assert_eq!(header(8, &padded), Err(CalError::BadPhredTable));
    }

    #[test]
    fn rejects_truncated_file() {
        let data = std::fs::read(fixture_path("g400")).unwrap();
        let err = CalHeader::read_validated(&temp_cal("short", &data[..data.len() - 1]));
        assert!(err.unwrap_err().to_string().contains("header implies"));
    }

    #[test]
    fn chunk_at_dnb_0_checks_every_cycle_number() {
        let data = std::fs::read(fixture_path("g400")).unwrap();
        let header = CalHeader::read_validated(&File::open(fixture_path("g400")).unwrap()).unwrap();
        for cycle in [0usize, 80, 160] {
            let mut bad = data.clone();
            bad[header.calls_offset(cycle) as usize - 4] = 0xEE;
            let file = temp_cal("cyc", &bad);
            // The header check doesn't read cycle numbers, so it passes ...
            assert_eq!(CalHeader::read_validated(&file).unwrap(), header);
            // ... and the chunk at DNB 0 catches it.
            let mut tile = Vec::new();
            let err = header.read_chunk(&file, 0, 2, &mut tile).unwrap_err();
            let want = format!("cycle block {cycle} is numbered");
            assert!(err.to_string().contains(&want), "{err}");
            // Later chunks don't re-check (they don't read the number).
            header.read_chunk(&file, 2, 3, &mut tile).unwrap();
        }
    }

    #[test]
    fn reads_a_chunk_cycle_major() {
        let file = File::open(fixture_path("g400")).unwrap();
        let header = CalHeader::read_validated(&file).unwrap();
        let data = std::fs::read(fixture_path("g400")).unwrap();
        for (start, len) in [(0, 5), (1, 3)] {
            let mut tile = Vec::new();
            header.read_chunk(&file, start, len, &mut tile).unwrap();
            for cycle in [0usize, 64, 160] {
                let at = header.calls_offset(cycle) as usize + start;
                assert_eq!(&tile[cycle * len..(cycle + 1) * len], &data[at..at + len]);
            }
        }
    }

    #[test]
    fn decodes_calls() {
        assert_eq!(decode_call(0), (b'N', b'!'));
        assert_eq!(decode_call(30), (b'A', b'?'));
        assert_eq!(decode_call((3 << 6) | 40), (b'T', b'I'));
    }
}
