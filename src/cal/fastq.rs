//! One chunk of DNBs (a cycle-major tile from `CalHeader::read_chunk`) -> R1 and R2 FASTQ text.

use super::geometry::Geometry;
use super::header::decode_call;
use std::io::Write;

/// Precomputed `decode_call` for every byte value.
const BASE: [u8; 256] = lut(0);
const QUAL: [u8; 256] = lut(1);

const fn lut(field: usize) -> [u8; 256] {
    let mut table = [0u8; 256];
    let mut byte = 0;
    while byte < 256 {
        let (base, qual) = decode_call(byte as u8);
        table[byte] = if field == 0 { base } else { qual };
        byte += 1;
    }
    table
}

/// Append records for DNBs `first_dnb..first_dnb+len` as `@{prefix}{dnb:07}/{1|2}`.
pub fn format_chunk(
    tile: &[u8],
    len: usize,
    first_dnb: usize,
    geometry: &Geometry,
    prefix: &str,
    r1: &mut Vec<u8>,
    r2: &mut Vec<u8>,
) {
    format_slice(tile, len, 0, len, first_dnb, geometry, prefix, r1, r2);
}

/// As `format_chunk`, for DNBs `offset..offset+len` of a tile `stride` DNBs wide, so one
/// large read can be formatted as several smaller batches. `first_dnb` is the FOV index
/// of tile DNB `offset`.
#[allow(clippy::too_many_arguments)]
pub fn format_slice(
    tile: &[u8],
    stride: usize,
    offset: usize,
    len: usize,
    first_dnb: usize,
    geometry: &Geometry,
    prefix: &str,
    r1: &mut Vec<u8>,
    r2: &mut Vec<u8>,
) {
    for i in 0..len {
        let (dnb, at) = (first_dnb + i, offset + i);
        push_record(r1, prefix, dnb, 1, &geometry.r1, tile, stride, at);
        push_record(r2, prefix, dnb, 2, &geometry.r2, tile, stride, at);
    }
}

#[allow(clippy::too_many_arguments)]
fn push_record(
    buf: &mut Vec<u8>,
    prefix: &str,
    dnb: usize,
    read: u8,
    cycles: &[usize],
    tile: &[u8],
    stride: usize,
    i: usize,
) {
    // Writing to a Vec can't fail.
    writeln!(buf, "@{prefix}{dnb:07}/{read}").unwrap();
    buf.extend(cycles.iter().map(|&c| BASE[tile[c * stride + i] as usize]));
    buf.extend_from_slice(b"\n+\n");
    buf.extend(cycles.iter().map(|&c| QUAL[tile[c * stride + i] as usize]));
    buf.push(b'\n');
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn lut_matches_decode_call() {
        for byte in 0..=255u8 {
            assert_eq!(
                (BASE[byte as usize], QUAL[byte as usize]),
                decode_call(byte)
            );
        }
    }

    #[test]
    fn slices_of_a_tile_match_the_whole_tile() {
        // 4 cycles x 3 DNBs; formatting DNBs 1..3 as a slice == formatting them alone.
        let tile = [
            30,
            31,
            32,
            0,
            0,
            0,
            (3 << 6) | 40,
            (2 << 6) | 20,
            (1 << 6) | 10,
            0,
            0,
            0,
        ];
        let g = Geometry::new(4, 2, 2, 0).unwrap();
        let (mut a1, mut a2) = (Vec::new(), Vec::new());
        format_slice(&tile, 3, 1, 2, 6, &g, "P", &mut a1, &mut a2);
        let alone = [31, 32, 0, 0, (2 << 6) | 20, (1 << 6) | 10, 0, 0];
        let (mut b1, mut b2) = (Vec::new(), Vec::new());
        format_chunk(&alone, 2, 6, &g, "P", &mut b1, &mut b2);
        assert_eq!((a1, a2), (b1, b2));
    }

    #[test]
    fn formats_two_dnbs() {
        // 4 cycles x 2 DNBs, cycle-major. P=2, R2=2: R1 = cycle 0, R2 = cycle 2, no barcode.
        let a30 = 30; // A, '?'
        let t40 = (3 << 6) | 40; // T, 'I'
        let tile = [a30, t40, 0, 0, t40, a30, 0, 0];
        let g = Geometry::new(4, 2, 2, 0).unwrap();
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        format_chunk(&tile, 2, 7, &g, "FCL1C001R001", &mut r1, &mut r2);
        assert_eq!(
            String::from_utf8(r1).unwrap(),
            "@FCL1C001R0010000007/1\nA\n+\n?\n@FCL1C001R0010000008/1\nT\n+\nI\n"
        );
        assert_eq!(
            String::from_utf8(r2).unwrap(),
            "@FCL1C001R0010000007/2\nT\n+\nI\n@FCL1C001R0010000008/2\nA\n+\n?\n"
        );
    }
}
