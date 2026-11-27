//! Native MGI cal input: read a lane's cal files (one per FOV) and produce FASTQ text
//! in memory, so mgikit can demultiplex without an intermediate cal -> FASTQ step.
//!
//! Adapted from cal2fastq (sagc-bioinformatics/cal2fastq v0.3.1); this copy is
//! independent and has no dependency on that crate. Both QC bases (R1's and R2's) are
//! always removed; the barcode stays on the 3' end of R2, as in MGI FASTQ.

pub mod fastq;
pub mod fov;
pub mod geometry;
pub mod header;
pub mod input;
pub mod reader;

#[cfg(test)]
mod tests {
    //! Golden tests: the micro fixtures must convert to exactly the expected FASTQ
    //! (splitBarcode's output with R2's QC base removed).

    use super::fastq::format_chunk;
    use super::fov::Fov;
    use super::geometry::Geometry;
    use super::header::CalHeader;
    use std::fs::File;
    use std::path::{Path, PathBuf};

    /// (platform, C, P, R2, barcode, FCID); barcodes per splitBarcodePython micro_cals.py.
    const FIXTURES: [(&str, u16, u16, u16, u16, &str); 2] = [
        ("g400", 161, 65, 76, 20, "V350421375"),
        ("t7", 318, 151, 151, 16, "E250110297"),
    ];

    fn fixture_dir(platform: &str) -> PathBuf {
        Path::new(env!("CARGO_MANIFEST_DIR"))
            .join("testing_data/cal")
            .join(platform)
    }

    #[test]
    fn fixtures_match_golden_fastq() {
        for (platform, c, p, r2, bc, fcid) in FIXTURES {
            let dir = fixture_dir(platform);
            let fov = Fov { col: 1, row: 1 };
            let file = File::open(dir.join("L01/calFile").join(fov.file_name())).unwrap();
            let header = CalHeader::read_validated(&file).unwrap();
            assert_eq!(header.cycles, c, "{platform}");
            let geometry = Geometry::new(c, p, r2, bc).unwrap();
            let prefix = fov.read_prefix(fcid, 1);
            let dnbs = header.dnbs as usize;

            // Whole FOV in one chunk, and in chunks of 2 (exercises chunk offsets).
            for chunk in [dnbs, 2] {
                let (mut r1, mut r2, mut tile) = (Vec::new(), Vec::new(), Vec::new());
                for start in (0..dnbs).step_by(chunk) {
                    let len = chunk.min(dnbs - start);
                    header.read_chunk(&file, start, len, &mut tile).unwrap();
                    format_chunk(&tile, len, start, &geometry, &prefix, &mut r1, &mut r2);
                }
                for (read, got) in [(1, r1), (2, r2)] {
                    let name = format!("{fcid}_L01_read_{read}.fq");
                    let want = std::fs::read(dir.join("expected").join(&name)).unwrap();
                    assert_eq!(
                        String::from_utf8(got).unwrap(),
                        String::from_utf8(want).unwrap(),
                        "{platform} {name} chunk {chunk}"
                    );
                }
            }
        }
    }
}
