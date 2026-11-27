//! Read geometry: which physical cycles go into R1 and R2 (both QC bases removed).
//!
//!   | R1 insert (P-1) | R1 QC (P) | R2 insert (R2-1) | R2 QC (P+R2) | barcode (BC) |
//!   read_1 = cycles 1..P-1
//!   read_2 = cycles P+1..P+R2-1 ++ P+R2+1..C
//!
//! All three lengths are given explicitly and must add up to C, so an R2/barcode split
//! that's off by one (which would move the QC cut) can't pass silently.

#[derive(Debug, PartialEq, Eq)]
pub struct Geometry {
    pub cycles: u16,
    /// 0-based cycle indices, in output order.
    pub r1: Vec<usize>,
    pub r2: Vec<usize>,
}

impl Geometry {
    /// `read1` and `read2` are physical cycles including their QC base; `barcode` is the
    /// total barcode length (barcode + dual barcode/UMI), may be 0.
    pub fn new(cycles: u16, read1: u16, read2: u16, barcode: u16) -> Result<Self, String> {
        let (c, p, r2, bc) = (
            cycles as usize,
            read1 as usize,
            read2 as usize,
            barcode as usize,
        );
        if p < 2 || r2 < 2 {
            return Err(format!(
                "read1 cycles ({p}) and read2 cycles ({r2}) must each be >= 2 (insert + QC base)"
            ));
        }
        if p + r2 + bc != c {
            return Err(format!(
                "read1 cycles ({p}) + read2 cycles ({r2}) + barcode cycles ({bc}) = {} \
                 but the cal files have {c} cycles",
                p + r2 + bc
            ));
        }
        // 0-based: R1 QC is index p-1, R2 QC is index p+r2-1.
        let r1 = (0..p - 1).collect();
        let r2 = (p..p + r2 - 1).chain(p + r2..c).collect();
        Ok(Self { cycles, r1, r2 })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn drops_both_qc_cycles_and_keeps_barcode() {
        // C=10, P=3, R2=4, BC=3: R1 = 1,2 | QC 3 | R2 = 4,5,6 | QC 7 | barcode 8,9,10 (1-based)
        let g = Geometry::new(10, 3, 4, 3).unwrap();
        assert_eq!(g.r1, vec![0, 1]);
        assert_eq!(g.r2, vec![3, 4, 5, 7, 8, 9]);
    }

    #[test]
    fn real_g400_lengths() {
        let g = Geometry::new(322, 151, 151, 20).unwrap();
        assert_eq!((g.r1.len(), g.r2.len()), (150, 170));
    }

    #[test]
    fn no_barcode_is_allowed() {
        let g = Geometry::new(8, 4, 4, 0).unwrap();
        assert_eq!(g.r2, vec![4, 5, 6]);
    }

    #[test]
    fn rejects_bad_geometry() {
        assert!(Geometry::new(10, 1, 4, 5).is_err());
        assert!(Geometry::new(10, 4, 1, 5).is_err());
    }

    #[test]
    fn lengths_must_add_up_to_cycles() {
        let err = Geometry::new(322, 151, 152, 20).unwrap_err();
        assert!(
            err.contains("= 323 but the cal files have 322 cycles"),
            "{err}"
        );
        assert!(Geometry::new(322, 151, 150, 20).is_err());
        assert!(Geometry::new(322, 151, 151, 21).is_err());
    }
}
