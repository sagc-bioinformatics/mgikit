//! Fields of view: enumeration order, cal file names and read-name prefixes.

#[derive(Debug, Clone, Copy, PartialEq, Eq)]
pub struct Fov {
    pub col: u32,
    pub row: u32,
}

impl Fov {
    pub fn file_name(&self) -> String {
        format!("C{:03}R{:03}.cal", self.col, self.row)
    }

    /// `{FCID}L{lane}C{col:03}R{row:03}`; the lane isn't zero-padded (MGI read names).
    pub fn read_prefix(&self, fcid: &str, lane: u8) -> String {
        format!("{fcid}L{lane}C{:03}R{:03}", self.col, self.row)
    }
}

/// Inclusive ranges, column-major (C001R001, C001R002, ..., C002R001, ...).
pub fn range(cols: (u32, u32), rows: (u32, u32)) -> impl Iterator<Item = Fov> {
    (cols.0..=cols.1).flat_map(move |col| (rows.0..=rows.1).map(move |row| Fov { col, row }))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn column_major_inclusive() {
        let names: Vec<_> = range((1, 2), (1, 2)).map(|f| f.file_name()).collect();
        assert_eq!(
            names,
            [
                "C001R001.cal",
                "C001R002.cal",
                "C002R001.cal",
                "C002R002.cal"
            ]
        );
    }

    #[test]
    fn read_prefix_format() {
        let fov = Fov { col: 1, row: 1 };
        assert_eq!(fov.read_prefix("V350441322", 1), "V350441322L1C001R001");
    }
}
