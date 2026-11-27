//! Resolve one lane's cal input: the cal directory, the read geometry (BioInfo.csv plus
//! overrides) and the FOVs to read, all validated before any output is written.
//!
//! Cal files carry no flowcell or lane, so both must be given. Geometry follows
//! splitBarcodePython's `_read_cycles`: a BioInfo read length is a base count, except on
//! T7 (flowcell starting with `E`), where it already includes the read's QC base.
//! Overrides are always base counts.

use super::fastq::format_chunk;
use super::fov::{self, Fov};
use super::geometry::Geometry;
use super::header::CalHeader;
use anyhow::{bail, Context, Result};
use log::{info, warn};
use std::collections::HashMap;
use std::fs::{self, File};
use std::path::{Path, PathBuf};

/// Each read (R1, R2) is followed by one QC cycle in the cal files.
const QC_BASE: u16 = 1;
/// Template reads are read in chunks of this many DNBs (bounds memory for large N).
const TEMPLATE_CHUNK_DNBS: usize = 65_536;

/// Cal input as given on the command line. `None` means "take it from BioInfo / the files".
#[derive(Clone, Debug, Default)]
pub struct CalOptions {
    pub cal_dir: String,
    pub flowcell: String,
    pub lane: String,
    /// Base counts (no QC base).
    pub read1_cycles: Option<u16>,
    pub read2_cycles: Option<u16>,
    pub barcode_len: Option<u16>,
    pub dual_barcode_len: Option<u16>,
    pub start_col: Option<u32>,
    pub end_col: Option<u32>,
    pub start_row: Option<u32>,
    pub end_row: Option<u32>,
}

/// One FOV to read: its file, validated header and read-name prefix.
#[derive(Debug)]
pub struct CalFov {
    pub fov: Fov,
    pub path: PathBuf,
    pub header: CalHeader,
    pub prefix: String,
}

#[derive(Debug)]
pub struct CalInput {
    pub cal_dir: PathBuf,
    pub flowcell: String,
    pub lane: u8,
    pub geometry: Geometry,
    /// In lane order (column-major), FOVs with no DNBs left out.
    pub fovs: Vec<CalFov>,
}

impl CalInput {
    /// `bioinfo` is only read for values not given as overrides.
    pub fn open(opts: &CalOptions, bioinfo: Option<&Path>) -> Result<Self> {
        let cal_dir = PathBuf::from(&opts.cal_dir);
        if !cal_dir.is_dir() {
            bail!("--cal-dir is not a directory: {}", cal_dir.display());
        }
        let flowcell = opts.flowcell.trim().to_string();
        if flowcell.is_empty() {
            bail!("--flowcell is required with --cal-dir (cal files don't record it)");
        }
        let lane = parse_lane(&opts.lane)?;
        let (p, r2, bc) = read_geometry(opts, &flowcell, bioinfo)?;
        let fovs = open_fovs(opts, &cal_dir, &flowcell, lane)?;
        let cycles = fovs[0].header.cycles;
        let geometry = Geometry::new(cycles, p, r2, bc).map_err(anyhow::Error::msg)?;
        if let Some(bad) = fovs.iter().find(|f| f.header.cycles != cycles) {
            bail!(
                "{}: {} cycles, but {} has {cycles}",
                bad.path.display(),
                bad.header.cycles,
                fovs[0].path.display()
            );
        }
        let fovs: Vec<CalFov> = fovs.into_iter().filter(|f| f.header.dnbs > 0).collect();
        if fovs.is_empty() {
            bail!("no reads in the cal files in {}", cal_dir.display());
        }
        info!(
            "Cal input: {} FOVs, {} reads, {cycles} cycles (R1 {} + QC, R2 {} + QC, barcode {bc}); \
             R1 length {}, R2 length {} (QC bases removed).",
            fovs.len(),
            fovs.iter().map(|f| f.header.dnbs as u64).sum::<u64>(),
            p - QC_BASE,
            r2 - QC_BASE,
            geometry.r1.len(),
            geometry.r2.len()
        );
        Ok(Self {
            cal_dir,
            flowcell,
            lane,
            geometry,
            fovs,
        })
    }

    pub fn total_reads(&self) -> u64 {
        self.fovs.iter().map(|f| f.header.dnbs as u64).sum()
    }

    /// R2 FASTQ text of the lane's first `reads` reads, in lane order: the same reads a
    /// fastq template run sees at the start of `read_2.fq.gz`.
    pub fn first_r2(&self, reads: usize) -> Result<Vec<u8>> {
        let (mut r1, mut r2, mut tile) = (Vec::new(), Vec::new(), Vec::new());
        let mut left = reads;
        for fov in &self.fovs {
            if left == 0 {
                break;
            }
            let file = File::open(&fov.path).with_context(|| fov.path.display().to_string())?;
            let dnbs = (fov.header.dnbs as usize).min(left);
            for start in (0..dnbs).step_by(TEMPLATE_CHUNK_DNBS) {
                let len = TEMPLATE_CHUNK_DNBS.min(dnbs - start);
                fov.header
                    .read_chunk(&file, start, len, &mut tile)
                    .with_context(|| fov.path.display().to_string())?;
                r1.clear();
                format_chunk(
                    &tile,
                    len,
                    start,
                    &self.geometry,
                    &fov.prefix,
                    &mut r1,
                    &mut r2,
                );
            }
            left -= dnbs;
        }
        info!(
            "Template reads: the first {} reads of the lane.",
            reads - left
        );
        Ok(r2)
    }

    /// FASTQ text (R1, R2) of the lane's first read, as the reader will produce it.
    pub fn first_records(&self) -> Result<(Vec<u8>, Vec<u8>)> {
        let fov = &self.fovs[0];
        let file = File::open(&fov.path).with_context(|| fov.path.display().to_string())?;
        let mut tile = Vec::new();
        fov.header
            .read_chunk(&file, 0, 1, &mut tile)
            .with_context(|| fov.path.display().to_string())?;
        let (mut r1, mut r2) = (Vec::new(), Vec::new());
        format_chunk(&tile, 1, 0, &self.geometry, &fov.prefix, &mut r1, &mut r2);
        Ok((r1, r2))
    }
}

/// BioInfo.csv: `--info-file` if it's a file, else next to the lane's `calFile` directory.
pub fn find_bioinfo(info_file: &str, cal_dir: &Path) -> Option<PathBuf> {
    let given = PathBuf::from(info_file);
    if !info_file.is_empty() && given.is_file() {
        return Some(given);
    }
    if !info_file.is_empty() {
        warn!("--info-file is not a file: {}", info_file);
    }
    let beside = cal_dir.parent()?.join("BioInfo.csv");
    beside.is_file().then_some(beside)
}

/// "L01", "L1" or "1" -> 1.
fn parse_lane(lane: &str) -> Result<u8> {
    let digits = lane.trim().trim_start_matches(['L', 'l']);
    match digits.parse::<u8>() {
        Ok(n) if (1..=9).contains(&n) => Ok(n),
        _ if lane.is_empty() => {
            bail!("--lane is required with --cal-dir (cal files don't record it)")
        }
        _ => bail!("--lane must look like L01 or 1, got '{lane}'"),
    }
}

/// Physical cycles (R1 incl. QC, R2 incl. QC, total barcode).
fn read_geometry(
    opts: &CalOptions,
    flowcell: &str,
    bioinfo: Option<&Path>,
) -> Result<(u16, u16, u16)> {
    let all_given = opts.read1_cycles.is_some()
        && opts.read2_cycles.is_some()
        && opts.barcode_len.is_some()
        && opts.dual_barcode_len.is_some();
    let values = match bioinfo {
        Some(path) => parse_bioinfo(path)?,
        None if all_given => HashMap::new(),
        None => bail!(
            "BioInfo.csv not found (give --info-file, or all of --cal-read1-cycles, \
             --cal-read2-cycles, --cal-barcode-len and --cal-dual-barcode-len)"
        ),
    };
    let source = bioinfo.map(|p| p.display().to_string()).unwrap_or_default();
    let get = |keys: &[&str]| -> Result<u16> {
        let (key, value) = keys
            .iter()
            .find_map(|k| values.get(*k).map(|v| (*k, v)))
            .with_context(|| format!("none of {keys:?} in {source}"))?;
        value.parse().with_context(|| {
            format!("'{key}' in {source} is not an integer: '{value}' (use the --cal-* overrides)")
        })
    };
    // T7's BioInfo read lengths already count the QC base.
    let bioinfo_qc = if flowcell.starts_with('E') {
        QC_BASE
    } else {
        0
    };
    let read = |given: Option<u16>, keys: &[&str]| -> Result<u16> {
        Ok(match given {
            Some(bases) => bases + QC_BASE,
            None => get(keys)? - bioinfo_qc + QC_BASE,
        })
    };
    let p = read(opts.read1_cycles, &["Read1 Cycles", "Read1"])?;
    let r2 = read(opts.read2_cycles, &["Read2 Cycles", "Read2"])?;
    let barcode = match opts.barcode_len {
        Some(n) => n,
        None => get(&["Barcode"])?,
    };
    let dual = match opts.dual_barcode_len {
        Some(n) => n,
        None => get(&["Dual Barcode"])?,
    };
    Ok((p, r2, barcode + dual))
}

/// `key,value` rows only (rows with more commas, e.g. camera gains, are skipped).
fn parse_bioinfo(path: &Path) -> Result<HashMap<String, String>> {
    let text = fs::read_to_string(path).with_context(|| path.display().to_string())?;
    Ok(text
        .lines()
        .filter_map(|line| {
            let fields: Vec<&str> = line.split(',').collect();
            (fields.len() == 2)
                .then(|| (fields[0].trim().to_string(), fields[1].trim().to_string()))
        })
        .collect())
}

/// Every FOV in range (from the files present, unless overridden), headers validated.
/// Missing files in the range are skipped with a warning; none at all is an error.
fn open_fovs(opts: &CalOptions, cal_dir: &Path, flowcell: &str, lane: u8) -> Result<Vec<CalFov>> {
    let present = present_fovs(cal_dir)?;
    if present.is_empty() {
        bail!("no C###R###.cal files in {}", cal_dir.display());
    }
    let span = |pick: fn(&Fov) -> u32| {
        let values = present.iter().map(pick);
        (values.clone().min().unwrap(), values.max().unwrap())
    };
    let (cols, rows) = (span(|f| f.col), span(|f| f.row));
    let cols = (
        opts.start_col.unwrap_or(cols.0),
        opts.end_col.unwrap_or(cols.1),
    );
    let rows = (
        opts.start_row.unwrap_or(rows.0),
        opts.end_row.unwrap_or(rows.1),
    );
    info!(
        "Cal FOV range: columns {}-{}, rows {}-{}",
        cols.0, cols.1, rows.0, rows.1
    );

    let (mut fovs, mut missing) = (Vec::new(), Vec::new());
    for fov in fov::range(cols, rows) {
        let path = cal_dir.join(fov.file_name());
        if !path.is_file() {
            missing.push(fov.file_name());
            continue;
        }
        let file = File::open(&path).with_context(|| path.display().to_string())?;
        let header =
            CalHeader::read_validated(&file).with_context(|| path.display().to_string())?;
        let prefix = fov.read_prefix(flowcell, lane);
        fovs.push(CalFov {
            fov,
            path,
            header,
            prefix,
        });
    }
    if !missing.is_empty() {
        warn!(
            "{} cal files in the FOV range are missing and skipped: {}",
            missing.len(),
            missing.join(", ")
        );
    }
    if fovs.is_empty() {
        bail!("no cal files for the FOV range in {}", cal_dir.display());
    }
    Ok(fovs)
}

fn present_fovs(cal_dir: &Path) -> Result<Vec<Fov>> {
    let entries = fs::read_dir(cal_dir).with_context(|| cal_dir.display().to_string())?;
    let mut fovs = Vec::new();
    for entry in entries {
        if let Some(fov) = entry?.file_name().to_str().and_then(parse_fov_name) {
            fovs.push(fov);
        }
    }
    Ok(fovs)
}

/// `C001R002.cal` -> col 1, row 2.
fn parse_fov_name(name: &str) -> Option<Fov> {
    let stem = name.strip_suffix(".cal")?;
    let (col, row) = stem.strip_prefix('C')?.split_once('R')?;
    let digits = |s: &str| {
        (s.len() == 3 && s.bytes().all(|b| b.is_ascii_digit())).then(|| s.parse().ok())?
    };
    Some(Fov {
        col: digits(col)?,
        row: digits(row)?,
    })
}

#[cfg(test)]
mod tests {
    use super::*;

    fn fixture(platform: &str) -> String {
        format!(
            "{}/testing_data/cal/{platform}/L01/calFile",
            env!("CARGO_MANIFEST_DIR")
        )
    }

    fn opts(platform: &str, flowcell: &str) -> CalOptions {
        CalOptions {
            cal_dir: fixture(platform),
            flowcell: flowcell.into(),
            lane: "L01".into(),
            ..Default::default()
        }
    }

    fn temp_bioinfo(name: &str, text: &str) -> PathBuf {
        let path =
            std::env::temp_dir().join(format!("mgikit_bioinfo_{}_{name}.csv", std::process::id()));
        fs::write(&path, text).unwrap();
        path
    }

    #[test]
    fn parses_lanes_and_fov_names() {
        assert_eq!(parse_lane("L01").unwrap(), 1);
        assert_eq!(parse_lane("L4").unwrap(), 4);
        assert_eq!(parse_lane("2").unwrap(), 2);
        assert!(parse_lane("").unwrap_err().to_string().contains("required"));
        assert!(parse_lane("L0x").is_err());
        assert_eq!(
            parse_fov_name("C012R003.cal"),
            Some(Fov { col: 12, row: 3 })
        );
        for bad in [
            "C12R003.cal",
            "C012R003.cal.bak",
            "R003C012.cal",
            "C01xR003.cal",
        ] {
            assert_eq!(parse_fov_name(bad), None, "{bad}");
        }
    }

    #[test]
    fn overrides_only_g400() {
        // G400 micro fixture: 161 = (64 + QC) + (75 + QC) + 20.
        let o = CalOptions {
            read1_cycles: Some(64),
            read2_cycles: Some(75),
            barcode_len: Some(10),
            dual_barcode_len: Some(10),
            ..opts("g400", "V350421375")
        };
        let input = CalInput::open(&o, None).unwrap();
        assert_eq!((input.geometry.r1.len(), input.geometry.r2.len()), (64, 95));
        assert_eq!(input.total_reads(), 5);
        let (r1, r2) = input.first_records().unwrap();
        assert!(r1.starts_with(b"@V350421375L1C001R0010000000/1\n"));
        assert!(r2.starts_with(b"@V350421375L1C001R0010000000/2\n"));
    }

    #[test]
    fn bioinfo_g400_adds_qc_base() {
        let bio = temp_bioinfo(
            "g400",
            "Machine ID,R1\nRead1 Cycles,64\nRead2 Cycles,75\nBarcode,10\nDual Barcode,10\nRead1 Camera Digital Gains,[3,3]\n",
        );
        let input = CalInput::open(&opts("g400", "V350421375"), Some(&bio)).unwrap();
        assert_eq!(input.geometry.r2.len(), 95);
        // An override wins over BioInfo: R2 one shorter no longer adds up to 161.
        let o = CalOptions {
            read2_cycles: Some(74),
            ..opts("g400", "V350421375")
        };
        let err = CalInput::open(&o, Some(&bio)).unwrap_err().to_string();
        assert!(err.contains("but the cal files have 161 cycles"), "{err}");
        fs::remove_file(bio).unwrap();
    }

    #[test]
    fn bioinfo_t7_already_counts_qc_base() {
        // T7 micro fixture: 318 = 151 + 151 + 16, BioInfo read lengths include QC.
        let bio = temp_bioinfo("t7", "Read1,151\nRead2,151\nBarcode,8\nDual Barcode,8\n");
        let input = CalInput::open(&opts("t7", "E250110297"), Some(&bio)).unwrap();
        assert_eq!(
            (input.geometry.r1.len(), input.geometry.r2.len()),
            (150, 166)
        );
        fs::remove_file(bio).unwrap();
    }

    #[test]
    fn missing_values_and_inputs_fail() {
        let none = CalInput::open(&opts("g400", "V350421375"), None).unwrap_err();
        assert!(none.to_string().contains("BioInfo.csv not found"), "{none}");

        let bio = temp_bioinfo(
            "empty",
            "Read1 Cycles,64\nRead2 Cycles,75\nBarcode,10\nDual Barcode,\n",
        );
        let err = format!(
            "{:#}",
            CalInput::open(&opts("g400", "V350421375"), Some(&bio)).unwrap_err()
        );
        assert!(
            err.contains("'Dual Barcode'") && err.contains("not an integer"),
            "{err}"
        );
        fs::remove_file(bio).unwrap();

        let all = CalOptions {
            read1_cycles: Some(64),
            read2_cycles: Some(75),
            barcode_len: Some(10),
            dual_barcode_len: Some(10),
            ..opts("g400", "V350421375")
        };
        let no_fc = CalOptions {
            flowcell: "".into(),
            ..all.clone()
        };
        assert!(CalInput::open(&no_fc, None)
            .unwrap_err()
            .to_string()
            .contains("--flowcell"));
        let no_lane = CalOptions {
            lane: "".into(),
            ..all.clone()
        };
        assert!(CalInput::open(&no_lane, None)
            .unwrap_err()
            .to_string()
            .contains("--lane"));
        let out_of_range = CalOptions {
            start_row: Some(3),
            end_row: Some(4),
            ..all.clone()
        };
        let err = CalInput::open(&out_of_range, None).unwrap_err().to_string();
        assert!(err.contains("no cal files for the FOV range"), "{err}");
        let no_dir = CalOptions {
            cal_dir: "/nonexistent".into(),
            ..all
        };
        assert!(CalInput::open(&no_dir, None)
            .unwrap_err()
            .to_string()
            .contains("not a directory"));
    }

    #[test]
    fn first_r2_is_the_start_of_the_lane() {
        let o = CalOptions {
            read1_cycles: Some(64),
            read2_cycles: Some(75),
            barcode_len: Some(10),
            dual_barcode_len: Some(10),
            ..opts("g400", "V350421375")
        };
        let input = CalInput::open(&o, None).unwrap();
        let expected = fs::read_to_string(format!(
            "{}/testing_data/cal/g400/expected/V350421375_L01_read_2.fq",
            env!("CARGO_MANIFEST_DIR")
        ))
        .unwrap();
        let records: Vec<&str> = expected.split_inclusive('\n').collect();
        // 5 DNBs: the first 3 are DNBs 0..=2; more than there are gives all 5.
        let first: String = records[..12].concat();
        assert_eq!(
            String::from_utf8(input.first_r2(3).unwrap()).unwrap(),
            first
        );
        assert_eq!(
            String::from_utf8(input.first_r2(100).unwrap()).unwrap(),
            expected
        );
    }

    #[test]
    fn finds_bioinfo_beside_cal_dir() {
        let lane = std::env::temp_dir().join(format!("mgikit_lane_{}", std::process::id()));
        let cal = lane.join("calFile");
        fs::create_dir_all(&cal).unwrap();
        assert_eq!(find_bioinfo("", &cal), None);
        fs::write(lane.join("BioInfo.csv"), "x,1\n").unwrap();
        assert_eq!(find_bioinfo("", &cal), Some(lane.join("BioInfo.csv")));
        fs::remove_dir_all(lane).unwrap();
    }
}
