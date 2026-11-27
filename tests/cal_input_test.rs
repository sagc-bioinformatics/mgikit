//! Cal input (`--cal-dir`): mgikit reading cal files directly must give the same output as
//! mgikit reading the same reads as fastq (the cal2fastq conversion of those cal files).
//!
//! The micro fixtures run in every `cargo test`. The real-data test is `#[ignore]`d and
//! needs MGIKIT_CAL_REAL_DIR (see `real_lane_matches_fastq_input`).

use flate2::read::MultiGzDecoder;
use flate2::write::GzEncoder;
use flate2::Compression;
use std::fs::{self, File};
use std::io::{Read, Write};
use std::path::{Path, PathBuf};
use std::process::{Command, Output};

const MGIKIT: &str = "target/debug/mgikit";

/// The G400 micro fixture: 5 reads, 161 cycles = (64 + QC) + (75 + QC) + 10 + 10.
const FCID: &str = "V350421375";
const GEOMETRY: [&str; 8] = [
    "--cal-read1-cycles",
    "64",
    "--cal-read2-cycles",
    "75",
    "--cal-barcode-len",
    "10",
    "--cal-dual-barcode-len",
    "10",
];
/// Barcodes (i7 = first 10, i5 = last 10 of the 20 at the end of R2) of 2 of the 5 reads.
const SAMPLE_SHEET: &str = "sample_id\ti7\ti5\tjob_number\ttemplate\ti7_rc\ti5_rc\n\
    S1\tCTAGACGATT\tTCCATCGGGC\t.\ti710:i510\t0\t0\n\
    S2\tCTCTGCACTG\tGCTATGATGG\t.\ti710:i510\t0\t0\n";

fn fixture() -> PathBuf {
    PathBuf::from("testing_data/cal/g400")
}

/// A fresh scratch dir with the sample sheets and the fixture's reads as fastq.gz.
fn scratch(name: &str) -> PathBuf {
    let dir = std::env::temp_dir().join(format!("mgikit_cal_it_{}_{name}", std::process::id()));
    let _ = fs::remove_dir_all(&dir);
    fs::create_dir_all(&dir).unwrap();
    fs::write(dir.join("ss.tsv"), SAMPLE_SHEET).unwrap();
    let simple: String = SAMPLE_SHEET
        .lines()
        .map(|l| l.split('\t').take(3).collect::<Vec<_>>().join("\t") + "\n")
        .collect();
    fs::write(dir.join("simple.tsv"), simple).unwrap();
    for read in [1, 2] {
        let name = format!("{FCID}_L01_read_{read}.fq");
        let text = fs::read(fixture().join("expected").join(&name)).unwrap();
        let mut gz = GzEncoder::new(File::create(dir.join(format!("{name}.gz"))).unwrap(), Compression::default());
        gz.write_all(&text).unwrap();
        gz.finish().unwrap();
    }
    dir
}

fn run(args: &[String]) -> Output {
    Command::new(MGIKIT).args(args).output().expect("run mgikit")
}

fn run_ok(args: &[String]) {
    let out = run(args);
    assert!(
        out.status.success(),
        "{args:?}\n{}\n{}",
        String::from_utf8_lossy(&out.stderr),
        String::from_utf8_lossy(&out.stdout)
    );
}

fn args(parts: &[&str]) -> Vec<String> {
    parts.iter().map(|s| s.to_string()).collect()
}

fn path(p: &Path) -> String {
    p.display().to_string()
}

fn cal_input() -> Vec<String> {
    let mut a = args(&["--cal-dir", "testing_data/cal/g400/L01/calFile", "--flowcell", FCID]);
    a.extend(args(&GEOMETRY));
    a
}

fn fastq_input(dir: &Path) -> Vec<String> {
    vec![
        "-f".into(),
        path(&dir.join(format!("{FCID}_L01_read_1.fq.gz"))),
        "-r".into(),
        path(&dir.join(format!("{FCID}_L01_read_2.fq.gz"))),
    ]
}

/// Fastq records of a gzip file, sorted (multi-threaded output order isn't fixed).
fn sorted_records(file: &Path) -> Vec<String> {
    let mut text = String::new();
    MultiGzDecoder::new(File::open(file).unwrap()).read_to_string(&mut text).unwrap();
    let lines: Vec<&str> = text.lines().collect();
    let mut records: Vec<String> = lines.chunks(4).map(|r| r.join("\n")).collect();
    records.sort();
    records
}

/// Same file names; reports byte for byte, fastq.gz as (sorted) records.
fn assert_same_outputs(a: &Path, b: &Path) {
    let names = |d: &Path| {
        let mut n: Vec<String> = fs::read_dir(d)
            .unwrap()
            .map(|e| e.unwrap().file_name().to_string_lossy().to_string())
            .collect();
        n.sort();
        n
    };
    let files = names(a);
    assert_eq!(files, names(b), "{} vs {}", a.display(), b.display());
    assert!(!files.is_empty());
    for name in files {
        let (fa, fb) = (a.join(&name), b.join(&name));
        if name.ends_with(".gz") {
            assert_eq!(sorted_records(&fa), sorted_records(&fb), "{name}");
        } else {
            assert_eq!(fs::read(&fa).unwrap(), fs::read(&fb).unwrap(), "{name}");
        }
    }
}

#[test]
fn demultiplex_cal_matches_fastq() {
    let dir = scratch("demux");
    for threads in ["1", "4"] {
        let common = args(&[
            "demultiplex", "-s", &path(&dir.join("ss.tsv")), "--lane", "L01", "--instrument", "MGI",
            "--run", "20260101", "--force", "--threads", threads,
        ]);
        let (cal_out, fq_out) = (dir.join(format!("cal_{threads}")), dir.join(format!("fq_{threads}")));
        let mut cal = common.clone();
        cal.extend(cal_input());
        cal.extend(["-o".into(), path(&cal_out)]);
        run_ok(&cal);
        let mut fq = common;
        fq.extend(fastq_input(&dir));
        fq.extend(["-o".into(), path(&fq_out)]);
        run_ok(&fq);
        assert_same_outputs(&fq_out, &cal_out);
        // 2 reads match S1/S2, 3 are undetermined.
        assert_eq!(sorted_records(&cal_out.join("S1_S1_L01_R1_001.fastq.gz")).len(), 1);
        assert_eq!(sorted_records(&cal_out.join("Undetermined_L01_R2_001.fastq.gz")).len(), 3);
    }
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn reformat_cal_matches_fastq() {
    let dir = scratch("reformat");
    let common = args(&[
        "reformat", "--sample-label", "S1", "--lane", "L01", "--instrument", "MGI", "--run",
        "20260101", "--force",
    ]);
    let mut cal = common.clone();
    cal.extend(cal_input());
    cal.extend(["-o".into(), path(&dir.join("cal"))]);
    run_ok(&cal);
    let mut fq = common;
    fq.extend(fastq_input(&dir));
    fq.extend(["-o".into(), path(&dir.join("fq"))]);
    run_ok(&fq);
    assert_same_outputs(&dir.join("fq"), &dir.join("cal"));
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn template_cal_matches_fastq() {
    let dir = scratch("template");
    for (input, out) in [(cal_input(), "cal"), (fastq_input(&dir), "fq")] {
        fs::create_dir_all(dir.join(out)).unwrap();
        let mut a = args(&["template", "-s", &path(&dir.join("simple.tsv")), "--barcode-length", "20", "--lane", "L01"]);
        a.extend(input);
        a.extend(["-o".into(), path(&dir.join(out).join("V350421375_L01"))]);
        run_ok(&a);
    }
    assert_same_outputs(&dir.join("fq"), &dir.join("cal"));
    let template = fs::read_to_string(dir.join("cal/V350421375_L01_template.tsv")).unwrap();
    assert!(template.contains("S1\tCTAGACGATT\tTCCATCGGGC\t.\ti710:i510"), "{template}");
    fs::remove_dir_all(dir).unwrap();
}

#[test]
fn cal_input_errors_exit_1_without_output() {
    let dir = scratch("errors");
    let base = |extra: &[&str], drop: &[&str]| {
        let mut a = args(&["demultiplex", "-s", &path(&dir.join("ss.tsv")), "--lane", "L01", "--force"]);
        a.extend(cal_input());
        for d in drop {
            let at = a.iter().position(|x| x == d).unwrap();
            a.drain(at..at + 2);
        }
        a.extend(args(extra));
        a
    };
    let cases: [(&[&str], &[&str], &str); 4] = [
        (&[], &["--flowcell"], "--flowcell is required"),
        (&[], &["--lane"], "--lane is required"),
        // Without one override, BioInfo.csv is needed (the fixture has none).
        (&[], &["--cal-read2-cycles"], "BioInfo.csv not found"),
        (&["--cal-start-row", "3", "--cal-end-row", "4"], &[], "no cal files for the FOV range"),
    ];
    for (i, (extra, drop, want)) in cases.iter().enumerate() {
        let out_dir = dir.join(format!("out_{i}"));
        let mut a = base(extra, drop);
        a.extend(["-o".into(), path(&out_dir)]);
        let out = run(&a);
        let stderr = String::from_utf8_lossy(&out.stderr);
        assert_eq!(out.status.code(), Some(1), "{a:?}: {stderr}");
        assert!(stderr.contains(want), "{a:?}: {stderr}");
        assert!(!out_dir.join("S1_S1_L01_R1_001.fastq.gz").exists());
    }

    // 64 + (76 + QC) + 20 + QC = 162, but the cal files have 161 cycles.
    let mut wrong = base(&["--cal-read2-cycles", "76"], &["--cal-read2-cycles"]);
    wrong.extend(["-o".into(), path(&dir.join("out_geometry"))]);
    let out = run(&wrong);
    let stderr = String::from_utf8_lossy(&out.stderr);
    assert_eq!(out.status.code(), Some(1), "{stderr}");
    assert!(stderr.contains("= 162 but the cal files have 161 cycles"), "{stderr}");

    // --cal-dir can't be combined with fastq input.
    let mut both = base(&[], &[]);
    both.extend(fastq_input(&dir));
    assert_ne!(run(&both).status.code(), Some(0));
    fs::remove_dir_all(dir).unwrap();
}

/// Real data: MGIKIT_CAL_REAL_DIR holds `calFile/` (one lane), `BioInfo.csv`,
/// `read_1.fq.gz` + `read_2.fq.gz` (cal2fastq output of the same FOVs), `ss.tsv` and a
/// `flowcell.txt` with the flowcell ID. Run: `cargo test --test cal_input_test -- --ignored`.
#[test]
#[ignore]
fn real_lane_matches_fastq_input() {
    let Ok(real) = std::env::var("MGIKIT_CAL_REAL_DIR") else {
        panic!("set MGIKIT_CAL_REAL_DIR");
    };
    let real = PathBuf::from(real);
    let flowcell = fs::read_to_string(real.join("flowcell.txt")).unwrap().trim().to_string();
    let out = std::env::temp_dir().join(format!("mgikit_cal_real_{}", std::process::id()));
    let common = args(&[
        "demultiplex", "-s", &path(&real.join("ss.tsv")), "--info-file", &path(&real.join("BioInfo.csv")),
        "--lane", "L01", "--force", "--threads", "16",
    ]);
    let mut cal = common.clone();
    cal.extend(args(&["--cal-dir", &path(&real.join("calFile")), "--flowcell", &flowcell, "-o", &path(&out.join("cal"))]));
    run_ok(&cal);
    let mut fq = common;
    fq.extend(args(&[
        "-f", &path(&real.join("read_1.fq.gz")), "-r", &path(&real.join("read_2.fq.gz")), "-o",
        &path(&out.join("fq")),
    ]));
    run_ok(&fq);
    assert_same_outputs(&out.join("fq"), &out.join("cal"));
    fs::remove_dir_all(out).unwrap();
}
