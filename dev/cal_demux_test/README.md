# Cal demux test scripts (throwaway)

Development scripts for testing mgikit's `--cal-dir` input on SAGCQA2445-0 / V350441322 L01. Paths are hardcoded on purpose. They aren't part of mgikit, and will be replaced once fastqchecks and Nextflow handle cal input.

| Script | What it does |
|---|---|
| `make_mgikit_sheet.py` | Converts an SAGC sample sheet to mgikit's format, as SAGC-fastqchecks does |
| `run_cal_demux.sbatch` | Runs `mgikit template` + `demultiplex` from cal. `MODE=10fov` also runs both from cal2fastq's FASTQ and compares the results. `MODE=lane` runs the full lane. Run locally with `bash`; use `sbatch` only from a tracked repo on the HPC |
| `time_cal_vs_fastq.sh` | Times cal → mgikit against cal → cal2fastq → mgikit on the same 10 FOVs, one after the other |
| `compare_outputs.sh` | Compares two mgikit output dirs: reports byte for byte, fastq.gz as sorted records |

Local, from the repo root:

```bash
T=/hdd1/scratchpad/mgikit_cal_test/sagcqa2445 MGIKIT=$PWD/target/release/mgikit MODE=10fov \
  bash dev/cal_demux_test/run_cal_demux.sbatch
MGIKIT=$PWD/target/release/mgikit bash dev/cal_demux_test/time_cal_vs_fastq.sh
```

Results (2026-11-27, local workstation, 10 FOVs, 14.08M reads, 16 threads):
- Outputs are identical across all 11 files.
- The template is identical.
- cal → mgikit took 48.7 s and 52.4 s.
- cal → cal2fastq → mgikit took 59.7 s and 62.1 s.
- Both routes are limited by the `/sequencers` read speed (about 90 MB/s).
