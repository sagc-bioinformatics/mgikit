#!/bin/bash
#SBATCH --job-name=mgikit_cal_V350441322
#SBATCH --mem=48G
#SBATCH --cpus-per-task=16
#SBATCH --time=04:00:00
#SBATCH --output=%x_%j.out
# Throwaway test: mgikit (cal-input branch) template + demultiplex straight from cal files,
# for SAGCQA2445-0 / V350441322 L01, mirroring the SAGC-fastqchecks MGIKIT_TEMPLATE and
# MGIKIT steps (same flags as the Nextflow modules and the fastqchecks config defaults).
#
#   MODE=10fov  C001-C002 x R001-R005, and the same demux from cal2fastq's fastq of those
#               FOVs (c2f10/out_c2f), with the outputs compared (default).
#   MODE=lane   the whole lane (432 FOVs), cal input only.
#
# Local (dev):  T=/hdd1/scratchpad/mgikit_cal_test/sagcqa2445 MGIKIT=<repo>/target/release/mgikit \
#               MODE=10fov bash run_cal_demux.sbatch
# HPC (later, from a tracked repo):  sbatch --export=ALL,MODE=10fov run_cal_demux.sbatch
set -euo pipefail
MODE=${MODE:-10fov}
SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
T=${T:-/hpc/capacity/SAGC/kickoffScripts/Fastq/simon/mgikit_cal_test_V350441322}
MGIKIT=${MGIKIT:-$T/mgikit}
FCID=V350441322
LANE=L01
QUOTE=SAGCQA2445-0
CAL=/sequencers/sequencers/mgi/MANUAL_G400/$FCID/$LANE/calFile
BIOINFO=/sequencers/backup/MGI/R2130400190024/$FCID/$LANE/BioInfo.csv
SHEET=/hpc/capacity/SAGC/sagcFrontEnd/outputs/sampleSheets/SampleSheet_${QUOTE}_${FCID}_Lane1.csv
C2F10=/hpc/capacity/SAGC/kickoffScripts/Fastq/simon/wrapper_v210_test_V350441322/c2f10/out_c2f/$FCID/$LANE
THREADS=${SLURM_CPUS_PER_TASK:-${THREADS:-16}}
# fastqchecks schema defaults: [extra_params.mgikit_params] / [extra_params.mgikit_template_params]
MGIKIT_PARAMS="--mismatches 1 --writing-buffer-size 2097152"
TEMPLATE_PARAMS="--popular-template --testing-reads 1000000 --barcode-length 20"

# The HPC venv provides splitbarcode-monitor; only under SLURM (its python doesn't run locally).
MONITOR_VENV=${MONITOR_VENV:-/hpc/vnx_homes/simon.lee/02_testSpace/01_unitTesting/15_splitBarcode/splitBarcodePython/.venv}
if [[ -n ${SLURM_JOB_ID:-} ]] && ! command -v splitbarcode-monitor >/dev/null; then
  source "$MONITOR_VENV/bin/activate"
fi
W=$T/$MODE
rm -rf "$W" && mkdir -p "$W"
cd "$W"
echo "node: $(hostname)  mode: $MODE  threads: $THREADS  $($MGIKIT --version | tail -1)"

# monitored LABEL LOG cmd...: splitbarcode-monitor if available, else /usr/bin/time.
monitored() {
  local label=$1 log=$2; shift 2
  if command -v splitbarcode-monitor >/dev/null; then
    splitbarcode-monitor --out "$W" --label "$label" --interval 1 -- "$@" > "$log" 2>&1
  else
    /usr/bin/time -f "label $label: wall=%es peak_rss=%MKB cpu=%P" -o "$label.time" "$@" > "$log" 2>&1
  fi
}

python3 $SCRIPTS/make_mgikit_sheet.py "$SHEET" samplesheet-mgikit.tsv "$QUOTE"

CAL_IN=(--cal-dir "$CAL" --flowcell $FCID --lane $LANE --info-file "$BIOINFO")
if [[ $MODE == 10fov ]]; then
  CAL_IN+=(--cal-start-col 1 --cal-end-col 2 --cal-start-row 1 --cal-end-row 5)
fi

# MGIKIT_TEMPLATE
mkdir -p result_cal
monitored template_cal template_cal.log \
  $MGIKIT template "${CAL_IN[@]}" --sample-sheet samplesheet-mgikit.tsv \
  --output result_cal/${FCID}_$LANE $TEMPLATE_PARAMS

# MGIKIT
monitored demux_cal demux_cal.log \
  $MGIKIT demultiplex "${CAL_IN[@]}" --sample-sheet result_cal/${FCID}_${LANE}_template.tsv \
  --instrument MGI --threads $THREADS --run $FCID -o out_cal $MGIKIT_PARAMS

if [[ $MODE == 10fov ]]; then
  FQ_IN=(-f $C2F10/${FCID}_${LANE}_read_1.fq.gz -r $C2F10/${FCID}_${LANE}_read_2.fq.gz)
  mkdir -p result_fq
  $MGIKIT template "${FQ_IN[@]}" --sample-sheet samplesheet-mgikit.tsv \
    --output result_fq/${FCID}_$LANE $TEMPLATE_PARAMS > template_fq.log 2>&1
  # Same template file as the cal run, so only the input differs.
  monitored demux_fq demux_fq.log \
    $MGIKIT demultiplex "${FQ_IN[@]}" --sample-sheet result_cal/${FCID}_${LANE}_template.tsv \
    --instrument MGI --threads $THREADS --run $FCID --lane $LANE -o out_fq $MGIKIT_PARAMS

  echo "== template (cal vs fastq): first 1M reads of the lane, from cal and from fastq"
  diff result_fq/${FCID}_${LANE}_template.tsv result_cal/${FCID}_${LANE}_template.tsv \
    && echo "template: identical" || echo "template: DIFFERENT (see above)"
  echo "== demux outputs (cal vs fastq)"
  bash $SCRIPTS/compare_outputs.sh --sorted out_fq out_cal | tee compare.txt
fi

echo "== resources"
cat "$W"/*.resources.summary.txt "$W"/*.time 2>/dev/null | grep -E "^label|wall_time_s|peak_rss_gb|total_read_mb" || true
grep -hE "reads were processed" demux_*.log
