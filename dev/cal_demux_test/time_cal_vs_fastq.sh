#!/usr/bin/env bash
# Throwaway timing, one machine: cal -> mgikit vs cal -> cal2fastq -> mgikit.
# Same 10 FOVs (V350441322 L01, C001-C002 x R001-R005), threads and template file.
# REPS rounds, alternating which route runs first (both read /sequencers, so they run
# one after the other, not concurrently).
set -euo pipefail
SCRIPTS=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
W=${W:-/hdd1/scratchpad/mgikit_cal_test/sagcqa2445/timing}
MGIKIT=${MGIKIT:?set MGIKIT}
C2F=${C2F:-/home/simon/01_work/02_testspace/44_cal2fastq/target/release/cal2fastq}
REPS=${REPS:-2}
THREADS=${THREADS:-16}
FCID=V350441322
LANE=L01
CAL=/sequencers/sequencers/mgi/MANUAL_G400/$FCID/$LANE/calFile
BIOINFO=/sequencers/backup/MGI/R2130400190024/$FCID/$LANE/BioInfo.csv
TEMPLATE=${TEMPLATE:-/hdd1/scratchpad/mgikit_cal_test/sagcqa2445/10fov/result_cal/${FCID}_${LANE}_template.tsv}
DEMUX=(--sample-sheet "$TEMPLATE" --instrument MGI --run $FCID --lane $LANE --threads $THREADS
       --mismatches 1 --writing-buffer-size 2097152 --force)

mkdir -p "$W"
cd "$W"
echo "host $(hostname)  threads $THREADS  reps $REPS"
# timed LABEL cmd...: wall seconds and peak RSS to LABEL.t, output to LABEL.log
timed() {
  local label=$1; shift
  /usr/bin/time -f "%e %M" -o "$label.t" "$@" > "$label.log" 2>&1
  read -r wall rss < "$label.t"
  printf "  %-14s %7.1f s  %5.2f GB\n" "$label" "$wall" "$(echo "$rss / 1048576" | bc -l)"
}

via_fastq() {
  rm -rf c2f out_fq
  timed cal2fastq "$C2F" -F "$CAL" -C 322 -P 151 --r2-cycles 151 --barcode-cycles 20 -U 1 -N $FCID \
    -o c2f --start_col 1 --Col 2 --start_row 1 --Row 5 -t $THREADS
  timed demux_fastq "$MGIKIT" demultiplex -f c2f/$FCID/$LANE/${FCID}_${LANE}_read_1.fq.gz \
    -r c2f/$FCID/$LANE/${FCID}_${LANE}_read_2.fq.gz "${DEMUX[@]}" -o out_fq
  local a b; read -r a _ < cal2fastq.t; read -r b _ < demux_fastq.t
  printf "  %-14s %7.1f s\n" "= via fastq" "$(echo "$a + $b" | bc -l)"
}

direct() {
  rm -rf out_cal
  timed demux_cal "$MGIKIT" demultiplex --cal-dir "$CAL" --flowcell $FCID --info-file "$BIOINFO" \
    --cal-start-col 1 --cal-end-col 2 --cal-start-row 1 --cal-end-row 5 "${DEMUX[@]}" -o out_cal
}

for rep in $(seq 1 "$REPS"); do
  echo "round $rep"
  if (( rep % 2 )); then via_fastq; direct; else direct; via_fastq; fi
done
echo "outputs (last round):"
bash "$SCRIPTS/compare_outputs.sh" --sorted out_fq out_cal
