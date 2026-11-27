#!/usr/bin/env python3
"""Throwaway: SAGC sample sheet ([Data] Sample_ID,...,index,index2) -> mgikit sample sheet.

Same columns as SAGC-fastqchecks' SampleSheetCsvParser.generateSampleSheetOneshot:
sample_id, i7, i5 (omitted if no sample has one), job_number, lane ("all").
"""
import csv
import sys


def main(src: str, dst: str, job: str) -> None:
    with open(src, newline="") as f:
        lines = f.read().splitlines()
    data = lines[lines.index("[Data]") + 1:]
    rows = [r for r in csv.DictReader(data) if r.get("Sample_ID")]
    if not rows:
        sys.exit(f"no samples in [Data] of {src}")
    has_i5 = any(r.get("index2") for r in rows)
    with open(dst, "w") as out:
        out.write("sample_id\ti7" + ("\ti5" if has_i5 else "") + "\tjob_number\tlane\n")
        for r in rows:
            i5 = f"\t{r['index2']}" if has_i5 else ""
            out.write(f"{r['Sample_ID']}\t{r['index']}{i5}\t{job}\tall\n")
    print(f"{len(rows)} samples, i5={'yes' if has_i5 else 'no'} -> {dst}")


if __name__ == "__main__":
    main(*sys.argv[1:4])
