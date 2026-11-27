#!/usr/bin/env bash
# Compare two mgikit output dirs: reports byte for byte, fastq.gz as decompressed records.
# --sorted: records compared as sorted sets (multi-threaded output order isn't fixed).
# Exit 0 if identical.
set -euo pipefail
sorted=0
if [[ "${1:-}" == "--sorted" ]]; then sorted=1; shift; fi
a=$1 b=$2
fail=0
digest() { zcat "$1" | paste - - - - | { if ((sorted)); then LC_ALL=C sort -S 4G; else cat; fi; } | sha256sum | cut -d' ' -f1; }
[[ "$(cd "$a" && ls)" == "$(cd "$b" && ls)" ]] || { echo "DIFFERENT file lists"; diff <(cd "$a" && ls) <(cd "$b" && ls) || true; fail=1; }
for f in "$a"/*; do
  n=$(basename "$f")
  [[ -e "$b/$n" ]] || continue
  if [[ $n == *.gz ]]; then
    [[ "$(digest "$f")" == "$(digest "$b/$n")" ]] || { echo "DIFF $n"; fail=1; }
  else
    cmp -s "$f" "$b/$n" || { echo "DIFF $n"; fail=1; }
  fi
done
if ((fail)); then echo "RESULT: DIFFERENT"; exit 1; fi
echo "RESULT: identical, $(ls "$a" | wc -l) files ($a vs $b)"
