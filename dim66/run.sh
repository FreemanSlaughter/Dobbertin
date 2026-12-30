#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
for name in small base33 lift66; do
  g++ -std=c++20 -O3 -mpclmul -fopenmp "$name.cpp" -o "$work/$name"
done
python3 -B rows.py > "$work/rows.txt"
cmp rows.txt "$work/rows.txt"
"$work/small" > "$work/small.log"
cmp small.log "$work/small.log"
"$work/base33" > "$work/base33.log"
cmp base33.log "$work/base33.log"
"$work/lift66" < "$work/rows.txt" > "$work/lift66.log"
cmp lift66.log "$work/lift66.log"
python3 -B audit.py
