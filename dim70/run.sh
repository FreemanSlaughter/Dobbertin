#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
g++ -std=c++20 -O3 -mpclmul -fopenmp lift70.cpp -o "$work/lift70"
python3 -B rows.py > "$work/rows.txt"
cmp rows.txt "$work/rows.txt"
"$work/lift70" < "$work/rows.txt" > "$work/lift70.log"
cmp lift70.log "$work/lift70.log"
python3 -B audit.py
