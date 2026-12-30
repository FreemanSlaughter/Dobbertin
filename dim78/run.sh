#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
g++ -std=c++20 -O3 -mpclmul -fopenmp lift78.cpp -o "$work/lift78"
python3 -B small.py
python3 -B rows.py > "$work/rows.txt"
cmp rows.txt "$work/rows.txt"
"$work/lift78" < "$work/rows.txt" > "$work/lift78.log"
cmp lift78.log "$work/lift78.log"
python3 -B audit.py
