#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -eu
cd -- "$(dirname -- "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/lift62" "$work/replay.log"; rmdir "$work"' EXIT
g++ -std=c++20 -O3 -march=native lift62.cpp -o "$work/lift62"
"$work/lift62" > "$work/replay.log"
cmp lift62.log "$work/replay.log"
python3 -B audit.py "$work/replay.log"
