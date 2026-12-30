#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
export PYTHONDONTWRITEBYTECODE=1
sha256sum -c SHA256SUMS
python3 audit_image.py > "$work/symbolic.txt"
cmp symbolic.txt "$work/symbolic.txt"
python3 test_image.py > "$work/small.txt"
cmp small.txt "$work/small.txt"
python3 audit.py > "$work/audit.txt"
cmp audit.txt "$work/audit.txt"
cat "$work/audit.txt"
if [[ ${1:-} == audit ]]; then exit 0; fi
cxx=${CXX:-g++}
opts=(-std=c++20 -O3 -march=native)
"$cxx" "${opts[@]}" gold40.cpp -o "$work/gold"
"$work/gold" > "$work/gold40.txt"
cmp gold40.txt "$work/gold40.txt"
"$cxx" "${opts[@]}" lifts.cpp -o "$work/lifts"
for m in 50 70; do
    for mode in 0 1 2; do
        "$work/lifts" "$m" "$mode"
    done > "$work/$m.txt"
    cmp "$m.txt" "$work/$m.txt"
    echo "Verified projections from degree $m"
done
"$cxx" "${opts[@]}" wide40.cpp -o "$work/wide"
"$work/wide" > "$work/40.txt"
cmp 40.txt "$work/40.txt"
echo "Verified projections from degree 40"
