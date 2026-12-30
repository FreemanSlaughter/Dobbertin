#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
python3 -B rows.py | cmp - rows.txt
python3 -B audit.py
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
g++ -O3 -std=c++20 -fopenmp -march=native lift90.cpp -o "$tmp/lift"
"$tmp/lift" < rows.txt > "$tmp/full"
{
    head -1 "$tmp/full"
    grep '^e=' "$tmp/full"|LC_ALL=C sort -n -k1.3
    tail -1 "$tmp/full"
} | cmp - lift90.txt
