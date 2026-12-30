#!/usr/bin/env bash
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
src=$PWD
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
python3 -B audit.py | cmp - survivors.txt
g++ -O3 -std=c++20 -march=native -fopenmp trace.cpp -o "$tmp/trace"
g++ -O3 -std=c++20 verify.cpp -o "$tmp/verify"
g++ -O3 -std=c++20 -march=native collide45.cpp -o "$tmp/collide"
g++ -O3 -std=c++20 -march=native boundary.cpp -o "$tmp/boundary"
"$tmp/boundary" | cmp - boundary.txt
cd "$tmp"
./trace 0 163172 > extra.txt
sha256sum -c "$src/streams.sha256"
./verify > pending.txt 2>check.log
cmp pending.txt "$src/pending.txt"
cmp check.log "$src/check.log"
cut -d, -f1 "$src/direct.csv" | ./collide > direct.csv
cmp direct.csv "$src/direct.csv"
python3 -B "$src/audit.py" | cmp - "$src/survivors.txt"
cat check.log
