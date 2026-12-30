#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
if [[ $# -ne 1 ]]; then
    echo 'Usage: bash replay.sh /path/to/sieve/block.cpp' >&2
    exit 2
fi
src=$(realpath "$1")
cd "$(dirname "$0")"
sha256sum -c SHA256SUMS
echo "a1193c9654be8b5ca45775b1159bd84b5f7a1a9bfe1c384c6cac79f0dcd7af06  $src" | sha256sum -c -
python3 -B audit.py | cmp - summary.txt
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
g++ -std=c++20 -O3 -march=native -fopenmp "$src" -o "$tmp/block"
g++ -std=c++20 -O3 -march=native weights.cpp -o "$tmp/weights"
g++ -std=c++20 -O3 -march=native collide43.cpp -o "$tmp/collide"
"$tmp/weights" | cmp - exclusions.csv
python3 -B targets.py | "$tmp/collide" | cmp - collisions.csv
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4}
for n in 41 43 45; do
    "$tmp/block" "$n" | cmp - "orig$n.txt"
done
