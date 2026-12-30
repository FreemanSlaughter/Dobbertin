#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
sha256sum -c --quiet SHA256SUMS
(cd ../projections && sha256sum -c --quiet SHA256SUMS && python3 -B test_membership.py)
python3 -B audit.py | cmp - counts.txt
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
g++ -O3 -march=native -std=c++20 wide.cpp -o "$work/wide"
g++ -O3 -march=native -std=c++20 degree60.cpp -o "$work/degree60"
g++ -O3 -march=native -std=c++20 degree74.cpp -o "$work/degree74"
for m in 52 58 40 44; do
    "$work/wide" "$m" | cmp - "$m.log"
done
"$work/degree60" | cmp - 60.log
"$work/degree74" | cmp - 74.log
echo 'All six calculations reproduced.'
