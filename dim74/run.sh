#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
dir=$(mktemp -d)
trap 'rm -rf -- "$dir"' EXIT
python3 -B check_exceptions.py
python3 -B test_moments.py
for name in odd inverse; do
    g++ -std=c++20 -O3 -mpclmul "$name.cpp" -o "$dir/$name"
    "$dir/$name" > "$dir/$name.log"
    cmp "$name.log" "$dir/$name.log"
done
python3 -B audit.py > "$dir/audit.log"
cmp audit.log "$dir/audit.log"
cat audit.log
