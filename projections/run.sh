#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
unset GOLD
dir=$(mktemp -d)
trap 'rm -rf -- "$dir"' EXIT
python3 -B test_membership.py
python3 -B fields.py > "$dir/fields.txt"
cmp fields.txt "$dir/fields.txt"
python3 -B audit.py > "$dir/counts.txt"
cmp counts.txt "$dir/counts.txt"
g++ -std=c++20 -O3 -mpclmul split.cpp -o "$dir/split"
while read -r -a params; do
    GOLD=1 "$dir/split" "${params[@]}"
    "$dir/split" "${params[@]}"
done <fields.txt > "$dir/census.log"
cmp census.log "$dir/census.log"
echo "All subgroup screens, joins and final lists reproduced."
