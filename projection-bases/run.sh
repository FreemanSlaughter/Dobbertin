#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
work=$(mktemp -d)
trap 'rm -rf "$work"' EXIT
g++ -std=c++20 -O3 bases.cpp -o "$work/bases"
"$work/bases" > "$work/bases.log"
cmp bases.log "$work/bases.log"
python3 -B audit.py > "$work/audit.log"
cmp audit.log "$work/audit.log"
if [[ ${1:-} == --find ]]; then
  g++ -std=c++20 -O3 find.cpp -o "$work/find"
  python3 -B audit.py --extra > "$work/extra.txt"
  "$work/find" < "$work/extra.txt" > "$work/witnesses.txt"
  cmp witnesses.txt "$work/witnesses.txt"
fi
cat "$work/audit.log"
