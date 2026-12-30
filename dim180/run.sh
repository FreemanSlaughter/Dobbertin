#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd -- "$(dirname -- "$0")"
case "${1:-full}" in
    full|fast|audit) ;;
    *) printf 'usage: bash run.sh [audit|fast|full]\n' >&2; exit 2 ;;
esac
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
sha256sum --check SHA256SUMS
python3 audit.py > "$work/audit.txt"
cmp audit.txt "$work/audit.txt"
cat "$work/audit.txt"
python3 audit.py fast > "$work/fast-audit.txt"
cmp fast-audit.txt "$work/fast-audit.txt"
cat "$work/fast-audit.txt"
python3 prospect.py
if [[ "${1:-full}" == full ]]; then
    g++ -std=c++20 -O3 -march=native -fopenmp lift180.cpp -o "$work/lift180"
    "$work/lift180" > "$work/90.txt"
    cmp 90.txt "$work/90.txt"
    printf 'Full transcript reproduced.\n'
elif [[ "${1:-full}" == fast ]]; then
    g++ -std=c++20 -O3 -march=native -fwrapv -fopenmp fast180.cpp -o "$work/fast180"
    "$work/fast180" > "$work/fast.txt"
    cmp fast.txt "$work/fast.txt"
    printf 'Power sum transcript reproduced.\n'
fi
