#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
# Optional arguments are the first and last interval numbers, inclusive.
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
work=$(mktemp -d)
trap 'rm -rf -- "$work"' EXIT
cd "$work"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
first=${1:-0}
last=${2:-122}
(( 0<=first && first<=last && last<=122 ))
for name in coord sieve verify41 final41; do
    g++ -O3 -march=native -fopenmp -std=c++20 "$src/$name.cpp" -o "$name"
done
./verify41 --test
./coord > L.bin
sha256sum -c "$src/coordinate.sha256"
OMP_NUM_THREADS=1 python3 -B "$src/test_verify.py" ./verify41 L.bin
python3 -B "$src/test_final.py" ./final41
for ((part=first;part<=last;part++)); do
    lo=$((part*16384))
    hi=$((lo+16384))
    if ((hi>2006237)); then hi=2006237; fi
    ./sieve L.bin "$lo" "$hi" >block.bin
    hash=$(sha256sum block.bin | cut -d' ' -f1)
    printf '%s %s %s\n' "$lo" "$hi" "$hash" >>intervals.txt
    OMP_NUM_THREADS=1 ./verify41 L.bin "$lo" "$hi" <block.bin >>unresolved.txt
done
sed -n "$((first+1)),$((last+1))p" "$src/intervals.txt" | cmp - intervals.txt
python3 -B "$src/audit.py" "$first" "$last" | cmp - unresolved.txt
if ((first==0 && last==122)); then
    test "$(wc -l <intervals.txt)" = 123
    cmp intervals.txt "$src/intervals.txt"
    cmp unresolved.txt "$src/unresolved.txt"
    ./final41 unresolved.txt "$src/collisions.csv" >survivors.txt
    cmp survivors.txt "$src/survivors.txt"
    python3 -B "$src/coverage.py" survivors.txt >coverage.log
    cmp coverage.log "$src/coverage.log"
    python3 -B "$src/audit.py" | cmp - "$src/counts.txt"
    echo "Verified all dimension-41 records and standard classes."
else
    echo "Verified selected subgroup intervals only."
fi
