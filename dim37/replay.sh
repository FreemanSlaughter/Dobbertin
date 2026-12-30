#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -euo pipefail
cd "$(dirname "$0")"
src=$PWD
dir=$(mktemp -d)
trap 'rm -rf -- "$dir"' EXIT
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
cd "$dir"
for name in coord sieve verify37 final37; do
    g++ -std=c++20 -O3 -fopenmp -march=native "$src/$name.cpp" -o "$name"
done
./verify37 --test
python3 -B "$src/test_final.py" ./final37
./coord > L.bin
sha256sum L.bin > binary.sha256
python3 -B "$src/test_verify.py" ./verify37 L.bin
lo=0
hi=262144
for part in {0..8}; do
    file="s$part.bin"
    ./sieve L.bin "$lo" "$hi" > "$file"
    sha256sum "$file" >> binary.sha256
    ./verify37 L.bin "$lo" "$hi" < "$file" >> unresolved.txt
    rm "$file"
    lo=$hi
    hi=$((lo+1048576))
    if ((hi>8328625)); then hi=8328625; fi
done
test "$lo" = 8328625
cmp unresolved.txt "$src/unresolved.txt"
./final37 unresolved.txt "$src/exceptional.csv" > survivors.txt
cmp survivors.txt "$src/survivors.txt"
python3 -B "$src/coverage.py" survivors.txt > coverage.log
cmp coverage.log "$src/coverage.log"
cmp binary.sha256 "$src/binary.sha256"
echo "All dimension-37 records and hashes verified."
