#!/usr/bin/env bash
set -eu
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
CXX=${CXX:-g++}
build=$(mktemp -d)
echo "Writing fresh results to $build"
for src in check29 lift58; do
    "$CXX" -std=c++20 -O3 -march=native -fopenmp "$src.cpp" -o "$build/$src"
done
"$build/check29" < base29.bin > "$build/checked.log"
diff -u checked.log "$build/checked.log"
"$build/lift58" > "$build/l29.log"
diff -u l29.log "$build/l29.log"
python3 verify.py
