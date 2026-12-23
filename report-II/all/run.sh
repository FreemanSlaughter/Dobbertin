#!/usr/bin/env bash
set -eu
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
CXX=${CXX:-g++}
flags=(-std=c++20 -O3 -march=native -fopenmp)
build=$(mktemp -d)
echo "Writing recomputed logs to $build"
for name in base lifts sixty; do
    "$CXX" "${flags[@]}" "$name.cpp" -o "$build/$name"
done
compare_log() {
    file=$1
    shift
    echo "Checking $file"
    "$@" > "$build/$file"
    diff -u "$file" "$build/$file"
}
compare_log base.log "$build/base" 11 12 13 14 15 23 25
compare_log small10.log "$build/base" 10
compare_log extra.log "$build/base" 9 27
for m in 9 10 11 12 13 14 15 22 23 24 25 26 27 28; do
    compare_log "l$m.log" "$build/lifts" "$m"
done
compare_log l30.log "$build/sixty"
python3 verify.py
python3 crosscheck.py
