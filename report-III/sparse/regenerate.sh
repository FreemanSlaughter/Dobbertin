#!/usr/bin/env bash
set -eu
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-2}
CXX=${CXX:-g++}
build=$(mktemp -d)
echo "Writing fresh certificates in $build"
for name in scan composite product signed; do
    "$CXX" -std=c++20 -O3 -march=native -fopenmp "$name.cpp" -o "$build/$name"
done
replay() {
    file=$1
    shift
    "$@" > "$build/$file"
    cmp "$file" "$build/$file"
}
replay c.csv "$build/composite"
for n in 37 41 47; do
    replay "p$n.csv" "$build/scan" "$n"
done
replay prod.csv "$build/product"
replay signed.csv "$build/signed"
python3 verify.py
