#!/usr/bin/env bash
# Optional replay of the two searches for the stored outputs.
set -euo pipefail
cd "$(dirname "$0")"
mkdir -p build/{scalar,blocked}
export TMPDIR="$PWD/build"
export OMP_NUM_THREADS="${OMP_NUM_THREADS:-4}"
flags=(-std=c++20 -Wall -Wextra -O3 -march=native -fopenmp)
g++ "${flags[@]}" sieve/sieve.cpp -o build/sieve
g++ "${flags[@]}" sieve/block.cpp -o build/block
g++ "${flags[@]}" -DSUFFIX=11 sieve/block.cpp -o build/block19
for n in {19..43..2}; do
    program=block
    if [[ $n == 19 ]]; then program=block19; fi
    build/"$program" "$n" > "build/blocked/$n.txt"
    build/sieve "$n" > "build/scalar/$n.txt"
    cmp "build/scalar/$n.txt" "build/blocked/$n.txt"
done
python3 -B verify.py --compare build/scalar --compare build/blocked
