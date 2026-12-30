#!/usr/bin/env bash
# Freeman Slaughter, University of South Florida, fslaughter@usf.edu
set -eu
cd -- "$(dirname -- "$0")"
work=$(mktemp -d)
trap 'rm -f "$work/coordinates" "$work/fast" "$work/verify" "$work/C31.bin" "$work/collisions.bin" "$work/unresolved.txt"; rmdir "$work"' EXIT
g++ -std=c++20 -O3 -march=native coordinates.cpp -o "$work/coordinates"
g++ -std=c++20 -O3 -march=native fast.cpp -o "$work/fast"
g++ -std=c++20 -O3 verify.cpp -o "$work/verify"
"$work/coordinates" > "$work/C31.bin"
"$work/fast" "$work/C31.bin" > "$work/collisions.bin"
"$work/verify" "$work/C31.bin" < "$work/collisions.bin" > "$work/unresolved.txt"
python3 -B audit.py "$work/unresolved.txt"
python3 -B audit.py --sample "$work/collisions.bin"
cmp "$work/unresolved.txt" unresolved.txt
(cd "$work" && sha256sum -c "$OLDPWD/binary.sha256")
