# All APN powers in dimension 35

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim35.pdf) · [Source](dim35.tex) · [Coverage argument](coverage.tex) · [Counts and classes](coverage.log) · [Surviving entries](survivors.txt)

The exhaustive check leaves **1,855 standard exponents**, in 53 classes under rotation and 27 under rotation and inversion. The 28 normalized entries include two representatives of one Dobbertin class. The classical APN theorems give the positive direction.

| Stage | Entries |
| --- | ---: |
| After the unit and subfield tests | 16,563,470,000 |
| Distinct classes under rotation and inversion | 236,621,002 |
| Entries tested, including repeats on four base rows | 236,624,850 |
| Collisions checked in the first stream | 236,534,799 |
| Entries for the direct check | 90,051 |
| Direct collisions checked | 90,023 |
| Standard entries | 28 |

## Full verification

Use a Linux x86-64 host with PCLMUL, GCC supporting C++20 and OpenMP, Python 3.10+ with assertions enabled, xz and about 1.3 GB of scratch space. Run from this directory. The first stream took about 11 minutes to generate on the four available cores. It is regenerated locally to keep the repository small. The checker independently constructs the rows and evaluates the claimed equalities in the field. The digests check reproducibility.

~~~sh
set -eu
sha256sum -c SHA256SUMS
work=$(mktemp -d)
export OMP_NUM_THREADS=4
g++ -O3 -std=c++20 -fopenmp sieve.cpp -o "$work/sieve"
g++ -O3 -std=c++20 -mpclmul verify35.cpp -o "$work/verify35"
g++ -O3 -std=c++20 final35.cpp -o "$work/final35"
"$work/verify35" --test
python3 -B test_final.py "$work/final35"
"$work/sieve" > "$work/dim35.bin"
"$work/verify35" < "$work/dim35.bin" > "$work/unresolved35.txt"
xz -dc unresolved.txt.xz | cmp - "$work/unresolved35.txt"
xz -dc witnesses.csv.xz > "$work/witness35.csv"
"$work/final35" "$work/unresolved35.txt" "$work/witness35.csv" > "$work/survivors35.txt"
cmp survivors.txt "$work/survivors35.txt"
python3 -B coverage.py "$work/survivors35.txt" > "$work/coverage.log"
cmp coverage.log "$work/coverage.log"
cp replay.sha256 "$work/"
(cd "$work" && sha256sum -c replay.sha256)
~~~

To regenerate the second search too, use the same scratch directory.

~~~sh
g++ -O3 -std=c++20 -fopenmp -mpclmul finish.cpp -o "$work/finish35"
"$work/finish35" < "$work/unresolved35.txt" > "$work/regenerated.csv"
cmp "$work/witness35.csv" "$work/regenerated.csv"
~~~

## Short audit

The following verifies only the second pass and the standard classes. Full coverage requires the first stream as well.

~~~sh
set -eu
work=$(mktemp -d)
g++ -O3 -std=c++20 final35.cpp -o "$work/final35"
xz -dc unresolved.txt.xz > "$work/unresolved35.txt"
xz -dc witnesses.csv.xz > "$work/witness35.csv"
"$work/final35" "$work/unresolved35.txt" "$work/witness35.csv" > "$work/survivors35.txt"
python3 -B coverage.py "$work/survivors35.txt"
cmp survivors.txt "$work/survivors35.txt"
~~~

For a first-pass pilot, run the sieve with arguments `0 1024` and the verifier with `--pilot`. It checks 1,971,200 entries and leaves 2,651 for the direct pass. Build the paper with two runs of `pdflatex -halt-on-error dim35.tex`.
