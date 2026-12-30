# All APN powers in dimension 39

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim39.pdf) · [Source](dim39.tex) · [Inverse-power theorem](inverse.tex) · [Counts and classes](coverage.log) · [Surviving entries](survivors.txt)

The complete test leaves **1,989 standard exponents**, in 51 classes under rotation and 26 under rotation and inversion. The five applicable families are Gold, Kasami, Welch, Niho and inverse. The classical APN theorems give the positive direction.

| Stage | Entries |
| --- | ---: |
| After the unit and subfield tests | 9,968,439,312 |
| Distinct classes under rotation and inversion | 127,800,506 |
| Tests including repeats on two base rows | 127,800,738 |
| Verified subgroup collisions | 127,800,436 |
| Entries sent to the direct pass | 302 |
| Verified direct collisions | 276 |
| Standard entries | 26 |

## What the subgroup misses

For a subgroup $H$ of index $h$ in the multiplicative group of $\mathbb F_q$, assume $|H|$ divides $d+1$. If $\gcd(q-1,d-1)=1$, the derivative on pairs with ratio in $H$ is a permutation power of the inverse derivative there. For other exponents such a collision is guaranteed when $q+1>2(h-1)^2\sqrt q+h^2$. The [intersection formula](inverse.tex) proves both statements and bounds the number of collisions. In dimension 39 this explains why 231 of the 234 lifts on the inverse row evade this subgroup test. The direct pass checks the entire row.

## Full verification

Use Linux x86-64, GCC with C++20 and OpenMP, and Python 3.10 or later with assertions enabled. Generating the search stream uses AVX-512F, AVX-512BW, AVX-512VBMI2, GFNI, PCLMUL and VPCLMULQDQ. Its independent checker uses only PCLMUL in addition to the usual x86-64 instructions. Allow about 1.3 GB of scratch space. Run from this directory.

~~~sh
set -eu
sha256sum -c SHA256SUMS
work=$(mktemp -d)
g++ -O3 -std=c++20 -march=native -fopenmp coord39.cpp -o "$work/coord39"
g++ -O3 -std=c++20 -march=native -fopenmp sieve39.cpp -o "$work/sieve39"
g++ -O3 -std=c++20 -mpclmul verify39.cpp -o "$work/verify39"
g++ -O3 -std=c++20 final39.cpp -o "$work/final39"
export OMP_NUM_THREADS=1
"$work/coord39" > "$work/L39.bin"
"$work/sieve39" "$work/L39.bin" 0 546157 > "$work/full.bin"
"$work/verify39" "$work/L39.bin" 0 546157 "$work/full.bin" > "$work/unresolved.txt"
cmp unresolved.txt "$work/unresolved.txt"
python3 -B test_verify.py "$work/verify39" "$work/L39.bin" "$work/full.bin"
"$work/final39" "$work/unresolved.txt" witnesses.csv > "$work/survivors.txt"
cmp survivors.txt "$work/survivors.txt"
python3 -B coverage39.py "$work/survivors.txt" > "$work/coverage.log"
cmp coverage.log "$work/coverage.log"
cp replay.sha256 "$work/"
(cd "$work" && sha256sum -c replay.sha256)
~~~

The $1,022,405,904$-byte witness stream is regenerated locally. The subgroup checker constructs the row and lift lists from the small fields independently and verifies every logarithm and collision by direct field arithmetic. The digest is a reproducibility check. Only a zero record can leave a test pending for the direct pass. Both programs accept a half-open row interval. For a pilot, use `0 2048` in place of `0 546157` in both commands. This pilot gives 478,997 verified collisions and 235 pending entries. Its output lists and digest differ from the full run.

To repeat the direct search as well, use the same scratch directory.

~~~sh
g++ -O3 -std=c++20 -march=native finish39.cpp -o "$work/finish39"
"$work/finish39" < "$work/unresolved.txt" > "$work/regenerated.csv"
cmp witnesses.csv "$work/regenerated.csv"
~~~

## Short audit

The following checks the direct pass, class counts, inverse row and intersection identities through dimension ten. Full coverage also requires the subgroup stream.

~~~sh
set -eu
work=$(mktemp -d)
g++ -O3 -std=c++20 final39.cpp -o "$work/final39"
python3 -B test_final.py "$work/final39"
"$work/final39" unresolved.txt witnesses.csv > "$work/survivors.txt"
cmp survivors.txt "$work/survivors.txt"
python3 -B coverage39.py "$work/survivors.txt"
python3 -B inverse39.py
python3 -B test_inverse.py > "$work/inverse-check.log"
cmp inverse-check.log "$work/inverse-check.log"
~~~

The optional command `python3 -B inverse39.py /path/to/L39.bin` also rediscovers the shared witness. Rebuild the paper with two runs of `pdflatex -halt-on-error dim39.tex`.
