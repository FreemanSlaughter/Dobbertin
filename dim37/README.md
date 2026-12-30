# All APN powers in dimension 37

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim37.pdf) · [Source](dim37.tex) · [Coverage proof](coverage.tex) · [Class list](coverage.log) · [Survivors](survivors.txt)

The classification leaves **2,775 exponents**, forming **75 classes under Frobenius** and **38 under Frobenius and inversion**. Every class belongs to the standard families. The positive direction uses the classical APN theorems. This prime dimension has no intermediate subfield. The reduction uses a subgroup of the multiplicative group.

| Stage | Count |
|---|---:|
| Unit exponents | 136,822,635,072 |
| Distinct classes under rotation and inversion | 1,848,954,530 |
| Normalized entries, including 220 repeated classes at the two endpoints | 1,848,954,750 |
| Verified subgroup collision records | 1,848,954,269 |
| Entries sent to the separate pass | 481 |
| Direct collision records verified | 443 |
| Standard entries remaining | 38 |

## Full verification

Use Linux x86-64, GCC with C++20 and OpenMP, and Python 3.10 or later with assertions enabled. The optimized search needs PCLMUL, AVX-512F/BW/VBMI2, GFNI and VPCLMULQDQ. Run from this directory.

~~~sh
sha256sum -c SHA256SUMS
OMP_NUM_THREADS=4 bash replay.sh
~~~

Allow about 1 GiB RAM, 3 GiB temporary disk space and hours of CPU time. The script builds in a temporary directory and processes nine consecutive blocks. The intermediate binary records total 14,791,638,000 bytes. Each block is checked and removed before the next one is generated. The archive contains the [binary digests](binary.sha256), the source to regenerate the records and the [full list of zero records](unresolved.txt) in row order. Hashes identify the streams. The proof uses the actual equalities checked by the verifiers. Rebuild the paper with two runs of `pdflatex -halt-on-error dim37.tex`.

## Short audit

~~~sh
work=$(mktemp -d)
g++ -std=c++20 -O3 final37.cpp -o "$work/final37"
python3 -B test_final.py "$work/final37"
"$work/final37" unresolved.txt exceptional.csv > "$work/survivors.txt"
cmp survivors.txt "$work/survivors.txt"
python3 -B coverage.py "$work/survivors.txt" > "$work/coverage.log"
cmp coverage.log "$work/coverage.log"
~~~

This checks the row arithmetic, the 443 direct collisions, and the complete final list. It takes the zero-record list as input and skips the large subgroup search. To generate the exceptional records again compile [hunt.cpp](../intervals/hunt.cpp) and run `python3 -B exceptional.py generate /path/to/hunt`. Regeneration of direct records is optional because [final37.cpp](final37.cpp) checks the actual powers.

## Separation of search and proof

* [coord.cpp](coord.cpp) prepares the field coordinates. [sieve.cpp](sieve.cpp) and [hash37.hpp](hash37.hpp) search for pairs having equal derivatives up to a Frobenius power. A match in the first projection can supply a collision for any of 222 lifts according to a single linear congruence.
* [verify37.cpp](verify37.cpp) verifies every field coordinate and every nonzero record with a full congruence modulo 2^37 − 1. It takes no input from the hash table and can also compile without PCLMUL. [test_verify.py](test_verify.py) supplies acceptance and rejection tests.
* [final37.cpp](final37.cpp) and [coverage.py](coverage.py) check everything left by that verifier. The inverse endpoint illustrates a limitation of the subgroup test. For 221 lifts, equality on those inputs is equivalent to equality for the APN inverse function. The [direct witnesses](exceptional.csv) use unrestricted inputs.
