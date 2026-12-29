# All APN powers in dimension 70

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim70.pdf) · [Source](dim70.tex) · [Rows](rows.txt) · [Results](lift70.log)

The exhaustive check leaves **1,680 exponents in 24 Frobenius classes**, all Gold, Kasami or Dobbertin. It uses the [dimension 35 classification](../dim35/). The positive direction uses the classical APN theorems.

| Stage | Entries |
| --- | ---: |
| After the subfield tests and rotation | 1,210,702,550 |
| Excluded by the gcd | 4,322,550 |
| Excluded by subgroup probes | 1,206,373,280 |
| Excluded by full-order probes | 6,696 |
| Standard lifts remaining | 24 |

## Verification

For the degree-35 input, see the [full replay](../dim35/#full-verification) there. For all other steps, run the following from this directory on Linux x86-64 with PCLMUL, GCC supporting C++20 and OpenMP, and Python 3.10 or later with assertions.

~~~sh
sha256sum -c SHA256SUMS
bash run.sh
~~~

Allow several minutes on one core and about 160 MiB of RAM. The script builds in a temporary directory and compares the regenerated lifts and results with the supplied files. To rebuild the paper run `pdflatex -halt-on-error dim70.tex` twice.

For a short check, `python3 -B audit.py` directly classifies degrees 10 and 14, checks the counts and survivors, then tests the conjugate-pair formulas on a sample by direct powering in the quadratic extension. This omits the large exclusions.

## File guide

* [rows.py](rows.py) combines the three smaller fields. The columns are the subfield family code (1 for Gold, 2 for Kasami, 0 for other), index if applicable, exponent modulo 2^35 − 1, the two allowed residues modulo 1419 up to sign and the expected survivor modulo 2^35 + 1. Zero in the last column means no expected survivor.
* [lift70.cpp](lift70.cpp) applies the conjugate-pair test first in the subgroup of order (2^35 + 1)/281. Each hit excludes 280 lifts. It tests the 6,720 remaining entries using the full group. The program checks each survivor list against the expected one.
* [field35.hpp](field35.hpp) implements the field with modulus X^35 + X^2 + 1 and checks that X generates the multiplicative group.
