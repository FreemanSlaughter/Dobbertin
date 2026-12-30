# All APN powers in dimension 66

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim66.pdf) · [Source](dim66.tex) · [Lift rows](rows.txt) · [Lift results](lift66.log)

The unrestricted calculation leaves **1,254 exponents in 19 Frobenius classes**, all Gold or Kasami. The positive direction uses the classical APN theorems. The programs recalculate the three maximal proper subfields, including the previously reported dimension 33.

| Stage | Entries |
| --- | ---: |
| Lifts after restrictions to dimensions 33, 22 and 6, up to rotation | 53,101,922 |
| Excluded by the gcd | 795,074 |
| Excluded by conjugate pairs | 52,306,829 |
| Standard lifts remaining | 19 |

## Replay

On Linux x86-64 with PCLMUL, GCC supporting C++20 and OpenMP, and Python 3.10 or later with assertions, run from this directory.

~~~sh
sha256sum -c SHA256SUMS
bash run.sh
~~~

Allow several minutes and about 300 MiB of RAM with the default two threads. The script builds in a temporary directory, regenerates the four text files and compares them with the supplied copies. It prints progress to standard error. To rebuild the paper run `pdflatex -halt-on-error dim66.tex` twice.

The short check `python3 -B audit.py` recomputes the restrictions from family formulas, checks counts and standard survivors, and tests the conjugate-pair identity by direct powering in the quadratic extension on a sample. It does not replay the exclusions.

## Calculation

* [small.cpp](small.cpp) directly tests derivatives in dimensions 6, 11 and 22. [Results](small.log)
* [base33.cpp](base33.cpp) directly tests degrees 3 and 11, then uses a subgroup search adapted from [dimension 35](../dim35/). Each proposed collision in dimension 33 is checked again by evaluating all four powers. The two searches exclude 6,894,228 of 6,894,250 normalized entries. The other 22 entries give 43 rotation classes after adjoining inverses. [Results](base33.log)
* [rows.py](rows.py) constructs the 19 rows for the quadratic extension. The columns are family code (1 for Gold, 2 for Kasami), index, exponent modulo the order of the multiplicative group of the degree-33 field, two allowed residues modulo 6147 after identifying signs, and the expected remaining residue modulo 2^33 + 1.
* [lift66.cpp](lift66.cpp) applies the conjugate-pair test of [Report II](../report-II/). The Gold rows use trace. Kasami rows use a compressed subset of the subfield derivative image. Every hit is exact. The code stops a row once a single candidate remains and checks it against the expected value.
* [field33.hpp](field33.hpp) implements the binary field with modulus X^33 + X^6 + X^4 + X + 1 and checks the order of the residue of X.
