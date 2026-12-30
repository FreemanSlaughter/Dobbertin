# APN powers in dimension 78

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim78.pdf) · [Source](dim78.tex) · [Kasami proof](kasami.tex) · [Rows](rows.txt) · [Results](lift78.log)

**Dependency.** This result uses the [exhaustive APN power classification in dimension 39](../dim39/). Given those 51 rotation classes, the calculation leaves exactly **1,794 exponents in 23 Frobenius classes** in dimension 78, all Gold or Kasami. The positive direction uses the classical APN theorems. The programs here independently check the other two maximal proper subfields, of degrees 6 and 26.

| Stage | Entries |
| --- | ---: |
| After the three subfield restrictions and rotation | 1,028,876,986 |
| Excluded by the gcd | 46 |
| Excluded by conjugate-pair probes | 1,028,876,917 |
| Standard lifts remaining | 23 |

## Verification

Replay the separate dimension-39 calculation for that input. For the remaining steps run the following from this directory on Linux x86-64 with PCLMUL, GCC supporting C++20 and OpenMP, and Python 3.10 or later with assertions.

~~~sh
sha256sum -c SHA256SUMS
bash run.sh
~~~

Allow several minutes on one core. The script builds in a temporary directory and compares the regenerated rows and results against the supplied ones. To build the paper run `pdflatex -halt-on-error dim78.tex` twice.

For a short check run `python3 -B small.py` and `python3 -B audit.py`. These classify the other two smaller fields, verify the rows and survivors, test the Kasami matrix rule on every output in degrees 3, 5, 7 and 9, and check sample probes by powering in the full quadratic extension. They omit the large exclusions.

## Files

* [small.py](small.py) exhausts degrees 6 and 13 and lifts from degree 13 to 26 using direct derivative images, checking three residual witnesses from [Report II](../report-II/all/witnesses.dat).
* [rows.py](rows.py) combines the three smaller fields. The columns are family code (1 for Gold, 2 for Kasami), index, exponent modulo 2^39 − 1, two allowed residues modulo 24579 up to sign and the expected survivor modulo 2^39 + 1.
* [lift78.cpp](lift78.cpp) tests all admissible lifts with trace and matrix tests for subfield image membership. Each row records its size, largest probe index yielding an exclusion, number of survivors and the expected survivor, which the checker requires to match. For a pilot, the optional arguments `100000 13` select the first 100,000 indices on each of the two progressions on row 13. Only a run without arguments checks full coverage.
* [field39.hpp](field39.hpp) implements arithmetic modulo X^39 + X^4 + 1 and verifies the multiplicative order of X.
