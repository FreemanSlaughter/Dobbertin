# An independent check of APN powers in degree 31

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim31.pdf) · [Source](dim31.tex) · [Scalar verifier](verify.cpp) · [Short audit](audit.py)

This calculation independently checks the previously reported degree-31 classification. It supplies the subfield input for degree 62. All 34,636,834 exponent classes under rotation and inversion are tested. The 32 surviving classes give 63 rotation classes and 1,953 exponents. Sufficiency uses the classical APN theorems.

## Reproduction

On Linux x86-64 with a C++20 compiler, AVX-512F/BW, GFNI, PCLMUL, and Python 3.10 or later with assertions enabled, run the following commands in this directory.

~~~sh
sha256sum -c SHA256SUMS
bash run.sh
~~~

The full run uses one CPU thread. Allow roughly 15 to 25 CPU minutes, 1 GiB of memory and 500 MiB of temporary disk space. It creates both binary streams in a temporary directory and checks their [recorded digests](binary.sha256). The binary streams are regenerated locally. To rebuild the paper, run `pdflatex -halt-on-error dim31.tex` twice.

For a short check run `python3 -B audit.py`. This verifies the group orders, enumerates the standard classes, and compares against the retained unresolved rows. Full verification of every binary exclusion requires the complete replay.

## Stages

1. [coordinates.cpp](coordinates.cpp) uses the polynomial field of modulus $X^{31}+X^3+1$ and writes 34,636,833 words of 32 bits each. The program [fast.cpp](fast.cpp) uses the coordinates to look for pairs of conjugate derivative values. It emits one 64-bit little-endian record for each normalized exponent, including zero markers when it has no collision.
2. [verify.cpp](verify.cpp) independently reconstructs the field and group parameters. It validates all coordinates by field powering, then verifies the derivative equality and disjointness for every nonzero record. This scalar program has no dependence on the search or its header. Its output [unresolved.txt](unresolved.txt) gives the row index and exponent at every zero record.
3. [audit.py](audit.py) checks that the 32 rows left by the binary checker are precisely the standard classes. During full replay its sample check also evaluates the original derivative powers at selected binary records.
