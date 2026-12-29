# Quadratic lifts in dimension 62

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim62.pdf) · [Source](dim62.tex) · [Search](lift62.cpp) · [Rows](lift62.log) · [Short audit](audit.py)

Using the previously reported classification in dimension 31, this checks all lifts to 62. The resulting 29 rotation classes consist of 15 Gold classes and 14 additional Kasami classes, together giving 1,798 exponents.

## Dependencies

* The restriction to degree 31 uses the earlier classification reported in Section 1 of *APN power functions and Moore exponent sets*. Page 35 of *Two families of APN exponents and one Moore code* attributes the computation to Edel and calls it unpublished. The present degree-62 search takes this base list as an input.
* [Report II](../report-II/) classifies Gold lifts, excludes inverse Gold lifts by the isolated-ones obstruction and the inverse-cube theorem, and excludes lifts of the inverse function in this degree.
* Sufficiency follows from the classical Gold and Kasami theorems.

## Verification

On Linux x86-64 with PCLMUL, GCC supporting C++20, and Python 3.10 or later with assertions enabled, run `bash run.sh` in this directory. It builds the checker, reruns every exclusion, compares the regenerated log byte for byte, and checks the surviving rows with Python. Allow roughly 2 GiB of memory and ten to twenty minutes on one CPU core. For a partial replay, compile `g++ -std=c++20 -O3 -march=native lift62.cpp -o lift62` and invoke `./lift62 first last` with inclusive row numbers in 1 through 32.

The short check `python3 -B audit.py` verifies the subfield class counts, the association of positive exponents to row residues, field orders, direct evaluations of the conjugate-pair identity, and the recorded survivors. Replay the C++ search to check the exclusions. To rebuild the paper run `pdflatex -halt-on-error dim62.tex` twice.

## Log format

Each line gives the normalized degree-31 exponent, the exclusive bound on subfield input words, the count of fixed bits removed when indexing the table, the number of lifts checked, the number of conjugate-pair tests, the largest number of tests on any lift, and the number of lifts remaining. Any final integers are surviving residues of the degree-62 exponent modulo 2^31 + 1.

The search adapts [the dimension-58 method](../report-II/degree58/) to a sampled image and a recurrence on the odd trace indices. Every exclusion uses a genuine subfield derivative value and a disjoint pair outside the subfield.
