# A counterexample to affine invariance for four positions

[The proof](proof.pdf) gives two affinely equivalent supports in dimension 17 with largest nonzero kernel dimensions 6 and 5. This refutes Conjecture 6 of the supplied single-run manuscript and Conjecture 5 of the findings manuscript in their stated generality. The three-position question and Dobbertin’s conjecture remain open.

## Reproduce the counterexample

From this directory use Python 3.10 or later, without optimization, and a C++20 compiler.

    python3 witness.py
    c++ -O3 -std=c++20 verify.cpp -o /tmp/verify-four
    /tmp/verify-four > /tmp/four-counts.csv
    cmp expected.csv /tmp/four-counts.csv

The witness checker uses binary polynomial arithmetic to find the six independent roots and test the small-support bound. The C++ program computes the complete normalized histograms independently from powers of the field generator. Its two scans take several seconds. A zero in the dimension-six row for the second support is essential to the counterexample.

## Optional census of every four-position class in dimension 17

    python3 classes.py
    c++ -O3 -std=c++20 -fopenmp all.cpp -o /tmp/check-all
    python3 classes.py list | OMP_NUM_THREADS=3 /tmp/check-all > /tmp/census.txt
    cmp all.txt /tmp/census.txt

The first command checks classes and counts in the supplied table. Regenerating the table performs 84 scans and uses the same counting routine as the two-support computation. Each row of all.txt lists a, b, c for the support {0, a, b, c}, followed by 18 exact-support histogram bins for dimensions 0 through 17 after normalization.

To rebuild the paper use TeX Live and run pdflatex -halt-on-error proof.tex twice.

## Independent factor test

Section 5 gives an independent exclusion using degree-64 subspace polynomials. Run the following to check that the maximum number of nonzero roots is 31.

    c++ -O3 -std=c++20 factor.cpp -o /tmp/check-factor
    /tmp/check-factor

The last paragraph gives a separate example in dimension 31 showing why the collinearity pattern observed in dimensions 11 through 19 cannot be extrapolated.
