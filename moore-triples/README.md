# Moore triples in prime dimension

[Research draft](triples.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

Theorem 1 classifies binary three-element Moore exponent sets in every odd prime dimension. Appendix B treats each fixed cardinality in sufficiently large prime dimension. The proof does not assume dilation invariance. It also bounds higher moments. The weight-three APN image condition remains a separate problem.

## Recheck the finite part

Run in this directory with Python 3.10 or later and a C++ compiler. The pipeline takes about a minute on the development machine.

```sh
sha256sum -c SHA256SUMS
python3 coverage.py > /tmp/moore-limits
g++ -std=c++17 -O3 list.cpp -o /tmp/moore-list
/tmp/moore-list < /tmp/moore-limits > /tmp/moore-jobs
python3 verify.py /tmp/moore-jobs certificates.csv
```

The expected output is `All 71113 independent triples verified. Largest prime 709`. The first program uses integer arithmetic for the Betti bound. The second lists every increasing cyclic gap triple outside that bound. The last checks exact ordered coverage, each polynomial modulus and each independent pair directly. Do not enable Python optimization.

Each headerless row gives n, modulus tail, b, c, x and y. Only y is hexadecimal. Bit i is the coefficient of T to the power i. The optional generator uses binary elimination and needs x86-64 with PCLMUL and C++20.

```sh
g++ -std=c++20 -O3 -march=native find.cpp -o /tmp/moore-find
/tmp/moore-find < /tmp/moore-jobs > /tmp/moore-fresh.csv
cmp /tmp/moore-fresh.csv certificates.csv
```

To rebuild the PDF, run `pdflatex triples.tex` three times. The included sections are `monodromy.tex` and `many.tex`. The external group classification and cohomological estimates are cited in the paper. The computational checks concern the finite part of the argument.
