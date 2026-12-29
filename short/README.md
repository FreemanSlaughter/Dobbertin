# Cubic ratios at a short return

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](short.pdf) · [Source](short.tex) · [Coverage check](check.py)

Theorem 1 treats irrational cubic ratios with odd constants. In the notation of [Local intersections](../paths/), suppose the loop has weight m strictly less than eh, x and y are nonzero, and the nonzero members of x, y, r, w have at least two different signed odd parts. Then there is a shift-stable component. The two final comparisons may both fail, and the link coefficients may vanish.

The proof works inside one finite completed cover. It bounds the number of critical points sharing a ramification invariant on each branch. The bound allows a comparison even when both branches have multiple critical points over the same value.

The criterion covers 603 of the 2,819 classes left by the previous local tests, including 340 of the 347 double failures. In the [additional search](../residuals/) it covers 3,451 of 16,686 classes, including 2,632 of the 2,638 double failures. All classes in these two samples have separate finite certificates.

This is a research draft. The program checks which formulas meet the hypotheses. The proof requires separate mathematical review.

## Reproduce

Run from this directory with Python 3.10 or newer. The CSV used by the checker is the final output of the [previous local tests](../paths/).

```sh
sha256sum -c SHA256SUMS
pdflatex -halt-on-error short.tex
pdflatex -halt-on-error short.tex
g++ -std=c++20 -O3 ../paths/census.cpp -o /tmp/cubic-box
/tmp/cubic-box /tmp/cubic-misses.csv
python3 -B ../paths/translates.py /tmp/cubic-misses.csv /tmp/cubic-left.csv
python3 -B ../paths/extra.py /tmp/cubic-left.csv --output /tmp/cubic-residual.csv
python3 -B check.py /tmp/cubic-residual.csv
```
