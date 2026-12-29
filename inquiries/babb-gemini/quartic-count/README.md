# Counting on a derivative fiber square

[Paper](count.pdf) · [LaTeX](count.tex) · [Exact checks](verify.py)

Theorem 1 gives a square-root error using only the derivative equations
and squaring relations, for any support size at least three. The fiber
square can have excess components. Perverse cohomology gives a Betti
bound with the expected dimension, and rotation of the boundary strata
removes their contribution to the selected trace.

For a four-element support, Proposition 5 gives a sufficiently small
compression with denominator coprime to the degree for every prime
degree at least 7687 and every composite degree with least prime
factor at least 157. Five more rows cover larger values of the degree
at smaller least prime factors. The extra stable component required
by Theorem 1 is a separate hypothesis.

## Reproduce

Run from this directory with Python 3.10 or later, assertions enabled.
The checks use only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier reads all seven rows from the source, checks the fourteen
power inequalities by clearing denominators, and integrates the volume
by exact rational arithmetic using 24 simplices. It compares the two
series expressions in 1,440 examples, checks 4,004 monomial determinants
and tests all invariant index sets for 46 coprime rotations. The latter
finite tests supplement the general proofs in the paper.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for i in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build count.tex
done
cmp build/count.pdf count.pdf
```

The last comparison assumes the same TeX distribution and fonts.
