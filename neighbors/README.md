# A shared fractional shift

[Paper](neighbors.pdf) · [Main source](neighbors.tex) · [Boundary and transposition argument](boundary.tex) · [Larger differences](powers.tex)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

For ℓ = 2, odd u ≥ 1, odd b ≥ 3 and a − b a power of two at least 2, the ratio (a + T^u)/(b + T^u) has a shift-stable component. This gives failure of APN for all sufficiently large odd dimensions with unit denominator. The first page states the explicit bound.

The case a − b = 2 uses a transposition and rules out blocks of size two by analyzing the ramification of a rational map. Larger differences give a doubly transitive local action. Both arguments must account for the two orderings of each secant.

This is a research draft. The build checks below do not verify the mathematical proof.

```sh
sha256sum -c SHA256SUMS
pdflatex -halt-on-error neighbors.tex
pdflatex -halt-on-error neighbors.tex
```
