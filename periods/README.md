# Periods of secant components

[Paper](periods.pdf) · [Main source](periods.tex) · [Cyclic quotient](cyclic.tex) · [Image torus](torus.tex) · [Permutation test](cosets.tex) · [Eventual period](eventual.tex)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

For the [secant map](../secants/) of ordered degree d, all geometric component periods of the one-step shift divide a common integer 2k with k ≤ d/2 − 1 when the collision space is nonempty. A nonempty collection of regular collision witnesses in odd prime degrees forces a stable component once the product of the distinct degrees reaches d/2. An upper bound for d also suffices. The group argument uses Guralnick’s results on transitive groups.

One can pass to the image torus for witnesses with unit denominator. This removes a square factor from the degree. Complementary minors give an intrinsic bound and improve the general product estimate for bad prime degrees in the absence of a stable component to 2^(4L+2ℓ−1). The last section bounds a single integer C such that the eventual APN decision depends only on gcd(n,C) in admissible dimensions, counting nonunit denominators as failures.

This is a research draft. Checking the build does not verify the mathematical arguments.

```sh
sha256sum -c SHA256SUMS
pdflatex -halt-on-error periods.tex
pdflatex -halt-on-error periods.tex
```
