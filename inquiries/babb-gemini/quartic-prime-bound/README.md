# Weighted degrees and the prime threshold

[Theorem 1](prime.pdf) classifies weight-four APN monomials when the
odd part `m` of the degree satisfies any of the following.

* `m` is prime and at least 3,989.
* `m` is composite with least prime factor at least 137.
* `m` is at least 40,000 with least prime factor at least 131.

The orbit is the set of translates of the Kasami support
`{0,3,4,5}`. Theorem 2 gives an individual test on a reduced
compression `U/e` in arbitrary degree, using all three gaps.
The component input is from the [large prime classification](../quartic-classification/).
The [quadratic lift](../weight-four-reduction/) handles doubling.

Proposition 3 gives a weighted degree bound on the trace of
a derivative collision scheme. It uses the selected trace of the
[full fiber square](../quartic-count/), the perverse calculation
for [coordinate cuts](../quartic-vertical/) and the
[torus estimate of Wan and Zhang](https://arxiv.org/abs/2501.12623v1).
Cutting every coordinate cancels the boundary terms from lower
dimensional coordinate subspaces of the generic affine system.

## Verification

Run from this directory with Python 3.10 or later, the standard
library and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier checks 400 inequalities by integer root enclosures,
24 changes of chamber coordinates and 72 specializations of the
symmetric function identity. It computes a lower integral sum over
2,048 triangles and 65 unbounded rectangles with directed rational
rounding. Multiplication by `10^15` gives `1988668514818`.
It also checks the two slab volumes independently of this sum.

## Document build

Use TeX Live with pdfLaTeX. The PDF is reproducible with matching
TeX versions and fonts.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build prime.tex
done
cmp build/prime.pdf prime.pdf
~~~
