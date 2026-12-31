# Short projections of four positions

[Paper](short.pdf) · [LaTeX](short.tex) · [Verifier](verify.py) · [Generator](generate.cpp)

Theorem 1 classifies weight-four APN powers in **every degree at least
6,400,000**, including even degrees. The Kasami support `{0,3,4,5}`
and its translates work when 3 does not divide the degree. There is
no weight-four APN support when 3 divides it.

Theorem 2 gives individual bounds for two carries over a subfield of
odd prime index at most 97. The proof uses the [projection
method](../quartic-projection/projection.pdf), the [fourth-moment
estimate](../quartic-dyadic/dyadic.pdf), [conjugate
arrays](../quartic-weighted-lifts/weighted.pdf), [prime-index
lifts](../quartic-all-large/large.pdf), [quadratic
lifts](../weight-four-reduction/reduction.pdf) and the upstream
weight-three theorem.

The two short-relation costs depend on the sign of the slope.
The proof checks 288 choices of signed slope, with ten additional
comparisons needed at index 19. For the larger indices it checks
1,969 grid minima. A dyadic cover gives a projection with multiplier
at most 98. These estimates leave smaller degrees beyond the stated
theorem.

## Verify the certificates

Run from this directory with standard-library Python 3.10 or later,
assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The Python checker independently reconstructs all 1,929,089 boxes by
intersecting six sets of possible multipliers. It checks the 15 levels in
[cover.csv](cover.csv) and frequencies of the first successful multiplier
in [multipliers.csv](multipliers.csv). The 1,668,448 accepted boxes,
together with the rejected boxes outside the normalized region, suffice.
The checker also recomputes all scalar comparisons in the paper with
integer powers and rational bounds.

## Regenerate the interval counts

The independent C++20 generator computes the total span directly from
three center intervals and the origin.

```sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra generate.cpp -o build/generate
build/generate >build/cover.csv 2>build/multipliers.csv
cmp cover.csv build/cover.csv
cmp multipliers.csv build/multipliers.csv
```

## Rebuild the paper

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build short.tex
done
cmp short.pdf build/short.pdf
```

The byte comparison assumes the same TeX and font versions.
