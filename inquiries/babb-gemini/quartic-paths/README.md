# Minimal generators and shortest paths

The [paper](paths.pdf) bounds the denominator of a weight-four
power with Sidon numerator residues. Take
`0 = u₀ < u₁ < u₂ < u₃` with `gcd(e,u₁,u₂,u₃) = 1`.
In a dimension `n > 14e + 6u₃` with `gcd(n,e) = 1`,
use the positions `uᵢ/e` modulo `n`.
If the twelve ordered differences of distinct numerators are
pairwise distinct modulo `e` and the power is APN, then
**`e ≤ 352`**. This holds in prime and composite dimensions.
The bound leaves open which smaller denominators can occur.

The first theorem treats costs that minimally generate their
additive monoid. Sections 6–8 in [redundant.tex](redundant.tex)
handle a cost that is a sum of smaller ones. The final
corollary uses the exposed-entry criterion from
[Weight four at infinity](../quartic-infinity/infinity.pdf).
The proof handles ties between shortest paths by differentiating
the path sum on a torus. A chain in a three-dimensional lattice
bounds the number of unusable directions.

## Verification

Use Python 3.10 or later with the standard library and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier checks 900 Betti coefficient lists, 5,984 exact
chain probabilities and 460,303 grid cases. For 60 sample supports
it checks 15,607 directions, among them 14,123 with ties and
974 that use a different terminal row. It records 67 additional
directions with a return to an early source coordinate.
For 112 samples over the field of order `2^17` it compares the
path sum to an independently evaluated determinant of the
ungrouped derivative equations. In 76 of these samples it also
tests the source specialization. The samples test the formulas
used in the proof.

## Document build

Use TeX Live with pdfLaTeX. Byte-for-byte comparison assumes
matching fonts and TeX versions.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build paths.tex
done
cmp build/paths.pdf paths.pdf
```
