# Rational templates in weight four

The [paper](fixed.pdf) addresses the fixed rational templates left by
the [prime-degree reduction](../quartic-two-slopes/two.tex).
Use a common denominator `e > 0` and integer numerators
`0 = u₀ < u₁ < u₂ < u₃` with `gcd(e,u₁,u₂,u₃) = 1`.
In degree `n` the four positions are the residues of `uᵢ/e` modulo `n`.
Both theorems assume `gcd(n,e) = 1` and `n > 14e + 6u₃`.
They include composite degrees.

**Theorem 7.** If `e > 2^108` and the power is APN, at least one
difference `(uⱼ − uᵢ)/e` has reduced denominator at most 64.

**Theorem 1.** The same conclusion holds for `e > 1,328³` provided
that for every pair of positive numerators, at least one term of
their reduced ratio exceeds `1,328²`.

The proofs use the [incidence count](../quartic-three-slopes/three.tex),
the [four-slope transfer](../quartic-lines/lines.tex) and the
[progression exclusion](../quartic-progressions/progressions.tex).
A cycle of separated sites connects the geometric components.
The second argument handles ties between shortest paths, including
the case where exactly two terms in a Jacobian minor cancel.
The classification for smaller denominators and the remaining
small-denominator differences stays open here.

## Reproduction

Run in this directory with Python 3.10 or later, standard library
only, with assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The script counts all 147 formal differences, compares the Betti
bound with the original coefficient formula on 900 degree lists,
checks 2,080 local exit graphs, verifies the numerical inequalities
and tests 6,084 terminal minors. It builds points on the monomial
families over the field of order `2^17` defined by `X^17 + X^3 + 1`.
It tests the original transformed Jacobian and its restriction to
tight occurrences on 64 examples from the first argument. For 167
further examples it computes minimum costs and sums contributions
along paths in forward order, checking both Jacobians again.
The supplementary generic points exhibit eight instances where
the first block loses rank and the full matrix has full row rank.

The examples use smaller circles to check local parts of the proof.
No classification by enumeration or external witness files enter
either theorem. The arguments for arbitrary parameters are in
[fixed.tex](fixed.tex) and [stronger.tex](stronger.tex).

## Document build

Use TeX Live with pdfLaTeX. The PDF comparison assumes the same
TeX installation and font versions.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build fixed.tex
done
cmp build/fixed.pdf fixed.pdf
```
