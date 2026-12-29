# Distinct residues in weight four

The [paper](distinct.pdf) strengthens both theorems in
[Rational templates in weight four](../quartic-fixed/fixed.pdf).
Take positions `uᵢ/e` modulo `n` with
`0 = u₀ < u₁ < u₂ < u₃`, `gcd(e,u₁,u₂,u₃) = 1`,
`gcd(n,e) = 1`, and `n > 14e + 6u₃`.

When all four numerators are distinct modulo `e`, an APN template
must have `e ≤ 2^108`. If every ratio of positive numerators has
a reduced numerator or denominator greater than `1328²`, then
`e ≤ 1328³` is necessary.

In particular a larger denominator requires an integral difference
between two of the original rational positions. The paper handles
the small nonintegral differences by analyzing the real group algebra
of a cyclic subgroup, resolving the Jacobian when one step has order
two, and treating the cases of coincident labels in a path sum.
Classification within the bounds and for integral differences
is open in this paper.

## Verification

Use Python 3.10 or later in this directory, with the standard
library and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier checks the arithmetic bounds and 900 Betti coefficient
lists. It performs 6,192 nontrivial exact character tests on 2,486
examples and computes 78,960 normalized exit matrices by binary
elimination, including 219 matrices of deficient rank. It then
constructs 336 points over the field of order `2^17` defined by
`X^17 + X^3 + 1`, evaluates the incidence equations and computes
the Jacobian ranks both before and after discarding the nontight
entries. The examples exhibit 16 deficient blocks and check full
row rank after the additional columns are included.

These deterministic local tests use small circles. The general
proof in [distinct.tex](distinct.tex) is independent of the
examples. It uses the companion paper for the cycle construction
and point estimate, and the
[progression theorem](../quartic-progressions/progressions.tex)
for four numerators in arithmetic progression.

## Document build

With TeX Live and pdfLaTeX, run the following in this directory.
Byte-for-byte comparison assumes matching fonts and TeX versions.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build distinct.tex
done
cmp build/distinct.pdf distinct.pdf
```
