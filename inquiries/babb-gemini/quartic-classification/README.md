# Classification of weight-four APN powers in large prime degrees

[Paper](classification.pdf) · [Source](classification.tex) · [Exact checks](verify.py) · [Companion audit](audit.py)

For the following odd parts of the dimension, the unique APN orbit of weight four is the Kasami exponent 57.

* Every prime at least 7687.
* Every composite with least prime factor at least 157.
* The five additional ranges in Theorem 1, reaching least prime factor 131.

The result includes all successive doublings. In arbitrary degrees the finer criterion in Theorem 2 classifies every support admitting a normalized coprime compression with `B(e,s)² < 2ⁿ`. Corollary 5 reduces a possible exception in degree `n ≥ 24649` to a lift over a subfield of degree at least `n/156`, of odd prime index at most 151. The general weight-four classification remains open.

## Logical dependencies

1. Apply the [repeated-residue exclusion](../quartic-three-residue/), [finite four-residue sweep](../quartic-four-residue/) and [unit-step theorem](../quartic-double-step/) only in arbitrarily large auxiliary prime degrees. These results give nontrivial collisions for every reduced denominator above one.
2. For each fixed support, Lemma 3 turns these collisions into a geometric component. The integer case uses the exceptional-exponent theorem of Hernando and McGuire.
3. The [fiber-square count](../quartic-count/) now applies in the target degree. Its volume calculation covers every support in the ranges above. With a nonunit multiplier it gives a compression in a subfield after dividing by the common factor.
4. The [quadratic lift](../weight-four-reduction/) handles doubling and excludes index two in the final reduction.

## Reproduction

Run from this directory with Python 3.10 or newer, standard library only, and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The standalone verifier checks all power and volume inequalities, 372 Betti values, 672 auxiliary-prime examples, and 652,050 signed projections including 130,612 ties. Finite examples check details of the formulas. The arguments for arbitrary parameters are in the paper.

For a full checkout, `packages.sha256` records the digests of the 25 companion manifests. The first command below checks all 194 listed files. The second repeats those checks and runs each companion's Python verifier.

```sh
python3 audit.py
python3 audit.py --verify
```

To rebuild the paper with the same TeX distribution and fonts, run

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build classification.tex
done
cmp build/classification.pdf classification.pdf
```
