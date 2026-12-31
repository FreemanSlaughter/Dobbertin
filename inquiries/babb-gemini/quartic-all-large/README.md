# Weight four in all sufficiently large degrees

[Paper](large.pdf) · [LaTeX](large.tex) · [Exact checks](verify.py) · [Companion audit](audit.py)

**Theorem.** In every dimension n ≥ 250,000,000,000, including even dimensions, a weight-four binary power is APN if and only if 3 does not divide n and the four bit positions are a cyclic translate of {0, 3, 4, 5}. This is the Kasami exponent 57.

The proof imposes no condition on the prime factors of n. It uses no classification hypothesis on smaller dimensions. Corollary 3 gives a finite remainder for the conjecture in all degrees n ≥ 14. The remaining check is large and has not been run.

## Guide to the proof

1. The [large-prime classification](../quartic-classification/) and the [point count](../quartic-count/) give a short multiplier. A nonunit multiplier projects a possible exception onto a proper subfield. Ascend one prime factor at a time to find the first non-Kasami lift. The [quadratic lift theorem](../weight-four-reduction/) excludes index two.
2. When all four labels stay distinct below, use the [Kasami lift theorem](../quartic-kasami-lifts/). With precisely one carry, the [cubic classification](../../../cubic-classification/) leaves six possible splittings. The [paired-position](../quartic-lift-pairs/), [Kasami splitting](../quartic-split-lifts/) and [Welch splitting](../quartic-welch-split/) results exclude them all.
3. Two carries give either two pairs or a pair and its successor. Apply [short relations](../quartic-approximation/), using the two geometric results on [pairs](../quartic-lift-pairs/) and [single moving labels](../quartic-lift-single/). In the only case left, the moving position has small additive order.
4. Restrict once more, separating the prime-power and coprime cases. The [three-position theorem](../quartic-triple-rise/) and its [small-index companion](../quartic-lift-triples/) treat the resulting supports. Label changes in this step transport geometric components. They require no conjecture on invariance under general multiplication of exponents.

## Reproduction

Run from this directory with Python 3.10 or later and assertions enabled. These commands use only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The independent verifier uses exact integers and fractions for the threshold, power and volume bounds. It checks the six reverse carries, 300 numerical exponent identities, 1,155 two-carry examples, 274,224 coincidences, 8,440 prime-power scalings and 26,618,744 simultaneous changes of labels for 1,668 ordered pairs of primes.

In a full checkout, the following commands first check the pinned [manifests](packages.sha256) of 34 companion packages and their 253 files, then repeat the checks while running every companion verifier.

```sh
python3 audit.py
python3 audit.py --verify
```

To reproduce the PDF with the same TeX installation and fonts, run

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build large.tex
done
cmp build/large.pdf large.pdf
```
