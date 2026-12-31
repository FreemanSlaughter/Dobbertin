# A smaller cutoff for weight four

[Paper](projection.pdf) · [LaTeX](projection.tex) · [Exact checks](verify.py)

For every degree n ≥ 33,000,000 a weight-four APN power exists exactly when 3 does not divide n. In that case its support is a translate of {0, 3, 4, 5}. The classification of all degrees from 14 remains open.

This sharpens the [uniform theorem](../quartic-all-large/). Theorem 2 gives smaller, index-dependent bounds for both kinds of lifts of a weight-two restriction. Its proof combines three steps.

1. Remove the part of the multiplier gcd coprime to the prime index by passing to another subfield. This sharpens the [short-relation estimate](../quartic-approximation/).
2. For small indices, choose a companion lattice vector avoiding a single prime. From index 23 on, choose a multiplier in a prescribed class to place both pairs in a short interval. The [compression theorem](../quartic-classification/) applies in the degree obtained after dividing out the multiplier gcd.
3. Ascend by the prime factors in increasing order. The largest necessary bound from the table in Section 6 is 32,258,000. The stated cutoff is rounded up.

## Reproduction

Run with Python 3.10 or later, standard library only and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier tests the exact lattice and volume bounds, all 1,643 ratios, 795,924 choices of multiplier window, 360,000 signed subfield examples and all 320 prime steps in the 129 factorizations. The proof uses results with separate certificates. Run the earlier [companion audit](../quartic-all-large/audit.py) with `--verify` to reproduce those checks.

To reproduce the PDF with the same TeX installation and fonts, run

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build projection.tex
done
cmp build/projection.pdf projection.pdf
```
