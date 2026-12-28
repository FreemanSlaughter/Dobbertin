# Small fields and stable components

[Paper](secants.pdf) · [Main source](secants.tex) · [Criterion](criterion.tex) · [Search interval](linear.tex) · [Finite ranges](boxes.tex)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

For the fractional Frobenius formulas of [the preceding paper](../templates/), Theorem 1 bounds the product of distinct odd primes that can support suitable collisions without forcing a stable component. The proof uses the regular directed graphs on the generic fiber of the secant map. Theorem 2 gives a finite alternative for every formula failing the number field test. Put

    L = s + ℓ log₂ H
    T = ceil(96L + 336ℓ)

Here s bounds the degrees and H bounds the sums of absolute coefficients of P and Q. Either every admissible dimension at least T is bad, or there is a nonstandard APN power in some prime dimension in (T, 4T]. In the latter case the product of all bad admissible odd primes is at most 2^(6L + 5ℓ − 2). A nonunit denominator counts as bad.

## Exhaustive coefficient ranges

Reduce P and Q modulo T^ℓ − 2 and require odd constants and distinct evaluations. Apply both coefficient restrictions to each polynomial. Representatives are taken up to simultaneous negation and interchange. They can still represent equal ratios. All nonstandard representatives in the table have a shift-stable geometric component. The last column is a sufficient lower bound for failure in dimensions coprime to ℓ.

| ℓ | Max absolute coefficient | Max sum of absolute coefficients | Standard | Certified nonstandard | Dimension |
|---|---:|---:|---:|---:|---:|
| 2 | 9 | 18 | 203 | 8,822 | 131 |
| 3 | 2 | 6 | 45 | 580 | 173 |
| 4 | 1 | 4 | 57 | 672 | 222 |
| 5 | 1 | 3 | 57 | 1,032 | 270 |

## Reproduce

Run in this directory with Python 3.9 or newer and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
pdflatex -halt-on-error secants.tex
pdflatex -halt-on-error secants.tex
```

The verifier uses [standard.py](../templates/standard.py) and the Python standard library. It checks 49,848 field witnesses and 11,106 certificates, generating every representative independently to test coverage. Sample degrees are odd prime powers through 43. No random searches are required.

* Each line of `moduli.txt` gives the degree and the binary coefficient vector of the lower terms of a monic irreducible polynomial.
* Each line of `witnesses.csv` gives the dimension, exponent and two derivative inputs. Field elements are encoded in the polynomial basis as integers.
* Each line of `cases.csv` gives ℓ, the ℓ coefficients of each of P and Q in increasing order, a degree bound and an ℓ by ℓ unimodular matrix in row order.

The verifier checks the arithmetic part of Theorem 3. The geometric and group arguments in Theorems 1 and 2 require mathematical review.
