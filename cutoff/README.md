# A sharp cutoff for standard powers

[Paper](cutoff.pdf) · [LaTeX](cutoff.tex) · [Threshold calculator](cutoff.py) · [Prime interval verifier](verify.py)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

For a normalized formula P/Q with T^ℓ = 2, let s be the larger degree, H the larger coefficient 1-norm, and L = s + ℓ log₂ H. Suppose H ≥ 2. For all n > 4(L+ℓ) coprime to ℓ with a unit denominator, the [number field test](../templates/) recognizes standard exponents exactly. A family of Kasami coincidences shows the leading constant 4 is optimal. The proof gives a sharper bound using the reduced coefficients and treats multiples of five by reducing modulo the five-term geometric sum.

If the number field test fails and the formula has no shift-stable component, a nonstandard APN specialization exists at some prime in (4t,8t] for every integer t ≥ ⌈L+ℓ⌉. This uses the [prime product bound](../periods/) from the paper on periods of secant components. The [earlier estimate](../secants/) gives (4t,9t]. These are conditional searches and do not establish existence of a nonstandard APN power.

## Reproduce

Run the following from this directory with Python 3.9 or newer.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
python3 cutoff.py 2 '[13,1]' '[1]'
python3 cutoff.py 1 '[2585]' '[5]' --pair '[[517],[1]]'
pdflatex -halt-on-error cutoff.tex
pdflatex -halt-on-error cutoff.tex
```

The prime verifier checks the two periodic weights, the exact logarithmic inequalities and all 131,070 smaller intervals in each of the two cases. It uses integer arithmetic only. The proof outside these finite checks requires separate mathematical review.

The calculator accepts integer coefficient lists ordered by increasing power, with odd constant terms. An optional alternate pair must give the same ratio. The inclusive bound is the first integer above the threshold in Theorem 1. Apply it only to dimensions coprime to ℓ and with unit original denominator. For Gold and Kasami also require that the displayed index be coprime to n, and for the inverse require odd n. The conditional search interval uses the original polynomials.
