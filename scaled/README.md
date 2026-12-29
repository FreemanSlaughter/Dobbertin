# Scaled Kasami differences

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](scaled.pdf) · [LaTeX](scaled.tex) · [Derivative checks](check.py) · [Counts](counts.txt)

Take ℓ ≥ 4, S = 2^(u/ℓ) for a positive u coprime to ℓ, and let c be a rational with odd numerator and denominator. For the fixed ratio 1 + c(S² − S), or its inverse, the only exceptions to shift stability are Kasami at c = 1 and Niho at (ℓ,u,c) = (4,1,−1). The APN exclusion outside these exceptions uses the formula-dependent bound in Section 1.

The proof extends the [cubic first variation](../cubic/coincide.tex). A backward derivative calculation separates the two surfaces, including when the first degrees of the two series agree. This theorem is used in both the [order-four reduction](../orderfour/) and the [order-five classification](../fifth/).

## Checks

Run in this directory with Python 3.10 or later and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py | cmp - counts.txt
pdflatex -halt-on-error scaled.tex
pdflatex -halt-on-error scaled.tex
~~~

The script tests the derivative assertions of Section 3 over the field with 8,192 elements on 3,233 choices of order, shift and coefficient. It uses orders 4 through 13, u from 1 through 8, and reduced odd fractions p/q other than one with |p| ≤ 15 and 1 ≤ q ≤ 9. Columns give order, number of cases and number with the exceptional derivative equality. The latter occurs in order four at c = −1. The equality obstructs the proof only when the two initial degrees are also equal. The sample is a diagnostic. The proof works over the function field.
