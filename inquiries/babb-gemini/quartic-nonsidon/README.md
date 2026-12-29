# Local characters in weight four

The [paper](windows.pdf) proves two results for normalized rational supports `{0,u₁/e,u₂/e,u₃/e}` with `0 < u₁ < u₂ < u₃` and `gcd(e,u₁,u₂,u₃) = 1`.

* If the numerators occupy exactly two classes modulo a divisor of `e` at least 9, the power fails APN when `gcd(n,e) = 1` and `n > 14e + 6u₃`. This uses the [two-slope construction](../quartic-two-slopes/) and the [twisted count](../quartic-prime/).
* For four distinct residues and `e > 72`, outside the two-class and arithmetic-progression cases, the [defining characters](windows.tex) are independent. Each coordinate is nonconstant, coordinates at a difference of two distinct residues have no monomial relation, and no extra three-site character is identically one. This strengthens [Distinct residues](../quartic-distinct/) and permits repetitions among ordered differences.

## Reproduction

Use Python 3.10 or later with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier checks 518,665 three-row determinants, 4,006,980 selections of supports, 9,544 character matrices and 28,886 extra character tests. It expands 108 Betti series and computes 1,200 integer determinants and 2,352 full transformed Jacobians, including both triple orientations and equal and unequal pairs.

To reproduce the PDF with the same TeX distribution and fonts, use three passes.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build windows.tex
done
cmp windows.pdf build/windows.pdf
~~~
