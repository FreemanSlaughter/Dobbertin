# Two shifts in an APN ratio

[Research draft](twostep.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

Let ℓ ≥ 3, let u be positive and coprime to ℓ, and write S = 2^(u/ℓ), m = 2^u. For every positive odd v satisfying v^⌊(ℓ−1)/2⌋ > m, the formula

    (v − S²)/(v − S)

and its reciprocal have shift-stable regular collision components. The resulting bound on APN specializations is in Section 1. It depends on the formula.

In order four the result includes every odd v > m. In particular it gives an alternative proof for v = (mT−1)/(T−1) with T = 2^b and b a positive divisor of u.

This gives a separate proof for a subfamily also covered by the [cycle argument](../cycle/) in orders at least five and by the [quartic classification](../quartic/) in order four.

The two specializations in Section 3 use the same labels on generic sheets, following the [cyclic grids](../grids/) method. The second specialization reduces the question to a single rational function on a ratio of adjacent entries. In even order the proof also separates two cyclic lifts above distinct roots. The final step uses the [ordered secant criterion](../periods/) and the [fixed-formula estimate](../templates/).

## Checks

The proof does not rely on computation. The optional script requires Python 3.10 or later with assertions enabled. It checks the weight inequalities, elimination identities and numerical ramification conditions in 3,606 examples of orders 3 through 16. It constructs trial weights by rounding and verifies them with integers. It does not test the monodromy arguments.

```sh
sha256sum -c SHA256SUMS
python3 -B check.py | cmp - checks.txt
pdflatex -halt-on-error twostep.tex
pdflatex -halt-on-error twostep.tex
```
