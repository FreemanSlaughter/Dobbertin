# Valuation two in the signed secant test

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

| Fractional order | Research draft | Source | Checks |
| --- | --- | --- | --- |
| Odd ℓ ≥ 3 | [Odd orders](odd-order.pdf) | [TeX](odd-order.tex) | [Python](check.py) |
| Even ℓ ≥ 4 | [Even orders](even-order.pdf) | [TeX](even-order.tex) | [Python](check_even.py) |

Let θ = 2^(1/ℓ) and δ = P(θ)/Q(θ), with integral coefficients and odd constant terms. Normalize the valuation by vθ(θ) = 1. Suppose vθ(δ − 1) = 2 and the geometric group is doubly transitive on at least four unordered secants.

* For **odd** ℓ ≥ 3, thinness of the signed shift coset forces δ or its reciprocal to equal 1 + θ² or 1 − θ² + θ⁴.
* For **even** ℓ ≥ 4, the signed shift coset cannot be thin.

Consequently every nonstandard ratio satisfying these hypotheses has a shift-stable collision component. The fixed-formula theorem then excludes APN for that ratio in all sufficiently large admissible dimensions.

Together with Corollary 3 of *A diagonal specialization of the signed secant action*, the two notes cover valuations v ≥ 2 under the group hypothesis for every ℓ ≥ 3. The [first-bit argument in PR 1](https://github.com/sneurlax/Dobbertin/blob/3390aef3adbfd50e6a8f813028391e6bacbcc0ed/inquiries/babb-orthogonal/cfsg-cosets/tangent.tex) treats v = 1 separately. These proofs adapt its tangent, determinant and torsion arguments without assuming its conclusion. The cubic case uses the earlier classification in the [upstream project](https://github.com/FreemanSlaughter/Dobbertin).

**Scope.** The geometric group hypothesis remains essential to these proofs. The results do not establish double transitivity or increase the unrestricted finite-dimensional threshold.

## Reading order

1. Read the [diagonal specialization note](../), especially Theorem 4 for odd orders and Theorem 5 and Corollary 6 for even orders.
2. For odd orders take every second row. This permutes the rows and squares some entries, preserving the geometric action. The proof keeps the original shift for the arithmetic argument. The resulting fourth-power recurrence gives a local equation of degree four. Ramification forces all tangent centers to differ only by scalar translations of order dividing three. After quotienting by these translations, the determinant tests apply. A cycle with a multiple of four steps gives the final torsion obstruction.
3. For even orders apply the determinant argument in Lemma 3 of the odd-order note to each parity separately. The remaining mixed terms are detected by cycles in the determinant expansion, except for one possible coefficient. Raising only the odd rows to suitable powers of two makes this coefficient accessible to the tangent map. The last two minors exclude it, including at order four.

## Checks

Use standard Python 3.10 or later and run the checksum verification before rebuilding the PDFs, since timestamps may change.

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py
python3 -B check_even.py
pdflatex -halt-on-error odd-order.tex
pdflatex -halt-on-error odd-order.tex
pdflatex -halt-on-error even-order.tex
pdflatex -halt-on-error even-order.tex
~~~

The odd-order checker reproduces the degree-seven collision, tests the torsion arithmetic through order 301 for odd integers 3 ≤ |m| ≤ 49, and finds violating determinant orders for 4,895 coefficient vectors. These are all vectors of orders 5, 7, 9 with f₀ = ±1, f₁ = −1 and the other entries in {−1, 0, 1} outside the forms retained by Lemma 3. The even-order checker tests all 31 exceptional supports, the quadratic cycle construction through order 30, and 960 instances of the terminal minor calculation. These checks supplement the proofs.
