# A diagonal specialization of the signed secant action

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research note](packet.pdf) · [LaTeX source](packet.tex) · [Finite checks](check.py)

For fractional Frobenius order ℓ, let θ = 2^(1/ℓ) and v = vθ(P/Q − 1), with vθ(θ) = 1. Theorem 1 constructs a member of the shift coset that acts on a subset of 2^v ordered sheets as the cyclic shift on binary words of length v. Partner reversal is word complementation. This is a bound on a generic fiber over an algebraic closure.

* In a thin coset the projected shift must have an orbital cycle of length p for every odd prime divisor p of v. For v even there is a fixed base orbital, which constrains the flip kernel even without primitivity.
* For doubly transitive projected monodromy with at least four letters, v ≥ 3 forces a shift-stable component. The proof uses the conference matrix theorem from [the upstream repository](https://github.com/FreemanSlaughter/Dobbertin).
* For v = 2 and ℓ ≥ 3 the note proves further digit, norm and determinant tests by a second specialization. It extends the first-bit tangent idea from [the first submission](https://github.com/sneurlax/Dobbertin/blob/3390aef3adbfd50e6a8f813028391e6bacbcc0ed/inquiries/babb-orthogonal/cfsg-cosets/tangent.tex). The first-bit theorem is not assumed in any of the new proofs.

The [valuation-two continuation](valuation-two/) completes the doubly transitive case for v = 2 in orders ℓ ≥ 3, for nonstandard formulas with at least four unordered secants.

The proof for v ≥ 3 is independent of the second specialization. The latter uses a generic tangent center and ramification of a four-point local fiber. The note is a research draft. The results neither force double transitivity nor classify every v = 2 case. They do not give a new unrestricted APN dimension.

## Applying the tests

Start with P and Q of odd constant term and distinct values at θ. Compute v by reducing P − Q in the power basis of θ. Each nonzero coefficient at θ^j contributes j + ℓ times its 2-adic valuation. Take the minimum.

Use Corollary 2 when the projected group is known only through its orbitals or flip kernel. With double transitivity on at least four letters, use Corollary 3 at v ≥ 3. At v = 2 and ℓ ≥ 3, test the odd coefficients in Theorem 4 first, then the integer norm and minor conditions of Theorem 5 and Corollary 6. Failure of a necessary condition for thinness forces a shift-stable component, which rules out APN for that fixed formula in all sufficiently large admissible dimensions by the upstream fixed-formula theorem. Passing these tests leaves the formula undecided.

## Reproducing the checks

Run the checks with standard Python 3.10 or later. Use two passes of pdfLaTeX for cross-references.

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py
pdflatex -halt-on-error packet.tex
pdflatex -halt-on-error packet.tex
~~~

The checks cover binary shifts through length 14, examples for all 1,922 masks of orders 3 through 11 meeting the odd-digit test, and both residue-field calculations over the field of order 256. These spot checks do not certify the general algebraic geometry. Check the original manifest before rebuilding the PDF as timestamps may change.
