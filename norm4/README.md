# Quartic norm powers divided by a Frobenius power

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Direct proof](direct.pdf) · [Direct source](direct.tex) · [Proof with the general trace lemma](norm4.pdf) · [Main source](norm4.tex) · [Trace lemma](rotation.tex) · [376 collisions](small.txt)

Let $s=2^a$ and let $N$ be the norm from the field of order $s^4$ to the field of order $s$. The draft proves that **no** map $N(x)^A/x^{2^b}$ on nonzero elements, extended by zero, is APN. Together with the [quintic case](../norm5/) and [Report II](../report-II/source/norm.tex), this classifies powers of relative norms divided by Frobenius powers for every relative degree at least four.

The [direct proof](direct.pdf) avoids finite computations. It restricts the base dimension to its largest power-of-two divisor and compares the even and odd positions of two binary words. A specialization over the field of 16 elements then gives the point-count contradiction.

The [first proof](norm4.pdf) uses a separate fact about absolute trace. For $a\ge6$, if two monomials of nonzero exponent modulo $2^a-1$ have equal traces on the trace-one set, their exponents differ by rotation or both traces vanish identically. The proof converts cancellation in a polynomial product to a graph with diameter at most two. This leaves only a family indexed by a rotation. Three simultaneous trace conditions and the symmetry under inversion give incompatible point counts for that family.

## Verification

Use Python 3.10 or later with assertions enabled. Run these commands in this directory.

~~~sh
set -eo pipefail
sha256sum -c SHA256SUMS
(cd ../projections && sha256sum -c --quiet SHA256SUMS)
python3 -B small.py | cmp - small.txt
python3 -B cycle.py | cmp - cycle.log
~~~

The first Python script regenerates every collision needed for the norm theorem in the small cases. It imports binary polynomial operations from [fields.py](../projections/fields.py). Each line after the header gives $a,A$, the subfield dimension, the irreducible modulus and two inputs to the derivative at one. Bit zero gives the constant coefficient.

The second script compares reduced trace polynomials in dimensions 6 through 39 for the finite part of the trace lemma. Each line of [cycle.log](cycle.log) gives the dimension, the number of candidate orbits with nonzero trace, and the number of distinct products with the absolute trace polynomial. The paper proves why all other orbits can be omitted.

To build the papers, run `pdflatex -halt-on-error norm4.tex` and `pdflatex -halt-on-error direct.tex` twice each.
