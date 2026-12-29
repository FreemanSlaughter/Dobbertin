# Kasami lifts on quadratic extensions

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](kasami.pdf) · [Source](kasami.tex) · [Matrix test](membership.tex) · [Geometric group](short.tex) · [Fractions](fractions.tex)

Let $q=2^m$, $2\le\ell<m$, $\gcd(\ell,m)=1$, $s=2^\ell$ and $e=s^2-s+1$. Suppose $d\equiv e\pmod{q-1}$ and $jd\equiv\pm i\pmod{q+1}$ for coprime positive $i,j$. If

$$6(s+1)(s+2)\max(i,ej)\le\sqrt q,$$

then APN on the quadratic extension forces $j=1$ and $i=e$ or $s^2+s+1$. Both correspond to Kasami powers up to rotation, with sufficiency iff the corresponding index is odd. For each fixed index the excluded fractions cover a positive proportion of lifts in the dimension sequences specified in Section 3. The bound leaves the general classification open.

For odd $m$ and the inverse restriction $d\equiv e^{-1}\pmod{q-1}$, all lifts with $6(s+1)(s+2)\max(j,ei)\le\sqrt q$ are excluded.

The matrix criterion for membership in the subfield derivative image has no size bound on the residue. Its proof uses the classical Kasami APN theorem on the quadratic extension.

The argument is theoretical. Two optional Python 3 checks test the identities on small examples.

* `python3 -B test_membership.py` compares the criterion with direct derivative images in degrees 2 to 10 for all coprime indices, including inverse powers in odd degrees.
* `python3 -B test_poles.py` checks the pole multiplicities of 2,581 nonstandard fractions for $s=4,8,16$ by binary polynomial arithmetic.

Run `pdflatex -halt-on-error kasami.tex` twice to regenerate the paper.
