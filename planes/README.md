# Conormals at two quartic divisors

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](planes.pdf) · [Source](planes.tex) · [Finite checks](check.py) · [Counts](counts.txt)

This paper treats the two exceptional planes of the [order-four comparison](../orderfour/) where the reduction of the ratio in the adapted basis is $1+S$ modulo two. If the local divided difference factors, we get two formal arcs of critical pairs with the same sums and tangent hyperplane. Comparing the common normal against the variations of the four rows rules out such arcs off the common line.

On the common line $K=-1+v/S$ the derivative argument leaves Gold and the values $v=(mT-1)/(T-1)$ with $T=2^{v_2(v-1)}$. The [contracted curve argument](../quartic/contracted.tex) and the [two-shift specialization](../twostep/) both establish stability for the second set of values. Gold is the genuine exception.

Run `python3 check.py` with assertions enabled. The checks use exact rational arithmetic on 432 normalized examples and exact cancellation of Laurent monomials in characteristic two for 1,200 parameter triples in equation (6). These are checks of selected algebraic identities in the proof.

Compile with two runs of `pdflatex planes.tex`.
