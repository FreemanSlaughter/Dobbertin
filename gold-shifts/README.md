# A uniform exclusion near Gold powers

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](shift.pdf) · [Source](shift.tex) · [Integer checks and a collision](check.py) · [Output](checks.log)

Let $h=(2^n-1)/\gcd(2^n-1,d-2^b-1)$. If $h>1$ and $n\ge18\log_2 h+16$, the power $x^d$ fails to be APN. The bound holds for every bit position $b$. Rotating the exponent also treats agreement with any two-bit power on a subgroup of index $h$.

In extension degree $k\ge20$ over $\mathbb F_{2^m}$ this classifies all products $x^{2^b+1}N(x)^a$ of a two-bit power and a power of the relative norm. The APN cases require $2^m-1\mid a$ and $\gcd(b,km)=1$. The result leaves the unrestricted Dobbertin conjecture open.

The proof uses three power conditions on a line and a separate surface count for indices near $n/2$. The surface has six Kummer coordinates. Interchanging the two triples in a square root of Frobenius reduces the number of character spaces contributing to the trace from $h^6$ to $h^3$.

Run these commands with Python 3.10 or later, with assertions enabled.

~~~sh
python3 -B check.py > reproduced.log
cmp checks.log reproduced.log
~~~

This reproduces the eleven integer estimates in the norm corollary and verifies a collision in dimension 69 by polynomial arithmetic. The geometric estimates in the paper are proved separately. Rebuild the PDF with two runs of `pdflatex -halt-on-error shift.tex`.
