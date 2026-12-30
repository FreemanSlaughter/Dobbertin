# The tied direct and triple paths in order four

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

These three drafts treat the formal list from the $h=1,C=1$ case of the [order-four comparison](../orderfour/), together with two related specializations. With $S=2^{u/4}$ for positive odd $u$, let $K=(1-S)/(R-1)=r+sS+tS^2+v/S$. The following table records the status of the algebraic families in that list.

| $(s,t,r,v)$ | Result |
| --- | --- |
| $(1,t,-1,1)$ | [First variation](lines.pdf), [source](lines.tex). Stability for every remaining $t\ne0$. The value $t=0$ is inverse Kasami. |
| $(1,0,-1,v)$ | The [scaled Kasami classification](../scaled/) gives stability except at $v=1$ and at $u=1,v=-1$. |
| $(0,1,0,v)$ | [Gradient comparison](lastline.pdf), [source](lastline.tex). Stability for every odd integer $v$, including the contracted case $v=-1$. |
| $(0,1,-1,1)$ | [Contracted intersection](point.pdf), [source](point.tex). Stability at the isolated point. |

The valuation conditions matter. Only the first two rows occur with $B>1,C=1$. Indeed in the third row, an admissible $v$ is a two-adic unit by the leading position of $K$, and $R-1$ reduces to $S+S^2$ modulo two. In the fourth it reduces to $S$, so the point is also treated in the [two planes](../planes/) paper. The last two proofs give separate arguments for these related formulas.

The [translated tests](../orderfour/labels4.tex) justify the dyadic restrictions before applying these proofs. The first paper uses the inverse of the displayed orientation. All three use the [local pair-orbit argument](../cross/) and [image-torus lifting](../periods/). In this part of the order-four list only the Kasami and Niho exceptions remain. The [quartic paper](../quartic/) assembles the classification of fixed formulas with the other cases. The unrestricted conjecture remains open.

## Verification

[Algebra checks](verify.py) use polynomial-basis arithmetic in the field with $2^{13}$ elements. At deterministic sample points the checks compare the eight raw sums with their normalized equations and separately test the central coefficient identities and obstructions. The samples cover $u=1,3,5,7$, positive and negative coefficients, all three valuation ranges of the first line, and $v=-1$ for the second line. [Output](checks.txt) counts successful evaluations. These are checks of the formulas. The formal arguments for arbitrary parameters use no finite search.

Run with Python 3 and assertions enabled.

~~~sh
python3 verify.py | diff -u checks.txt -
for name in point lines lastline
do
    pdflatex -halt-on-error "$name.tex"
    pdflatex -halt-on-error "$name.tex"
done
~~~
