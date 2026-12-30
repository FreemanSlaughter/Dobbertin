# Classification of fixed quartic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](quartic.pdf) · [Main source](quartic.tex) · [Short returns](smaller.tex) · [Contracted curve](contracted.tex)

Let $θ=2^{1/4}$ and fix an irrational ratio $R=P(θ)/Q(θ)$ with integer coefficients, degrees below four and odd constant terms. The draft proves that the exceptions to shift stability, up to inversion, are exactly

* $1+θ^j$ and $1-θ^j+θ^{2j}$ for positive $j$ not divisible by four,
* $1+3θ^2$ and $1+θ-θ^2$.

These give Gold, Kasami, Welch and Niho powers. Every other fixed ratio fails APN above the explicit bound in Section 1 for odd dimensions with an invertible denominator. The bound depends on the coefficients. In particular, this theorem gives no uniform cutoff for arbitrary exponents in one field.

## Proof guide

The [comparison list](../orderfour/) gives the initial cases. Its coordinates use $S=θ^u$, $m=2^u$ and $K=(1-S)/(R-1)=r+sS+tS^2+v/S$.

| Case | Argument |
| --- | --- |
| Only even indices in the ratio | [Quadratic theorem](../quadratic/) and [product reduction](../lines/) |
| Reverse weight below one | [Section 2](smaller.tex) changes the step length and compares short returns |
| Two exceptional planes at reverse weight one | [Conormals](../planes/) compare critical pairs with the same tangent hyperplane |
| Common line $K=-1+v/S$ with $v=(mT-1)/(T-1)$ | [Section 3](contracted.tex) and a separate [two-shift specialization](../twostep/) |
| Tied direct and triple paths | [First variation](../ties/) and [scaled Kasami theorem](../scaled/) |

At a contracted fiber the local equation at the diagonal can have two branches. Section 3 compares two distinct points in the fiber with the same mixed coefficient and different pure coefficients. Irreducibility at that pair forces both branches into the same global component. The final section also improves the bound on exceptional irrational ratios of coefficient height at most $B$ to $O_{ℓ,ε}(B^{1+ε})$ in every fixed order $ℓ≥2$.

## Finite checks

[Coefficient checks](check.py) evaluate the three leading coefficients in the field with 256 elements for five choices of $(m,T)$, including $(2,2)$. [Output](checks.txt) gives the number of points and an example of a matched pair for each choice. These samples supplement the proof with a variable parameter.

[Counterexample search](hunt.py) covers the following grid at every prime dimension from 5 through 43. Write $y=2^{u/4}$ with the index taken modulo $n$, and test $(D+y-y^2)/D$ modulo $2^n-1$. Use the denominators

* $v+ry$, $v-y+ty^3$, $v+y^3$, $1-y+y^2+ty^3$,
* $v-y$ with $v=(2^{u+h}-1)/(2^h-1)$ for every positive divisor $h$ of $u$.

Take all positive odd $u$ through the limit below. In the first bullet take odd $v,r$ and any integer $t$ in the given interval.

| Prime dimensions | Maximum $u$ | Interval |
| --- | ---: | --- |
| 5 through 31 | 15 | −7 through 7 |
| 37 | 9 | −3 through 3 |
| 41 | 5 | −3 through 3 |
| 43 | 3 | −3 through 3 |

[Counts](counts.txt) separate nonunit denominators, nonpermutations, standard exponents, the identity and repeated uses. [Records](hunt.csv.xz) give 8,680 distinct pairs of dimension and exponent with verified collisions, including 252 in dimension 37. The records give decimal n,d,x,y in the polynomial basis specified by [the field table](../residuals/verify.py). This grid tests specializations below the theoretical cutoff. It is a targeted search and can overlap other packages.

Run in this directory with Python 3.10+ and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py | diff -u checks.txt -
python3 -B hunt.py | diff -u counts.txt -
pdflatex -halt-on-error quartic.tex
pdflatex -halt-on-error quartic.tex
~~~

To regenerate the collision records on a machine with carryless multiplication, run the existing finder.

~~~sh
g++ -std=c++20 -O3 -march=native ../intervals/hunt.cpp -o /tmp/quartic-hunt
python3 -B hunt.py /tmp/quartic-hunt
~~~
