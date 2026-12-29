# Shift stability for quadratic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Draft](quadratic.pdf) · [Source](quadratic.tex) · [Finite checks](search.tex) · [Collision witnesses](intersection.csv)

The [classification proof](classification.tex) treats fixed irrational ratios $(a+b\sqrt2)/(c+d\sqrt2)$ with $a,c$ odd, after cancellation in the quadratic ring. It gives a shift-stable regular collision component except for the following entries and their inverses, with $j\ge0$.

* Gold gives $1+2^j\sqrt2$.
* Kasami gives $1+2^{2j+1}-2^j\sqrt2$.
* Welch gives $1+3\sqrt2$.

For every other ratio, put $H_1=\max(|a|+|b|,|c|+|d|)$ and $B_1=3+3^{12}(2H_1)^4(4H_1+14)^4$. The power with exponent $(a+b2^{(n+1)/2})/(c+d2^{(n+1)/2})$ modulo $2^n-1$ fails APN for odd $n\ge3$ with unit denominator and $2^n>B_1^2$. A simpler sufficient condition is $n>74+16\log_2 H_1$ for odd $n$ with unit denominator. In terms of primitive height $H=\max(|E|,\sqrt{2}|\Delta|)$, the [height corollary](classification.tex) gives $n>90+16\log_2 H$. The bound comes from the [fixed-point estimate](../templates/). The classification is a research draft and needs independent review. An arbitrary exponent can require coefficients too large for this bound.

## Proof guide

Let $A=a^2-2b^2$, $C=c^2-2d^2$, $E=ac-2bd$ and $\Delta=ad-bc$. Use the [negative theorem](../negative/) for negative ratios. For positive ratios take signed odd parts of $A-E,E-C,2\Delta$.

| Case | Argument |
| --- | --- |
| A zero | [Fractional coefficients](../fermat/) and [integral coefficients](../positions/) |
| Three distinct odd parts | [Signed criterion](distinct.tex) |
| First two equal | [Translated component](repeated.tex) and [unit case](unitrepeat.tex) |
| Third equal to one of the others | After inversion if needed, $(E-C)/\Delta$ is a power of two. Use [the reverse relation](opposite.tex) above one and [the monomial image](repeatedthird.tex) at or below one. |
| High multiplicity in the last case | [Polynomial recursion](one.tex), [translation](translatedone.tex), and [simultaneous specializations](grid.tex) |

In the final family $U=2^u$, $e=2^{2j+1}$ and $u\mid 2j+1$ with $u\ge3$. Near a point on both critical curves the proof labels $(U+1)^2$ sheets at once. Two specialization orders give doubly transitive actions on different ratios of these labels. They put horizontal and vertical pairs in one orbit, which the shift must preserve. The [independent finite check](gridcheck.py) verifies [123 regular collisions](grid.csv) through dimension 43 for 15 formulas. Section 22 of the paper specifies the sample and degree bounds.

## Earlier sufficient tests

The proportion admitting a shift-stable component tends to one. This holds by the [primitive quadratic height](../projective/) up to inversion, separately for each sign, and for the coefficient boxes specified in Theorem 1. The field-size threshold for excluding APN powers depends on the formula. No conclusion on the density of APN exponents in a single field follows from this limit.

[The signed criterion and its corollary](distinct.tex) improve the [earlier quantitative bounds](quantitative.tex). For every $\epsilon>0$, there are at most $O_\epsilon(B^{1+\epsilon})$ classes without a stable component up to height $B$, out of order $B^2\log B$. The corresponding bound for presentations or distinct ratios in coefficient boxes of radius $B$ is $O_\epsilon(B^{2+\epsilon})$.

Theorem 2 is an explicit sufficient test. [Theorem 6](sharp.tex) strengthens it by using sums of roots to control the ramification at infinity. The proof separates one critical curve by its orders of vanishing and extracts a doubly transitive local action on a set of unordered sheets. If that action is only a transposition, the shift could interchange two matchings within blocks of size two. An intersection of the critical curves prevents this. This argument allows arbitrarily many other orbits. The [negative-ratio theorem](../negative/) gives a separate bound on their number under a sign hypothesis.

The [exception theorem](goldexception.tex) gives the exact generic inverse-pair count under its hypotheses. Extra pairs occur precisely when the three odd parts have a common sign and multiplying their absolute values by one odd number makes all three Gold exponents with a common divisor greater than one in their binary positions. The two examples have two and six inverse pairs. Both are stable. The second, at height 383,853, has ten field witnesses in the paper.

[The corollary on order directions](directions.tex) drops the determinant test and only needs an intersection when the local action has size two. It certifies 3,255,278 classes in [the same census](exact.csv). Its last three columns record the first failure for the absolute odd parts, the unused determinant test, and extra pairs. The option name refers to the inverse-pair count. All these stability criteria are sufficient only.

## Signed odd parts

For positive ratios remove every factor of two from each of $A-E,E-C,2\Delta$, keeping the signs. When all three numbers are nonzero and the results are pairwise distinct, a stable component exists. The [separation argument](small.tex) allows absolute values of one and opposite signs. [Local invariants](local.tex) and the [affine case](affine.tex) treat multiple pairs. The [boundary argument](noblocks.tex) and [deck proof](deck.tex) rule out the size-two obstruction. A [translated component](repeated.tex) handles equal first and second odd parts of common magnitude greater than one.

In [signed.csv](signed.csv), each row gives height, sign, number covered by the negative theorem or the signed criterion, then the remaining counts in these disjoint categories.

1. Some critical exponent is zero.
2. Exactly the first two odd parts agree, with magnitude one.
3. Exactly the first two agree, with magnitude above one.
4. The third agrees with exactly one of the others, with magnitude one.
5. The third agrees with exactly one of the others, with magnitude above one.
6. All three agree.

The first two theorems together cover 3,514,215 of 3,523,020 nonstandard classes through height 1,024. The translated case adds 928. The categories describe the input to further proofs, with no implication of instability.

The [proof audit](../quadratic-audit/) includes degree checks for 2,416 triples, examples with many critical pairs, and a three-witness certificate for the deferred ratio in Section 15.

## Reproduction

From this directory, keep assertions enabled and run

```sh
sha256sum -c SHA256SUMS
g++ -std=c++17 -O3 -Wall -Wextra test.cpp -o /tmp/quadratic-test
/tmp/quadratic-test | cmp - counts.csv
/tmp/quadratic-test --sharp | cmp - sharp.csv
/tmp/quadratic-test --exact | cmp - exact.csv
/tmp/quadratic-test --signed | cmp - signed.csv
python3 -B hunt.py
python3 -B goldexception.py
python3 -B gridcheck.py
(cd ../fermat && python3 -B check.py)
```

The columns of [counts.csv](counts.csv) give the height bound, real sign, number passing, and counts failing first at conditions 1, 2, 3, 4. This is one pass on the canonical representative up to inversion. The test is sufficient only. It certifies 1,799,596 of the 3,523,020 nonstandard classes through height 1,024. The [stronger test](sharp.csv) certifies 3,225,696 with the same representatives. The code also checks that none of the earlier successes are lost. The [earlier census](../projective/) verifies all those classes by another method.

The Python script independently checks 9,273 witnesses for 1,136 larger ratios where the critical intersection is missing. It imports the degree formula and field arithmetic from the projective directory. In the records n,u,v,e,x,y the ratio is (u+(v+1)√2)/(u+v√2), e is its exponent at n, and x,y give the colliding derivative pairs. Field elements are binary coefficient vectors, constant term first in the low bit. To regenerate on x86 with carryless multiplication, compile the [existing finder](../intervals/hunt.cpp) and pass its path to the script. Regeneration rewrites the two CSV files.

```sh
g++ -O3 -march=native -std=c++20 ../intervals/hunt.cpp -o /tmp/quadratic-hunt
python3 -B hunt.py /tmp/quadratic-hunt
python3 -B gridcheck.py /tmp/quadratic-hunt
```

Rebuild the draft with three runs of `pdflatex quadratic.tex`. These computations check finite examples only. The geometric and density proofs need independent review.
