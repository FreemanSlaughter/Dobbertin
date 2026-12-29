# Stability for almost all quadratic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Draft](quadratic.pdf) · [Source](quadratic.tex) · [Finite checks](search.tex) · [Collision witnesses](intersection.csv)

For irrational ratios (a + b√2)/(c + d√2) with a,c odd, the proportion admitting a shift-stable component tends to one. This holds by the [primitive quadratic height](../projective/) up to inversion, separately for each sign, and for the coefficient boxes specified in Theorem 1. The field-size threshold for excluding APN powers depends on the formula. No conclusion on the density of APN exponents in a single field follows from this limit.

[The quantitative theorem](quantitative.tex) gives quantitative bounds. For every $\epsilon>0$, there are at most $O_\epsilon(B^{3/2+\epsilon})$ classes without a stable component up to height $B$, out of order $B^2\log B$. The corresponding bound for presentations or distinct ratios in coefficient boxes of radius $B$ is $O_\epsilon(B^{3+\epsilon})$.

Theorem 2 is an explicit sufficient test. [Theorem 6](sharp.tex) strengthens it by using sums of roots to control the ramification at infinity. The proof separates one critical curve by its orders of vanishing and extracts a doubly transitive local action on a set of unordered sheets. If that action is only a transposition, the shift could interchange two matchings within blocks of size two. An intersection of the critical curves prevents this. This argument allows arbitrarily many other orbits. The [negative-ratio theorem](../negative/) gives a separate bound on their number under a sign hypothesis.

The [exception theorem](goldexception.tex) gives the exact generic inverse-pair count under its hypotheses. Extra pairs occur precisely when the three odd parts have a common sign and multiplying their absolute values by one odd number makes all three Gold exponents with a common divisor greater than one in their binary positions. The two examples have two and six inverse pairs. Both are stable. The second, at height 383,853, has ten field witnesses in the paper.

[The final corollary](directions.tex) drops the determinant test and only needs an intersection when the local action has size two. It certifies 3,255,278 classes in [the same census](exact.csv). Its last three columns record the first failure for the absolute odd parts, the unused determinant test, and extra pairs. The option name refers to the inverse-pair count. All these stability criteria are sufficient only.

## Reproduction

From this directory, keep assertions enabled and run

```sh
sha256sum -c SHA256SUMS
g++ -std=c++17 -O3 -Wall -Wextra test.cpp -o /tmp/quadratic-test
/tmp/quadratic-test | cmp - counts.csv
/tmp/quadratic-test --sharp | cmp - sharp.csv
/tmp/quadratic-test --exact | cmp - exact.csv
python3 -B hunt.py
python3 -B goldexception.py
```

The columns of [counts.csv](counts.csv) give the height bound, real sign, number passing, and counts failing first at conditions 1, 2, 3, 4. This is one pass on the canonical representative up to inversion. The test is sufficient only. It certifies 1,799,596 of the 3,523,020 nonstandard classes through height 1,024. The [stronger test](sharp.csv) certifies 3,225,696 with the same representatives. The code also checks that none of the earlier successes are lost. The [earlier census](../projective/) verifies all those classes by another method.

The Python script independently checks 9,273 witnesses for 1,136 larger ratios where the critical intersection is missing. It imports the degree formula and field arithmetic from the projective directory. In the records n,u,v,e,x,y the ratio is (u+(v+1)√2)/(u+v√2), e is its exponent at n, and x,y give the colliding derivative pairs. Field elements are binary coefficient vectors, constant term first in the low bit. To regenerate on x86 with carryless multiplication, compile the [existing finder](../intervals/hunt.cpp) and pass its path to the script. Regeneration rewrites the CSV.

```sh
g++ -O3 -march=native -std=c++20 ../intervals/hunt.cpp -o /tmp/quadratic-hunt
python3 -B hunt.py /tmp/quadratic-hunt
```

Rebuild the draft with three runs of `pdflatex quadratic.tex`. These computations check finite examples only. The geometric and density proofs need independent review.
