# A cyclic trace bound for the four-term progression

This argument removes 125 of the 229 pairs left open in the Gemini
progression draft (`inquiries/babb-gemini/quartic-progressions`
at commit `ac0276f`). The input table is copied in
[remaining.csv](remaining.csv). The [certificates](flags.csv)
give the relation used in each case.

Take two independently generic lines on each projective plane.
Extension by zero at one line and direct image at the other put
cohomology in a single degree. A cyclic permutation removes almost
all boundary terms from the trace. A field automorphism closes up the
generic lines under that permutation. We use weights only for the
ordinary cohomology of the original variety over the finite field.

The [referee note](../../review/geometry.md) gives a detailed proof of the generic-line step, including the relative case and the choice of coefficients.

## Statement

Write $q=2^n$. Suppose $2\le l<n$, $s>0$, $\gcd(l,s)=1$ and
$lt\equiv s\pmod n$. One may change the sign of $t$ first.
The hypotheses imply $\gcd(n,l)=1$ because any common divisor
would also divide $s$. Put $w_i=\lfloor is/l\rfloor$ and use the ring
$\mathbb Z[h_0,\ldots,h_{l-1}]/(h_i^3)$, with subscripts on $h$
read modulo $l$. Define
$$
 d_i=\sum_{r=0}^3 2^{w_{i+r}-w_i}h_{i+r},\qquad
 [*]=[h_0^2\cdots h_{l-1}^2],
$$
$$
 A=[*]\prod_i(1-h_i)\prod_i\frac{d_i}{1-d_i},
 \qquad B=[*]\prod_i h_i\prod_i d_i .
$$

**Proposition.** The product of the four Frobenius images at
$0,t,2t,3t$ modulo $n$, with repetitions allowed, fails APN if
$$
 q-1>(A+2B-4)\sqrt q.
$$

### Geometric input

Work over $k=\overline{\mathbb F}_2$. Take $X=(\mathbb P^2)^l$,
identifying each plane with $\sum_{a=0}^3 P_a=0$ in $\mathbb P^3$.
For vertices $Z_j$ use $Z_{j+l}=Z_j^2$ on coordinates.
In $X$ let $W$ be given by
$$
 \sum_{a=0}^3\prod_{r=0}^3 Z_{j+rs,a}=0\quad(0\le j<l).
$$
Order the vertices by $i\mapsto is\bmod l$. The hyperplane classes
in that order are the $h_i$. The row at $j=is-lw_i$ has multidegree
$d_i$. Keeping the different degrees at different vertices matters
for the numerical bound.

We use the **dimension lemma** in `purity.tex` and the **stable
component proposition** in `progressions.tex` of the cited draft.
The correspondence to its projective convention is
$P_i=Z_{is\bmod l}^{2^{w_i}}$. This is a universal homeomorphism
and the row pullbacks are the indicated rows raised to $2^{w_i}$.
In particular $W$ has pure dimension $l$ and is a complete
intersection locally on the smooth ambient product. The shift
$D(Z_0,\ldots,Z_{l-1})=(Z_1,\ldots,Z_{l-1},Z_0^2)$ satisfies
$D^l=\operatorname{Fr}_1$. At least four geometric components are
stable under $D$. Three are the products of lines given by the
three pairings of the four coordinates. They lie in $W$ and have
dimension $l$. The fourth is the closure of the component off the
pairings in the affine chart of the proposition.

### Ordinary trace

Let $T=D^n$. The proper fixed point formula gives for every $a\ge1$
$$
 N_a=\#\operatorname{Fix}(T^a\mid W)=
 \sum_j(-1)^j\operatorname{Tr}(T^{a*}\mid H^j(W)).
$$
Here and below the coefficients are $\mathbb Q_\lambda$ for a prime
$\lambda\ne 2$. Indeed $(T^a)^l=\operatorname{Fr}_{an}$ gives
finiteness, and $n>l$ gives a full Frobenius factor contracting
the maximal ideal at each fixed point. The local terms are one by
[Varshavsky, Theorem 2.1.3](https://arxiv.org/abs/math/0505564).
Passing to the reduction does not change the cohomology.

For $a=1$ the list is determined by its first vertex over
$\mathbb F_q$. On these points $D$ acts by raising coordinates to
$2^u$, where $ul\equiv1\pmod n$. Thus $D^s$ acts by the required
$2^t$ power. In the chart with first two coordinates distinct the
first vertex is $(x,x+1,y,y+1)$. This gives exactly the derivative
collision equation. The rest have form $(x,x,y,y)$, giving $q+1$
points. Consequently APN would imply $N_1=3q+1$.

The degree-$2l$ trace of $T$ is $c q$, where $c\ge4$ is the
number of stable components for $T$. Indeed the top component lines
are permuted with generic degrees, and on a fixed line the $l$th
power acts by $q^l$.

We recall the weight cancellation used in the draft. Group the
nonzero eigenvalues with their signed multiplicities. These
multiplicities are Galois invariant by the integer power sums $N_a$
and Vandermonde inversion. By Deligne's weight theorem a degree-$j$
eigenvalue has $l$th power of integral weight $h\le j$ for
$\operatorname{Fr}_n$, so all its conjugates have absolute value
$\rho=q^{h/(2l)}$. If the sum of the roots of its monic minimal
polynomial $P=\sum_{i=0}^b p_i X^i$ is nonzero, both $p_b$ and
$p_{b-1}$ are nonzero. The identity
$X^bP(\rho^2/X)=p_0P(X)$ then shows $\rho^2\in\mathbb Q$.
Thus $l\mid h$, since $\gcd(n,l)=1$. At $a=1$ every weight
strictly between $l$ and $2l$ has total trace zero. Each remaining
lower eigenvalue has absolute value at most $\sqrt q$.

## Two generic lines on each factor

Over an algebraically closed extension take independently generic
lines $H_i,J_i$ on the planes. Let $U,V$ be the products of their
respective complements in $X$, with inclusions $u,v$.
Write $\Lambda=\mathbb Q_\lambda$ and set
$$
 L=u_!\Lambda_U\otimes Rv_*\Lambda_V.
$$
We claim
$$
 H^j(W,L|_W)=0\quad(j\ne l),\qquad
 \dim H^l(W,L|_W)\le A. \tag{1}
$$

Here is a relative version of the concentration argument. Take a base
$S$ and a perverse sheaf $K$ on $X\times S$ defined independently of
the lines. In this paragraph the opens and $L$ are pulled up from $X$,
and $p$ denotes the projection to $S$. Then
$$
 Rp_*(K\otimes L)\text{ is perverse}.
$$
For the generic $V$ the projection map
$$
 M\otimes Rv_*\Lambda_V\longrightarrow Rv_*v^*M
$$
is an isomorphism for both $M=K$ and $M=u_!u^*K$.
To check this introduce the product of the dual planes parametrizing
the $J_i$. Over a coordinate chart on $X$ the universal open of
lines missing the indicated points is a product over that chart.
Indeed one can change frames algebraically to take each point
to a fixed point. For $M$ pulled up from $X\times S$ the assertion
on the universal family follows by the exterior product formula.
Pass to the geometric generic parameters by generic base change for
the direct image (Deligne, SGA 4½, Finitude). In the second application take the independent
$H_i$ as given first. This argument works for the complexes in
a one-parameter deformation as well.

It follows that $K\otimes L$ can be formed by either
$u_!u^*Rv_*v^*K$ or $Rv_*v^*u_!u^*K$. These open inclusions are
affine and quasi-finite. Their extensions are perverse exact by
BBD, Corollary 4.1.3. Since $p$ is proper while $p u$ and $p v$
are affine, Artin vanishing for affine morphisms applied to the
first expression puts the pushforward in ${}^pD^{\ge0}$
using $R(p u)_!$, and the second puts it in
${}^pD^{\le0}$ using $R(p v)_*$. This is BBD,
Corollary 4.1.2 and its dual.

For $S$ a point take $K$ to be the constant sheaf of $W$ shifted
by $l$ and pushed forward by the closed immersion. It is perverse
by the dimension statement and [Wan–Zhang, Lemma 2.1.1](https://arxiv.org/abs/2501.12623).
This proves the vanishing in (1).

To bound the rank, interpolate the equations to general sections of
the same multidegrees over a line with parameter zero at $W$.
The generic fiber has dimension $l$. Shrinking around zero, all
fibers have that dimension by properness and the dimension bound
for a system of $l$ equations. The total space has dimension $l+1$
and its constant sheaf shifted by $l+1$ is likewise perverse.
Choose the lines independently of the pencil. The relative assertion
gives a perverse sheaf on the base curve. Its stalk in degree $-1$
at zero has rank at most the corresponding geometric generic rank.
Indeed the degree $-1$ sheaf injects into the direct image of its
restriction to a dense smooth open by the perverse cosupport
condition, as in the proof of Wan–Zhang, Lemma 3.1. Proper base
change identifies these stalks with the degree-$l$ groups in (1).
Thus it suffices to compute the signed Euler characteristic on a
generic smooth fiber.

For completeness, general sections meet all the indicated boundary
strata transversely even in characteristic two. First impose any
selection of the line equations, leaving a product of projective
spaces. A row separates first jets in the factors where its degree
is positive. If a Jacobian dependence has support $I$, project to
the factors touched by the rows of $I$, of total dimension $r$.
For a fixed point and a fixed projective relation with all coefficients
on $I$ nonzero, vanishing of the $|I|$ row values and of the linear
combination of their gradients imposes $|I|+r$ independent linear
conditions. The point and relation vary in dimension $r+|I|-1$.
Thus such dependence is generically absent. This argument includes
constant rows after restriction. The usual intersection class then
applies, including zero for an empty intersection. The coefficient
of $\prod h_i$ in $\prod d_i$ is positive, so the generic uncut
fiber is nonempty.

On the ambient product the cohomology sheaves of $Rv_*\Lambda$
are indexed by subsets of the $J_i$. A subset of size $m$ gives a
constant sheaf on the corresponding intersection in degree $m$
with twist $(-m)$. This follows from the one-factor smooth divisor
calculation and Künneth. Restricting to the fiber and extending by
zero at the $H_i$ gives inclusion-exclusion over both sets of lines
for its Euler characteristic. By the Gauss–Bonnet formula for smooth
proper complete intersections, before the line cuts the coefficient
to take is
$$
 [*]\prod_i(1+h_i)^3\prod_i\frac{d_i}{1+d_i}.
$$
Each included line contributes $h_i/(1+h_i)$ inside the coefficient.
Consequently the two exclusions multiply by
$(1-h_i/(1+h_i))^2$ per vertex. The resulting expression, multiplied
by $(-1)^l$ for the shift, is precisely $A$. This proves (1).

## Closing the cycle of flags

Take as extension field $\Omega$ an algebraic closure of the rational
function field over $k$ in the line coefficients, normalized using the same affine chart
on every copy of the dual plane. On $X$ the map $T$ permutes the planes cyclically,
and the output at each position $i$ is the input at $\pi(i)$ raised
to a power $2^{e_i}$. The permutation is one cycle since
$\gcd(n,l)=1$. There is a field automorphism $\tau$ of $\Omega$ over
$k$ sending the normalized coefficients of $H_i,J_i$ to the
$2^{e_i}$ powers of those of $H_{\pi(i)},J_{\pi(i)}$.
Indeed this substitution maps a transcendence basis to another
one with the same algebraic closure.

Use the semilinear pullback $g^*$ given on equations by applying
$\tau$ to coefficients and substituting $T$ on the coordinates.
The inverse image of each chosen line is therefore the corresponding
line at $\pi(i)$ with a possible power-of-two multiplicity.
The opens $U,V$ are preserved. The map is a universal homeomorphism,
so pullback on étale sheaves is an equivalence and commutes with
the displayed extensions for the preserved opens
([topological invariance](https://stacks.math.columbia.edu/tag/04DY)).
In particular it acts on (1). The semilinearity concerns $\Omega$.
The action on cohomology is $\mathbb Q_\lambda$-linear, and the
canonical identifications of the constant sheaves give
$(g^a)^*=(g^*)^a$. On the ordinary cohomology of $W$
it gives precisely $T^*$ by invariance under algebraically closed
extension and the fact that $\tau$ fixes $k$. The same construction
on stable locally closed sets acts on compactly supported cohomology
by extending by zero in the proper ambient space.

Consider all powers $a=1+bl$ for integers $b\ge0$. The coordinate
permutation for $g^a$ is still $\pi$. Stratify $W$ by the subset of
the $H_i$ containing the corresponding vertices. Using the closed
filtration by the number of memberships, all nonempty proper subsets
make zero contribution to the alternating trace because they are
permuted without fixed indices. The all-$H$ intersection is finite
of length at most $B$. Indeed incidence with independent lines
drops the expected dimension by $l$ or gives the empty set, and
intersection with the $l$ row divisors gives the stated degree.
The same holds for all $J_i$. The remaining contribution for the
$H_i$ comes from $W\cap U$.

Now use the cohomology sheaves of $L$ on $W$ described above.
The ordinary truncation spectral sequence is equivariant, so its
alternating trace equals the alternating trace on (1). The
Künneth summands for the $J_i$ are permuted by $\pi$ because the
map is a factor permutation followed by coordinate powers and a
common field automorphism. Again the terms indexed by nonempty
proper subsets have zero trace. The empty subset contributes the
alternating trace on $W\cap U$ with compact supports. The full
subset contributes the trace on the finite intersection of all
$J_i$ inside $W\cap U$, with its induced twist and permutation
signs. Only the dimension bound $B$ is needed for this term.

We have thus expressed $N_a$ for every $a=1+bl$ as a signed sum
of powers of at most $A+2B$ eigenvalues, counted with multiplicities.
All actions used here are invertible. Neither the semilinear
eigenvalues nor the intervening generic flags need a weight theorem.

To see why this suffices, compare that expression with the ordinary
trace. Group eigenvalues on each side by their $l$th powers $\beta$.
Vandermonde inversion in $b$ shows equality of the signed sums of
eigenvalues within each group at $a=1$. This argument takes place
over $\overline{\mathbb Q}_\lambda$ and does not require every
semilinear eigenvalue to be algebraic over $\mathbb Q$. Groups
absent from the ordinary trace contribute zero. In any group present
on both sides all eigenvalues are algebraic and have the same
absolute value in a chosen complex embedding. In particular the top
trace $cq$ needs at least $c$ slots of size $q$. After weight
cancellation all other contributions together cost at most
$(A+2B-c)\sqrt q$. Hence
$$
 N_1\ge 4q-(A+2B-4)\sqrt q.
$$
The test in the proposition makes this greater than $3q+1$.

## Transfer calculation

A state $(u,v,z)\in\{0,1,2\}^3$ records how much exponent earlier
rows have already allocated to the current and next two vertices.
In $d_i/(1-d_i)$ choose multiplicities $(a,b,c,d)$ of the four
successive positions with positive sum. The multinomial coefficient
is multiplied by the coefficient of degree $2-u-a$ of the one-site
numerator. The outgoing state is $(v+b,z+c,d)$. Discard exponents
above two. Multiply this transition by
$$
 2^{(v+b+z+c+d)(w_{i+1}-w_i)}.
$$
Each position of a row pays one factor at every edge on its way to
its destination, giving exactly the degree weights in $d_i$. Taking
the trace of the product of these 27 by 27 matrices enforces the
cyclic convention. This also works for $l=2,3$ since the formal
occurrences of a position in the four slots are still distinguished
before expanding. Each assignment of row multiplicities determines
the incoming states uniquely by looking back three rows.

Use $1-h$ for $A$ and $h$ for $B$. For $B$ there is room for just
one power per row, so the denominator expansions reduce to $d_i$.
The optional all-point numerator $h^2$ gives zero. All tests use
integers. The second command verifies each claimed bound by direct
multivariate polynomial multiplication, independent of the transfer
matrices. Run both commands in this directory.

```sh
python3 flags.py | cmp - flags.csv
python3 check.py
```

## Affine variant

Here is the form that permits smaller Newton supports and applies to
the derivative collision chart. Fix the same line $H$ over
$\mathbb F_2$ in every plane, use $U=(\mathbb P^2-H)^l$, and take
the $J_i$ independently generic as before. Let $Y\subset U$ be cut
out by $l$ polynomials $f_i$ over $\mathbb F_2$, of pure dimension
$l$ and preserved in both directions by $D$. Suppose a generic system
with arbitrary specified supports containing the supports of the
$f_i$ cuts out $Y_{\rm gen}$ of dimension $l$ or empty. Define
$$
 A_{\rm aff}=(-1)^l\chi_c(Y_{\rm gen}\cap V).
$$
Then, writing $c$ for the number of geometric components of $Y$
stable under $T=D^n$, one has
$$
 \left|\#\operatorname{Fix}(T\mid Y)-cq\right|
 \le A_{\rm aff}\sqrt q. \tag{2}
$$
The generic Euler characteristic here must be justified for the
chosen supports in the given characteristic. The bound itself
requires no nondegeneracy hypothesis or smoothness of $Y_{\rm gen}$.

Indeed the concentration proof only needs $V$ generic, and $u$ is
still an affine open immersion. For the closed immersion $i:Y\to U$
use the perverse sheaf $u_!i_*\Lambda_Y[l]$ in place of the
projective one. Its tensor with $L$ has cohomology concentrated in
degree zero. Before shifting this is the degree-$l$ compactly
supported cohomology of $Y$ with the restriction of
$Rv_*\Lambda_V$. For specialization use a line from $f_i$ to a
generic system of the indicated supports. Delete finitely many
parameters away from zero so each fiber has dimension at most $l$,
using constructibility of the fiber dimension strata. The total
space has dimension at most $l+1$ and is cut out by $l$ equations
in dimension $2l+1$. Extend its shifted constant sheaf by zero to
the proper product over the line. The same relative perverse and
specialization argument gives the generic upper bound. The ambient
description of the cohomology sheaves of $Rv_*\Lambda_V$ and
inclusion-exclusion for compact supports give exactly $A_{\rm aff}$.
This explains why the Euler calculation can use the smaller affine
supports without imposing conditions on a projective closure.

For the ordinary trace take the closure of $Y$ in $X$.
The universal homeomorphism $D$ preserves it and its boundary.
At each fixed point the full Frobenius factor gives contraction,
so Varshavsky applied to extension by zero gives the ordinary
compactly supported trace formula for $Y$. Its weight cancellation
and top trace are as above. For the semilinear comparison take
$\tau$ only on the $J_i$ parameters. There is no all-$H$ term
since the sheaf was extended by zero. The all-$J$ term is supported
on a finite set, by dimension of incidence with the independent
lines. Its eigenvalues are $q$ times roots of unity. To see this,
on the degree-one stalk at a single line the class of a local
equation in the Kummer description of the punctured normal direction
pulls back by multiplication by $2^{e_i}$. The field automorphism
fixes all prime-to-two roots of unity. The tensor product over all
vertices thus acts by $\prod_i2^{e_i}=q$, times the sign of the
permutation in degree one. On the finite intersection there is
additionally a permutation of its points. In particular this entire
term belongs to the top weight in the Vandermonde comparison.
The lower weights therefore cost at most $A_{\rm aff}\sqrt q$,
which proves (2).

For the four-term derivative chart of the cited draft there are
at least three stable components in $Y$, and APN would give
$2q$ fixed points. Thus $A_{\rm aff}^2<q$ suffices.

### References for the cohomological arguments

* A. Beilinson, J. Bernstein and P. Deligne, *Faisceaux pervers*,
  Astérisque 100, Corollaries 4.1.2 and 4.1.3.
* P. Deligne, *Théorèmes de finitude en cohomologie ℓ-adique*,
  SGA 4½, for generic base change, and *La conjecture de Weil II*,
  Theorem 3.3.1, for weights.
* Y. Varshavsky, [Lefschetz–Verdier trace formula and a generalization
  of a theorem of Fujiwara](https://arxiv.org/abs/math/0505564).
* D. Wan and D. Zhang, [Betti number bounds for varieties and
  exponential sums](https://arxiv.org/abs/2501.12623), especially
  Sections 2–4.
