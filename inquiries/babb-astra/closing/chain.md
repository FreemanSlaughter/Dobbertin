# The generic closing polynomial for one positive block

This note finishes the irreducibility question in the Mythos cut-chain
experiment. It takes the **monodromy arguments** in Slaughter's
[A moving binary position](../../../moving/moving.tex) and
[reverse-shift proof](../../../positions/reverse.tex) as input. The
existence of a stable component alone would be insufficient. The key
extra step below shows that *every* factor of the generic closing
polynomial accounts for a component dominating the derivative target.

## Statement

Work over $k=\overline{\mathbb F}_2$. Take an odd integer $m\ge3$
(the parameter called $a$ in the experiment), $\ell\ge2$, and an integer
$j\ne0$ of either sign. Put
$$
L=\ell-1,\qquad q_+=2^{\max(j,0)},\quad q_-=2^{\max(-j,0)},\quad
q=2^{|j|}.
$$
Write
$$
g(Z)=(Z+1)^m,\qquad h(Z)=Z^m+(Z+1)^m,\qquad F_c(Z)=g(Z)+c h(Z).
$$
The parameters $s,t,x_1,\ldots,x_{L-1}$ are independent, with rational
function field $K$ over $k$. Set
$$
x_0=s^{q_-},\quad y_0=t^{q_-},\quad x_L=X,\qquad
y_{i+1}=\frac{h(x_i)x_{i+1}+g(x_i)+g(y_i)}{h(y_i)}
\quad(0\le i<L).
$$
This leaves the closing equation
$$
C(X)=F_{s^{q_+}}(X)+F_{t^{q_+}}(y_L)=0.
$$

**Proposition for review.** The polynomial $C$ has degree $m$ and is
separable over $K$. Its irreducible factor degrees over $K$ are as follows.

| Parameters | Degrees |
|---|---|
| $m=3,\ \ell=2,\ j=-1$ | $1,2$ by the [Welch factorization](welch.md) |
| $\ell=2,\ m=p+1,\ j=2e$ with $p=2^e,\ e\ge1$ | $1,p$ |
| All other cases | $m$ |

In particular for a reduced twist $\gcd(j,\ell)=1$ only the first
exception occurs. There is **no** extra hypothesis $\gcd(m,2^{|j|}-1)=1$.
For example $m=7,j=3,\ell=2$ gives an irreducible septic despite that
gcd being seven. The case $m=9,j=3,\ell=2$ gives an irreducible polynomial of degree nine.

Irreducibility here means over the rational function field with
algebraically closed **constants**, or equivalently absolute
irreducibility of the primitive polynomial after clearing parameter
denominators. Individual finite-field specializations can factor.
The assertion for unreduced twists concerns this precise chain.
Identifying it with the reordered one-step shift on $\ell$ original
coordinates requires $\gcd(j,\ell)=1$.

## Degree and dominance

Write $\alpha_i=h(x_i)/h(y_i)$ for $i<L$. These ratios are all
nonzero and nonconstant. This is immediate at $i=0$. For $1\le i<L$,
the variable $x_i$ is new, and $y_i=\alpha_{i-1}x_i+\beta_{i-1}$
with coefficients over the preceding variables. Thus $h(y_i)$ is
nonzero. A constant ratio would force $\alpha_{i-1}^{m-1}$ constant
by comparing leading coefficients, since $h$ is monic of degree $m-1$.
This proves the induction. As $F_c$ is monic of degree $m$, the
coefficient of $X^m$ in $C$ is $1+\alpha_{L-1}^m\ne0$.

The triangular substitutions above solve exactly the first $L$ rows
of equality of the two derivative lists, on inverting the denominators.
To identify these lists with the ones in the monodromy calculations,
use the following order for the first list, and the same order for
the second with $t,y_i$.

* For $j>0$ use $z=(s,x_1,\ldots,x_L)$ and
  $H_i(z)=F_{z_{i+1}}(z_i)$.
* For $j<0$ use $z=(s,x_L,x_{L-1},\ldots,x_1)$ and
  $H_i(z)=F_{z_i}(z_{i+1})$. This puts the closing row first and
  reverses the other rows.

In both formulas $z_{L+1}=z_0^q$. In particular the negative
twist uses $s$ itself as the first coordinate. There is no extraction
of a root in the elimination. Each map $H$ is dominant and
generically étale. Its Jacobian is upper triangular with generically
nonzero diagonal $F'_{z_{i+1}}(z_i)$ for the positive twist or
$h(z_{i+1})$ for the negative one.

Take a root $X$ of **any** irreducible factor of $C$ over $K$.
If it were algebraic over $k(s,x_1,\ldots,x_{L-1})$, then $t$ would
remain transcendental over the field obtained by adjoining $X$ to
this smaller field. Freeze that field and set $b_i=F_{x_{i+1}}(x_i)$
for $i<L$. At $t=\infty$ use
$$
y_{i+1}=R_{b_i}(y_i),\qquad R_b(Z)=\frac{b+g(Z)}{h(Z)}\sim Z
\quad(Z\to\infty).
$$
Inductively $y_i\sim t^{q_-}$, meaning the quotient has leading
coefficient one and order zero. In the last row the two terms
$g(y_L)$ and $t^{q_+}h(y_L)$ have respective pole orders
$m q_-$ and $q_++(m-1)q_-$. The orders differ since $j\ne0$.
Their sum cannot equal the frozen $F_{s^{q_+}}(X)$.

Hence the first list is generic, and its derivative target is
generic. The second list is generic too, since its coordinates
generate a field containing all $\ell$ independent target values.
The lists are neither identical nor simultaneous translates, by
independence of $s,t$.

Consequently every irreducible factor over $K$ gives a distinct
nontrivial component of $H(z)=H(w)$ dominating the target. Indeed,
after inverting the denominators and localizing at the nonzero
parameter polynomials, the coordinate ring is exactly $K[X]/(C)$.
Distinct minimal primes after localization come from distinct
components. At each such prime the derivative Jacobian in the
second list has full rank by genericity. Thus the collision scheme
is smooth there, so no irreducible factor of $C$ has multiplicity
greater than one. If there is just one nontrivial dominating
component, $C$ is therefore irreducible. Its odd degree then gives
separability even though $K$ is imperfect.

## The converse and the whole open

Every nontrivial component dominating the target also occurs in
this localization. Both lists are generic on it, so the denominators
are nonzero. Suppose the parameters were dependent there. Since
the component has dimension $\ell$ and the recurrence computes
everything from the parameters and $X$, the element $X$ would
be transcendental over their field. This forces an identity
$F_c(X)=F_d(A X+B)$ with $c=s^{q_+}$, $d=t^{q_+}$ and $A^m=1$.
The following centered-coefficient argument is from the critical-pair
lemma of [the positive-shift paper](../../../moving/moving.tex).

Put $E=2^{v_2(m-1)}$. The unique shift killing degree $m-1$ is
$X=Z+1+c$. In the centered polynomial
$(1+c)(Z+c)^m+c(Z+1+c)^m$ the coefficients in degrees $m-E$ and
$m-E-1$ are $c+c^E$ and $c+c^2$. Indeed the two relevant binomial
coefficients are odd. The centers on both sides must correspond, so
$$
 d+d^E=A^E(c+c^E),\qquad d+d^2=A^{E+1}(c+c^2).
$$
Express $d+d^E$ as the sum of successive squares of $d+d^2$,
and likewise for $c$. Comparing the linear term in the transcendental
$c+c^2$ gives $A^{E+1}=A^E$, since $A$ is constant. Thus $A=1$ and
$d+c\in\mathbb F_2$. This translates the initial pair by zero or
one, and that same translation propagates through the recurrence.
Both possibilities were excluded.

In particular, for reduced twists the irreducible case gives
**geometric integrality** of the entire smooth open $U_3$.
On the open with distinct nonbinary columns and the first-list
Jacobian invertible, projection to the second list is étale, so
each component dominates that list and hence the common target.
Conversely a nontrivial dominating component has both lists generic.
All required distinctness holds because coincidence up to translation
in any one row propagates around the cycle. The Jacobian condition
holds generically as well. Reordering the rows in the original
coordinates uses individual squarings and permutations, which
preserve components by universal homeomorphisms. Dividing the four
columns by the fourth and recovering its reciprocal from the sum of
the first two normalized columns identifies the original open with
$U_3$ of [the templates paper](../../../templates/templates.tex).
Smoothness there gives reducedness.

This converse also lets the [finite specialization proof](survey.md)
replace the monodromy input wherever the finite certificates apply.
For $m=11$ the [companion paper](../moving-bit/eleven.pdf) gives
a smaller table covering even the unreduced two-row twists and a
three-row zero twist.

## Monodromy input and the two coprimality questions

For $\gcd(j,\ell)=1$, the final section of
[the positive-shift proof](../../../moving/moving.tex) and the
subsection *From pairwise independence to a single component* in
[the reverse-shift proof](../../../positions/reverse.tex) give
exactly one nontrivial component dominating the target, apart
from the Welch exception. These conclusions are obtained from
transitivity on ordered sheets in distinct translation pairs.
The positive proof includes the case of coincident critical values,
for instance $m=91,j=13,\ell=2$. Neither argument needs coprimality
between $m$ and $q-1$.

Here are the changes for the **unreduced** case. We work directly
with the two maps $H$ above, so the initial reordering in each paper
and the final passage back to fractional shifts are unnecessary.

### Positive $j$

In the positive proof the additional use of $\gcd(j,\ell)=1$
is the hypersurface lemma separating the critical divisors and
their images. Write
$$
\beta(Z)=g'(Z)/h'(Z),\qquad
\alpha(Z)=\frac{(Z(Z+1))^{m-1}}{h'(Z)}.
$$
The reduced critical divisors are $C_i:z_{i+1}=\beta(z_i)$ with
row value $\alpha(z_i)$. They are irreducible by the graph
description for $C_0$ and the cyclic universal homeomorphism
$S(z)=(z_1,\ldots,z_L,z_0^q)$, which also commutes with $H$.
The within-divisor fiber calculation in the critical-pair lemma
of the positive proof uses $q$ only as a power of two greater
than one. In particular the binary changes of variables and
the centered-coefficient comparison there do not use the
hypersurface lemma. The following separates the images.

For $\ell\ge3$ the divisors themselves have distinct coordinate
supports. Each maps to its image with separable degree two by
the within-divisor calculation. Shift any two indices until both
are below $L$, possible since there are at least three positions.
For $i<L$, projection from $C_i$ to the first $L$ target coordinates
has total field degree
$$
2(m-1)m^i.
$$
Solve $\alpha(z_i)=a_i$ first, of degree $2(m-1)$, then set
$z_{i+1}=\beta(z_i)$. Each earlier row solves a monic degree-$m$
equation backwards, and each later row up to $L-1$ gives a linear
equation forwards. At each step a new independent target parameter
is adjoined, so these are full field degrees, including inseparable
parts. If two image closures agreed, the ratio of these degrees
would be a power of two since the respective degrees onto that
image have separable part two. Distinct indices give a positive
power of the odd integer $m$ or its reciprocal, impossible. This is the
degree comparison used in [the three-row descent](../odd-degrees.md).

For $\ell=2$ parametrize $C_0$ by $Z=z_0$. Its image is
$(\alpha(Z),F_{Z^q}(\beta(Z)))$. The only zeros of $\alpha$
are $0,1$, each of order $m-1$. At zero the second coordinate
has order $\min(q,m(m-1))$, since $\beta(Z)+1$ has order $m-1$
and $h(\beta(0))=1$. Equality of the competing orders is impossible
since $m>1$ is odd. Translation gives the same calculation at one.
Hence on the normalization of this image, at every place over
the origin the ratio of orders of the second coordinate to the
first is
$$
\rho=\min(q,m(m-1))/(m-1).
$$
Passing down from the parametrization preserves this ratio. On
the image of $C_1$ the ratio is $q/\rho$ by the shift. These
differ unless $q=(m-1)^2$ or $q=m^2$. The latter is impossible.
The former gives exactly the positive exception in the table.
Outside it the images are distinct, so the divisors are distinct
as well.

With this replacement the local ramification, finite-inertia
and lifting arguments of the positive proof apply unchanged to
the ordered map $H$. They use $q$ as a power of two greater
than one. The special case $L=1$, $q=m(m-1)+2^{v_2(m-1)}$
cannot occur for even $j$, since this $q$ lies strictly between
$(m-1)^2$ and $m^2$.

### Negative $j$

For $L\ge2$ the local invariant separation argument of the
reverse-shift proof uses two independent parameters and requires
no coprimality. For $L=1$ the parity of $|j|$ is used to show
that $F_\zeta$ and
$$
J_\zeta(Z)=h(Z)^q/(Z+\zeta^q),\qquad h(\zeta)=0,
$$
generate $k(Z)$. For even $|j|$ we have $q\ge4$. A proper
subfield would give a common polynomial right factor of degree
$d>1$ by Lüroth's theorem and the common unique pole at infinity.
Then $d$ divides $m$ and $q(m-1)-1$, hence $q+1$. The zeros of
$J_\zeta$ have order $q$ except for $\zeta^q$ of order $q-1$.
If the fiber of the right factor through $\zeta^q$ has only one
point, $d\mid q-1$, impossible since $\gcd(q-1,q+1)=1$.
Otherwise the corresponding outer zero has multiplicity dividing
both $q$ and $q-1$, so is simple. That fiber then has degree
at least $2q-1>q+1$, also impossible. The rest of the separation,
transitivity and lifting proof uses no parity restriction. This
also gives a shorter field-generation step whenever $q\ge4$.

## The unreduced positive exception

Take $\ell=2$, $m=p+1$ with $p=2^e\ge2$ and $q=p^2$. For a moving
position $b$ satisfying $2b\equiv2e\pmod n$, odd $n$ forces
$b\equiv e\pmod n$. Then $m+2^b$ represents the Gold power
$2^{e+1}+1$, which is APN precisely when $\gcd(e+1,n)=1$.
For $n=2h$ there is also the solution $b\equiv e+h\pmod n$.
It gives $X N(X)^p$ with $N$ the norm to $\mathbb F_{2^h}$.
For $0<e<h$ the [norm argument](../moving-bit/all-degrees.tex)
excludes APN on this second solution.

For the generic factorization in the two-row chain put
$Y=y_1$, $u=s+t$, $D=u^p+u$, $v=u^2+u$ and
$$
\delta=X+s^p,\qquad \epsilon=Y+t^p,\qquad W=\delta+\epsilon .
$$
Here $h(Z)=Z^p+Z+1$. Direct expansion gives
$$
F_{s^q}(X)+F_X(s)^p=\delta^{p+1}+\delta,\qquad
F_X(s)=s^{2p}+s+1+\delta h(s).
$$
Use the same identities at $(t,Y)$ and $F_X(s)=F_Y(t)$. Then
$$
C(X)=\delta^{p+1}+\epsilon^{p+1}+W,\qquad
\delta=d+\lambda W,\quad
d=\frac{u^{2p}+u}{D},\quad \lambda=\frac{h(t)}D .
$$
The affine coordinate $W$ has nonzero slope $D/h(t)$ in $X$.
Consequently
$$
C=W\big((d+1)^p+d W^{p-1}+h(\lambda)W^p\big).
$$
The second factor has nonzero constant and degree $p$. To prove
its irreducibility put $w=1/W$, $z=(d+1)w+\lambda$ and
$A=v z+t$. Dividing the second factor by $W^p$ gives the equation
$$
(d+1)^p w^p+d w+h(\lambda)=0.
$$
Since $(d+1)D=v^p$, the equation in $z$ is
$z^p+(d/(d+1))z=h(t)/v^p+1$. Equivalently
$$
A^p+B A=(1+B)t+1+v^p,\qquad
B=\frac{u^{2p}+u}{v},\qquad 1+B=\frac{D^2}{v}\ne0.
$$
This is irreducible of degree $p$ in $A$ over $k(u,t)=K$.
Indeed the equation is linear in $t$ with a nonzero constant
coefficient of $t$ over $k(u)$, hence defines a prime ideal in
$k(u)[A,t]$, and it is monic in $A$. The derivative in $A$ is
$B\ne0$. The invertible fractional-linear changes preserve root
fields, proving the claimed separable factorization.

## Why the degree-nine experiment can fluctuate

For $(m,j,\ell)=(9,3,2)$ we can identify the entire geometric
Galois group of the closing polynomial independently of the
monodromy input above.

**Claim.** Over $\mathbb F_8(s,t)$ and over $k(s,t)$ this group
is $\mathrm{PGL}_2(8)$ acting on nine points. Over $\mathbb F_2(s,t)$
the arithmetic group is $\mathrm{P}\Gamma\mathrm L_2(8)$, with
constant field $\mathbb F_8$ in the splitting field.

**Proof.** Since $F_c$ and its affine substitutions have exponents
among $0,1,8,9$, write
$$
C(X)=aX^9+bX^8+cX+d,\qquad X^8=\frac{cX+d}{aX+b}.
$$
The nonvanishing of $a$ and $ad+bc$ follows, for example, from
either row of the table below. The second identity therefore holds
on the nine distinct projective roots. Their cross-ratios equal
their eighth powers by invariance under the fractional-linear map.
Normalize three ordered roots to $\infty,0,1$. The other six
coordinates are exactly $\mathbb F_8\setminus\{0,1\}$. In particular
the splitting field over $\mathbb F_2(s,t)$ contains $\mathbb F_8$,
and transformations fixing $\mathbb F_8$ act through
$\mathrm{PGL}_2(8)$ by preservation of cross-ratios.

Here are two good specializations over $\mathbb F_{4096}$, using
binary polynomial encoding modulo $Z^{12}+Z^6+Z^4+Z+1$.
The script [census.py](census.py) checks the factor degrees.

| $s$ | $t$ | $(a,b,c,d)$ | Factor degrees |
|---:|---:|---|---|
| 2003 | 2943 | $(1383,561,626,827)$ | $1,1,7$ |
| 1852 | 1959 | $(217,3012,426,2674)$ | $9$ |

On the parameter open where coefficients are defined and
$a(ad+bc)\ne0$, the monic normalization gives a finite étale
root cover. Frobenius at a point has the displayed cycle type
in the arithmetic group over $\mathbb F_8$. For example the
finite étale cover ordering all nine roots splits into connected
components corresponding to generic Galois orbits of orderings.
Frobenius preserves each component defined over $\mathbb F_8$,
giving precisely this inclusion of cycle types.

The group is transitive by the nine-cycle. The stabilizer of a
point fixed by the seven-cycle is either transitive on the other
eight points or fixes the second fixed point too. In the latter
case the point stabilizers of the two fixed points coincide by
transitivity. Equality of point stabilizers defines an invariant
partition, and the equivalence class of the chosen point would have
size exactly two by the seven-cycle. This cannot divide nine.
Thus the group is doubly transitive and its order is divisible by
$9\cdot8$ and by $7$, hence by $504=|\mathrm{PGL}_2(8)|$.

The geometric subgroup is normal with cyclic quotient arising
from the constants. But $\mathrm{PGL}_2(8)=\mathrm{SL}_2(8)$
is perfect. Indeed squares cover $\mathbb F_8^*$ and the scalar
center of $\mathrm{SL}_2(8)$ is trivial. Elementary upper and lower
unipotents generate by elimination and are commutators with a
diagonal matrix $\operatorname{diag}(a,a^{-1})$, $a^2\ne1$,
since the parameters are rescaled by $a^{\pm2}$. This proves the
geometric assertion. Allowing automorphisms of $\mathbb F_8$ acts
on the normalized cross-ratios by Frobenius. All three actions on
constants occur because the splitting extension is normal. This
gives the full semilinear group and exactly the stated constant
field.

**Consequence for random specializations.** As $r\to\infty$ along
either indicated range, the proportions of good ordered pairs over
$\mathbb F_{2^r}$ with each number of roots in that field tend to

| Range | 0 | 1 | 2 | 3 | 9 |
|---|---:|---:|---:|---:|---:|
| $3\mid r$ | $224/504$ | $63/504$ | $216/504$ | 0 | $1/504$ |
| $3\nmid r$ | $1/3$ | $1/2$ | 0 | $1/6$ | 0 |

For $3\mid r$, any element fixing three points is the identity.
For $3\nmid r$, conjugate any two fixed points to $0,\infty$.
The map becomes $x\mapsto c x^{2^i}$ on $\mathbb F_8$, $i=1,2$.
It has exactly one nonzero finite fixed point since
$\gcd(2^i-1,7)=1$. These restrictions on possible root counts
are exact at every good specialization. For the limiting
probabilities the covers marking one, two or three ordered
distinct roots are geometrically irreducible by triple
transitivity. By Lang–Weil each has $2^{2r}+O(2^{3r/2})$ rational
points, as does the parameter open. Thus the first three falling
factorial moments tend to one. Solving for the supported
probabilities gives the table.

Both limiting means are one. The error constants in this argument
are unspecified. In particular the limits do not predict a small
error at $r=12$. The [finite census](survey.md) tests that field
directly.
