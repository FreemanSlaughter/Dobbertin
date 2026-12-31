# Double transitivity at a critical intersection

This note reviews the last family in Freeman Slaughter's quadratic
classification at `32ce7575f662217f722bd6c1adfff2cea90d8781`. It gives
a local strengthening of `quadratic/grid.tex` and extends its argument
to some of the cases treated separately in `quadratic/one.tex`. The
new conclusion concerns the permutation group of a **completed local
map**. The classification in the cited revision already gives the
global stability conclusion for the examples below.

The main point in the review is the compatibility of two orders of
specialization. I found no obstruction to the common labels in
`grid.tex`. Working with the complete local ring at the original
intersection gives a way to see why they suffice. Its entire local
fiber has the size of the grid, and the two permutation actions
together are doubly transitive on this fiber. The ramified subsets
can then be read off at the two height-one primes of the original
completed ring. There is no need to transport a chosen pair of roots
between two iterated completions.

## Statement and scope

Work over $k=\overline{\mathbb F}_2$. Let $u,j$ be positive integers
and set
$$
 U=2^u,\qquad T=2^j,\qquad e=2T^2,\qquad
 g=\gcd(u,2j+1),\qquad l=U+1 .
$$
Assume
$$
 g>1,\qquad q>0,\quad q\mid\frac{e-1}{2^g-1},
 \qquad r\in\mathbb Z\setminus\{0\},\quad v_2(r)=u .
$$
In particular $g$ is odd and at least three, $q$ is odd and $U\ge8$.
With $\theta=\sqrt2$ consider the ratio
$$
 \alpha=1+\frac rq(1-T\theta),\qquad
 L=1-\frac{r(e-1)}q .
$$
Here $L$ is an odd integer different from one. We allow negative powers
on tori. The focus is the positive irrational case, including every
$r<0$.

**Proposition for review.** At the centers constructed below, the
ordered secant map after quotient by simultaneous scaling has local
degree $l^2$. The Galois action on the $l^2$ sheets over the fraction
field of the completed target local ring is doubly transitive.
In particular, over that field the algebra of ordered pairs of
distinct local sheets is a field. The global geometric orbit containing
these pairs is shift-stable, and $\alpha$ has a stable regular
collision component.

In `quadratic/grid.tex` one has $u\mid2j+1$, $q=(e-1)/(U-1)$ and
$r=-U$. The hypotheses above allow a proper common divisor $g$ of
$u$ and $2j+1$, smaller denominators and other odd multiples of $U$.
For instance, $(u,j,q,r)=(6,4,73,-192)$ gives $L=1345$, below
$U^2-U+1=4033$, the first exceptional index of `quadratic/one.tex`.
Section 5 also allows denominators giving nonintegral $L$. We give
separate finite stability certificates for both examples at the end.

The inputs concerning secants are the quotient description in
`quadratic/quadratic.tex` and the orbit criterion in
[Periods of secant components](../../../periods/cosets.tex), with its
[image-torus reduction](../../../periods/torus.tex). To inspect the
upstream revision even in a checkout based on an earlier commit, use

```sh
git show 32ce757:quadratic/grid.tex
git show 32ce757:quadratic/one.tex
git show 32ce757:quadratic/classification.tex
```

## 1. The two local equations

Use the raw pair $P_0=q+r-rT\theta$, $Q_0=q$. A monomial $a+b\theta$
on the parameter torus sends $(z,w)$ to the two entries
$(z^a w^b,z^{2b}w^a)$. Use the **image** torus of all four entries
for $P_0,Q_0$. The kernel of the parametrization is contained in
$\mu_q^2$ and is finite étale. Both the raw parametrization onto its
image and the projection of the image to the two denominator entries
are odd isogenies. One may therefore compute in the raw coordinates
at a chosen lift without adding sheets to the local calculation.

Choose $a\in\mathbb F_{2^g}\setminus\mathbb F_2$, $b=a^{2T}$.
Then $a^U=a$, $b^U=b$ and $b^T=a$. There are $\xi,\zeta\in\mathbb F_e^*$
with $\xi^q=a$ and $\zeta^q=1+a$, because $\mathbb F_{2^g}^*$ is
contained in the image of the $q$th power on $\mathbb F_e^*$.
Use the two raw points
$$
 (\xi,\xi^{2T}),\qquad (\zeta,\zeta^{2T}).
$$
At each point the numerator entries agree with the denominator
entries, by $\xi^e=\xi$ and $\zeta^e=\zeta$. Both lists of sums are
$(1,1)$. The center is distinct from its reversal since $a\ne1+a$.

Normalize the two denominator sums to one. This is an étale slice
for simultaneous scaling by the image torus, on source and target,
since the projection to denominator entries is étale. More explicitly,
normalizing amounts to choosing a preimage in that torus of the
inverse denominator sums. Locally at the chosen lift there is a unique
such choice through the identity. Denote the denominator entries of
the first summand by $X,Y$ and those of the second by $1+X,1+Y$.
The normalized numerator sums are $1+s,1+t$. At the center put
$x=X-a,\ y=Y-b$.

The first summand has numerator entries
$$
 X(Y^T/X)^{-r/q},\qquad Y(X^{2T}/Y)^{-r/q}.
$$
Indeed taking $q$th powers gives the two monomial identities, and
the units in parentheses are one at the center. We take their
unique formal $q$th roots with constant term one. The analogous
formulas apply to the other summand.

With $H=x+y^T$, $K=y+x^{2T}$ this gives
$$
 \begin{aligned}
 s&=H^U\big(c x+O(x^2,H^U)\big),&
 c&=1/(a(1+a)),\\
 t&=K^U\big(d y+O(y^2,K^U)\big),&
 d&=1/(b(1+b)).
 \end{aligned} \tag{1}
$$
The $O$ terms belong to the indicated ideals. For example
$(1+H/X)^{-r/q}=1+(H/X)^U+O(H^{2U})$ because $-r/(Uq)$ has odd
numerator and odd denominator. The coefficient of $H^U$ in the sum
is $X^{1-U}+(1+X)^{1-U}$. Its value at $a$ is zero and its
derivative there is $a^{-U}+(1+a)^{-U}=c$. This calculation does
not require $r=-U$.

## 2. All local sheets have common labels

Put $R=k[[s,t]]$, $B=k[[x,y]]$, $F=\operatorname{Frac}R$.
The initial forms of $s,t$ for ordinary total degree in $x,y$ are
$c x^l,d y^l$ by (1) and $T\ge2$. Hence $R\to B$ is injective and
$B$ is free of rank $l^2$ over $R$ with basis $x^i y^h$,
$0\le i,h<l$. Indeed the leading monomials of
$s^v t^w x^i y^h$ run once through all monomials of $x,y$ with
nonzero scalar factors. Successive subtraction by increasing total
degree converges and uniqueness follows in the least differing degree.
In particular $B\otimes_R F$ is a field. The degree is odd, so the
extension is separable.

The resulting sheets are a subset of the original generic ordered
secant sheets. For detail, the local equations define a quasi-finite
map at the center since $(s,t)$ is primary there after completion.
In particular, all source coordinates used above are algebraic
functions of the target on the generic fiber. The local embeddings
restrict to embeddings of the generic source field, and distinct
ones are distinguished by $x,y$ in the normalized chart, since the
displayed basis spans $B$ over $R$. Here the normalization uses
the chosen target lift. Given a generic quotient sheet and that
target lift the ordered summands are recovered uniquely by scaling
in the image torus. Thus distinct normalized sheets cannot coalesce
under passage to the quotient. Reversal sends the center to the
other center. In the series realization below it changes the
constant terms, so no two local sheets are reversals. A permutation
obtained by a field extension of $F$ acts through a subgroup of the
local Galois group and extends on the original sheets to a global
geometric permutation over $k$.

For the two actions use Slaughter's substitution with independent
parameters $A_0,B_0,M,N$,
$$
 \begin{array}{ll}
 s=c(M^T N)^l A_0,& x=M^T N X_0,\\
 t=d(M N^{2T})^l B_0,&y=M N^{2T}Y_0 .
 \end{array} \tag{2}
$$
It embeds $R$ into $\overline{k(A_0,B_0)}[[M,N]]$, since the two
target monomials have exponent determinant $l^2(e-1)\ne0$.
Divide the two equations by $c(M^T N)^l$ and $d(M N^{2T})^l$. Then
the residual equations modulo $(M,N)$ are $X_0^l=A_0$,
$Y_0^l=B_0$. Indeed
$$
 H=M^T N(X_0+N^{e-1}Y_0^T),\qquad
 K=M N^{2T}(Y_0+M^{e-1}X_0^{2T})
$$
and the two remainders in the parentheses in (1), divided by
$M^T N,M N^{2T}$ respectively, vanish modulo each of $M,N$.
The residual roots are simple. Hensel lifting gives $l^2$ distinct
solutions in the common two-variable series ring, with labels
$$
 (\omega,\eta)\in\mu_l^2,\quad
 (X_0,Y_0)\bmod(M,N)=(\omega A_0^{1/l},\eta B_0^{1/l})
$$
for fixed choices of the two roots. These are **all** the local sheets
by freeness. Thus one can read the full local action in either order
of completion without making any claim about the remaining global
sheets.

## 3. Two permutations on the same grid

Reduce first at $M=0$. We get
$$
 Y_0^l=B_0,\qquad X_0(X_0+N^{e-1}Y_0^T)^U=A_0.
$$
Over $k(N,B_0^{1/l})(A_0)$ the polynomial in
$Z=X_0/(N^{e-1}Y_0^T)$ is the same for every $\eta$,
$$
 Z(Z+1)^U=\frac{A_0}{N^{(e-1)l}B_0^T}.
$$
It is separable and transitive since the right-hand side is a free
parameter and the polynomial map has degree $l$. At zero the map
has one simple point and one totally ramified point of index $U$,
both rational over the coefficient field. Thus inertia fixes one
root and acts transitively on the other $U$, giving double
transitivity.

To justify simultaneous labeling, take the $M$-constant terms in
the common series ring. They give the $l$ roots of this last
polynomial in the Laurent series field in $N$ with coefficients
in $\overline{k(A_0,B_0)}$. Their leading terms are
$$
 N^{1-e}\frac{A_0^{1/l}}{(B_0^{1/l})^T}
 \frac{\omega}{\eta^T}.
$$
For each $\eta$ these terms distinguish all roots. Thus the
same ratio of labels on different rows denotes the same root.
The residual automorphisms extend coefficientwise in the
**outer** variable $M$ and fix the image of $R$. More precisely,
the residual roots generate a finite splitting field over
$k(N,B_0^{1/l})(A_0)$ in the indicated Laurent series field.
The normalized equations after (2) have coefficients in that
base field as series in $M$, since each coefficient uses only
finitely many terms of (1). All lifting takes place over this
finite splitting field by simple-root Hensel uniqueness. This
gives a doubly transitive group on $\omega/\eta^T$ acting the
same way on every row, fixing $\eta$.

With $N=0$ first the two equations become
$X_0^l=A_0,\ Y_0(Y_0+M^{e-1}X_0^{2T})^U=B_0$.
The corresponding action is doubly transitive on
$\eta/\omega^{2T}$ and fixes $\omega$. Both actions are on the
labels of the original two-variable series, so they belong to
the same local permutation group.

**Double transitivity on the full grid.** These groups together
are transitive since they can move along any row or column.
Write the two labels additively as $i,h\in\mathbb Z/l$. In the
stabilizer of $(0,0)$, the first group is transitive on
$$
 R_h=\{(i,h):i\ne Th\}
$$
for each $h$, by its double transitivity on the ratio. Similarly
the second is transitive on $C_i=\{(i,h):h\ne 2Ti\}$.
The only point omitted by both families is the origin. Indeed
the two equalities would give $(e-1)i=0$, and
$\gcd(e-1,l)=1$. A common odd prime divisor would make the
order of two both odd (dividing $2j+1$) and even (because
$2^u$ would equal minus one).

Each $R_h$ meets at least $l-2$ of the sets $C_i$ and conversely,
since $2T$ and $T$ are units modulo $l$. The bipartite incidence
graph is connected as $l-2>l/2$. This proves transitivity of the
point stabilizer on all remaining points. The field assertion of
the proposition follows by the Galois correspondence for finite
separable algebras. No assertion of double transitivity on the
whole global fiber is required.

## 4. Why the global orbit is stable

Let $\mathcal O$ be the single global geometric orbit containing
the ordered pairs of distinct local sheets. It remains to identify
one of its pairs with a shifted pair in the same orbit.

At the height-one prime $H=0$ of $B$ the order of $s$ is exactly
$U$, since the residual coefficient in (1) there starts with
$c y^T$ as a series in $y$. The order of $t$ along the curve
in its parameter $y$ is $l$, with leading coefficient $d$.
Thus the prime contracts to $(s)$ in $R$ and its residue extension
$k((y))/k((t))$ has degree $l$ and is separable. At the prime
$K=0$ the two assertions hold with the roles interchanged.

Here is the link to ramified rows of the generic cover. Localize
$R$ at $(s)$ and complete, giving $k((t))[[s]]$. Since $B$ is
finite and normal its base change to this completion splits into
the completions at the primes above $(s)$. The factor at $H$
has index $U$ and residue degree $l$ by the preceding calculation.
After separating the residue embeddings it gives $U$ generic
sheets at each of the resulting centers. Concretely one can solve
the $t$ equation for $y$ as a series in $H$ at such a center,
since the residue derivative in $y$ is nonzero. The other
equation is $s=H^U$ times a unit. Weierstrass preparation gives
degree $U$, and generic separability was proved above. All these
sheets come from $B$, so all their distinct pairs belong to
$\mathcal O$. The same argument at $(t)$ supplies a row of
$U$ sheets from $K=0$.

On the first curve write $Z=Y$, so $X=Z^T$. The numerator
entries of the first summand are $(Z^T,Z^L)$, those of the
second are $((1+Z)^T,(1+Z)^L)$. Indeed $Z^{L-1}$ is the required
root of $Z^{-r(e-1)}$ and has value one at $Z=b$ since
$2^g-1\mid L-1$. Thus
$$
 s=0,\qquad t=F_L(Z)+1,\qquad F_L(Z)=Z^L+(1+Z)^L .
$$
Here $Z$ is transcendental since $t$ is. With the other curve
write $Z=X$, so $Y=Z^{2T}$. The entries are $(Z^L,Z^{2T})$
and their companions. The target is
$s=F_L(Z)+1,\ t=0$. The denominator entries in this second
description are $(Z,Z^{2T})$.

The shift on normalized coordinates sends $(X,Y)$ to $(Y,X^2)$
and $(s,t)$ to $(t,s^2)$. It carries the first generic center
to the second description with the **same** $Z$, including both
numerator entries. The value of $Z$ need not lie on the same
formal branch through the original closed center. To compare
the rows, both descriptions of the second center have coefficients
in the rational field $k(Z)$ with $Z$ transcendental. Identify
these two copies of $k(Z)$ over $k$, and use the same transverse
parameter. The completed equations at an indicated generic
point depend only on those entries, by the odd-root formulas
for the torus with their specified values at that point.
Consequently the two rows give the same geometric pair orbits.
In more detail, extending the coefficient-field identification
to the algebraic closures of the transverse Laurent series fields
acts on the normalized generic sheets over the identified targets.
Any two identifications of the generic splitting field differ by a
geometric Galois permutation. The change of transverse parameter
$s\mapsto s^2$ under shift is purely inseparable and changes no
separable sheet actions. The $U$ distinct shifted roots therefore
exhaust the second row, which also has size $U$.

It follows that the shift sends a pair of $\mathcal O$ into
$\mathcal O$. By the orbit criterion the ratio is stable.
This argument needs neither uniqueness of all ramified points
over a target value nor separation from other boundary branches.

## 5. A larger set of denominators

**Corollary.** Keep $g>1$ and $v_2(r)=u$. Replace the divisibility
hypothesis on $q$ by the following condition for a positive odd $q$.
There exists $a\in\mathbb F_{2^g}\setminus\mathbb F_2$ for which both
$a,1+a$ are $q$th powers in $\mathbb F_e^*$. The local conclusion
holds at the corresponding centers, and the ratio is stable.
A sufficient condition, giving every such $a$, is
$$
 \gcd(q,e-1)\mid (e-1)/(2^g-1).
$$
In particular every odd $q$ coprime to $e-1$ works.

**Proof.** The sufficient condition is the subgroup inclusion in
the cyclic group $\mathbb F_e^*$. The two lifts $\xi,\zeta$ now
exist by hypothesis. Sections 1–3 and the discrete valuation calculation in
Section 4 use no other property of $q$ except oddness. One must
change the generic row identification because $L$ can be a
nonintegral rational number. Set $D=q-r(e-1)$, an odd integer.
Use the Fermat curve
$$
 v^q+w^q=1,\qquad Z=v^q,\qquad 1+Z=w^q.
$$
The projective closure is smooth by oddness of $q$ and irreducible
by Bézout, since two different components would meet. This includes
the line when $q=1$.

On the horizontal divisor $H=0$, take the unique formal roots of
$Y,1+Y$ lifting $\xi^{2T},\zeta^{2T}$, respectively. These are $v,w$.
The first summand's denominator entries are $(Z^T,Z)$, and its
numerator entries are $(Z^T,v^D)$. For the second summand use
$1+Z$ and $w$. In fact $(v^D)^q=Z^D$, and $v^D$ specializes to
$b$ at the center because the chosen lift lies in $\mathbb F_e^*$.
This agrees with the unique root in the normalized chart.

On the vertical divisor $K=0$ take the roots of $X,1+X$ lifting
$\xi,\zeta$. The denominator entries of the first summand are
$(Z,Z^{2T})$, and the numerator entries are $(v^D,Z^{2T})$.
Again use $1+Z,w$ for the other summand. In both cases the free
target parameter is $v^D+w^D+1$ and is nonconstant by the order
$l$ computation above. The two copies of $(v,w)$ therefore give
generic points of the **same irreducible curve** over $k$.
After identifying these function fields the shift on the first
center gives precisely the second center as before. The argument
with the transverse parameter in Section 4 now applies over
$k(v,w)$, proving the corollary.

For example $(u,j,q,r)=(3,1,3,-8)$ gives
$\alpha=(-5+16\theta)/3$ and $L=59/3$. This lies in the range
treated by `quadratic/repeatedthird.tex` in the cited revision.
The corollary gives the stronger local permutation conclusion for
it.

## 6. Independent checks

Run `python3 -B check.py` here. The [script](check.py) checks
11,520 weighted series comparisons over $\mathbb F_8$ for
$(u,j,q,r)=(3,1,1,-8),(3,4,73,-8),(6,4,73,-192),(3,4,73,24)$
and $(3,1,3,-8)$.
It expands the two unit powers directly along all slope pairs
with weights $(1,1),(T,1),(1,2T)$ through the relevant leading
degrees. It also checks connectivity of the stabilizer sets for
the sampled grids. These checks do not establish the formal
specialization or Galois arguments.

For an independent certificate in the example with $u=6$, the raw
and primitive presentations are
$$
 \frac{-119+3072\theta}{73}=\frac{-183+382\theta}{9-2\theta},
$$
with common factor $9+2\theta$. The primitive invariants are
$E=-119,\ \Delta=-3072$. The [positive degree bound](../../../projective/projective.tex)
is $(E^2+2\Delta^2-1)/2=9\,444\,264$ on the unordered degree.
The script checks the following collisions. Entries $x,y$ give
one input from each pair in direction one. Field elements are
binary polynomial coefficients, low bit first, and the modulus
is $X^n$ plus the listed tail.

| $n$ | Tail | Exponent | $x$ | $y$ |
|---:|---:|---:|---:|---:|
| 11 | 5 | 897 | 26 | 38 |
| 13 | 27 | 7629 | 104 | 106 |
| 17 | 9 | 8976 | 88 | 700 |
| 19 | 39 | 287279 | 1208 | 1468 |
| 23 | 33 | 976754 | 252 | 9958 |
| 29 | 5 | 67568512 | 9330 | 22476 |

The moduli are irreducible, both denominators are units in the
indicated exponent rings, and each collision has four distinct
nonzero inputs with slopes not all equal. The product of the six
primes is $30\,808\,063$. It exceeds the degree bound, certifying
stability for this example by the [prime-product theorem](../../../periods/torus.tex)
independently of the local proof.

For the fractional example $(-5+16\theta)/3$, the primitive
invariants are $E=-15,\Delta=-48$. Three regular collisions suffice.

| $n$ | Tail | Exponent | $x$ | $y$ |
|---:|---:|---:|---:|---:|
| 11 | 5 | 1022 | 86 | 182 |
| 13 | 27 | 681 | 262 | 290 |
| 17 | 9 | 2729 | 1702 | 1896 |

Here the prime product $2431$ exceeds the unordered degree bound
$2416$. The same verifier checks this certificate.
