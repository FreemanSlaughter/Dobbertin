# Vertical cuts and the critical locus

**Verdict.** I find the vertical estimate of
[Babb and Gemini](https://git.cypherstack.com/math-research/dobbertin/src/commit/f39e68081c7f9b870c53338229435c1764dffc1c/inquiries/babb-gemini/quartic-vertical/vertical.tex)
valid. There is a small extension. Keep $n>\ell>1$ and
$\gcd(\ell,s)=\gcd(\ell,n)=1$. For the vanishing of the extra
traces one may replace $\gcd(n,3s)=1$ by
$$
                  g=\gcd(n,s)\text{ odd},\qquad 3\nmid n/g. \tag{1}
$$
These are exactly the conditions for absence of simultaneous
critical fixed points. When they fail the support argument alone
does not decide the trace. For progression steps prime to $n$ we
have $g=1$, so this extension does not shrink the list of open primes.

Below is a proof covering the seven [numerical cases](../progressions/followup/vertical.csv)
without assuming the vertical estimate. All have $\ell\ge6$. At
shorter lengths one can use the separate stable-component proof of
[Four-term progressions](https://git.cypherstack.com/math-research/dobbertin/src/commit/f39e68081c7f9b870c53338229435c1764dffc1c/inquiries/babb-gemini/quartic-progressions/progressions.tex).
The trace and projection arguments work in both ranges. We use the
standard geometric results identified below and in the
[review of specialization](geometry.md).

## Incidence, dimension and a third component

Over $k=\overline{\mathbf F}_2$, let each list satisfy
$X_{i+\ell}=X_i^2$. Write $D$ for the left shift, $R=D^n$, $q=2^n$ and
$$
 f_i(X)=\prod_{h=0}^3 X_{i+hs}+\prod_{h=0}^3(1+X_{i+hs}),\qquad
 V=\{(X,Y): f(X)=f(Y)\}.
$$
Thus $D^\ell$ is squaring, $R^\ell$ is the $q$th power, and the
Jacobian of $f$ is triangular with diagonal
$$
 H_i(X)=\prod_{h=1}^3 X_{i+hs}+\prod_{h=1}^3(1+X_{i+hs}).
$$
Even if a slot repeats modulo $\ell$, its wrapped occurrences have
zero derivative. Since $H_i(0)=1$, the étale open is dense.

Here are details of the dimension argument from
[the purity lemma](https://git.cypherstack.com/math-research/dobbertin/src/commit/f39e68081c7f9b870c53338229435c1764dffc1c/inquiries/babb-gemini/quartic-progressions/purity.tex).
Use vertices $P_i=(X_{is},1+X_{is},Y_{is},1+Y_{is})$ in the projective
plane $\sum P_{ij}=0$ in $\mathbf P^3$, with $P_{i+\ell}=P_i^{2^s}$.
This is a permutation and separate powers of two onto the affine
chart, hence preserves dimension on reduced loci. The equations are
$P_i\cdot V_i=0$ for the componentwise product
$V_i=P_{i+1}P_{i+2}P_{i+3}$. Stratify by the zero entries and by
whether $V_i$ is zero, a nonzero constant vector, or neither.

A vertex with $z_i>0$ zero entries supplies $z_i$ pivots, at most
two. At a zero-free vertex, a nonconstant $V_i$ gives one pivot,
since the hyperplane form restricts nontrivially to the plane and
vanishes on the vertex. The other derivatives are at later vertices.
For zero-free $P_i$ with $V_i$ a nonzero constant, the three successors
are zero-free. The condition on the projective class of $V_i$ gives
two pivots at $i+1$ by invertible diagonal scaling on that plane,
provided $i+1<\ell$. This replaces at most one pivot already counted.
The successors are distinct for distinct missing rows. Rotate so
the last index does not need this replacement, using the shift
homeomorphism. If every index needs it, $2(\ell-1)\ge\ell$ suffices.

For zero-free $P_i$ with $V_i=0$ the successors cover four zeros
in distinct coordinate positions. Match each such deficit to a
second pivot at a successor with two zeros. A consecutive pair
of deficits forces two double-zero vertices immediately after it.
There is no run of three deficits. For an isolated deficit, take
the first double-zero successor. If the next deficit is two or three
steps ahead there must already be a double zero before it. Thus
each assignment precedes the next group and there is no reuse.
At length two a single distinct other vertex cannot cover four
zeros. At length three both other vertices must have two zeros.
These replacements are disjoint from the earlier ones because
their target vertices have zeros. All chosen pivots are triangular
in vertex order. This proves the upper dimension bound on each
stratum. The number of defining equations gives the reverse bound
on each component, so $V$ is a pure local complete intersection
of dimension $\ell$.

Both $Y=X$ and $Y=X+1$ are components and stable. For $\ell\ge6$
choose $b\equiv1\bmod3$ with $bs\equiv\pm r\bmod3\ell$ and
$2\ell/3<r<\ell$. Multiples $(1+3j)s$ run through one class modulo
three. For $\ell\ge10$ the interval has length greater than three.
For $6,9$ take $r=5,7$ respectively with a suitable sign.
For $7,8$ the interval contains both types of residue up to sign.
Let $a_0,a_1,a_2$ be the roots of $Z^3+Z+1$ in squaring order.
Put $X=0$, $Y_i=a_{\lfloor bi/\ell+\theta\rfloor\bmod3}$.
Each row sees the three colors, since the circular gaps of its four
arguments on a circle of length three are $r/\ell$ three times and
$3-3r/\ell$ once, all less than one. Both products on the three
colors are one, giving $f_i(Y)=1$. In a row at most one argument
jumps at once. Indeed no multiple $j r/\ell$ for $1\le j\le3$
is an integer. Whenever one changes, the other three must already
contain all colors since each adjacent configuration does.
The jumping entries may therefore be varied freely to join adjacent
configurations, keeping an unchanged nonbinary entry. These joins
are in the smooth locus $H_i(X)\ne0$ off the two sections.
The shift sends $\theta$ to $\theta+b/\ell$. Disjointness of the
components on this smooth open puts the configurations on one
stable component. Thus the number $c$ of $R$-fixed components is
at least three.

## Filtering and the higher perverse terms

Use middle perversity, with $\mathbf Q_\lambda$ or $\mathbf F_\lambda$
coefficients at an odd prime. In the trace calculation use the former.
Let $\mathcal T$ be alternating trace retaining only the algebraic
eigenvalues whose conjugates all have absolute value at most $\sqrt q$.
This is additive in equivariant triangles, by generalized eigenspaces.
The rule is invariant under multiplication by roots of unity.

For clarity, the filtering step from
[the cyclic estimate](https://git.cypherstack.com/math-research/dobbertin/src/commit/f39e68081c7f9b870c53338229435c1764dffc1c/inquiries/babb-gemini/quartic-cycle-bound/cycle.tex)
can be proved as follows. Compactify in a product of projective planes,
one per coordinate pair. Every positive iterate of $R$ has finite
fixed set by its $\ell$th power, preserves the boundary in both
directions, and contracts at each fixed point since $n>\ell$.
Apply [Varshavsky, Theorem 2.1.3](https://arxiv.org/pdf/math/0505564)
to the graph and extension by zero. Top trace for $R^a$ is $q^a$
times the number of fixed components, by taking degrees of the
$\ell$th power on the fixed components. One can remove the singular
and intersection loci and the first $\ell$ inverse translates of their
union to compute top cohomology on invariant disjoint smooth opens.

The lower signed power sums are integers for all $a>0$.
A Vandermonde system makes signed multiplicities constant on
Galois orbits. By [Deligne, Weil II, 3.3.1](https://www.numdam.org/item/PMIHES_1980__52__137_0/)
the common modulus on such an orbit is $\rho=2^{nw/(2\ell)}$
with integral $w<2\ell$. For a nonzero orbit sum, division by the
sum of inverses gives the rational number $\rho^2$, so $\ell\mid w$
by $\gcd(n,\ell)=1$. Thus $w\le\ell$, and the other orbits have
sum zero. We have proved
$$
 \mathcal T(R\mid R\Gamma_c(V))=\#\operatorname{Fix}(R|V)-cq.
$$

Write $B=\mathbf A^\ell_X$, $\pi:V\to B$,
$K=R\pi_!\Lambda[\ell]$, $P_j={}^{p}H^jK$. By affine vanishing
$P_j=0$ for $j<0$. Indeed the shifted constant sheaf is perverse
by the local complete intersection property. We use
[BBD, 4.1.1–4.1.3](https://publications.ias.edu/sites/default/files/Faisceaux%20pervers.pdf#page=103)
and the finite-coefficient form discussed in [the field argument](geometry.md).
For an affine map $h$ from a pure local complete intersection of
dimension $\ell$, the same lower bound combines with
$\dim(\operatorname{source}\times_{\operatorname{target}}\operatorname{source})\le\ell$
to give perversity. In fact a stratum of dimension $b$ with fibers
of dimension $d$ has $b+2d\le\ell$, so stalks vanish above
$2d-\ell\le-b$. Apply this to $h=f$. By compact support base change
$K=f^*Rf_!\Lambda[\ell]$, perverse wherever the pulling-back $f$
is étale. Thus every $P_j$, $j>0$, is supported on $\bigcup_i\{H_i=0\}$.

The shifts on base and incidence are finite universal homeomorphisms.
The induced map from the source to the base-changed source is also
one, by finiteness and universal bijectivity. This gives $R^*K\simeq K$
with the actual pullback action on compact cohomology. Equivalence of
étale sites preserves support dimensions, so the $P_j$ inherit the
action.

**The vanishing concerns filtered traces.** The positive perverse
sheaves themselves can have support. Filter by the number of zeros
of the diagonals, then split into exact zero sets. Every proper
nonempty subset has an orbit of size $a>1$ under rotation by $n$.
On such an orbit the compact cohomology is a direct sum cycled by
$R$. Rescaling the summands shows the operator is conjugate to its
multiple by any $a$th root of unity, so its filtered trace vanishes.
Apply this also to the set of binary coordinates on the all-critical
stratum. A fixed all-binary word must be constant, where $H_i=1$.

When no coordinate is binary put $u_i=X_i/(1+X_i)$. Criticality
gives $u_{i+s}u_{i+2s}u_{i+3s}=1$. Dividing consecutive such
identities at distance $s$ yields $u_{j+3s}=u_j$ for all $j$,
using injectivity of squaring to undo wraps. Therefore
$u_j^{2^{3s}}=u_j$ and the stratum is finite. In a fixed list
$u_j$ is the $2^{j\ell^{-1}\bmod n}$ conjugate of $u_0\in\mathbf F_q$.
Set $\sigma=\mathrm{Fr}_{s\ell^{-1}\bmod n}$. Its order is $n/g$.
The conditions on $u=u_0$ are precisely
$$
 u\ne0,1,\qquad \sigma^3u=u,\qquad u\,\sigma(u)\,\sigma^2(u)=1 .
$$
If $3\mid n/g$, this is the norm kernel from $\mathbf F_{2^{3g}}$
to $\mathbf F_{2^g}$ with one removed, of size $2^{2g}+2^g$.
Otherwise $u\in\mathbf F_{2^g}$ and $u^3=1$, giving two solutions
for even $g$ and none for odd $g$. This proves (1).
Every remaining point orbit under (1) has length greater than one.
Thus $\mathcal T(R\mid R\Gamma_c(B,P_j))=0$ for $j>0$.

## A generic vertical cut on the first list

Over a geometric generic parameter field let $j$ remove the divisors
$X_i=t_i$ in $B$, with independent parameters. Define
$N(A)=R\Gamma_c(B,Rj_*j^*A)$ for $A$ defined before adjoining them.
For perverse $A$, this complex is concentrated in degree zero.
Here are the needed exchanges. Compactify by
$C=(\mathbf P^1)^\ell$ with $b:B\to C$ and let $h$ remove the same
cuts in $C$. Write $a$ for the inclusion from the cut complement
in $B$ to the corresponding complement in $C$. Then
$$
 b_!Rj_*j^*A=Rh_*a_!j^*A,\qquad
 Rj_*j^*A=A\otimes Rj_*\Lambda .
$$
Indeed, before specializing, translate the cut parameters by the
finite coordinates of the point. For an infinite coordinate restrict
to the open avoiding that cut. For the other coordinates the
universal removed divisors are now independent coordinate divisors
in the parameter factors. Both identities follow by exterior products
with punctured lines, also after the open restriction. This gives
the same exchange for the first projection from any affine list
scheme, since the translated parameters there are still independent.
Pass to the generic parameters by generic base change, as in the
[field comparison](geometry.md).

The immersions are affine and quasi-finite. Thus the compact expression
gives no negative degrees by Artin vanishing on $B$, and the ordinary
expression on the affine domain of $h$ gives no positive degrees.
Perverse truncation and the projection formula give
$$
 H^0 N(P_0)=H^0 N(K)=
 H_c^\ell(V,\pi^*Rj_*\Lambda). \tag{2}
$$

The action on the parameter field must move the cuts. Put
$\tau(i)=i+n\bmod\ell$ and $\gamma_i=\lfloor(i+n)/\ell\rfloor$.
Take the automorphism over $k$ sending $t_i$ to
$t_{\tau(i)}^{2^{\gamma_i}}$ on the perfect closure and extend to an
algebraic closure. Combining it with $R$ gives a semilinear pullback,
linear on the coefficient field. The ordinary cohomology sheaves
of $Rj_*\Lambda$ are the sums of the supported Kummer factors for
subsets of cuts, with twist $(-a)$ in degree $a$ for subsets of
size $a$. Filter by ordinary truncation and tensor with $P_0$.
All proper nonempty subsets give zero filtered trace by rotation.
At the full intersection $P_0=K$ since $f$ is generically étale.
The geometric generic fiber of $\pi$ has dimension zero by purity
and the diagonal component. The stalk is shifted cohomology of a
finite set, with permutation action. Each Kummer factor acquires
$2^{\gamma_i}$, with at most a sign from reordering. Their product
has modulus $2^{\sum\gamma_i}=q$. No eigenvalue here survives.
The empty subset gives the original trace, by base extension.
Consequently
$$
 |\#\operatorname{Fix}(R|V)-cq|
 \le\sqrt q\dim H_c^\ell(V,\pi^*Rj_*\mathbf Q_\lambda).
$$
The use of generic constants in cuts of fixed direction is justified
on the base $B$. It would be insufficient simply to specialize the
directions in a formula for generic lines.

## Specialization, Euler characteristic and the bound

For each row permit independent coefficients on the two separate
boxes of monomials, sharing a single constant. They contain all actual
terms and the linear monomial $Y_i$ in row $i$. Lift in the Witt trait
of [the specialization proof](geometry.md), with binary coefficients
prescribed modulo two and joint algebraic independence in characteristic
zero. Use vertical Kummer cones in the smooth ambient affine space.
This avoids a smoothness premise on any critical stratum.

In detail, use the cone of the divisor class
$\Lambda_{\{X_i=t_i\}}(-1)[-2]\to\Lambda$ on the ambient space
for each vertical cut and tensor their pullbacks to the family.
Its restriction on either geometric ambient fiber is the usual
punctured-coordinate complex by purity and the Kummer boundary.
The tensor product is the required pullback in (2). In the total
family its filtration pieces after shift by $\ell+1$ are constants
on intersections with $a$ cuts shifted by $\ell+1-a$ and twisted by
$(-a)$. Starting with the smooth ambient constant in degree
$-(2\ell+1)$, impose $\ell+a$ equations successively. The principal
open localization triangle and affine vanishing give perverse
degrees $\ge0$ on each shifted intersection, whether or not the
intersection is smooth. Use [Illusie, Theorem 2.4 and Corollary 2.7](https://doi.org/10.1007/s00229-003-0407-z)
on the trait with finite field coefficients. The compact direct image
to the trait retains the lower bound. Its degree $-1$ closed stalk
therefore injects into the inertia invariants of the degree $-1$
geometric generic stalk, since the closed costalk has no negative
degrees and the generic stalk has none below $-1$. Compact base
change and the integral coefficient comparison in [the proof](geometry.md)
bound the right side of (2) over $\mathbf Q_\lambda$ by the generic
counterpart over $\mathbf F_\lambda$. This needs concentration only
on the generic fiber.

For generic coefficients, a fixed pair imposes one independent
condition per row. The incidence dimension bound and number of
equations give the pure dimension $\ell$ when nonempty. Special
points have flat lifts locally in the sense that the family is
flat there, by permuting the uniformizer through the regular sequence.
For triples $(X,Y,Z)$ with $Y,Z$ differing precisely on $U$, there
are $2\ell+|U|$ coordinates. The two evaluations impose at least
$\ell+|U|$ independent conditions, using each constant and additionally
$Y_i$ in row $i\in U$. Thus the generic first projection has fiber
square of dimension at most $\ell$. The affine criterion above
makes its shifted direct image perverse. Equation (2) and concentration
identify the dimension with $(-1)^\ell$ times the Euler characteristic
of the cut complement.

In the reordered coordinates set
$w_{ij}=\sum_{0\le h\le3,\,i+h\equiv j\bmod\ell}
2^{\lfloor(i+h)s/\ell\rfloor-\lfloor is/\ell\rfloor}$,
$B_i=\prod_j[0,w_{ij}]$ and
$\Delta_i=\operatorname{conv}((B_i,0)\cup(0,B_i))$.
On a torus stratum, evaluation at cut constants and zeros maps
onto the projected supports since every monomial independent of
the removed coordinates was already present. Apply the
[nondegenerate torus formula](geometry.md) after complex comparison.
In inclusion-exclusion, the uncut signs for both coordinates,
$X$ alone, $Y$ alone and neither are $+,-,-,+$. Cutting $X$
adds $+$ for $Y$ alone and $-$ for neither. Thus all $X$ are
retained and only the $Y$ list has optional coordinates.

Let $L_J$ keep $X$ and the $Y$ entries in $J$. Let $\mathcal M$
weight a monomial by the product of its exponent factorials if
all $\ell$ variables occur and by zero otherwise. This gives
$$
 E=\mathcal M\sum_{J}(-1)^{\ell-|J|}
 \operatorname{vol}_{\ell+|J|}\left(\sum_i z_iL_J\Delta_i\right).
$$
The [box calculation](../progressions/newton/README.md) applies
with exactly one change. Nontight pairs have factor $p_j(q_j-1)$
for their two widths. Tight $X$ leaves $q_j-1$, tight $Y$ leaves
$p_j$. The $-1$ implements the omitted second coordinate. The
[code](../progressions/newton/check.py) uses integer costs, tests all
active and reduced signs, and integrates the two endpoint assignments
by factorial moments. For a free split the monomial integral is
$\int_0^t v^a(t-v)^b\,dv=t^{a+b+1}a!b!/(a+b+1)!$, explaining
the two independent factorials.

At $(127,11)$ the relation is $12\cdot11\equiv5\bmod127$.
The coloring uses $b=31$ and $r=11$. The exact check is
$$
 E=12\,740\,687\,434\,150\,306\,491,\qquad
 2^{127}-E^2=7\,816\,067\,165\,753\,711\,333\,400\,043\,486\,647\,372\,647>0 .
$$
As $c\ge3$, this gives more than $2q$ fixed pairs. The fixed lists
are the conjugates specified in the critical-locus calculation, so the two translation
graphs cannot contain them all. This verifies the last step of the
[cutoff above 113](../progressions/followup/README.md). The proof
still uses the vertical-cut method. It now includes the justification
of that method for this case.

## Checks

From `inquiries/babb-astra` run

~~~sh
python3 -B review/check_vertical.py
python3 -B progressions/followup/vertical.py
~~~

The first program checks the exact coloring across all jumps at each
of the seven pairs, matches zero patterns independently
through length 12 (797,157 words), and evaluates criticality directly
in small fields. Among 569 tested triples, 345 satisfy the original
hypotheses, 64 additional ones satisfy (1), and the remaining 160 have
the predicted fixed critical points. The second program recomputes all
seven integers from their row lengths. The listed minor counts in the
source table play no role in this recomputation.
