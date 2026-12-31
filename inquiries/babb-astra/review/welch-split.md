# Referee check of the middle Welch split

I find Theorem 1 of [Babb and Gemini, Splitting the middle Welch bit](https://git.cypherstack.com/math-research/dobbertin/src/commit/f81c15e6f50dc99bde22a5cd4e76eb1f2ff35c2e/inquiries/babb-gemini/quartic-welch-split/welch.tex)
valid in the stated range. In particular the input used by
[our descent](../compression/inputs.md) holds for odd $m\ge33p$,
odd primes $p\le89$, **including $p\mid m$**. This note supplies the
local, gluing and trace details I used to reach that conclusion.
The [independent program](check_welch.py) checks the entire certificate
through $151$ and tests selected jets directly in the original equations.

## 1. Reduction and the incidence

Put $n=pm$, $Q=2^m$, $h=(p+1)/2$. The support is
$\{0,am,bm,(m-1)/2+cm\}$ with $0,a,b$ distinct modulo $p$.
For $p=3$ the first three slots give the norm to $\mathbf F_Q$.
Exactly $Q^2+Q$ elements $x$ have equal norms at $x$ and $1+x$,
by applying $x\mapsto x/(1+x)$ and removing $1$ from the norm kernel.
Their derivatives lie in $\mathbf F_Q$ and the input count exceeds $2Q$.
For $p\ge5$ a translation by $-(m-1)/2-cm$ gives the positions
$0$ and $(n+1)/2+ms$ for $s\in S=\{0,a,b\}-c-h$ modulo $p$.

Work over an algebraic closure in characteristic two. Use two lists of
$2p$ coordinates indexed by $x_i,y_i$ for $i\in\mathbf Z/p$. Put
$N(x_i)=\{y_{i+s}:s\in S\}$ and $N(y_i)=\{x_{i+s}:s\in S\}$.
The exponents $e_i$ are $2$ on the $x$ layer and $1$ on the $y$ layer.
At a site $i$ apply $L(B)=\prod B+\prod(1+B)$ to the central entry
and the three neighboring entries raised to $e_i$. Equate the results
on the two lists. The left shift $T$ and $D(X,Y)=(Y^2,X)$ commute,
and $D^2$ is simultaneous squaring. They are homeomorphisms of the
incidence on geometric points. Scaling $S$ by a unit conjugates $T$
to a generator and respects $D$, which suffices for the component argument.

Write the two local coordinates as $1/(1+Z_i)$ and $(1+W_i)/(1+Z_i)$,
where all $Z_i$ avoid zero and one. With $P_i=\prod_{j\in N(i)} Z_j$,
clearing denominators gives
$$
 E_i=1+Z_i P_i^{e_i}+(1+W_i)\prod_{j\in N(i)}(1+W_j)^{e_i}
                +(Z_i+W_i)\prod_{j\in N(i)}(Z_j+W_j)^{e_i}.
$$
In the **original** coordinates the derivative with respect to the
first list is triangular, starting with the $x$ rows. Its $i$th
diagonal vanishes precisely at $P_i=1$, called a critical site.
This computation uses $\partial Y^2/\partial Y=0$.

## 2. Isolating one local component

Set $q=y_0$, $I=\{x_{-s}:s\in S\}$, let $W_q=w\ne0$ and initially
set all other $W$ to zero. The locus requires $P_q=1$ and
$Z_i(P_i/Z_q)^2=1$ on $I$. Solve these last three equations for
their central $Z_i$. If $N(q)\ne I$, solve the first equation
for a further $Z$ on $N(q)\setminus I$. Otherwise
$S=\{0,a,-a\}$ and after taking the reduced equation the condition is
$Z_{y_a}^2 Z_{y_{-a}}^2 Z_{y_{2a}} Z_{y_{-2a}}=1$.
The four indices are distinct for $p\ge5$. Either way the reduced
locus is irreducible when nonempty. Taking a square root here is only
a statement about the underlying locus.

If only $q$ is critical, the rows outside $I\cup\{q\}$ eliminate
their own $dW$ in layer order. They have zero $Z$ differential.
For $i\in I$ the equations give
$$
 w^2\,dZ_i/Z_i=(1+Z_q^2/Z_i+w^2(1+1/Z_i))\,dW_i.
$$
The last row has differential
$$
 w\sum_{i\in N(q)}dZ_i/Z_i+
 \sum_{i\in N(q)}(1+Z_q/Z_i+w(1+1/Z_i))\,dW_i.
$$
There is a free pivot unless $N(q)=I$. In that case the coefficients
after substitution, multiplied by $wZ_i$, are
$Z_i+Z_q^2+w(Z_i+Z_q)$. At least one must be nonzero, which is
checked at every such endpoint.

Now allow exactly one additional critical site $r$. There are two
cases used by the certificate.

* In X, $r=x_t$ lies outside $I$ and $N(q)\setminus(I\cup\{r\})$
  is nonempty.
* In Y, $r=y_t$, $0\in S$, $t\notin S-S$ and $N(q)\ne I$.

Omit row $r$. The same pivots give a smooth germ with free
$v=W_r$, $A_i=W_i$ for $i\in I$, $z=Z_r-\gamma$ with
$\gamma=Z_r$ at the endpoint, and other parameters. The pivot for
row $q$ is chosen away from $r$. Write
$$
 a=\prod_{j\in N(r)}(1+W_j),\qquad
 b=\prod_{j\in N(r)}(Z_j+W_j),\qquad
 u=a+b,\quad f=P_r+b,\quad g=1+a .
$$
When $A=v=0$, the eliminated differences vanish by uniqueness of
the formal solution. There $u=1+P_r$. In X take any $Z$ on $N(r)$
as the pivot for $u$. These are all on the $y$ layer and avoid $q$.
In Y take $Z_{x_t}$, available since $t\notin S-S$ and $0\in S$.
In particular $u,v,z,A_i$ are independent parameters. The remaining row is
$$
                     v u^{e_r}+(\gamma+z) f^{e_r}+g^{e_r}=0. \tag{1}
$$

### Shortest paths and cancellation

Draw edges $i\to j$ for $j\in N(i)$. Stop on reaching $I$ or $r$,
excluding the initial visit to $r$. A visit to $q$ requires first
entering $I$. At any intermediate site the coefficient of $W_i$
is a unit. Expanding the solved expression gives a sum of $W_j^{e_i}$
with constant coefficients
$$
 b_{ij}=\frac{1+Z_i(P_i/Z_j)^{e_i}}{1+P_i^{e_i}},
$$
plus coefficient corrections in the maximal ideal and products of
two or more neighboring powers. For the first edge of $f,g$ use
exponent one and coefficients $1/Z_j,1$. Every two successive
ordinary edges double the order. Thus only finitely many substitutions
can affect a fixed jet. A product correction has at least two branches
ending at parameters or of arbitrarily high order. Either branch alone
already costs at least the shortest allowed order. Coefficient
corrections cost positive order too, even after the change to $u$.
Paths to $I$ have a fixed parity, so increasing their length by two
strictly increases this lower bound.

At $v=0$ let $d$ be the shortest distance from $r$ to $I$. Compute
$H_i$ starting with $A_i$ on $I$ and summing $b_{ij}H_j^{e_i}$ over
neighbors one step closer. At $r$ replace $b_{rj}$ by
$1+\gamma/Z_j^{e_r}$. This computes the leading candidate in (1).
The checker evaluates it at $A_{x_{-s}}=\alpha,\alpha^2,\alpha^4$
in increasing order of $s$ and requires a nonzero value. It sums
all shortest paths, including those that have the same endpoint.

### Why the extra singularity does not split the germ

In X write $d=2k$, $a_0=2^{k-1}$. The certificate excludes a shorter
positive return from $r$ to $r$. Both endpoint types are on the
$x$ layer so this also gives order at least $a_0$ for $f,g$ when
$v$ is allowed. Their parts of degree $a_0$ involve only $A_i,v$,
and $\gamma f_{a_0}^2+g_{a_0}^2$ stays nonzero at $v=0$.

For $k=1$ the quadratic part is $L^2$ with $L$ a linear form using
some $A_i$. Two nonunits would both have linear parts proportional
to $L$, so $L$ would divide the cubic term $vu^2+zf_1^2$. Its
$u^2$ coefficient is $v$ and $L$ is independent of $u$, a contradiction.

For $k\ge2$ the initial form is $vu^2$. In any factorization into
two nonunits, one has a linear term proportional to $u$ or $v$.
Solving a factor starting with $u$ for $u$ leaves $v,z$ independent.
In this graph ring $1,v,z$ are independent over squares by parity
of exponents. Hence (1) implies $u=f=g=0$ on the graph, contradicting
the degree-$a_0$ test at $v=0$. For a factor starting with $v$, solve
for $v$ of order at least two, then set $u=0$. The part of degree
$2a_0$ is exactly the nonzero test at $v=0$. This also gives a
contradiction. The separate free parameter $z$ is essential here.

In Y write $d=2k+1$, $b_0=2^k$. At $v=0$ the first nonzero term is
$B(A)$ of degree $b_0$. Every other row uses $v$ only squared. The
equation defining the new parameter $u$ also has this property since
$N(r)$ is on the $x$ layer. Formal uniqueness, or first solving over
a parameter $V$ and substituting $V=v^2$, puts all corrections outside
$vu$ in the ring of series in $v^2$ and the other parameters.
For $b_0=1$ the point is smooth. Otherwise assign $v$ weight $b_0-1$
and all other parameters weight one. The initial form is
$vu+B(A)$, with a possible scalar multiple of $v^2$ added when
$b_0=2$. Its two coefficients as a linear polynomial in $u$ are
coprime, hence it is irreducible. Initial forms multiply.

In both cases the power series ring is factorial and the completed
quotient is a domain. The Noetherian local ring injects into it.
Thus every tested endpoint has a unique local component. Irreducibility
of the one-site locus then puts that entire locus on this component.

## 3. Why the endpoints are on one component

The issue is to have a single irreducible set meeting both endpoints.
Let the sites be $q$ and $x_t$ unless both are in the $y$ layer.
Each uses four rows, the central one and three incoming ones.

**No common row.** On the same $Z$ impose both sets of four one-site
conditions. The two differences then vary freely on an affine plane.
The other orientation is obtained by $T^tD$, or $T^t$ for a pair
of $y$ sites. A square in this operation preserves uniqueness of the
local component because the map is a homeomorphism. The two endpoints
can be chosen independently on this plane.

**A common row.** Exclusive rows impose monomial conditions on the
$Z$ coordinates away from the two sites. Use the reduced identity
component and remove entries equal to one. This is an irreducible
open of a torus. For all such records the exponent rows have full
rank modulo $8191$. Therefore no invariant factor in Smith form is
divisible by $8191$. A solution of order dividing $8191$ maps trivially
to the component group, so these endpoints lie over this same base.
Taking the reduced identity component avoids any requirement that a
matrix of monomial differentials have full rank in characteristic two.

With exactly one common row, use the orientation $t\in S,-t\notin S$.
Let $Y,X$ be $Z$ at the two sites and $w,v$ the corresponding $W$.
Write $r$ for the product on the other two neighbors of $q$.
The remaining equation is
$$
 w(1+Xr)+v(1+Yr)+wv(1+r)=0 .
$$
It solves for $X$ on $w\ne0$, and for $Y$ on $v\ne0$.
Both opens are irreducible. For fixed nonzero $w,v$ the solved
$X$ has nonzero slope in $Y$. Avoiding finitely many values realizes
an intersection. This joins the two orientations.

**Two common rows.** Let $r,s$ be the products on the other two
neighbors of $q,x_t$ respectively. Appending both character rows to
the four exclusive equations gives rank six modulo $8191$, hence
rational rank six. The two characters are algebraically independent
on the reduced identity component. Delete $r=1,s=1$ and put
$R=r/(1+r)$, $H=s^2/(1+s^2)$. Use original entries $x,y$ at
$x_t,q$ and original differences $b,w$ in that order. Expanding the
two common rows gives
$$
 b(y^2+H)+w^2(x+b+H)=0,\qquad w(x+R)+b(y+w+R)=0.
$$
For $w\ne0$ solve the second for $x$ and substitute to get
$$
                 b\,[y^2+H+w(y+R)]=w^2(R+H).
$$
The graph with nonzero bracket is irreducible. At $y$-only endpoints
$x=R=H$ by the equations or the two monomial conditions. In particular
the deleted divisors were absent there, since $Z_{x_t}$ avoids one.
The bracket is nonzero for generic $w$ with other data fixed, since
$y=R$ and $y^2=H=R$ would imply $R=0$ or $1$. Thus each such endpoint
is in the closure. On the dense open $R\ne H$, $H\ne R^2$ both
differences are nonzero. Conversely any such mixed solution has
nonzero bracket. This characterization is preserved by $T^tD$ since
$(R,H)$ goes to $(H,R^2)$ and the exclusive conditions correspond up
to squaring. The closure contains the other endpoints as well.

If the mixed connection uses $t\ne0$, the component at $y_i$
agrees with that at $x_{i+t}$ and hence $y_{i+2t}$.
The latter shift generates the index group. For $t=0$ a second
connection joins two distinct $y$ sites. Both arguments give one
$T,D$-stable component. Its endpoint has a nonzero diagonal and
lies in neither trivial section. Transitivity now gives simultaneous
nonvanishing of the diagonals on a dense open.

## 4. Trace and size, with sections accounted for

Invert the $2p$ first-list diagonals. The incidence is étale over
the second list and smooth of dimension $N=2p$. The equal and
complementary sections are closed there. They are also open, since
on the open of the base where they exist each is a section of a
separated étale map. Delete them to form $U$. The maps $T,D$ preserve
$U$ in both directions. For $R_0=T^{-h}D^m$ we have
$R_0^2=T^{-1}\mathrm{Fr}_m$, $R_0^{2p}=\mathrm{Fr}_n$, with
$\mathrm{Fr}_j$ denoting coordinatewise $2^j$ powers.

Use the closure of $U$ in a product of projective lines. These maps
extend by permutations and powers on the projective factors. The
power relation ensures finitely many fixed points for every positive
iterate, including at infinity. At each fixed point the pullback of
its maximal ideal lies in the square, by the full squaring factor.
Apply [Varshavsky, Corollary 1.2.6 and Theorem 2.1.3](https://arxiv.org/pdf/math/0505564)
to the graph and the constant sheaf on $U$ extended by zero.
The local terms are one on $U$, zero on its complement.
On the top compactly supported cohomology a fixed component for
$R_0^a$ contributes its degree $2^{na}$, by taking its $2p$th power
in dimension $2p$. The stable component above supplies at least $2^n$
for $a=1$.

Subtract this integral top trace for every iterate. The lower signed
power sums are integers. A Vandermonde system on the distinct nonzero
eigenvalues and their conjugates makes the signed multiplicities
constant on conjugacy classes. By [Deligne, Weil II, 3.3.1](https://www.numdam.org/item/PMIHES_1980__52__137_0/)
and the power relation each such orbit has a common modulus
$\rho=2^{mj/4}$ for an integer $j<2N$. For a nonzero orbit sum,
$\rho^2$ is the sum divided by the sum of inverses, since conjugation
permutes the orbit. This is rational. Odd $m$ forces even $j$ and
hence $\rho\le 2^{n-m/2}$. Zero-sum orbits have no effect. This
saves a half step in the weight bound without assuming purity of
the whole cohomology group.

To bound the error, **retain the sections** in an affine presentation
with $2p$ auxiliary squares on the two $y$ lists and $2p$ diagonal
inverses. There are $8p$ variables, $2p$ quadratics and $4p$ cubics,
using cancellation of the top term and the resulting quadratic
diagonals. The dimension is $2p$ by étaleness. Compact Betti numbers
add over open-and-closed pieces. For the degree list $d$ of length
$r=6p$, put $D_0=\prod d_i$ and $H(z)=\prod_i(1-(d_i-1)z)^{-1}$.
In [Wan and Zhang, Theorem 4.2.1(ii)](https://arxiv.org/pdf/2501.12623v1)
the coefficient $N(r+j;d)$ equals $D_0[z^j]H(z)/(1+z)$ by binomial
expansion. The corrections $-(-1)^j$ for $1\le j\le2p$ sum to zero.
Summing their bounds over $j$ thus gives $D_0$ times the even
coefficients of $H$ through degree $2p$. Evaluation at $1/8$ yields
$$
 B_c(U)\le 8^{2p}4^{4p}(16/7)^{2p}<2^{33p/2},
$$
as $16^4<32\cdot7^4$. This makes $2^n-B_c(U)2^{n-m/2}>0$
throughout the required range.

At a fixed point $T=\mathrm{Fr}_m$ and
$D^m=T^h$, hence $D=\mathrm{Fr}_{(n+1)/2}$ there.
Row $x_0$ realizes a derivative collision in $\mathbf F_{2^n}$.
The lists are determined by their first coordinates and taking the
complement respects both recursions, so neither trivial pair survives.

## 5. Reproducing the finite part

Run `python3 -B review/check_welch.py` from `inquiries/babb-astra`.
The script reads the pinned Git blob for
[bridges.csv.gz](https://git.cypherstack.com/math-research/dobbertin/src/commit/f81c15e6f50dc99bde22a5cd4e76eb1f2ff35c2e/inquiries/babb-gemini/quartic-welch-split/bridges.csv.gz)
or accepts its path as a positional argument. It verifies the digest,
constructs $\mathbf F_{8192}$ by checking the full multiplicative
cycle, and reconstructs all coordinates. No collaborator code is run.

| Connections | Classes |
|---|---:|
| Disjoint rows, mixed sites | 36,842 |
| One common row | 30 |
| Two common rows at opposite nonzero indices | 1,194 |
| Two common rows at zero and a same-layer connection | 1,000 |

Coverage is checked against the canonical scalings of every triple
containing one. Of 79,132 endpoints, 3,418 use the smooth axis test.
For the others the program propagates signals **from** $I$ in the
reverse graph. A bit set for each sumset of $S$ excludes short
even returns in case X. The greatest tested distance is 73.

For a separate test the program differentiates the original chart
equations by evaluation in the dual numbers, then solves successive
linear systems over $\mathbf F_{8192}$ with $u=v=0$ and the indicated
three differences on a line. It verifies the full Jacobian rank for
two smooth examples and the first nonzero coefficient for eight
examples of X and Y through order 16. The jet samples test the formulas.
The proof in Section 2 controls unbounded orders. The last test compares
4,878 exact coefficients in the two expressions in Section 4.
