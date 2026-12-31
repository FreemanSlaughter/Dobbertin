# What the closing-polynomial survey proves

The unfinished Mythos survey sampled the number of roots of a polynomial obtained by opening a cycle of derivative equations. There are two different conclusions here.

* **An exact finite-field census.** For $(a,j,\ell)=(9,3,2)$ the sample mean $427/240$ was high. Even the complete mean over full-degree squarefree specializations in $\mathbb F_{4096}$ is $26\,023\,200/16\,627\,168\approx1.5651$. The increase is real in this field. The generic polynomial is nevertheless geometrically irreducible.
* **A finite proof for infinitely many chain lengths and twists.** The [certificates](witnesses.csv) establish irreducibility over algebraically closed constants by combining factor degrees, a rational root and a way to insert two more links into a chain. In particular the **entire smooth collision open** $U_3$ is geometrically integral for the templates $T^u-m$ and $1-mT^u$ with odd $3\le m\le31$, any $\ell\ge2$ and any positive $u$ coprime to $\ell$. The [signed-shift proof](../../../signed/signed.tex) already supplies a stable component for unrestricted odd $m\ge3$.

Here $j$ is a signed twist and $\ell$ a chain length. The results concern components. They do not assert a census of every power in every field of degree up to a stated $n$.

## 1. Polynomial and range

Let $k=\overline{\mathbb F}_2$, $L=\ell-1$, and take independent $s,t,x_1,\ldots,x_{L-1}$. Use the rational function field $K$ in these $\ell$ parameters over $k$. For odd $a$ put
$$
 g(z)=(1+z)^a,\qquad h(z)=z^a+(1+z)^a,\qquad
 G(z,w)=g(z)+w h(z).
$$
Set $q_\pm=2^{\max(\pm j,0)}$, $x_0=s^{q_-}$, $y_0=t^{q_-}$, $u=s^{q_+}$ and $v=t^{q_+}$. For $0\le i<L$ solve $G(x_i,x_{i+1})=G(y_i,y_{i+1})$ by
$$
 y_{i+1}=\alpha_i x_{i+1}+\beta_i,\qquad
 \alpha_i=h(x_i)/h(y_i),\qquad
 \beta_i=(g(x_i)+g(y_i))/h(y_i).
$$
Leave $X=x_L$ free and write $Y=y_L$. The closing polynomial is
$$
 C(X)=G(X,u)+G(Y,v)
$$
for $a>0$. For $a=-m<0$ multiply the right hand side by $(X(X+1)Y(Y+1))^m$. In particular the cleared numerator of $G(X,u)$ alone is $(1+u)X^m+u(X+1)^m$.

**Finite-certificate theorem.** Take any odd $-31\le a\le31$ other than $1$. For $\ell\ge3$ and every nonzero integer $j$, the polynomial $C$ is separable and irreducible over $K$, of degree $d=a$ if $a>0$ and $d=-3a$ otherwise. For $\ell=2$ the same conclusion holds for all odd $j$ subject only to the following omissions from the finite proof.

| Coefficient | Residue omitted by this proof |
|---|---|
| $3$ | $j\equiv -1\bmod 1680$ |
| $-1$ | $j\equiv 1\bmod 1680$ |

In particular for $0<|j|\le1678$ the only omitted reduced twists are Welch and inverse Gold themselves. See [the positive-block argument](chain.md), [Welch](welch.md) and [the single-run argument](single-runs.md) for the exact treatment beyond the finite certificates. The chain calculation for unreduced twists does not require a reordering of the original $\ell$ rows.

## 2. How to read a certificate

One group fixes $a$, the initial length $\ell_0\in\{2,3,4\}$, the field degree $r$ and the residue of $j$ modulo $r$. The file has 602 groups and 1,819 rows. Each row gives the initial pair, intermediate $x_i$ values, an optional return path, and the factor degrees of a squarefree specialization retaining the upper degree bound $d$. Field elements are binary polynomial encodings with primitive moduli in [gf2poly.py](gf2poly.py). The code checks that the residue of the indeterminate runs through the entire multiplicative group. For each residue use the initial pair recorded as $x_0,y_0$. The terminal pair is their image under the $j$th power of Frobenius. For negative $j$ this exactly matches the displayed parametrization on taking $s,t$ to be the terminal pair. Thus the same finite-field rows work for every $j$ in the residue class, in either direction.

**Arithmetic irreducibility.** First work over $F=\mathbb F_{2^r}$. If $C$ has a monic factor of degree $e$ over the rational function field over $F$, it gives such a factor at every listed specialization in this group. Indeed divide $C$ by its leading coefficient in the local ring at that point. The monic factors have coefficients integral over this ring since they are symmetric expressions in integral roots. The local ring is integrally closed, and the denominators used to construct the monic polynomial are units there. Thus $e$ must be a subset sum of the listed factor degrees for **each** row. The verifier intersects these sets and finds exactly $\{0,d\}$. A squarefree specialization also implies generic separability.

**Geometric irreducibility.** The arithmetic irreducibility forces coefficient Frobenius over $F$ to act transitively on the monic irreducible factors over $K$. Otherwise an orbit product would descend to a proper monic factor. These geometric factors specialize with degree retained by the same integral-closure argument over $k$. At least one listed squarefree specialization has a linear factor over $F$. Its root lies in exactly one of the specialized geometric factors. Frobenius fixes this root and the parameter point, hence preserves that factor, so transitivity gives just one geometric factor.

For example at $a=9,\ell=2,j=3$ over $\mathbb F_{256}$ the pairs $(246,61)$ and $(169,213)$ give degrees $(1,2,6)$ and $(9)$, respectively. The latter alone proves arithmetic irreducibility. The former supplies the simple rational root. In other groups several rows combine to exclude all proper factor degrees.

**Length and twist.** For $\ell_0=3,4$ every row records $(z,w)$ satisfying
$$
 (x_0,y_0)\longrightarrow (z,w)\longrightarrow (x_0,y_0),
 \qquad (x,y)\longrightarrow (x',y')\iff G(x,x')=G(y,y').
$$
Both links have valid recurrence denominators. Insert this return path any number of times before the original first link. The last affine substitution, terminal pair and specialized polynomial remain unchanged. Thus the certificates for lengths 3 and 4 prove all odd lengths at least 3 and all even lengths at least 4, respectively. All seven twist residues modulo 7 are covered for these lengths.

For length 2 the verifier checks all odd residues modulo 8 or 10 according to the coefficient. For $a=3,-1$ it instead checks all odd residues except the exceptional residue modulo **each** of $8,10,12,14,16$. A twist escapes all five tests only in the indicated class modulo their least common multiple, 1680. This proves the theorem.

## 3. From the polynomial to the whole collision open for negative coefficients

Assume $a=-m$ with odd $3\le m\le31$, $j\ne0$ and $\gcd(j,\ell)=1$. Use $Q=1$ and $P=T^j-m$ if $j>0$, $P=1-mT^{-j}$ if $j<0$. Work over $k$. The affine derivative-collision lists have four columns $x,x+\mathbf1,y,y+\mathbf1$ with nonbinary entries and $x_i+y_i\notin\{0,1\}$ in each row. Dividing by the fourth column and dropping it gives the [normalized open](../../../templates/templates.tex) $U_3$ when the first-pair slope differences are nonzero. The sum of the first two normalized columns recovers the reciprocal divisor, so this is an isomorphism on the indicated open.

In the original indexing the derivative map has upper triangular Jacobian with generically nonzero diagonal. Its diagonal entries are the first-pair slope differences. In particular the projection to the second list is étale on this open. Every component therefore has dimension $\ell$ and its second list is generic. The derivative target is then generic by dominance of the derivative map, so the first list is generic too.

For $j>0$ reorder the lists by indices $0,j,\ldots,Lj$ with the squaring convention for a wrap. This yields the chain equations above. For $j<0$ reorder by $0,-j,\ldots,-Lj$ instead. In this order the first list is $(s,x_L,x_{L-1},\ldots,x_1)$, with final successor $s^{q_-}$. Each row uses $G(\text{successor},\text{current})$, so reversing the order of the equations gives precisely the same chain. The corresponding changes are permutations and coordinate squarings, finite universal homeomorphisms which preserve components and dimension. The slope conditions in the reordered equations are nonvanishing of the partial derivative in the first slot of $G$ for $j>0$ and in its second slot for $j<0$.

On every component the lists are generic, so the preceding substitutions are defined at its generic point. If the parameters $s,t,x_1,\ldots,x_{L-1}$ did not vary dominantly, then $X$ would have to be transcendental over their field by dimension, making the closing equation an identity in $X$. This is impossible. The two rational functions $G(X,u),G(\alpha_{L-1}X+\beta_{L-1},v)$ would have identical pole sets, each with two poles since $u,v$ are nonbinary. Consequently the affine change permutes $0,1$. Comparing the coefficients at the poles gives $u=v$ or $u=v+1$, excluded in the initial row. This rules out components supported over a proper parameter subset. The generic closing equation is irreducible by Section 2, so at most one component survives.

For nonemptiness, start instead with independent parameters in $K$ and a root $X$ of degree $3m$. Every $\alpha_i$ is nonzero and nonconstant. This is immediate at $i=0$ by independence. At later steps $x_i$ is a new variable and $y_i$ is an affine function of it with nonzero slope. A constant ratio $h(x_i)/h(y_i)$ would identify the pole sets $\{0,1\}$ and their affine preimages, forcing the preceding slope equal to one. Thus the earlier coordinates are nonbinary and differ across the two lists by neither zero nor one. In the last row these exclusions follow from the degree of $X$ and the fact that $Y$ is affine of slope different from one. No cleared denominator vanishes.

For $j>0$ the required partial in slot one is
$$
 G_z(z,w)=w z^{-m-1}+(1+w)(z+1)^{-m-1}.
$$
At every link before the penultimate one this is nonzero by independence of the next variable. At the penultimate link it is a nonzero polynomial of degree at most one in $X$ up to a nonzero denominator. At the final link its numerator has degree at most $m+1<3m$ and is nonzero. For $j<0$ the required partial is $h(z)$, nonzero by the same genericity and degree argument. The resulting point thus belongs to the desired open. This proves nonemptiness, and smoothness from the normalized construction now gives geometric integrality.

## 4. The degree-nine anomaly

In the original seeded experiment ($r=12$, seed 7, 240 accepted trials), the factor-degree routine finds 427 affine roots in total. Direct evaluation of all 4096 arguments in each trial produces exactly the same count **for every trial**. Two trials have degree eight. Dropping them gives $411/238$. An observed mean near one is not a test of irreducibility, and individual degree drops cannot certify a generic polynomial of higher degree.

Here is the complete count over the field defined by $Z^{12}+Z^6+Z^4+Z+1$. Take all ordered nonbinary $s,t$ with $s+t\notin\{0,1\}$. Exclude pairs with $h(s)h(t)=0$, as in the original sampling code.

| Type | Affine roots | Ordered pairs |
|---|---:|---:|
| Excluded | — | 65,424 |
| Degree 9, repeated | 2 | 3,552 |
| Degree 8, squarefree | 0 | 21,504 |
| Degree 8, squarefree | 8 | 35,000 |
| Degree 9, squarefree | 0 | 5,665,568 |
| Degree 9, squarefree | 1 | 1,422,048 |
| Degree 9, squarefree | 2 | 8,750,688 |
| Degree 9, squarefree | 9 | 788,864 |

The large number of fully split specializations matters. About 4.74% of the full-degree squarefree cases have nine roots. The [geometric group calculation](chain.md) gives a limiting frequency of $1/504$ along field degrees divisible by three. The finite count at degree twelve is far from that limit, even after eliminating sampling error. The field here is the field of **specialization of the parameters**. Its degree need not be an admissible degree of the APN problem.

### Census method

Under exchange of the two lists or translation by one of either list separately, the last unknown undergoes an invertible affine change. Simultaneous squaring acts by field automorphism. Thus degree, squarefreeness and root count survive all three operations. The code groups by these symmetries, keeping the exact orbit size of each pair.

The polynomial has the form $aX^9+bX^8+cX+d$. If $ad+bc\ne0$, on the projective line its equation is $X^8=M(X)$ with $M(X)=(cX+d)/(aX+b)$. All nine projective roots are simple since the map on the right is unramified and the eighth power has zero derivative. Iteration gives
$$
 X^{4096}=M^{(512)}M^{(64)}M^{(8)}M(X),
$$
where superscripts act on coefficients. If the product is scalar, all nine roots are rational, with one at infinity when $a=0$. Otherwise test the at most two projective fixed points of the product against the original equation, keeping finite points only. Singular matrices use the polynomial routine directly.

A second count avoids factorization entirely. For each nonbinary $s$ of low bit zero with $h(s)\ne0$ and each $X$, increment the count $n_b$ of the ordered row-value pair $b=(G(s,X),G(X,s^8))$. At fixed $b$, the first row determines $X$ given $s$. Two different representatives over $b$ therefore satisfy the required exclusions on $s,t$, and restoring translations gives
$$
 4\sum_b n_b(n_b-1)=26\,310\,304
$$
affine roots over all accepted parameter pairs. This agrees exactly with the census including the repeated and degree-eight cases.

## 5. Reproduction

From this directory with Python 3.10 or newer and assertions enabled, run

~~~sh
python3 -B certificates.py
python3 -B census.py
~~~

The first command checks every listed specialization, factor pattern, return path and subset-sum intersection. Use the optional flag `--generate` to regenerate the deterministic witness file and then verify it. The second command reproduces the sample, both exact counts, and the two group witnesses in [chain.md](chain.md).

[closing.py](closing.py) and [gf2poly.py](gf2poly.py) adapt the unfinished Mythos tools. The field constructor verifies the full nonzero cycle. The polynomial code handles constants in squarefree extraction and rejects invalid denominators. The exploratory sampling loop has a finite attempt limit. The witness verifier uses no root-count heuristic. The numerical scope of these checks is separate from the geometric arguments, which still require mathematical review.
