# Structural obstructions and suborbit criteria for the general Dobbertin conjecture

[Standalone verification script](check_general.py)

The general Dobbertin conjecture—that every APN power function $x^d$ on
$\mathbb F_{2^n}$ belongs, up to cyclotomic rotation and inversion when
defined, to the Gold, Kasami, Welch, Niho, inverse, or Dobbertin
families—remains open. This note addresses the two open gaps recorded in
[Slaughter's guide to the results](../../../RESULTS.md) and documents
three concrete results:

1. **A suborbit obstruction for thin signed-secant cosets (Gap 2).**
   Whenever the geometric flip kernel $W$ is nondiagonal
   ($\dim_{\mathbb F_2}W\ge2$), a shift-stable collision component is
   guaranteed whenever the shift projection $h$ either lies inside the
   projected monodromy group $P$ or preserves *any* nontrivial
   $P_o$-suborbit on $I\setminus\{o\}$ setwise. In particular, every
   doubly transitive projected group on $N\ge2$ unordered secants and
   every group with a unique subdegree forces a shift-stable component
   with no local valuation restriction. This explains structurally why
   two-row Welch and four-row Niho ($N=9$, $|P|=72$, flip ranks $8$ and
   $9$) realize the imprimitive wreath group $S_3\wr S_2$ with equal
   subdegrees $1+4+4=9$ swapped by $h$, rather than the doubly
   transitive group $\mathrm{AGL}_1(9)$ of the same degree and order.
2. **Sharp compressibility and weight-five circle-cover barriers.**
   Within the optimal Weil template window $4(L+\ell)<n$ of
   [A sharp cutoff for standard powers](../../../cutoff/), fractional
   Frobenius templates cover an exponentially vanishing fraction
   $O(n^3 2^{-n/2})$ of all unit exponent classes. Extending the
   weight-four circle-cover descent to binary weight $w$ hits a
   measure-theoretic multiplier lower bound $H\ge 4^{w-1}/w$ even for
   the $1/4$ arc threshold; already at weight five, the explicit prime
   support $\{0,1,191,269,371\}/401$ forces $401\mid h$.
3. **Exact moment-rank separation in small prime degrees (Gap 1).**
   Complete censuses of $W(d)=\#\{b\in\mathbb F_{2^n}:r_b\text{ odd}\}$
   across all unit classes in prime degrees $n=7,11,13$ record the
   separation between APN ($W(d)=2^{n-1}$), the extremal single runs
   ($W(d)/2^n\to71/168\approx0.4226$), and multi-run non-APN units.

## 1. Suborbit obstruction for thin signed-secant cosets

Let $G\le(\mathbb Z/2)^N\rtimes S_N$ be the geometric monodromy group
acting transitively on $2N$ ordered secant sheets ($N\ge2$), with
projection $P\le S_N$ on unordered secants $I=\{1,\ldots,N\}$ and
flip kernel $W=\ker(G\to P)\le\mathbb F_2^N$. Let $\sigma$ be the
signed shift permutation normalizing $G$, with projection
$h\in N_{S_N}(P)$. By [the permutation test](../../../periods/cosets.tex),
absence of a shift-stable collision component is equivalent to $G\sigma$
being *thin*: every $\tau\in G\sigma$ fixes $0$ or $2$ ordered sheets
(half and half). By
[Theorem 1 of the signed-secants note](https://git.cypherstack.com/math-research/dobbertin/src/commit/3390aef081fc83d6be86c1c4ff4d3c56bb683a27/inquiries/babb-orthogonal/cfsg-cosets/cosets.tex),
whenever $W\not\subseteq\langle\mathbf 1\rangle$ (equivalently
$\dim_{\mathbb F_2}W\ge2$, or $W$ contains a nonconstant flip vector;
note $G$-transitivity makes $W$ a $P$-submodule of $\mathbb F_2^N$),
$G\sigma$ is thin only if every $t\in Ph$ fixes **exactly one** letter
of $I$.

**Proposition 1 (Suborbit criterion).** *Let $P\le S_I$ be transitive on
$|I|=N\ge2$ letters and $h\in N_{S_N}(P)$. The following are equivalent:*
1. *Every $t\in Ph$ fixes exactly one letter of $I$.*
2. *There exists $t_0\in Ph$ fixing some $o\in I$ such that every
   element of $P_o t_0$ acts fixed-point-freely on $I\setminus\{o\}$.*

*When (1) holds, replacing $h$ by $t_0$, the conjugation action of $h$
on $P_o$ preserves **no** $P_o$-orbit $\mathcal O\subseteq I\setminus\{o\}$
setwise.*

**Proof.** $(1)\Rightarrow(2)$: Pick any $t_0\in Ph$; it fixes a unique
$o\in I$. Any $p\in P_o$ satisfies $(pt_0)(o)=p(t_0(o))=o$, so by (1)
$pt_0$ fixes no element of $I\setminus\{o\}$.

$(2)\Rightarrow(1)$: Because $P$ is transitive on $I$, the coset $Ph$
has average fixed-point count $1$ on $I$. For any $t\in Ph$ fixing some
$x\in I$, choose $g\in P$ with $g(o)=x$. Since $h\in N_{S_N}(P)$, we
have $g^{-1}hg=g^{-1}(hgh^{-1})h\in Ph$ and hence $g^{-1}tg\in Ph$.
Because $g^{-1}tg$ fixes $o$, it lies in $(Ph)_o=P_ot_0$, which by (2)
fixes no point of $I\setminus\{o\}$. Thus every $t\in Ph$ fixes at most
one point of $I$. Since the mean of $|\mathrm{Fix}_I(t)|$ over $t\in Ph$
is $1$, every $t\in Ph$ fixes exactly one point of $I$.

For the final assertion, suppose $h=t_0\in (Ph)_o$ preserves a
$P_o$-orbit $\mathcal O\subseteq I\setminus\{o\}$ setwise. Because $h$
normalizes $P_o$, the coset $P_oh$ acts on $\mathcal O$, and by
orbit-stabilizer (Burnside's lemma on a transitive coset) the average
number of fixed points of $ph$ on $\mathcal O$ as $p$ ranges over $P_o$
is $1$:
$$
 \frac{1}{|P_o|}\sum_{p\in P_o}|\mathrm{Fix}_{\mathcal O}(ph)|
 =\frac{1}{|P_o|}\sum_{x\in\mathcal O}
  |\{p\in P_o: p(h(x))=x\}|
 =\frac{1}{|P_o|}\cdot|\mathcal O|\cdot\frac{|P_o|}{|\mathcal O|}=1.
$$
Hence some $ph\in P_oh$ fixes a point of $\mathcal O\subseteq I\setminus\{o\}$
in addition to $o$, contradicting (2). $\square$

**Corollary 2 (Inner-shift obstruction).** *If $h\in P$ (so $Ph=P$) and
$W\not\subseteq\langle\mathbf 1\rangle$, then no thin coset exists for
any transitive group $P$ on $N\ge2$ letters; a shift-stable collision
component always exists.*

*Proof.* Taking $t_0=1\in P$ fixes all $N\ge2$ letters (equivalently
$1$ preserves every $P_o$-suborbit, or by Jordan's theorem $P$ contains
a derangement). $\square$

**Corollary 3 (Unique-subdegree and doubly-transitive obstruction).**
*Suppose $W\not\subseteq\langle\mathbf 1\rangle$ and $P_o$ has at least
one orbit $\mathcal O\subseteq I\setminus\{o\}$ whose cardinality
$|\mathcal O|$ occurs with multiplicity one among the subdegrees of
$P$ on $I\setminus\{o\}$. Then for every $h\in N_{S_N}(P)$, $G\sigma$
is not thin and a shift-stable collision component exists. In
particular, this holds unconditionally whenever $P$ is **doubly
transitive** on $N\ge2$ letters, with no restriction on $N$ or on the
local valuation $v_\theta(P/Q-1)$.*

*Proof.* Conjugation by $h\in (Ph)_o$ permutes the $P_o$-orbits on
$I\setminus\{o\}$ while preserving their cardinalities. A suborbit of
unique cardinality must therefore be mapped to itself, contradicting
Proposition 1. When $P$ is doubly transitive, $I\setminus\{o\}$ is a
single $P_o$-orbit of size $N-1$. $\square$

**Why Welch and Niho escape ($N=9$, $|P|=72$).** Two-row Welch and
four-row Niho both have $N=9$ unordered secants, projected group $P$ of
order $72$, and nondiagonal flip kernels of ranks $8$ and $9$
respectively. There are two famous transitive groups of degree $9$ and
order $72$:
* $\mathrm{AGL}_1(9)=\mathbb F_9^+\rtimes\mathbb F_9^\times$ is doubly
  transitive with subdegrees $1+8$; by Corollary 3, neither coset in
  $\mathrm{A\Gamma L}_1(9)$ can be thin (the Frobenius coset fixes $3$
  points whenever the multiplier is a nonzero square in $\mathbb F_9$).
* The imprimitive wreath product
  $P=S_3\wr S_2=\mathbb F_3^2\rtimes D_4$ has point stabilizer $D_4$
  splitting $\mathbb F_3^2\setminus\{0\}$ into **two suborbits of equal
  size $4$** (Hamming weights $1$ and $2$). The outer normalizer element
  $h=\bigl(\begin{smallmatrix}1&1\\1&-1\end{smallmatrix}\bigr)\in\mathrm{GL}_2(3)$
  swaps the two size-$4$ suborbits, and every one of the $72$ elements
  of $Ph$ fixes a unique point of $\mathbb F_3^2$. Lifting $P$ by
  either the even-weight hyperplane $W=(\mathbb F_2^9)_0$ ($\dim 8$,
  Welch) or the full kernel $W=\mathbb F_2^9$ ($\dim 9$, Niho) produces
  an exact thin coset with $b_1=0$.

Thus Corollary 3 explains both why generic 2-transitive or
asymmetric-subdegree monodromy groups with large flip kernel never
yield nonstandard APN powers, and why the standard degree-$9$
exceptions must have matched subdegrees. Closing Gap 2 completely
therefore narrows to two remaining group-theoretic fronts:
(i) thin lifts with small flip kernel $W\subseteq\langle\mathbf 1\rangle$
(where `cfsg-cosets` Theorem 5 handles $v_\theta=1$ and 2-transitive $P$),
and (ii) imprimitive or matched-subdegree affine/wreath projected groups
with an outer suborbit-swapping shift $h\notin P$.

## 2. Compressibility and higher-weight circle-cover barriers

Even if Gap 2 were closed for *every* fixed fractional Frobenius
template, a separate quantitative barrier blocks a proof of the general
Dobbertin conjecture by template compression alone.

### Template entropy inside the sharp Weil cutoff

In [A sharp cutoff for standard powers](../../../cutoff/), Slaughter
proves that the leading constant $4$ in the template-recognition bound
$n>4(L+\ell)$ is optimal already in prime degrees, where $\ell$ is the
fractional Frobenius order and $L$ measures the binary coefficient
height of $P(T)/Q(T)$. For any fixed prime $n$, counting all pairs of
polynomials $(P,Q)$ of degree $<\ell$ with total coefficient weight
$\le 2^L$ across all $\ell$ with $4(L+\ell)<n$ gives at most
$O(n^2 2^{n/2})$ distinct values modulo $2^n-1$, hence an exponentially
vanishing fraction $O(n^3 2^{-n/2})$ of the $\varphi(2^n-1)/(2n)\sim 2^n/(2n)$
cyclotomic-inversion classes of units. Direct enumeration in
[check_general.py](check_general.py) illustrates this collapse already
in small primes:

| Prime $n$ | Unit classes | Classes hit in $4(L+\ell)<n$ | Fraction |
|---:|---:|---:|---:|
| 13 | 316 | $\le 8$ | $2.53\%$ |
| 17 | 3,856 | $\le 102$ | $2.65\%$ |
| 19 | 13,798 | $\le 102$ | $0.74\%$ |

### Exponential multiplier explosion in weight-$w$ circle covers

The weight-four classification in large degrees succeeds because every
$4$-point subset of $\mathbb R/\mathbb Z$ admits a multiplier
$1\le h\le98$ compressing it into an arc of length $<1/4$, forcing a
finite descent through primes $p\le89$. For general binary weight $w$
and target arc length $\delta\in(0,1/2)$, the set of
$(x_1,\ldots,x_{w-1})\in(\mathbb R/\mathbb Z)^{w-1}$ for which
$\{0,hx_1,\ldots,hx_{w-1}\}\bmod 1$ lies in an arc of length $<\delta$
has Lebesgue measure at most $w\delta^{w-1}$ for each fixed integer
$h\ge1$ (since $x\mapsto hx\bmod 1$ preserves Haar measure, and fixing
which of the $w$ points leads the arc constrains the other $w-1$
coordinates to intervals of length $\delta$). By a union bound, any
uniform circle cover of $w$-point sets into arcs of length $<\delta$
using multipliers $h\in\mathcal H$ must satisfy
$$
 |\mathcal H|\ge \frac{1}{w}\,\delta^{-(w-1)}.
$$
For $\delta=1/4$, this already forces $|\mathcal H|\ge 4^{w-1}/w$,
growing exponentially with the binary weight $w$. Already at **weight
five** ($w=5$), explicit prime obstructions push the required
multiplier bound well past weight four's sharp ceiling $H=98$:

| Prime $M$ | Five-point support modulo $M$ | Minimum arc span over $1\le h<M$ |
|---:|---|---:|
| 307 | $\{0,1,197,241,272\}$ | $78/307 > 1/4$ |
| 353 | $\{0,1,23,283,324\}$ | $91/353 > 1/4$ |
| 401 | $\{0,1,191,269,371\}$ | $101/401 > 1/4$ |

Thus any uniform weight-five circle cover for $\delta=1/4$ must include
multipliers divisible by $401$, raising the $O(p^4)$ prime-index lift
threshold by more than two orders of magnitude relative to $p\le89$—and
exponentially further as $w$ grows. Proving the general Dobbertin
conjecture therefore cannot proceed solely by fixed-weight circle covers
or Weil template bounds; it requires a genuinely global non-Weil
mechanism (such as a direct multi-run upper bound on the moment-matrix
rank $W(d)$ in Gap 1 of [RESULTS.md](../../../RESULTS.md), or a global
algebraic obstruction ruling out arbitrary high-weight APN supports).

## 3. Exact moment-rank censuses in prime degrees $n=7,11,13$

Writing $r_b=\#\{\{x,x+1\}:x^d+(x+1)^d=b\}$ and
$W(d)=\#\{b\in\mathbb F_{2^n}:r_b\equiv1\bmod2\}$, $x^d$ is APN iff
$W(d)=2^{n-1}$. Complete censuses across all cyclotomic-inversion
classes of units in prime degrees $n=7,11,13$ confirm that every APN
exponent belongs to the Gold, Kasami, Welch, Niho, or inverse families
and show the empirical gap between the extremal non-APN single runs
($W(d)/2^n\to71/168\approx0.4226$ asymptotically) and all multi-run
non-APN units:

| Prime $n$ | Unit classes | APN classes (all standard) | Max non-APN single run $W/2^n$ | Max non-APN multi-run $W/2^n$ |
|---:|---:|---:|---:|---:|
| 7 | 10 | 6 | $0.3906$ ($d=7$) | $0.1719$ ($d=19$) |
| 11 | 90 | 12 | $0.4248$ ($d=7$) | $0.3818$ ($d=29$) |
| 13 | 316 | 14 | $0.4111$ ($d=7$) | $0.3762$ ($d=303$) |

Proving an unconditional upper bound $W(d)<2^{n-1}$ for arbitrary
multi-run exponents outside the standard families without passing
through Weil-degree template bounds remains the central open problem of
Gap 1.

## Reproduction

From `inquiries/babb-astra` with Python 3.10 or newer and assertions
enabled, run

~~~sh
python3 -B general/check_general.py
~~~
