# When the derivative multiplicities have a Poisson limit

For $q=2^n$ let $r_b$ count unordered pairs $\{x,x+1\}$ in $\mathbb F_q$ with
$x^d+(x+1)^d=b$. Then $W(d)/q$ is the probability of odd $r_b$ for uniform $b$,
and $x^d$ is APN exactly when $W(d)=q/2$. A Poisson variable of mean $1/2$
has odd probability $p=(1-e^{-1})/2$, about $0.31606028$.

Three results bear on the extremal rank problem.

* **A universal upper bound of $p+o(1)$ fails** even for locally admissible non-APN powers outside single runs in prime dimension. The exponent $-5$ has limiting density $77/240$, and even the fixed positive exponent $23$ exceeds $p$ in the limit.
* **The Poisson law holds for growing degrees under a group hypothesis.** For $d=2m+1$ with $m\to\infty$ and $\log m=o(n)$, the hypothesis holds automatically if $m$ is odd and $m+1$ is not a power of two. A finite version gives $W(d)<W(-5)$ once $m\ge7$ and $\sqrt q\ge256m^5$ under the same group hypothesis.
* **The signed case needs no group hypothesis.** For every odd $D\ge9$ for which $D+1$ is not a power of two, the exponent $-D$ satisfies the Poisson limit as $D\to\infty$ with $\log D=o(n)$, and $W(-D)<W(-5)$ whenever $\sqrt q\ge512D^5$.

This note uses [Report IV](../../report-IV/Dobbertin-IV.pdf) as a mathematical input.
The fixed-exponent limits are consequences of that report. The argument below extends its
ordered-root count to a uniform estimate in each moment and uses five moments for a finite comparison.

## 1. Fixed exponents disprove the proposed upper bound

The proposal under discussion appears in §2.1 of the frontier note at
CypherStack commit 7277a7c, file
*inquiries/babb-gemini/00-frontier-synthesis-and-attack-map.md*.
It asks whether $W(d)/q\le p+o(1)$ outside the APN and single-run classes
after imposing the necessary gcd and proper-subfield conditions.
We take $n$ through odd primes. There is no proper subfield of degree at least two,
and the gcd condition is $\gcd(d,q-1)=1$. Negative exponents denote their
positive residues modulo $q-1$, with zero mapped to zero.

**Excluding inverse runs.** Suppose the binary support of $K$ lies in $[0,L]$,
has size $w\ge2$, and $n>wL+1$. Neither $K$ nor $-K$ can be the inverse
of a rotation of $2^t-1$ with $0<t<n$. Indeed, otherwise
$\pm K(2^t-1)\equiv 2^a\pmod{q-1}$ for some $a$.
For the minus sign multiply by $2^{-t}$. Either sign then gives
$2^u K\equiv K+2^v$ for some $u,v$ modulo $n$.
Rotation preserves weight, so exactly one carry occurs in the cyclic addition
on the right. Each carry decreases the count of bits by one, and the initial count $w+1$
is below $n$. The support is therefore changed by moving one bit from $v$ to $v+1$.
Summing positions gives $wu\equiv1\bmod n$. At least one bit is shared between the old
and new supports, so $u$ has a signed representative of absolute value at most $L$.
Then $|wu-1|\le wL+1<n$, forcing $wu=1$, impossible.

For $K=5,23$ the respective supports $\{0,2\}$ and $\{0,1,2,4\}$ are not cyclic
intervals for $n>17$. Taking the negative complements the bits, which also preserves
the property of being a cyclic interval. The lemma excludes inverse runs as well.
Both exponents are units for these primes since the orders of $2$ modulo $5$ and $23$
are $4$ and $11$.

* For $d=-5$, use [Report IV, Theorem 18](../../report-IV/source/negative.tex)
  with $\ell=3$. The condition on four distinct elements is vacuous. The result is

$$
\frac{W(-5)}q
 =\frac12\left(1-\frac1{2!}+\frac1{3!}-\frac1{4!}\right)
 +\frac1{5!}+O(q^{-1/2})
 =\frac{77}{240}+O(q^{-1/2}).
$$

* For $d=23$, [Theorem 12](../../report-IV/source/jones.tex) treats $m=11$
  explicitly and gives $S_{11}$. Thus [Corollary 14](../../report-IV/source/sidon.tex) gives

$$
\frac{W(23)}q
 =\frac12\sum_{i=1}^{10}\frac{(-1)^{i-1}}{i!}
  +\frac1{11!}+O(q^{-1/2}).
$$

In both cases the final factorial term is twice its coefficient in the alternating
series for $p$. The limits exceed $p$ by more than $1/(2\cdot5!)$ and
$1/(2\cdot11!)$ respectively. Both are strictly less than $1/2$, so both exponents
are eventually non-APN. The same reasoning applies for every fixed $d=-(2^j+1)$,
$j\ge2$, using Theorem 18. Indeed $2^j+1$ divides $2^{2j}-1$, so the gcd condition
holds for prime $n>2j$, and the support lemma applies for $n>2j+1$.

These examples leave the single-run comparison with limiting density $71/168$
untouched. They place a lower bound of $77/240$ on any proposed asymptotic ceiling
for the non-run classes in question.

## 2. Uniform moments and the growing-degree limit

Write $d=2m+1$, $m\ge5$, and define $G$ by

$$
(X+1)^d+X^d=G(X^2+X).
$$

As in [Report IV, §5](../../report-IV/source/sidon.tex), $G$ is monic of degree $m$
and separable as a map. Assume that $d$ is not a Gold integer $2^a+1$ and that
the geometric Galois group of $G(Y)-b$ over $\overline{\mathbb F}_2(b)$
contains $A_m$. [Theorem 12](../../report-IV/source/jones.tex) supplies the group
hypothesis for odd $m$ with $m+1$ not a power of two.

**Moment estimate.** For $2\le i\le m-2$, put
$N_i=2^i m!/(m-i)!$ and let $U$ omit all branch values of $G$ and infinity.
Define

$$
A_i=2^i i!\sum_{b\in U(\mathbb F_q)}\binom{r_b}{i}.
$$

Then

$$
|A_i-q|
\le \left(2+(i-1)(2m)^i\right)\sqrt q+1+\frac{m+1}{2}N_i. \tag{1}
$$

**Proof.** Over $U$, order $i$ distinct roots $Y_j$ of $G(Y)=b$ and choose lifts
$X_j^2+X_j=Y_j$. This gives a finite étale cover of degree $N_i$.
The group $A_m$ is transitive on ordered $i$-tuples for $i\le m-2$, since two spare
letters allow correction of parity. [Report IV, Lemma 13](../../report-IV/source/lift.tex)
gives independent Artin–Schreier classes for these roots over the geometric
splitting field. Hence the lifts also form one geometric orbit, so the cover is
geometrically irreducible. Its rational point count is $A_i$.

For the genus bound, use the divided differences from the proof of Theorem 10
in [Report IV, §5](../../report-IV/source/sidon.tex), now in $i$ variables.
Substitute $Y_j=X_j^2+X_j$, set $b=G(Y_1)$, and impose

$$
G[Y_1,\ldots,Y_j]=0,\qquad 2\le j\le i.
$$

The divided differences are polynomials, given by successively removing
the known linear factors of $G(Y)-b$ on the preceding equations. Over $U$
this selects precisely the ordered lists above. The $j$th equation has total
degree $D_j=2(m-j+1)$ and is monic of that degree in $X_j$.
Consequently the affine scheme is finite over $X_1$. At infinity the leading
forms remain monic in each new variable, so $X_1=0$ would force all coordinates
zero. In the chart $X_1=1$ at infinity there are only finitely many solutions.

The homogenized equations thus define a complete intersection curve in
$\mathbb P^i$. The omitted fibers contain no component, since the projection
to the affine $X_1$-line is finite and there are only finitely many points at infinity.
The curve is generically reduced, geometrically irreducible and has no embedded
components by the complete intersection property. By adjunction its arithmetic
genus bounds the genus $g_i$ of the smooth completion, giving

$$
2g_i\le 2+\left(\sum_{j=2}^i D_j-i-1\right)\prod_{j=2}^iD_j
\le 2+(i-1)(2m)^i.
$$

Since $G'$ is a nonzero square of degree at most $m-1$, at most $(m+1)/2$
values including infinity are omitted. Each fiber of the smooth completion
has at most $N_i$ points. Hasse–Weil now gives (1).

**Poisson limit.** Suppose $n\to\infty$, $m\to\infty$, $\log m=o(n)$ and the
above hypotheses hold along the sequence. There is no primality requirement on
$n$ for this limit. For uniform $b\in\mathbb F_q$ the distribution of $r_b$
converges to Poisson of mean $1/2$, and $W(d)/q\to p$.

For fixed $i\ge2$, putting the deleted finite fibers back into (1) costs
$O_i(m^{i+1})$ since $r_b\le m$. Thus

$$
\mathbb E\binom{r_b}{i}
 =\frac1{2^i i!}
 +O_i\left(\frac{m^i}{\sqrt q}+\frac{m^{i+1}}q\right).
$$

The first moment is exactly $1/2$. To see convergence directly, expand
$(1-x)^r$ in $x$ at zero through order $j$. For $0\le x\le2$ the absolute
remainder is at most $\binom r{j+1}x^{j+1}$, by Taylor's theorem since
$|1-x|\le1$ (and it vanishes for $r\le j$). For fixed $j$, the expected remainder
therefore has limit superior at most $(x/2)^{j+1}/(j+1)!$. Sending $j$ to infinity
gives $\mathbb E(1-x)^{r_b}\to e^{-x/2}$. On $0\le x\le1$ this identifies the
probability generating function. The laws are tight by the first moment, so every
subsequential limit has that generating function and equals Poisson of mean $1/2$.
At $x=2$ this gives the rank limit directly.

## 3. An effective comparison with the exponent $-5$

**Proposition.** Under the group and non-Gold hypotheses of §2, for $m\ge7$
and $\sqrt q\ge256m^5$ one has

$$
W(2m+1)\le\frac{19}{60}q+m^5\sqrt q<W(-5).
$$

For the upper bound, the degree-five Taylor polynomial of $(1-x)^r$ at $x=0$
is a lower bound at $x=2$. For $r\le5$ it is exact. For $r\ge6$ the integral
remainder is a positive multiple of

$$
\int_0^2(2-x)^5(1-x)^{r-6}\,dx\ \ge 0,
$$

as is seen by pairing $x$ and $2-x$ for $0\le x\le1$. Hence

$$
r\bmod2\le\sum_{i=1}^5(-2)^{i-1}\binom ri.
$$

Use this on $U$ and $r\bmod2\le r$ elsewhere. The first moment on the whole
field contributes $q/2$. For $2\le i\le5$, (1) gives
$|A_i-q|\le i(2m)^i\sqrt q$, using $N_i\le(2m)^i$ and $\sqrt q\ge256m^5$.
Consequently

$$
W(d)\le\frac q2\sum_{i=1}^5\frac{(-1)^{i-1}}{i!}
 +\sqrt q\sum_{i=2}^5\frac{i(2m)^i}{2i!}.
$$

The first term is $19q/60$. The second sum divided by $m^5$ is
$2/m^3+2/m^2+4/(3m)+2/3\le310/343<1$.

For the lower bound, use the [explicit estimate following Report IV, Theorem 18](../../report-IV/source/negative.tex)
at $D=5$, $\ell=3$. Omit the pair $\{0,1\}$, which changes $W$ by at most one.
On the unramified finite values of the rational map there, write $C_i$ for the sum
of $\binom{r_b}{i}$ with that pair omitted. Its ordered-root covers for $1\le i\le4$
have degrees $N'_i=10,80,480,1920$ respectively. The genus and deleted-fiber bounds
there give

$$
|2^i i! C_i-q|\le(2+2N'_i)\sqrt q+1+3N'_i.
$$

Four rational trace-zero roots force the fifth to be rational of trace zero
since all five sum to zero. Hence $C_5=C_4/5$ on these values. Their contribution
to the parity count is exactly
$C_1-2C_2+4C_3-(24/5)C_4$. Branch values contribute nonnegatively.
Substitution gives

$$
W(-5)\ge\frac{77}{240}q-212\sqrt q-317.
$$

Indeed the normalized absolute coefficients are at most $1/(2i!)$,
and summing the corresponding errors gives $(5081/24)\sqrt q+15161/48$
before allowing one for the omitted pair.
Since $77/240-19/60=1/240$ and $\sqrt q/240\ge(16/15)m^5$,
the comparison follows from $m^5/15>212+317$ for $m\ge7$.

This improves the comparison target in a more restrictive field-size range
than [Report IV, Theorem 10](../../report-IV/source/sidon.tex).
It does not bound arbitrary multi-run exponents. In particular, the argument
requires the stated group hypothesis and is ineffective for $m$ comparable to $q$.

## 4. Negative powers without a Sidon hypothesis

**Theorem.** Let $D\ge9$ be odd with $D+1$ not a power of two. For the
exponent $-D$ the following statements hold.

1. If $D\to\infty$ and $\log D=o(n)$, then $r_b$ for uniform $b$ converges in
   distribution to Poisson of mean $1/2$, and $W(-D)/q\to p$.
2. If $\sqrt q\ge512D^5$, then

$$
W(-D)\le\frac{19}{60}q+2D^5\sqrt q<W(-5).
$$

There is no group hypothesis here. This extends the rank comparison to negative
powers beyond the Sidon subgroups of [Report IV, §8](../../report-IV/source/negative.tex).
It does not assert that the full symmetric group or the exact fixed-degree formula
in Theorem 18 persists in all these cases. The excluded $D=2^k-1$ give cyclic
runs after negation when $k<n$.

### The group on the unordered pairs

Work over $k=\overline{\mathbb F}_2$. Put $L=(D+1)/2$, $Y=X^2+X$, and write

$$
F(X)=X^{-D}+(X+1)^{-D}=h(Y),\qquad
h(Y)=\frac{B_D(Y)}{Y^D},\qquad B_D(X^2+X)=X^D+(X+1)^D.
$$

Here $B_D$ is monic of degree $L-1$, with constant term one and simple roots.
Indeed the zeros upstairs correspond to the $D$th roots of unity other than one
under $X\mapsto X/(X+1)$, with reciprocal pairs giving the same $Y$.
Thus $h$ is separable of degree $D$, with a unique pole of order $D$ at zero.
Its geometric group $H$ is transitive and contains a full $D$-cycle by tame
inertia at the target infinity. Above the target zero there is a point of
index $L$ at $Y=\infty$, and $L-1$ simple points. Inertia there has one orbit
of size $L$ and fixes the remaining letters, even when $L$ is even.

These orbits imply primitivity. In a nontrivial block system each block has size
$a$ with $1<a\le D/2<L$. A block meeting the large orbit cannot contain a fixed
letter, since it would then be invariant under inertia and contain the entire
orbit. Hence $a$ divides both $L$ and $D$, which are coprime.

We show $H\supseteq A_D$. If $L$ is odd, tame inertia gives an $L$-cycle
with $L-1\ge4$ fixed letters, so this follows from
[G. A. Jones, Corollary 1.3](https://arxiv.org/pdf/1209.5169#page=2).
If $L$ is even, use [Jones, Theorem 1.2(1)](https://arxiv.org/pdf/1209.5169#page=1)
on the full $D$-cycle. The possible exceptions are as follows.

* The affine action in prime degree is impossible. A nonidentity element of
  inertia at zero fixes at least $L-1>1$ letters.
* In a projective action $D=1+Q+\cdots+Q^{s-1}$ with $s\ge2$ and $Q$ a prime power.
  The value $Q=2$ is excluded by the hypothesis on $D+1$. For even $Q\ge4$
  one has $D\equiv1\bmod4$, contrary to $D=2L-1\equiv3\bmod4$.
  For odd $Q$, $s$ must be odd. Then $Q\equiv3\bmod4$ would again give
  $D\equiv1\bmod4$. Thus $Q\ge5$ and $s\ge3$.
  A nonidentity projective linear map fixes at most
  $1+(Q^{s-1}-1)/(Q-1)$ lines by the eigenspace bound in
  [Report IV, Theorem 12](../../report-IV/source/jones.tex).
  This is strictly less than $(D-1)/2=L-1$.
  For a semilinear map with nontrivial field automorphism, the same bound
  suffices if the fixed lines do not span. Otherwise use a basis of fixed lines.
  Scaling the first nonzero coordinate to one gives at most
  $1+Q_0+\cdots+Q_0^{s-1}$ fixed lines, where $Q_0\le\sqrt Q$ is the size of
  the fixed field. Indeed ratios of possible nonzero values of each further
  coordinate belong to that field. Here $Q_0\ge3$ and
  $1+Q_0+\cdots+Q_0^{s-1}<Q^{s-1}/2\le (D-1)/2$.
  This again contradicts the inertia at zero.
* The remaining degrees are $D=11,23$. Both have $D+1=3u$ with $u=4,8$
  respectively. The derivative of $F$ vanishes at a finite nonpole precisely
  when $X/(X+1)$ is a nonidentity cube root of unity. The two such points
  give the same $Y=1$, with $h(1)=1$. There is no other ramified point over one.
  At $X=x_0+z$ with $x_0^2+x_0=1$, use
  $(1+z)^{-D}=(1+z)(1+z^u)^{-3}$.
  The coefficient of $z^j$ in $F(x_0+z)$ is the binomial coefficient
  $\binom{-D}j$ times $x_0^{-D-j}+(x_0+1)^{-D-j}$.
  The latter factor vanishes for $j\equiv1\bmod3$ and equals one otherwise.
  Through degree $u+1$ the binomial series has support $\{0,1,u,u+1\}$.
  The resulting supports are $\{0,5\}$ for $D=11$ and $\{0,8,9\}$ for $D=23$.
  Since $w=Y+1=z+z^2$, we have $z=w+O(w^2)$ and $z^8=w^8+O(w^{16})$.
  Thus

$$
h(1+w)-1=
\begin{cases}
 w^5+O(w^6),& D=11,\\
 w^8+w^9+O(w^{10}),& D=23.
\end{cases}
$$

The first expansion supplies a tame 5-cycle. The second supplies a 7-cycle
by the [local calculation (W1)](../../derivative-note/wild.tex) with $s=8$.
Equivalently, over the field $k((w))$ of one chosen sheet, the Newton polygon
of $(h(1+w+Z)-h(1+w))/Z$ starts with the segment from $(0,8)$ to $(7,0)$.
For $1\le j<7$ the coefficient at $Z^j$ has valuation at least $8-j$,
strictly above the segment. Thus the seven other local sheets have differences
of valuation $8/7$, forcing an orbit of size seven under the chosen sheet's
stabilizer. Its order is divisible by seven, so it contains a 7-cycle.
In either case the cycle fixes at least three letters, and Jones's corollary applies.

### Independence of the lifts

Let $y_1,\ldots,y_D$ be the roots of $h(Y)=b$ in its geometric splitting field $E$.
The sum of all roots vanishes by the coefficient of $Y^{D-1}$ in
$bY^D+B_D(Y)$. We claim that no nonempty proper subset sums to $z^2+z$ in $E$.

If such a relation holds, the action of $A_D$ on subsets and comparison of
two subsets differing by one exchange imply that every $y_j+y_k$ is an
Artin–Schreier difference. The group argument in [Report IV, Lemma 13](../../report-IV/source/lift.tex)
then gives a quadratic intermediate field between $k(b)$ and $k(X)$ for
$b=F(X)$. For clarity, the portion used here precedes the polynomial obstruction
in that proof. The lifted splitting group is transitive on $2D$ roots since $F$
is a separable rational map of degree $2D$. The kernel over $H$ is contained
in the simultaneous flip of all pairs because all pairwise sums of lifts lie
in $E$. The unique order-three lifts of 3-cycles generate a normal copy of
$A_D$ with two orbits of size $D$, as proved there. Its orbit partition
gives the asserted quadratic intermediate field.

By Lüroth this would give $F=U\circ V$ with degrees $2,D$ respectively.
Both poles of $F$ have odd order $D$, so $U$ cannot have a double pole.
It has two simple poles, each with a single preimage under $V$. After a change
of intermediate coordinate $V$ thus has divisor $D[0]-D[1]$, and is a constant
times $(X/(X+1))^D$. With $t=X/(X+1)$ this would make

$$
F=(1+t)^D(1+t^{-D})
$$

invariant under multiplying $t$ by a $D$th root of unity. The zero at one has
order $D+1$, whereas the other $D$th roots of unity are simple zeros.
This contradiction proves independence for every proper sublist.

### Counting in the rational case

Omit the pair $\{0,1\}$ and denote the resulting multiplicities by $r'_b$.
Over the complement $U$ of the branch values of $F$, the cover of ordered
$i$-tuples of distinct $Y$-roots with their lifts is geometrically irreducible
for $2\le i\le D-2$, by the group and independence just proved.
The target values zero and infinity are both branch values, so the points
$X=\infty,0,1$ do not occur there. Write $M=2D$ and
$N_i=2^i D!/(D-i)!$. This cover has degree $N_i$ and rational count

$$
A_i=2^i i!\sum_{b\in U(\mathbb F_q)}\binom{r'_b}{i}.
$$

To bound its genus take the full fiber product $C$ in $(\mathbb P^1)^i$ given
by $F(X_j)=F(X_1)$ for $2\le j\le i$. Each equation has divisor class
$M(H_1+H_j)$, where $H_j$ is a point in the $j$th factor pulled back to the
product. The projection to any factor is finite flat of degree $M^{i-1}$
by base change from the finite flat map $F$. Hence these equations define a
complete intersection curve. It is generically étale over the first factor,
and reduced since it has no embedded components. The tuple cover is an
open and closed part over $U$ and hence its closure is one geometric component.

Adjunction with $H_j\cdot C=M^{i-1}$ gives the arithmetic genus

$$
p_a(C)=1+\big((i-1)M-i\big)M^{i-1}.
$$

There are at most $M^{i-1}$ geometric components by projection to the first
factor. The normalization exact sequence bounds the sum of their genera by
$p_a(C)+M^{i-1}-1$, so the desired genus is at most $(i-1)M^i$.
Riemann–Hurwitz for $F$ bounds the number of deleted values by $2M-2$.
Hasse–Weil yields

$$
|A_i-q|\le2(i-1)M^i\sqrt q+1+(2M-2)N_i.
$$

For fixed $i$ this gives the same moment estimate as §2 with $D$ in place of
$m$. Restoring the pair changes a single multiplicity by one. This has no
effect on the asserted distributional limit or on the limiting parity density.

For the finite comparison take $2\le i\le5$. Under $\sqrt q\ge512D^5$
the last bound is at most $2i(2D)^i\sqrt q$. The first moment sum is
$q/2-1$, and restoring the omitted pair costs at most one in rank.
Applying §3's parity inequality therefore gives
$W(-D)\le19q/60+2D^5\sqrt q$. The lower bound on $W(-5)$ from §3 wins
because $\sqrt q/240\ge(32/15)D^5$ and $2D^5/15>212+317$.
