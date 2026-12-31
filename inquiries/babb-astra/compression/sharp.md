# An explicit bound for the last moving position

This is the quantitative version of the [signed relation lemma](approximation.md).
Babb and Gemini’s *Short relations for a lift of a Gold power* uses a sharper rounding
of the counting cost, a sieve on a lattice basis and a norm dual to the
cost. We use those ideas here. The changes are to use a Euclidean
shortest vector in scaled coordinates, separate one direction on a flat
face of the cost ball, and exploit the reduced prime range from the
circle cover. In particular the worst direction no longer pays a sieve
error. All constants below have [integer checks](descent.py).

## Statement

Put $C(x,y)=(24/5)(4|x|+\max(|x|,|y|))$. Let $3\le p\le89$ be an
integer. Assume either $m\ge625\,000\,000$ or both $p\le83$ and
$m\ge560\,000\,000$. For an integer $t$ of additive order
$q=m/\gcd(t,m)>5p$ modulo $m$, there exist integers $l,r$, both
nonzero, with
$$
                     lt\equiv r\bmod m,\qquad
         p\gcd(l,m) C(l,r)<m .                             \tag{1}
$$

For the two applications, write $d=\gcd(l,m)$,
$M=m/d$, $\ell=|l|/d$, $u=|r|/d$. Thus $\gcd(\ell,M)=1$ and
$\ell t\equiv\pm u\bmod M$. We use the counts before final rounding
in *Paired positions*, Section 1, and *An adjacent carry*, Section 1.
In the paired case exchange the pairs if necessary and put $s=u$.
For the positive adjacent case put $s=\max(\ell,u)$. Their first
bound with $N=pd\ell$ gives
$$
 B_c\le 8^N4^{3N}(16/7)^{d\ell+2pds},
 \qquad B_c^2<2^{pd((18+12/(5p))\ell+(24/5)s)}.
$$
For the negative adjacent case $s=\ell+u$ and
$$
 B_c\le 2^{7N}(16/7)^{2pds},\qquad
 B_c^2<2^{pd(14\ell+(24/5)s)}.
$$
Here $(16/7)^5<2^6$, and both $18+12/(5p)$ and $14+24/5$
are at most $96/5$. Consequently (1) gives $B_c^2<2^M$ and
$M>\ell$ as required in the two proofs. A positive adjacent
relation with $u=2\ell$ already gives a linear power on the
degree-$M$ subfield. These applications still rely on the
geometric constructions and twisted count in the two drafts.

## The short sieve

If $m\ge2^{42}$ use the elementary lemma, since
$C(l,r)\le19|l|+5\max(|l|,|r|)$. In the remaining range we use
three finite facts. In an interval of $K$ consecutive integers,
forbidding one class for each of at most $k$ distinct primes leaves
at least one integer in the following cases.

| $k$ | 8 | 10 | 12 |
|---:|---:|---:|---:|
| $K$ | 34 | 46 | 300 |

Here is the finite proof implemented by the checker. On the surviving
subset of $[0,K-1]$, allow an arbitrary singleton deletion for any prime
that would cover at most one point, including all primes at least $K$.
Defer such singletons to the end. If the number of points exceeds
the remaining budget, try the smallest prime actually used for a
deletion of at least two points, in every possible way. The sum of
the largest available class sizes, one maximum per remaining prime
and padded with ones up to the budget, bounds the possible coverage
from above. Prune a branch only when this sum cannot cover the
surviving set. Exhaustion proves the table.

## Scaled reduction

Let $v=(x,y)$ minimize $\lambda=\sqrt{16x^2+y^2}$ on the nonzero
vectors of the lattice $xt\equiv y\bmod m$. The scaled lattice
$(4x,y)$ has determinant $4m$. Extend the primitive vector $v$ to
an oriented basis $v,w_0$. By subtracting an integer multiple of
$v$ in the scaled coordinates, one gets a second basis vector with
parallel component at most $\lambda/2$ in absolute value and
perpendicular component $4m/\lambda$. It has length at least
$\lambda$. Thus
$$
 \lambda^2\le 8m/\sqrt3 < (43/20)^2 m,\qquad
 C(v)\le (24/5)\sqrt 2\,\lambda .
$$
The latter follows from $4|x|+\max(|x|,|y|)\le\sqrt2\,\lambda$.
A nonzero vertical vector has length at least $m$, so $x\ne0$.

Let $d=\gcd(x,m)$. For $y\ne0$, return $v$ if (1) holds.
Otherwise $m/d\le pC(v)$. For $y=0$ we have $|x|=d=q>5p$.
In any interval of $K$ consecutive integers $j$ we can arrange that
the first coordinate of $w=w_0+jv$ is coprime to $m$. Indeed the
first coordinates of $v,w_0$ are coprime by surjectivity of the
first lattice projection. Primes dividing $x$ impose no condition.
Each other prime dividing $m$ forbids one class, and their number
is at most the number of distinct prime divisors of $m/d$.
The second coordinate of the chosen $w$ is nonzero since $q>1$.

For $m<3\,200\,000\,000$, the two bounds for $m/d$ above give
$m/d<223\,092\,870$, the product of the first nine primes.
For $m<200\,000\,000\,000$ the product of the first eleven exceeds
$m$, and for $m<2^{42}$ the product of the first thirteen exceeds
$m$. Accordingly use the following endpoint tests. For each row
$P$ is an upper bound on $p$ and $m_0$ a lower bound on $m$.

| $P$ | $m_0$ | $K$ |
|---:|---:|---:|
| 83 | 560,000,000 | 34 |
| 89 | 625,000,000 | 34 |
| 89 | 3,200,000,000 | 46 |
| 89 | 200,000,000,000 | 300 |

Choose the first applicable sieve length, using either of the first
two rows for $K=34$ according to the hypothesis.

## Three cases

**Horizontal shortest vector.** Solve $lt\equiv m/q\bmod m$.
Using the sieve on this progression of step $q$, choose
$0<|l|\le Kq/2$ coprime to $m$. Put $r=m/q$. Since
$5p<q\le Q\sqrt m$ for $Q=43/80$, the bound needed is
$$
 \frac{24p}{5}\max\{5Kq/2,2Kq+m/q\}<m.
$$
Use the right endpoint for the first term and both endpoints for
the convex second term. The three sufficient inequalities are
$$
 (12KPQ)^2<m_0,\qquad 48KP^2<m_0/25,\qquad
 ((24/5)P(2KQ+1/Q))^2<m_0.
$$

**Length at least $\sqrt m/10$.** Among the $K$ translates nearest
to a perpendicular vector in the scaled coordinates we may take a
coprime first coordinate. The parallel component is at most
$K\lambda/2$ in absolute value. For $b=\lambda^2/m$ the square of
$pC(w)/\sqrt m$ is bounded by
$$
            2P^2(24/5)^2(16/b+K^2 b/4).
$$
At $b=1/100$ and $(43/20)^2$ this is strictly less than $m_0$ in
every row. Convexity proves (1).

**Nonhorizontal and shorter.** Define $T=\max(5|x|,|x|+|y|)$.
Then $T\le 5\lambda/4<\sqrt m/8$ and $C(v)\le192T/25$.
Write $(|x|,|y|)=d(a,b')$ with $a,b'\ge1$. The crucial distinction is
$$
 \frac{d C(v)}{T^2}\le
 \begin{cases}
 192/125 &(a,b')=(1,4),\\
 168/125 &\text{otherwise}.
 \end{cases}
$$
Indeed if $T/d\ge6$ the upper bound is $(192/25)/6$.
For $T/d=5$ substitute $a=1$, $1\le b'\le4$.

In the first case reflect coordinates if necessary to take $v=(d,4d)$.
This is just an isometry for the search, with the same absolute costs
and gcd conditions. Reorient the basis accordingly. The real line
of determinant $m$ against $v$ consists of $(l,4l+m/d)$.
On the entire segment $-m/(5d)\le l\le0$ the cost is constant,
equal to $24m/T$. The segment has length $m/(5d^2)>640$ in units
of the lattice step, by $\lambda^2=32d^2<m/100$. Thus the sieve
fits inside the segment. Since $m\le p d C(v)$, we have
$T^2\ge125m/(192p)$. It suffices that
$576(192/125)P^3<m_0$. At $P=89$ the left side is
$623\,711\,453.184$.

In the other cases $T^2\ge125m/(168p)$. One real vector $w_*$
of determinant $m$ against $v$ has cost exactly $24m/T$.
For $T=5|x|$ take $(0,m/x)$. Otherwise use
$(m/T)(-\operatorname{sgn} y,\operatorname{sgn} x)$.
Choose the $K$ translates nearest $w_*$ along the line
$w_0+\mathbb R v$. One has coprime first coordinate and
$$
 C(w)\le 24m/T+96KT/25.
$$
For $b=T^2/m$, the square of $pC(w)/\sqrt m$ is bounded by
$$
 P^2\left(576/b+48(96K/25)+(96K/25)^2 b\right).
$$
At $b=125/(168P)$ and $1/64$ this is less than $m_0$ for the
four rows. Convexity again proves (1), completing the argument.
