# A short signed relation with a controlled common divisor

The next lemma handles the moving position in two kinds of lifts of
a Gold power. The coefficient of the common divisor matters. A small
lattice vector alone can give a common divisor as large as either
coordinate. The proof samples consecutive translates of a second
basis vector, keeping the product of the common divisors small.

**Lemma.** Let $m,p$ be integers with $m\ge 2^{42}$, $3\le p\le89$, $t\in\mathbb Z$. Put
$q=m/\gcd(t,m)$. If $q>5p$, there exist positive integers $l,r$ with
$$
 lt\equiv\pm r\bmod m,\qquad
 p\gcd(l,m)(19l+5\max(l,r))<m .                    \tag{1}
$$
Neither $p$ nor $m$ needs to be prime.

## A basis and 24 translates

Take the lattice
$$
 \Lambda=\{(24l,5r):l,r\in\mathbb Z,\quad lt\equiv r\bmod m\}.
$$
It has determinant $120m$. A shortest nonzero Euclidean vector $v$
has length $\lambda\le\sqrt{240m}$ by Minkowski applied to a square
of half-side just above $\sqrt{120m}$. It cannot be vertical since
a nonzero vertical vector has length at least $5m$. Write $L(v),R(v)$
for its two **unscaled** coordinates. Taking their absolute values
allows either sign in (1). For every vector $z$,
$$
 19|L(z)|+5\max(|L(z)|,|R(z)|)
 \le 24|L(z)|+5|R(z)|\le \sqrt2\,\|z\|.
$$

Suppose first $R(v)\ne0$. If $\lambda\le4\sqrt{m/p}$, use $v$.
Indeed $\gcd(L(v),m)\le\lambda/24$, and $16\sqrt 2<24$.

Otherwise extend the primitive lattice vector $v$ to a basis $v,w$
and reduce the parallel component of $w$ to absolute length at most
$\lambda/2$ by adding multiples of $v$. Its perpendicular component
has length $120m/\lambda<30\sqrt{pm}$. Each of the 24 vectors
$z_j=w+jv$ for $-11\le j\le12$ therefore satisfies
$$
 2\|z_j\|^2 < 2\left(900\cdot89+(25/2)^2\cdot240\right)m
 <490^2m.
$$
None is vertical. At most one is horizontal since $R(v)\ne0$.
Keep any 23 with both entries nonzero.

Set $d_j=\gcd(L(z_j),m)$. We claim $\prod_j d_j\mid m\cdot23!$.
Indeed $L(w),L(v)$ are coprime since the unscaled first projection
of the whole lattice is $\mathbb Z$. Fix a prime dividing some
$d_j$ and choose $j_0$ with maximal valuation. This prime does
not divide $L(v)$. For $j\ne j_0$ the valuation of $d_j$ is at
most the valuation of $j-j_0$, by subtraction. The product of the
absolute differences divides $(11+j_0)!(12-j_0)!$, a divisor of $23!$.
The maximum itself is bounded in valuation by $m$, proving the claim.

For some retained $j$ we now have
$$
 d_j\le(m\cdot23!)^{1/23}
 <34(m/2^{42})^{1/23}.
$$
Since $89\cdot490\cdot34<2^{21}$ and $1/23<1/2$, this gives (1).

## The horizontal case

If $R(v)=0$, then $|L(v)|=q$. Solve $Lt\equiv m/q\bmod m$
and center $L$ modulo $q$. Such a solution exists because
$t/(m/q)$ is a unit modulo $q$. This gives $|L|\le q/2$, whence
$$
 (24q)^2\le(12q)^2+(5m/q)^2,\qquad
 q^2\le5m/\sqrt{432}<m/4 .
$$

Every solution of this congruence is in a single unit class modulo $q$.
Put $J=\lfloor\sqrt m/1100\rfloor$. We show below that among any $J$
consecutive members of this progression some member is coprime to $m$.
Choose the $J$ closest to zero. With $l$ the absolute value of a
coprime member and $r=m/q$ we have $0<l\le Jq/2$.

It suffices that $12pJ q^2<m(q-5p)$, since then
$p(24l+5r)<m$. If $q\ge10p$ use $q-5p\ge q/2$ and
$24pJ q\le 12\cdot 89 m/1100<m$. Otherwise, for **integer** $p$
the function $q^2/(q-5p)$ decreases up to $10p$, giving
$$
 12pJ q^2/(q-5p)\le 12\cdot89\cdot446^2\sqrt m/1100 < m.
$$

## A short sieve

Let $\nu$ count the distinct prime divisors of $m$. Only the primes
not dividing $q$ have to be avoided, each forbidding one index class
in the progression. Write these primes in increasing order. For the
first $k$ use inclusion-exclusion, and put
$\alpha=\prod_{i\le k}(1-1/p_i)$. At least
$$
 J\alpha\left(1-\sum_{i>k}1/p_i\right)-2^k(\nu-k+1)           \tag{2}
$$
indices survive. In fact the first count has error at most $2^k$,
and each tail prime removes at most $J\alpha/p_i+2^k$ by the
same inclusion-exclusion and the Chinese remainder theorem.

If $\nu\le12$, take the first three primes or all available if fewer.
Then $\alpha\ge4/15$ and the tail sum is at most the sum of the
reciprocals of primes from 7 through 37. The error is at most 80,
and $J\ge1906$ makes (2) positive.

If $\nu\ge13$, put $K=\lceil\nu/2\rceil$ and use $k=K$ or all
available if fewer. Then $\alpha\ge1/(K+1)$ since $p_i\ge i+1$.
Any tail has sum less than $1/2$ since $p_i\ge 2i-1$ there. The error
is at most $2^K(\nu-K+1)$ by monotonicity in $k\le K$.
It suffices that
$$
 J>2(K+1)2^K(\nu-K+1).
$$
For $\nu=13$, the product of the first 13 primes is
$304250263527210$ and already gives $J>14336$. At each further
primorial the lower bound on $J$ grows at least sixfold, whereas
the displayed right side grows by a factor below three. This proves
the sieve assertion and completes the proof.

Run [the checker](descent.py) to verify the constants. It also checks
the prime-power labels in the application to small $q$.
