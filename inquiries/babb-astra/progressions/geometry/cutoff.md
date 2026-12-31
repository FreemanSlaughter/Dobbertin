# A uniform cutoff at dimension 127

**Claim for review.** For every $n>127$ and every step $t$, the product of the four Frobenius images fails APN. This argument uses the [cyclic trace proposition](flags.md), but it does not use the draft's 229-pair list, its separate even-degree argument or its cutoff at 300.

The main ingredient is a uniform growth bound on products of just two fixed matrices. A polygon adapted to that bound gives the conclusion for all $n\ge150$ by Minkowski's theorem. In the intervening dimensions three short relations need the exact coefficients.

## A five-letter certificate

Write $M_0,M_1$ for the two transfer matrices in the cyclic trace argument for $A$, with edge increment 0 or 1. Their entries are nonnegative. This can be checked in the construction, or by fixing the last three multiplicities of a row. If their sum is positive the multinomial coefficient is nondecreasing in the first multiplicity. When their sum vanishes, omitting the forbidden constant term also gives a nonnegative difference.

For a binary word $w$, let $P_w$ denote the ordered product of its matrices, and put
$$
 c(w)=15^{|w|}16^{\#\text{ ones in }w},\qquad v=(32M_0+M_1)^7\mathbf 1 .
$$
Here $|w|$ denotes length. The following two inequalities suffice. The [exact checker](uniform.py) verifies them by rational arithmetic over $16$ choices for each four-letter word $u,w$ and two choices of the bit $b$. Vector inequalities are coordinatewise. Every denominator is positive.

* $P_{wb}v\le c(b)P_w v$.
* For $a_j(w,b)=\max_i (P_{wb})_{ij}/(P_w v)_i$,
  $$
   \sum_j a_j(w,b)(P_u v)_j\le \frac{199}{200} c(u)c(b).
  $$

It follows that $\operatorname{tr}(P_z)\le (199/200)c(z)$ for **every** word $z$ of length at least five. Indeed write $z=rb$ and take $u,w$ the first and last four letters of $r$ respectively. By the definition of $a_j$ and nonnegativity we have $P_z e_j\le a_j(w,b)P_r v$. Strip the letters of $r$ from the right using the first inequality with the four immediately preceding letters. This gives
$$
 P_r v\le \frac{c(r)}{c(u)}P_u v .
$$
Take the $j$th coordinate and sum over $j$, using the second inequality. The words $u,w$ are allowed to overlap.

In the product defining $A$, the edge increments sum to $s$. If $s\le\ell$ these increments are bits. If $s>\ell$ they are at least one, and each unit of increment beyond one multiplies each entry by at most $2^6$, since each of the three state coordinates is at most two. Thus for $\ell\ge5$,
$$
 A\le\frac{199}{200} C(\ell,s),\qquad
 C(\ell,s)=15^\ell 16^{\min(\ell,s)}64^{\max(0,s-\ell)}.
$$

For $B$ each row selects a single position, of four possible positions, and each vertex receives exactly one selection. The selected directed paths wind through equally many edges at each cut of the cycle, since at each vertex one path starts and one ends. No path uses more than three edges, so each cut is crossed at most three times, with multiplicity. Hence $B\le 4^\ell 2^{3s}$. Since $2(4/15)^5<1/200$, we obtain
$$
 A+2B\le C(\ell,s).
$$
For $\ell=2,3,4$ check this last inequality directly at $0\le s\le\ell$. From $s=\ell$ onwards both transfer matrices increase entrywise by a factor of at most $64$ per **additional unit on an edge**, giving the same bound. This proves the estimate for all $\ell\ge2$.

## A polygon of short relations

Let $\alpha=86/11$, so $15^{22}<2^{86}$. Put
$$
 H(x,y)=\max\{\alpha |x|+8|y|,\ (\alpha-4)|x|+12|y|\}.
$$
Then $C(\ell,s)^2\le2^{H(\ell,s)}$. Consequently a primitive relation $\ell t\equiv\pm s\bmod n$ with positive $\ell,s$, $\gcd(\ell,s)=1$, $\ell\ge 2$ and $H(\ell,s)<n$ gives failure by the cyclic trace proposition. Indeed $A+2B<\sqrt{2^n}$ suffices there.

The same sufficient condition works for $\ell=1$. Use the ordinary curve argument in the proof of the main theorem of [the progression draft](https://git.cypherstack.com/math-research/dobbertin/src/commit/ac0276fb160c259711b9bc7a36237ddfef3334c5/inquiries/babb-gemini/quartic-progressions/progressions.tex). Here $n>12s+\alpha-4$ implies $n\ge12s+4$. For the odd exponent $a=1+2^s+2^{2s}+2^{3s}$ put $b=a-3$. The draft uses the [Hernando–McGuire theorem](https://arxiv.org/abs/0903.2016) to obtain an absolutely irreducible factor defined over $\mathbb F_2$ of degree at most $b$ after removal of the trivial lines. The exponent has weight four and is different from 57, the only weight-four Kasami integer. With $q=2^n$ we have $\sqrt q\ge 4\cdot 2^{6s}>b^2$, whence
$$
 q+1-(b-1)(b-2)\sqrt q-3b>0
$$
as required by the curve argument.

We may assume $\gcd(n,t)=1$, since otherwise restriction to the subfield of degree $\gcd(n,t)$ gives the additive function $x^4$ on at least four elements. Consider the lattice of $(x,y)$ with $xt\equiv y\bmod n$. Its determinant is $n$. The open convex region $H(x,y)<n$ is centrally symmetric. Its first-quadrant boundary joins
$$
 (n/\alpha,0),\quad (n/(\alpha+8),n/(\alpha+8)),\quad (0,n/12).
$$
Its full area is $2n^2(1/\alpha+1/12)/(\alpha+8)$, greater than $4n$ when
$$
 n>\frac{24\alpha(\alpha+8)}{\alpha+12}
 =\frac{179568}{1199}.
$$
Thus for $n\ge150$ there is a nonzero lattice point inside the region. Neither coordinate can be zero by the unit condition and the axis intercepts. By changing signs as needed we get $l,r>0$ with $l(\pm t)-r=kn$.

Divide $l,r,k$ by their common divisor. Now $g=\gcd(l,r)$ is coprime to $k$, so $g\mid n$. Write $\ell=l/g$, $s=r/g$, $h=n/g$. The relation descends to a primitive one modulo $h$ with $H(\ell,s)<h$. The sufficient condition just proved applies in the subfield of degree $h$. A derivative collision there remains one in the original field.

## The last 22 dimensions

For $128\le n<150$ the checker visits 930 unit steps up to sign. It tries $1\le l\le\lfloor n/7\rfloor$ and $r$ the absolute least residue of $lt$. Larger $l$ cannot satisfy $H(l,r)<n$. The three failures of the polygon test all satisfy the exact cyclic trace inequality with the following relations.

| $n$ | $t$ | $\ell$ | $s$ | $A+2B$ |
|---:|---:|---:|---:|---:|
|131|40|13|4|41,663,148,576,926,842,450|
|131|47|3|10|2,673,104,983,483,562,818|
|133|61|2|11|84,475,499,166,777,751,650|

This proves the claimed uniform cutoff subject to the cited geometric inputs. Run the following in the geometry directory to reproduce all finite parts.

~~~sh
python3 -B uniform.py
~~~
