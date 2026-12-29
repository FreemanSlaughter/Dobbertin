# A cutoff of 20,620,000 by ordering the lifts

**Conditional theorem.** With the geometric inputs of Section 2 and
the large-index part of Theorem 2 of Babb and Gemini's
[projection paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/124dadba15a8af67e312d4ac3400ccb0a9c82824/inquiries/babb-gemini/quartic-projection/projection.tex),
the same classification holds for every
$$
                          n\ge N=20\,620\,000 .
$$
That paper obtains $33\,000\,000$. The two main changes here are
to start with the 98-multiplier cover, and to choose the side of the
rounding at three signed slopes of index 19. The projection paper
also gives the subfield step in Section 3, with the cost $C$.

## The index budget

Repeat Section 2 with the prime factors of $g$ in nondecreasing order,
as in the projection paper. At the first exceptional level $pm$, the
integer $r=n/m$ is at most 98 and its least prime divisor is $p$.
In particular $r=p$ for $p\ge11$. We have $p\le89$, and index two
is impossible. At every odd index $m\ge H_p$, where
$$
 H_p=\begin{cases}
 200\,000 & p=3,5,7,\\
 200p^3+1 & p=11,13,17,\\
 N/19 & p=19,\\
 2000p & 23\le p\le89 .
 \end{cases}
$$
Indeed $98\cdot200\,000<N$, $17(200\cdot17^3+1)<N$ and
$2000\cdot89^2<N$. The Kasami and one-carry steps of Section 2
need only $m>63p$. This leaves the two patterns in that section.
For $p\ge23$ apply the projection paper's Theorem 2. It uses a
multiplier in a prescribed nonzero residue class to put both pairs
in one interval. The rest of this section handles $p\le19$.

## Small orders and the lattice

Use $q=m/\gcd(t,m)$ as before. For $p<19$ we have $m>200p^3$.
Thus $q\le5p$ implies $m>8pq^2$ and the small-order argument of
Section 2 applies. In that argument only $q\le5p$ and $M=m/q>8pq$
are needed. At the larger endpoint $q'=p^2$ can also occur at
$p=5$, explicitly included in the prime-power input.

At $p=19$ use $q\le22p/5$ instead, since $8p(22p/5)^2<N/p$.
For $22p/5<q\le5p$ use the signed inverse of Section 3 with
$z=1/128$. The corresponding bound is
$$
                 30p(5p)/m+4.05/4.4<1.
$$
The pair pattern always has $q=m$. We may assume $q>5p$ below.

Take $v=(x,y)$ and $T$ as in Section 3. The ball for this norm
has area $4\int_0^{T/5}(T-s)\,ds=18T^2/25$. Applying Minkowski
to its interior gives $T\le\sqrt{50m/9}$. Put $c=192/25$.
We have $C(v)\le cT$ and $m>2200p^2$. Consequently $x\ne0$,
and if $y\ne0$ and $D(x)=1$ the test $pC(v)<m$ already suffices.
Here $D(x)$ denotes the $p$-part of $\gcd(x,m)$.

For $y\ne0$ we may therefore assume $p\mid x,y$. If $p<19$ then
$T\ge26p$. Indeed, otherwise $D(x)\le|x|<26p/5$, hence
$D(x)\le5p$. For $p\ge7$ this forces $D(x)=p$ and
$pD(x)C(v)<26cp^3<200p^3$. For $p=3,5$ even
$26c\cdot5p^3<200\,000$. Either would give a contradiction.

## Longer vectors

Use the companion point $w_*$ of Section 3. As in the projection
paper, write $w=w_*+uv$ where $u$ ranges over a real translate of
the integers. We have $\det(v,w)=m$. Whenever $p\mid x$, every
choice has first coordinate prime to $p$.

* If $y=0$, then $T\ge25p+5$. Choose between the two adjacent
  translates as in Section 3 to ensure $|u|\le1$ and first
  coordinate prime to $p$. The second coordinate stays nonzero.
  Now $C(v)=24T/5$.
* If $y\ne0$ and $T<\sqrt{2m}$, take $|u|\le1/2$. This keeps the
  second coordinate nonzero since $|(w_*)_2|\ge m/T>T/2$.
* Otherwise, for $y\ne0$ take $|u|\le1$, avoiding the single
  possible zero of the second coordinate.

In these cases we obtain, respectively,
$$
 \frac{pC(w)}m\le p\left(\frac{24}{T}+\frac{K T}{m}\right),
 \qquad K=24/5,\ c/2,\ c.
$$
For $y\ne0$ treat here $T\ge26p$ for $p<19$ and $T\ge25p$ for
$p=19$. Convexity reduces the comparisons to the following endpoints.
At $\sqrt{Bm}$ with $B=2,50/9$ even the square of the bound with
$K=c$ is at most $(576/B+48c+c^2B)/2200<1$. At the lower endpoints
use $m\ge H_p$. For the horizontal case
$$
 \frac{24p}{25p+5}+\frac{24p(25p+5)}{5H_p}<1
$$
by substitution for the seven primes. In the second case put
$k=26$ for $p<19$ and $k=25$ for $p=19$. Then
$24/k+ckp^2/(2H_p)<1$. This finishes all but the short nonhorizontal
vectors at index 19.

## Three directed roundings

Take $p=19$, $T<25p$, $x>0$ after reversing the vector if necessary.
Set $a=x/p$, $b=|y|/p$. These are positive integers with $a\le4$
and $a+b\le24$. Thus $D(x)=p$. The following replacements for
$C_1$ in (2) follow from the degree lists of Section 3. We give
them for arbitrary nonzero coordinates $X,Y$.

| Sign of $XY$ | $z$ | Cost |
|---|---:|---|
| Positive | $1/17$ | $18.89\lvert X\rvert+4.35\max(\lvert X\rvert,\lvert Y\rvert)$ |
| Negative | $1/17$ | $19.59\lvert X\rvert+4.35\max(\lvert X\rvert,\lvert Y\rvert)$ |
| Positive | $1/10$ | $18.21\lvert X\rvert+4.61\max(\lvert X\rvert,\lvert Y\rvert)$ |

For the negative sign the cost also bounds that of the two-pair
pattern after exchange, by the first row. After removing a factor
$p$, the first two rows give at most $150.12$ for $a\le3$, at most
$156.66$ for $a=4,b\le18$, and $158.21$ for $(a,b)=(4,19)$
with positive sign. In each case the test on $v$ holds since
$$
             158.21\cdot19^4=20\,618\,085.41<N.
$$

For the other three signed slopes, choose the translate on the side
that reduces the absolute value of the first coordinate. Write
$y=\epsilon bp$ with $\epsilon=\pm1$, $W=m/T$, and take
$$
 w_*=(-\epsilon,1)W,\qquad w=w_*+uv,\qquad 0\le\epsilon u<1 .
$$
Then $|w_1|=W-4p|u|>0$ and $w_2=W+bp|u|$. Indeed
$m>(24p)^2$. This time $D(w_1)=1$.

* For $b=20$ and either sign, $T=24p$. The increase in $C_1$ is
  at most $(20\cdot4.8-4\cdot18.8)p=20.8p$. Hence
  $pC_1(w)/m\le23.6/24+20.8p^2/m<1$.
* For $b=19$ and $\epsilon=-1$, $T=23p$ and both entries of
  $w$ are positive. The last cost row increases by at most
  $(19\cdot4.61-4\cdot18.21)p=14.75p$. Thus the ratio is at most
  $22.82/23+14.75p^2/m<1$.

This proves the conditional theorem. The [exact checks](projection.py)
cover 231 ascending steps, all endpoint and degree estimates, and
the 172 signed slopes. The argument leaves the smaller dimensions
outside the ranges of Section 1 for further work.
