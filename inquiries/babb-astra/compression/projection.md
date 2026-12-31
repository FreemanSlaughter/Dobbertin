# A cutoff of nine million by signed approximation

**Conditional theorem.** Assume the geometric and lifting results of
Section 2, the compression criterion of Section 1 and Theorem 1 of
Babb and Gemini's [weighted lift paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/28034a2e1da7bc5fefedc0ff8bf58f9e44816608/inquiries/babb-gemini/quartic-weighted-lifts/weighted.tex).
For $n\ge9\,000\,000$ the weight-four APN supports are exactly the
translations of $\{0,3,4,5\}$ when $3\nmid n$. There are none when
$3\mid n$.

Keep the ordering of Section 4. We prove the needed projection estimate
here, using the idea of prescribed residues from
[Babb and Gemini](https://git.cypherstack.com/math-research/dobbertin/src/commit/124dadba15a8af67e312d4ac3400ccb0a9c82824/inquiries/babb-gemini/quartic-projection/projection.tex).
The numerical bounds of Section 4 are no longer needed. At the first
exceptional level $pm$, the predecessor $m$ satisfies

| Index $p$ | Sufficient bounds on $m$ |
|---|---|
| $3,5,7,11,13$ | $m>1300p^2$, $m>200p^3$ and $m>291p^3$ if $p=3$ |
| $17$ | $m>1300p^2$ and $m>97p^3$ |
| $19$ | $m>1300p^2$ and $m>69p^3$ |
| $23\le p\le89$ | $m\ge1120p$ |

Indeed $n/m\le98$ has least prime divisor $p$, so is at most $93,95,91$
at $p=3,5,7$ respectively, and equals $p$ for $p\ge11$.
In particular $69\cdot19^4=8\,992\,149$ and
$1120\cdot89^2=8\,871\,520$. Section 2 excludes the quadratic step,
Kasami lifts and all one-bit splits. The two remaining patterns are
$$
 \mathrm{I}:\{0,Am,t,t+Bm\},\qquad
 \mathrm{II}:\{0,Am,1+Bm,t\}
$$
with $p\nmid A$ and, in I, $p\nmid B$ and $\gcd(t,m)=1$.

## Two numerical tests

For $xy\ne0$ and $xt\equiv y\bmod m$ put $D(x)=p^{v_p(\gcd(x,m))}$.
By the subfield argument of Section 3 and the weighted lift paper,
either pattern fails APN if
$$
 pD(x) F(x,y)<m,\qquad F(x,y)=12.115|x|+4|y|.                 \tag{3}
$$
In II, for $xy>0$ one can instead use
$$
 F_+(x,y)=|x|\big(4.115+4\log_2(3+2^{|y/x|})\big).           \tag{4}
$$
To check the substitution put $d=\gcd(x,m)$, $h=d/D(x)$ and
$m'=m/h$. Both tests imply $m'>5$ and $0<|y|<m$. As in Section 3,
the restricted labels in degree $pm'$ are distinct or give the
excluded cubic. The required units modulo $p$ persist. Apply
Corollary 2 of the weighted lift paper to $(x/h,y/h)$, or its
Theorem 1(2) to $\ell=|x|/d$ and $u=|y|/d$ with base $M=m/d$
and divisor $D(x)$. Indeed $\ell t\equiv u\bmod M$ in (4) and
$\gcd(\ell,M)=1$. These substitutions give (3) and (4).

For an integer multiplier $h\ne0$ in degree $L$, an arc of integer
length $s$ is sufficient for compression if
$$
                        24|h|+4.01s<L.                       \tag{5}
$$
This follows from Section 1 with its series parameter $1024$.
Reverse the arc for negative $h$, take $f=\gcd(h,L)$ and assume
the marks are distinct. Dividing the differences and $|h|$ by $f$
gives a unit denominator in degree $L/f$, where the original labels
are still distinct. Remove any remaining common factor.
By Section 1 an APN example restricts to a Kasami translate.
This is impossible if two labels coincide modulo some divisor
greater than five of $L/f$.

## Small order at the lower indices

Let $q=m/\gcd(t,m)$. In I we have $q=m$. For II and $p\le19$,
suppose $q<5p$ and put $M=m/q$. The argument of Section 2 uses
the prime case for $M>8p$, the prime-power case for
$M>8p\,p^{v_p(q)}$ if $p\mid q$, and the two-prime case for
$M>8p r$ with a prime $r\mid q$ if $p\nmid q$ and $q>1$.
At $p\le13$ these follow from $m>200p^3$. The case $p=5,q=25$
is absent by strictness.

At $p=17,19$ the first bound holds, the second follows from
$p^{v_p(q)}=p$ when $p\mid q$, and the third holds for $r\le5$.
Suppose we need the two-prime case with $r\ge7$. Recall the last
paragraphs of Section 2. In degree $L=prM$, after translation the
actual positions are
$$
                   0,\quad 1,\quad uM,\quad vM,
$$
where $u,v$ have orders $p,r$ modulo $pr$. This uses the carry
argument in degree $pM$ to force the distinguished label to be $1$.
Take $h$ coprime to $pr$ with $hu\equiv r$, $hv\equiv p\bmod pr$
and $|h|\le pr/2$. Indeed the first congruence specifies a unit
modulo $p$ and the second a unit modulo $r$. If the sign is
negative, the mark $h$ lies just to the left of zero. Thus the
span is at most $\max(p,r)M+|h|$.
Here $M>1000$ and $2M>5pr$ by $m>69p^3$ and $q<5p$.
The marks are distinct and
$$
       (24|h|+4.01s)/L\le28.01/(2M)+4.01/7<1.
$$
Since $f=\gcd(h,L)\mid M$ and $M/f>5$, the two labels
$0,uM$ give the contradiction after (5).

## A grid with a prescribed residue

By the smallest circular gap among the first $5p$ multiples
of $t/m$, and cancellation of a common factor, choose
$$
 1\le d<5p,\quad \gcd(d,k)=1,\qquad r=dt-km,\quad |r|\le m/(5p).
                                                               \tag{6}
$$
Always $q\ge d$. Otherwise the distance of $t/m$ from $k/d$
is at least $1/(qd)$, contradicting (6).

We treat both patterns at $p\ge23$, and I also at $p=19$.
For $p\ge23$ we have $d\ge9$. Indeed $d\le8$ implies $D(d)=1$.
If $r\ne0$, (3) applies since $12.115\cdot8p+4m/5<m$.
If $r=0$, then $q=d$ and the small-order argument of Section 2
applies since $m>8p\cdot8^2$. In I at $p=19$ we have $d\ge20$.
Here $q=m$, and $d\le19$ would give
$12.115\cdot19p^2+4m/5<m$ even with $D(d)=p$.

Choose $c\ne0\bmod p$ so the centered residues $a,b$ of $cA,cB$
satisfy
$$
 \begin{array}{ll}
 \mathrm{I}:&\max(|a|,|b|)/p\le R,\qquad
 R=4/23\ \text{or }4/19\text{ at }p=19,\\
 \mathrm{II}:&R=\operatorname{span}\{0,a,b\}/p\le5/23 .
 \end{array}
$$
This finite check tries every nonzero $a$ for each $B/A$.
Use $d$ consecutive integers $j$ with $|j+c/p|\le d/2$
and put $h=c+pj$. Thus $0<|h|<5p^2/2<m/5$.
The points
$$
      z_j=\frac{ht}{pm}=(j+c/p)\frac{k}{d}
                         +(j+c/p)\frac{r}{dm}\pmod1
$$
differ from a regular grid by at most $1/(10p)$.
They are distinct by $q\ge d$.

In I choose a grid point nearest to $(a-b)/(2p)$.
The pairs $(0,a/p)$ and $(z_j,z_j+b/p)$ have midpoint distance
at most $1/(2d)+1/(10p)$ after lifting. Their total span divided by
the circumference is at most $R+1/(2d)+1/(10p)$.
The pairs cannot meet since $q=m>|h|$.

In II use the two grid points nearest the midpoint of
$\{0,a/p,b/p\}$. At most one choice has $q\mid h$.
Indeed if $p\mid q$ neither does, and otherwise two choices would
have indices differing by a multiple of $q$. Thus one $z_j$
avoids both $0,a/p$. Its distance to the midpoint is at most
$1/d+1/(10p)$. Move the third mark by $h/(pm)$, so that the
normalized span is at most
$$
          \max(R,R/2+1/d+1/(10p))+|h|/(pm).
$$
This shifted mark avoids the first two since $0<|h|<m$.
A tie with $z_j$ means $t\equiv1+Bm\bmod pm/f$ for
$f=\gcd(h,m)$, giving the excluded cubic of Section 3.

Both span bounds imply (5) on substituting the indicated lower
bounds on $d,m$. Since $p\nmid h$, we have $\gcd(h,pm)=f\mid m$
and $m/f>5$. The labels $0,Am$ give the required tie modulo $m/f$.

## A directed companion at a short rational slope

It remains to handle $p\le17$, and II at $p=19$. With (6) we can
assume $q\ge5p$ and $r\ne0$. Write $H=m/p^2>1300$.
If $D(d)=1$, (3) follows from $5\cdot12.115/H+4/5<1$.
Otherwise $p\mid d,r$ and we have
$$
    v=(d,r)=(pa,\epsilon pb),\qquad
    1\le a\le4,\quad 1\le b\le H/5,\quad \epsilon=\pm1.
$$
The relation lattice has basis $(1,t),(0,m)$ and determinant $m$.
Since the coordinates of $v$ in that basis are $(d,-k)$, it is
primitive. Choose a lattice vector $w$ with $\det(v,w)=m$.
Its first coordinate is a unit modulo $p$, by the determinant in
basis coordinates. All choices differ by integral multiples of $v$.

For $b\ge13$ choose the translate
$$
       w=(-\epsilon m/(pb),0)+\epsilon\lambda v,\qquad 0<\lambda\le1.
$$
Both coordinates are nonzero because $m/(pb)\ge5p>pa$.
Now $pF(w)/m\le12.115/b+4b/H<1$. The function is convex on
$[13,H/5]$ and the strict inequality holds at both ends.
This proves (3).

Suppose $b\le12$. Then $F(v)<97p$ and $D(d)=p$ except possibly
$D(d)=9$ at $p=3$. The table proves (3) for $p\le17$.
At $p=19$ we use only II. We need a coefficient below 69 after
removing one $p$ from $F(v)$ or $F_+(v)$.

* For positive sign, (4) gives
  $a(4.115+4\log_2(3+2^{b/a}))<69$ except at $(4,12)$.
  There $\gcd(d,m)=\gcd(d,r)=4p$ by (6). Restrict by the
  prime-to-index factor four as in (4). With $\ell=1,u=3$
  the sharper degree-one bound of the weighted lift paper needs
  $2^{m/(4p)}>(3/2)11^{4p^2}$. This holds since $m>69p^3$.
* For negative sign, (3) works whenever $12.115a+4b<69$.
  For all remaining negative slopes take $w$ with
  $x=pw_1/m$ in the indicated interval. Then
  $pw_2/m=(1-bx)/a$.

| $a$ | $b$ | Interval for $x$ |
|---:|---:|---:|
| 2 | 12 | $[1/16,1/13]$ |
| 3 | 9 through 12 | $[1/19,1/18]$ |
| 4 | 6 through 12 | $[1/32,1/25]$ |

The spacing is $a/H$, less than each corresponding interval length.
Both coordinates are positive. To apply (4) with $D(w_1)=1$, we need
$$
       x\left(4.115+4\log_2(3+2^{(1-bx)/(ax)})\right)<1 .
$$
The left side is convex. Indeed $g(u)=\log_2(3+2^u)$ has $g''>0$
and $xg(1/(ax)-b/a)$ has second derivative $g''(1/(ax)-b/a)/(a^2x^3)$.
At an endpoint $1/j$ the test is
$3+2^{(j-b)/a}<2^{(j-4.115)/4}$. All 24 endpoint checks pass.
This exhausts (6) and proves the conditional theorem.

The [integer verifier](projection.py) checks all 231 ordered steps,
the small-order inequalities, 1,774 ratios, the coefficient 4.115
and every signed slope in the final rectangle. It rounds radicals
up by bisection on integers before clearing denominators.
