# An explicit square-root bound for short signed relations

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

This is a self-contained version of the bounded-relation part of Theorem 10 of *Trace correlations and formal Walsh spectra* in the orthogonal inquiries, [revision 3390aef](https://github.com/sneurlax/Dobbertin/blob/3390aef3adbfd50e6a8f813028391e6bacbcc0ed/inquiries/babb-orthogonal/terwilliger-sdp/bounded.tex). It builds on the [trigonometric approach](https://github.com/sneurlax/Dobbertin/blob/3390aef3adbfd50e6a8f813028391e6bacbcc0ed/inquiries/babb-orthogonal/terwilliger-sdp/sparse.tex) and the original Sidon set and adaptive shift ideas. A shifted kernel of degree $O(r\log r)$ and a direct elimination of integer multipliers reduce the signed input weight from $64$ to $16$. Bernoulli inputs and fourth moments suffice in both ranges. The constants are explicit. No trace-label hypotheses are required.

For $n\ge3$ put $M=2^n-1$. Use residues modulo $M$, with $w$ the ordinary binary weight of the representative in $[0,M-1]$. Write $\sigma(z)=w_\pm(z)$ for the fewest signed powers of two summing to $z$ modulo $M$. Both weights are subadditive by cyclic carrying, $\sigma$ is submultiplicative, and $\sigma(z)\le n/2$ by taking the shorter of the expansions from $z$ and $-z$.

**Theorem.** If $d$ is a unit modulo $M$ and

$$
 w(dx)-w(x)\le n/2+2^{-11}\sqrt n\qquad(x\bmod M),
 \tag{1}
$$

then there exists a nonzero $h$ with $\sigma(h)\le16$ and $\sigma(dh)\le2^{2048}$. One can alternatively require $\sigma(h)\le8$ at the expense of $\sigma(dh)\le2^{33000}$, as shown in Section 7.

This is a structural bound. The large constant on signed weight makes it ineffective as a search cutoff in the dimensions of current computations. The multiplier is allowed to be a nonunit.

## 1. A minimum and an elementary reduction

Take $n\ge2^{20}$, since otherwise $h=1$ suffices. If $0<\sigma(z)\le4$, then

$$
 bz\ne0\pmod M\qquad (0<|b|\le2^{n/8}).
 \tag{2}
$$

Rotate the signed expansion after a largest cyclic gap. The resulting nonzero integer has absolute value at most $4\cdot 2^{3n/4}$, so its nonzero product with $b$ has magnitude less than $M$.

Let $R$ be the smallest positive integer for which there is some $h\ne0$ satisfying $\sigma(dh)\le R$ and at least one of the following two conditions.

* $\sigma(h)\le16$.
* $h=uz$ with $1\le u\le8R(1+\log_2 R)$ an integer and $\sigma(z)\le4$.

Fix such a witness, set $v=dh$, $r=\sigma(v)$, and observe $r\le R\le n/2$. In the first alternative $r=R$ by minimality. In the second let $J=\lceil4\sqrt u\rceil$. We have $J\le13\sqrt{R(1+\log_2 R)}\le n/8$. Since $\binom{J}{2}>u$, two distinct pairs of indices from $0,\ldots,J-1$ have equal sums of powers of two modulo $u$. Their difference $b$ of sums satisfies $0<|b|<2^J$ and $\sigma(b)\le4$. By (2) the multiplier $bz$ is nonzero and has signed weight at most $16$. Its image $(b/u)v$ has signed weight at most $Jr$. Consequently

$$
 R\le Jr\le13\sqrt{R(1+\log_2 R)}\,r,\qquad R\le169r^2(1+\log_2 R).
$$

In either alternative the last bound on $R$ holds. Thus if $r\le2^{1000}$ then $R<2^{2030}$ by monotonicity of $x/(1+\log_2 x)$ for $x\ge2$. In the second alternative substituting these bounds in $Jr$ gives $Jr<2^{2048}$, so the theorem follows. In the first we already have the required relation.

Suppose henceforth $r>2^{1000}$ and put $\ell=\log_2 r$. The same comparison gives $R<r^3$. Our original witness satisfies

$$
 \sigma(h)\le16\ell
 \tag{3}
$$

since in the second alternative $\sigma(uz)\le4(1+\log_2 u)$ and $u\le8r^3(1+3\ell)$.

## 2. A minorant and a sparse random input

Write $\mathrm e(x)=\exp(2\pi\mathrm i x)$, $e_k(y)=\mathrm e(ky/M)$ and $\Delta_k(s)=e_k(s)-1$. Let $\theta_z=n^{-1}\sum_{i=0}^{n-1}e_{2^i}(z)$. Then

$$
 1-\Re\theta_z\ge \sigma(z)/n,\qquad
 1-|\theta_z|\ge \sigma(z)/(4n).
 \tag{4}
$$

Indeed each change of adjacent cyclic digits gives a rotation with leading fractional bits $01$ or $10$, contributing at least one to the sum of $1-\Re e_{2^i}(z)$. Each run of ones costs two signed powers, so the number of changes bounds $\sigma(z)$. Also a uniformly sampled $U=e_{2^i}(z)$ has $\mathbb EU=\mathbb EU^2=\theta_z$. Hence $|\theta_z(1-\theta_z)|\le\mathbb E|U-\theta_z|^2=1-|\theta_z|^2$. Use this when $|\theta_z|\ge1/2$, and the trivial bound otherwise.

Let $f(x)=\{x\}-1/2$ on the circle and $\widehat f(u)=\int_0^1 f(x)\mathrm e(-ux)\,dx$. Set $m=2r$, $k=\lceil\ell\rceil$, $N=k(m-1)<3r\ell$. We construct a real trigonometric polynomial $g\le f$ of degree at most $N$ with

$$
 \widehat g(0)=-2/r-1/r^2,\qquad
 |\widehat g(u)|\le1/(2\pi |u|),\qquad
 \left|\widehat g(u)-\frac{\mathrm i}{2\pi u}\right|\le3/r
 \quad(u\ne0).
$$

On $[-1/2,1/2]$ take a random variable $T$ with density proportional to

$$
 K(t)=\left|\frac1m\sum_{j=0}^{m-1}\mathrm e(jt)\right|^{2k}.
$$

Its integral before normalization is at least $1/(N+1)$. Indeed the $k$th power inside the modulus is a polynomial of degree $N$ taking value one at zero, so this follows from its coefficient square sum and Cauchy–Schwarz. For $|t|\ge1/r$, the geometric sum divided by $m$ has magnitude at most $1/(m|\sin(\pi t)|)\le1/4$. Thus $\Pr(|T|\ge1/r)\le(N+1)r^{-4}\le1/r^2$. Put

$$
 g(x)=\mathbb E f(x+1/r+T)-2/r-1/r^2 .
$$

This is a polynomial of degree at most $N$ in the trigonometric basis by convolution. Outside the tail the shift lies in $[0,2/r]$ and increases $f$ by at most $2/r$, while on the tail the increase is at most one. This proves the minorant. The mean follows by integration. For $u\ne0$, the coefficient $\widehat f(u)=\mathrm i/(2\pi u)$ is multiplied by a factor of magnitude at most one in the convolution, and $\int(f-g)\le3/r$ gives the last estimate.

Define

$$
 F(y)=\sum_{i=0}^{n-1}g(2^i y/M)\le w(y)-n/2,\qquad
 G_s(y)=F(y+s)-F(y).
$$

The inequality uses the sum $Mw(y)$ of the integer representatives of all rotations. The sum of absolute coefficients of $F$ is at most $4n\ell$, by the harmonic sum bound, even counting repeated frequencies. Each nonconstant term has index $k=u2^i$ with $0<|u|\le N$.

Take $X=\sum_i B_i2^i$ with independent Bernoulli bits of mean $p=512\ell/r$, and let $Y=dX+y_0$ for any fixed translate $y_0$. Thus $\mathbb Ew(X)\le np$. Call $k$ exceptional when $\sigma(dk)<R/5$, including zero. At every other frequency,

$$
 |\mathbb E e_k(Y)|\le \exp[-p(1-p)n(1-\Re\theta_{dk})]\le r^{-60}.
 \tag{5}
$$

This follows by multiplying the factors $1-p+pe_{2^i}(dk)$ and using (4). By minimality at $R-1$, no nonzero residue of signed weight at most $16$, or of the form $uz$ with $0<|u|\le2N$ and $\sigma(z)\le4$, has image of signed weight less than $R$. Here $2N\le8(R-1)(1+\log_2(R-1))$. In particular every nonconstant index of $F$ is nonexceptional. We get

$$
 \mathbb E F(Y)\ge -3n/r.
 \tag{6}
$$

## 3. Exceptional pairs of frequencies

For each integer $u$ with $0<|u|\le N$ let $V_u$ consist of all integers $b$ with $0<|b|\le N$ such that $u2^a+b$ is exceptional for some $a\bmod n$. The exceptional frequency itself may be zero. The relative shift $a$ is unique for given $u,b$, by subtracting two expressions and applying the preceding minimality test to $u(2^a-2^{a'})$ together with (2). Distinct $b$ have distinct $a$ by applying the same test to $b-b'$.

If $b_1+b_2=b_3+b_4$ in $V_u$, then $u(2^{a_1}+2^{a_2}-2^{a_3}-2^{a_4})$ has image of signed weight below $4R/5$. Minimality and (2) imply the expression in parentheses vanishes modulo $M$. A sum of two positive powers determines their unordered cyclic positions uniquely, including repeated positions by carrying. Thus $V_u$ is a Sidon set. In particular

$$
 \#\{b\in V_u:2^c\le |b|<2^{c+1}\}\le5\cdot2^{c/2}
 \tag{7}
$$

by counting the distinct unordered sums in an interval of length $8\cdot2^c$. For $u=\pm1$, omit $b$ whose associated frequency is zero. Each remaining $b$ has $c\ge28$. Indeed every integer of magnitude below $2^{28}$ has a signed expansion of length at most $15$. For an even current integer take digit zero. For an odd integer choose the sign to make the remainder divisible by four. Subtract the digit and halve. The absolute residual integer after $28$ steps is at most one, and the nonzero digits occupy nonadjacent positions among $0,\ldots,28$. Hence any such $b$ would give a frequency of signed weight at most $16$. By (7) the remaining sum of $1/|b|$ is at most $20\cdot2^{-14}$.

## 4. Fourth moments and a correlated direction

We use two ranges of shifts $s$. In the first, $s$ is any cyclic rotation of $v$ and $q=r$. In the second, $s$ is arbitrary and $q=n$, with $r>n^{8/15}$. In either range $q\le r^2$. For $2^a\le |u|<2^{a+1}$,

$$
 \sum_i|\Delta_{u2^i}(s)|\le2\pi q(a+1).
 \tag{8}
$$

One signed power contributes at most $2\pi\sum_i2^i/M=2\pi$ to the sum, so use $\sigma(us)\le(a+1)r$ in the first range. In the second range the sum is at most $2n$.

Consider the real first-harmonic sum

$$
 H_s(y)=\sum_{i,\epsilon=\pm1}
       \mathrm i\epsilon\,\Delta_{\epsilon2^i}(s)e_{\epsilon2^i}(y),
$$

where $0\le i<n$. The absolute coefficient sums for $H_s$ and $G_s$ are at most $4\pi q$ and $160q\ell^2$, respectively, by (8) and the bounds on $\widehat g$. For the latter use $a+1\le2\ell$ on the support. In particular $|\mathbb E G_s(Y)|\le q r^{-50}$. For the moments $H_s^4,G_s^2,H_sG_s$, the entire contribution of nonexceptional frequencies to each expectation has magnitude at most $r^{-40}$ by (5), the coefficient bounds and $q\le r^2$.

We claim

$$
 \mathbb E H_s(Y)^4\le4096q^2,\qquad
 \mathbb E G_s(Y)^2\le1024q .
 \tag{9}
$$

In the second range the bounds improve to $321n^2$ and $100n$.

For $H_s^4$ every nonzero frequency is nonexceptional by minimality. Each nonzero residue has at most four ordered representations as the sum of two signed powers. Two positive powers produce weight one or two, and two negative powers give the complementary weights. Each choice has at most two orderings and these weight ranges are disjoint. Opposite signs produce a single cyclic run whose endpoints determine the powers, with at most two orderings. If $a_j$ are the coefficients of $H_s$, the constant term of $H_s^4$ is the squared coefficient norm of $H_s^2$. By Cauchy–Schwarz the nonzero indices in that norm contribute at most $4(\sum|a_j|^2)^2$ and the zero index at most $(\sum|a_j|^2)^2$. Now $\sum|a_j|^2\le8\pi q$ and also $\sum|a_j|^2\le8n$. These give the claimed bounds.

For $G_s^2$ the exceptional terms require $b\in V_u$ with $i-j$ prescribed in $u2^i+b2^j$. This relation is symmetric by rotation. In the dyadic ranges $a,c$ of $|u|,|b|$ the number of pairs is at most $10\min(2^{a+c/2},2^{c+a/2})$ by (7). The total per pair is at most $4\pi q(\min(a,c)+1)/(\pi^2 |ub|)$ by (8), and also at most $4n/(\pi^2|ub|)$. Grouping by $j=\max(a,c)$ gives the respective bounds

$$
 \frac{40}{\pi}q\sum_{j\ge0}(j+1)^2 2^{-j/2},\qquad
 \frac{40}{\pi^2}n\sum_{j\ge0}(2j+1)2^{-j/2}.
$$

The series are below $70$ and $21$ by the geometric series formula, proving (9) including the nonexceptional error.

Next we have

$$
 \mathbb E H_s(Y)G_s(Y)\ge q
 \tag{10}
$$

in the first range, and also in the second range provided $1-\Re\theta_s\ge1-\exp(-2)$.

Indeed the zero frequency arises from $\epsilon2^i+u2^j=0$. Since $N<M/4$ these are exactly $u=-\epsilon2^a$ with $2^a\le N$ and $j=i-a\bmod n$. The coefficient sum over these $u$ differs from $-\mathrm i\epsilon/\pi$ by at most $12\ell/r$, by the coefficient approximation in Section 2 and the geometric tail. The factors from the shift are conjugates, so each product is a squared magnitude. The zero contribution is at least

$$
 (1/\pi-12\ell/r)\sum_{i,\epsilon}|\Delta_{\epsilon2^i}(s)|^2
 =4n(1/\pi-12\ell/r)(1-\Re\theta_s).
$$

By (4) or the extra hypothesis in the second range this exceeds $1.09q$. For nonzero exceptional frequencies use the last bound of Section 3 for each sign, the prescribed relative shift, $|\Delta_{u2^j}(s)|\le2$ and (8) for the other factor. The total magnitude is at most $8q\cdot20\cdot2^{-14}$. With the nonexceptional error this proves (10).

For $D>0$ let $p_s(y)$ be $(1+H_s(y)/D)/2$ clipped to $[0,1]$. Combining (9) and (10) gives

$$
 \mathbb E[p_s(Y)G_s(Y)]\ge
 -q r^{-50}+\frac1{2D}\left(q-\frac{\sqrt{(\mathbb E H_s^4)(\mathbb E G_s^2)}}{D}\right).
 \tag{11}
$$

Indeed the change in the numerator on clipping is bounded by $\mathbb E |H_sG_s|\mathbf1_{|H_s|>D}$, at most the displayed error by Cauchy–Schwarz.

## 5. One choice when $r>n^{8/15}$

Take $b=\lceil8n/r\rceil$. Some sum $s$ of $b$ rotations of $v$ has $\Re\theta_s\le\exp(-2)$. In fact for independent uniform rotations the average of $\theta_s$ is $\theta_v^b$, of magnitude at most $\exp(-2)$ by (4). Use the same rotations of the signed powers in $h$ to write $s=d(a^+-a^-)$, each $a^\pm$ a sum of at most $16b\ell$ positive powers.

Take $Y=d(X+a^-)$ and choose $Y+s$ with probability $p_s(Y)$, retaining $Y$ otherwise. Denote the resulting variable by $Y'$. Use $D=512\sqrt n$ and the sharper second-range bounds in (11). Since $\sqrt{321\cdot100}<180$,

$$
 \mathbb E F(Y')\ \ge\ -3n/r+\frac{3}{5\cdot1024}\sqrt n .
$$

But the expected input weight is at most $np+16b\ell$. By (1),

$$
 \mathbb E F(Y')\le np+16b\ell+2^{-11}\sqrt n .
$$

These inequalities contradict each other, since $(np+16b\ell+3n/r)/\sqrt n\le 2^{11}\ell r^{-1/16}<2^{-20}$ by $\sqrt n<r^{15/16}$ and $r>2^{1000}$.

## 6. Several choices when $r\le n^{8/15}$

Work in the first range with $D=r^{7/12}$. Equation (11) gives

$$
 \mathbb E[p_s(Y)G_s(Y)]\ge r/(8D).
 \tag{12}
$$

Indeed $\sqrt{4096\cdot1024}\sqrt r/D=2048 r^{-1/12}$. We also need a mixed estimate, uniform over rotations $s,s'$ of $v$ and every nonconstant index $k=u2^i$ of $F$:

$$
 \left|\mathbb E e_k(Y)p_s(Y)p_{s'}(Y)\right|\le 2^{15}r^{-1/3}.
 \tag{13}
$$

To see this, if $k+z$ is exceptional with $z$ a sum of one or two signed powers, all such $z$ represent the same nonzero residue. Otherwise a nonzero difference has weight at most four with image weight below $2R/5$, or $k$ itself is exceptional. The one-term representation is unique if it exists, and the two-term count is at most four. Thus

$$
 |\mathbb E e_k(Y)H_s(Y)|\le3,\qquad
 |\mathbb E e_k(Y)H_s(Y)H_{s'}(Y)|\le17
$$

by the coefficient bounds and (5). These estimates give (13) for the unclipped product with bound $(r^{-60}+6/D+17/D^2)/4$. When clipping changes the product, $B=\max(|H_s|,|H_{s'}|)/D\ge1$. The change has magnitude at most $1+((1+B)/2)^2\le2B^4$. Its expectation is at most $2^{14}r^2/D^4$ by (9), proving (13).

Set

$$
 t=np+\sqrt n,\qquad m=\lceil32tD/r\rceil.
$$

Write $h=h^+-h^-$ by splitting a minimum signed expansion. Independently of $X$ take $m$ independent uniform shifts $i_j\bmod n$, and set

$$
 s_j=2^{i_j}v,\qquad Y=d\left(X+\sum_{j=1}^m 2^{i_j}h^-\right).
$$

Conditional on the shifts and $X$, take independent Bernoulli variables $A_j$ with probabilities $p_{s_j}(Y)$. Then $Y'=Y+\sum_j A_j s_j$ is the image of a sum of $X$ and the corresponding rotations of $h^-$ or $h^+$. By (1) and (3),

$$
 \mathbb E F(Y')\le t+16m\ell\le t+mr/(32D).
 \tag{14}
$$

For a lower bound, the conditional expectation of $e_k(Y')$ is

$$
 e_k(Y)\prod_{j=1}^m (1+p_{s_j}(Y)\Delta_k(s_j)).
$$

Each factor has magnitude at most one. Retaining terms through order two incurs an error bounded by the sum of absolute triple products of the $\Delta_k(s_j)$ with three distinct indices in increasing order. Indeed group the higher terms by their first three indices and leave the later factors unexpanded. Summing the constant and linear terms with the coefficients of $F$ gives $F(Y)+\sum_j p_{s_j}(Y)G_{s_j}(Y)$. Its expectation is at least $-3n/r+mr/(8D)$ by (6) and (12), conditioning on the shifts first.

If $m\ge2$, then $m\le64tD/r$. For quadratic terms apply (13) at fixed shifts, then average the products of absolute $\Delta$ factors. Each has individual mean at most $40r\ell/n$ by (8), and the shifts are independent. The same averaging applies to the triple error. Using the coefficient sum of $F$, the total absolute error is at most

$$
 4n\ell\left[
 2^{15}r^{-1/3}\left(\frac{40mr\ell}{n}\right)^2+
 \left(\frac{40mr\ell}{n}\right)^3\right].
$$

Dividing by $t$ and using $t/n\le2^{10}\ell r^{-15/16}$ gives the upper bound

$$
 2^{51}\ell^4 r^{-5/48}+2^{58}\ell^6 r^{-1/8}<1/2.
$$

Both terms decrease for $\ell\ge1000$, and substitution at $1000$ verifies the inequality. For $m=1$ the error is zero. Thus $\mathbb E F(Y')\ge -t+mr/(8D)$ since $3n/r<t/2$. This contradicts (14) by $mr/D\ge32t$ and completes the proof.

## 7. Reducing the input weight to eight

We record the changes giving the alternative bound. Use $\alpha=31/32$, take $n\ge2^{33001}$ since smaller $n$ are immediate, and define the minimum $R$ with the alternatives

$$
 \sigma(h)\le8,\qquad\text{or}\qquad
 h=uz,\quad 1\le u\le8R^\alpha(1+\log_2 R),\quad\sigma(z)\le4.
$$

For the second alternative take $J=u+1\le9R^\alpha(1+\log_2 R)\le n/8$. Two of the powers with exponents $0,\ldots,J-1$ agree modulo $u$. Their difference $b$ gives $0<\sigma(bz)\le8$ by (2) and $\sigma(dbz)\le Jr$. Thus $R\le9R^\alpha(1+\log_2 R)r$ in either alternative. If $r\le2^{1000}$, then $R<2^{33000}$ by comparing $x^{1/32}/(1+\log_2 x)$ at $x=2^{33000}$ and using monotonicity thereafter. Substitution gives $Jr<2^{33000}$ in the second alternative. For $r>2^{1000}$ the comparison at $x=r^{33}$ gives $R<r^{33}$ and hence $\sigma(h)\le256\ell$ in place of (3).

Use $m=\lceil2r^\alpha\rceil$ and shift the kernel by $r^{-\alpha}$ instead of $1/r$. We have $N<3r^\alpha\ell$, so $2N\le8(R-1)^\alpha(1+\log_2(R-1))$. The tail beyond $r^{-\alpha}$ is still at most $1/r^2$. Subtract $2r^{-\alpha}+1/r^2$ in the definition of $g$. The coefficient approximation and (6) now have errors $3r^{-\alpha}$ and $3nr^{-\alpha}$ respectively. All coefficient magnitude bounds and (5) are unchanged.

The argument for $V_u$ is unchanged since it uses scalar multiples of at most four signed powers. For $u=\pm1$ the nonzero exceptional frequencies now have $c\ge12$ by the same nonadjacent expansion with at most seven terms for $|b|<2^{12}$. Improve (7) for $c\ge12$ to $3\cdot2^{c/2}$ by counting differences. Indeed for $m_0$ elements in that range the $m_0(m_0-1)$ ordered nonzero differences are distinct and lie in an interval of length $8\cdot2^c$. Thus the remaining sum of $1/|b|$ is at most $11/64$.

For the zero frequency in (10) the coefficient error becomes at most $12\ell r^{-\alpha}$. Keep $|\widehat g(u)|\le1/(2\pi |u|)$ in the exceptional estimates. This bounds the nonzero exceptional error by $4r(11/64)$ in the first range and $(4n/\pi)(11/64)$ in the second, using $\sum_i|\Delta_{\epsilon 2^i}(s)|\le2n$ there. Hence the lower bound in (10) can be taken as $r/2$ and $4n/5$, respectively. The same coefficient bound divides the exceptional estimate for $\mathbb E G_s^2$ by four relative to Section 4. In particular in the second range the new upper bound is $25n$, including the nonexceptional error.

Consequently (11), using the adjusted main term, still gives (12) in the first range and gain at least $3\sqrt n/(5\cdot1024)$ in the second since $4/5-\sqrt{321\cdot25}/512>3/5$. The last comparison in Section 5 holds with

$$
 (np+256b\ell+3nr^{-\alpha})/\sqrt n
 \le2^{12}\ell r^{-1/16}+3r^{-1/32}<2^{-20}.
$$

For Section 6 take $t=np+\sqrt n+6nr^{-\alpha}$, still with $t/n\le2^{10}\ell r^{-15/16}$. Equation (14) uses $256m\ell\le mr/(32D)$, and (13) uses only nonexceptionality for signed weights at most four besides (9). The bounds for the quadratic and triple terms are unchanged, and $3nr^{-\alpha}\le t/2$. This proves the alternative.

## Consequence and scope

For a unit $d$ the Walsh weight minimum $\lambda(d)=\min_{x\ne0}(w(x)+w(-dx))$ equals $n-\max_x(w(dx)-w(x))$. Thus (1) covers the full window $\lambda(d)\ge n/2-2^{-11}\sqrt n$. This step is uniform and uses no APN assumption. Turning a bounded **nonzero** relation into a bounded **unit** relation for APN powers, and reducing the resulting scalar formulas, are separate problems. The constants proved here do not give an effective dimension threshold for those steps.

Run `python3 checks.py` for arithmetic checks on the two reductions, moment estimates, error bounds and the multiplicity of sums of two signed powers. The checks do not require a large dimension search.
