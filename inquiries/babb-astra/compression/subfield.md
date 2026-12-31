# Removing the prime-to-index part of the common divisor

This argument gives a lower threshold than the signed approximation
lemma alone. It uses the shape of the lift before choosing the
approximating vector. In particular it does not require a sieve over
the prime factors of the base degree.

**Lift proposition.** Let $p$ be an odd prime and suppose either

* $p\le83$ and $m\ge100\,000\,000$, or
* $p=89$ and $m\ge112\,300\,000$.

Use the two patterns in Section 2, with $p\nmid A$ and also $p\nmid B$
for the two-pair pattern. Assume four distinct positions modulo $pm$.
If $q=m/\gcd(m,t)>21p/5$, neither pattern is APN, subject to the same
geometric inputs from *Paired positions* and *An adjacent carry*.

## The subfield step

Let $x,y$ be nonzero integers with $xt\equiv y\bmod m$. Write
$$
 d=\gcd(x,m)=D h,\qquad D=p^{v_p(d)},\qquad p\nmid h .
$$
In particular $d\mid y$. For $a=|x|$, $b=|y|$ write
$$
 C_1(x,y)=18.8a+4.8\max(a,b),\qquad
 C(x,y)=19.2a+4.8\max(a,b).
$$
We first justify the sufficient test
$$
                         pD C_1(x,y)<m .                       \tag{2}
$$
There are also stronger numerical variants below. Every decimal in
this proof is an exact rational number.

Indeed restrict to degree $p m'$ with $m'=m/h$. The two possible
supports, before carrying, become
$$
 \{0,A' m',t,t+B' m'\},\qquad
 \{0,A' m',1+B' m',t\},\qquad A'=hA,\quad B'=hB.
$$
The required nonzero classes of $A,B$ modulo $p$ remain nonzero.
The signed relation becomes $(x/h)t\equiv y/h\bmod m'$ with
$\gcd(x/h,m')=D$. Since $0<|y|<m$, the label $t$ does not vanish
modulo $m'$. Also $m'>5$ since $|x|\ge h$ and (2) holds.
Thus the two pairs stay distinct.

For the adjacent pattern the only possible tie modulo $pm'$ is
$t\equiv1+B'm'$. Carrying it gives positions
$0,A'm',2+B'm'$ modulo $pm'$. These are distinct and have no adjacent
pair, since $m'>5$, whereas both possibilities in the weight-three
classification have one. This is already a contradiction to APN.
In all remaining cases the restricted labels are distinct.

Apply the two lift arguments in degree $pm'$ with the common divisor
$D$, the base $M=m'/D$ and
$\ell=a/d$, $u=b/d$. Now $\gcd(\ell,M)=1$ and
$\ell t\equiv\pm u\bmod M$. The counting condition is
$m'>pD^2 C_1(\ell,u)$, precisely (2). The crucial point is that the
restriction is by $h$, so the cost contains $D$ in place of $d$.
The use of an APN restriction is justified by persistence of any
collision in the full field.

## Coefficients before rounding

For clarity, the exact estimates needed from the two geometric
arguments are as follows. Let $0<z<1/2$ and put
$$
 \begin{aligned}
 L(z)&=4\log_2(2/(1-z)),\\
 A_+(z)&=2\log_2\left(\frac{1}{z}\left(\frac3{1-2z}\right)^3\right)
                   +\frac{L(z)}{2p},\\
 A_-(z)&=2\log_2\left(\frac{1}{z}\left(\frac3{1-2z}\right)^2\right).
 \end{aligned}
$$
The row counts in Section 1 of *Paired positions* give an upper
bound on $\log_2 B_c^2$ of $pD(A_+(z)\ell+L(z)s)$ for the two
pairs with $s=u$ and the positive adjacent case with $s=\max(\ell,u)$.
In the negative adjacent case Section 1 of *An adjacent carry* gives
$pD(A_-(z)\ell+L(z)(\ell+u))$. The signs refer to the sign of $xy$.
For pairs exchange the two pairs when necessary. These are the
degree-list estimates with $pD\ell$ free variables, before rounding
the exponents. Condition $M>\ell$ also holds in every test here.
The positive adjacent case $u=2\ell$ already fails on degree $M$.

At $z=1/8$ these inequalities justify $C_1$ in (2) since
$(16/7)^5<2^6$, $18+12/(5p)\le18.8$ and $14+4.8=18.8$.
At $p=89$ we may replace $C_1$ in (2) by the costs in this table.

| Sign | $z$ | Cost |
|---|---:|---|
| Positive | $1/16$ | $18.7a+4.38\max(a,b)$ |
| Negative | $1/16$ | $19.5a+4.38\max(a,b)$ |
| Positive | $1/10$ | $18.12a+4.61\max(a,b)$ |

These also work for two pairs since the negative row bounds the
positive estimate at the same $z$. The inequalities for the
logarithms are checked by integer powers. The subfield proof uses
only $m'>5$ and $|y|<m$ before applying the numerical criterion,
so these replacements preserve the argument.

## The transition from small orders

If $21p/5<q\le5p$, write $t=\beta m/q$. Of the two representatives
of $\beta^{-1}\bmod q$ immediately on either side of zero, at least
one is a unit modulo $p$. Indeed if both were multiples of $p$ then
$p\mid q$, contradicting the inverse relation. Take that representative
for $x$ and $y=m/q$. Then $0<|x|<q<y$ and $D=1$.
At $z=1/128$ both signs admit the cost $30a+4.05\max(a,b)$ for
every $p\ge3$, again by the degree lists above. This suffices since
$$
 \frac{p(30|x|+4.05y)}{m} <
 \frac{30\cdot89\cdot445}{100\,000\,000}+\frac{4.05}{4.2}<1 .
$$
This leaves $q>5p$ for the lattice argument.

## Finding a relation

In the lattice $xt\equiv y\bmod m$ take a shortest nonzero vector
$v=(x,y)$ for the norm
$$
 T(v)=\max(5|x|,|x|+|y|).
$$
Write $T=T(v)$. By Minkowski on the square of half-side just above
$\sqrt m$ we have $T\le5\sqrt m$. In particular $x\ne0$. If $y=0$,
then $|x|\ge q$ so $T>25p$. For any vector
$C_1\le C\le(192/25)T$. The gauge $T$ and the dual vector below
are from Babb and Gemini's *Short relations for a lift of a Gold power*.
We exploit the subfield step to avoid all but one forbidden prime.

Whenever $y\ne0$ and $D=1$, the vector $v$ suffices, since
$p C(v)\le38.4 p\sqrt m<m$. In the remaining nonhorizontal case
both $x$ and $y$ are divisible by $p$.

The shortest vector is primitive in the lattice. Complete it to a
basis $v,w_0$ with determinant $m$. The coordinates $x$ and
$(w_0)_1$ are coprime since the first projection is the full integer
lattice. On the line of second vectors of determinant $m$, take the
real point
$$
 w_*=\begin{cases}
 (0,m/x)&T=5|x|,\\
 (-\operatorname{sgn}y,\operatorname{sgn}x)m/T&\text{otherwise}.
 \end{cases}
$$
It has $C(w_*)=24m/T$. The two consecutive translates $w_0+jv$
bracketing $w_*$ differ from it by at most one copy of $v$.
If it is a lattice point include it and an adjacent translate.
For $p\mid x$, all first coordinates are units modulo $p$, and
at most one translate is horizontal. For $p\nmid x$ we need this
argument only when $y=0$, in which case neither is horizontal and
at most one first coordinate is divisible by $p$. We can therefore
choose $w$ with both coordinates nonzero and with $D(w)=1$.

If $T\ge25p$, then
$$
 \frac{p C_1(w)}m\le p\left(\frac{24}T+\frac{192T}{25m}\right)<1.
$$
For the last step use convexity on $[25p,5\sqrt m]$. At the endpoints
the bounds are $24/25+192p^2/m$ and $43.2p/\sqrt m$.

## The last integral slopes

We may now assume $p\mid x,y$ and $T<25p$. In particular $T/p$
is an integer. At $T=24p$ the diagonal choice of $w_*$ applies
since $5|x|/p$ cannot be 24. It has $C_1(w_*)=23.6m/T$, so
$p C_1(w)/m\le23.6/24+(192/25)24p^2/m<1$.

For $T\le23p$, write $a=|x|/p$, $b=|y|/p$ in the remainder of
the proof. They are positive integers with $a\le4$, $a+b\le23$.
Here $D\le4p$, and $D=p$ for $p\ge5$. Thus
$C(v)\le168p$. For $p\le83$ we have $pD C(v)<m$, including
$p=3$ where the estimate $D\le4p$ suffices.

For $p=89$ it is enough to obtain a cost at most $159p$ on $v$,
since $159\cdot89^3<112\,300\,000$. With positive sign use the
first row at $1/16$. The factor after extracting $p$ is at most
$18.7\cdot4+4.38\cdot19=158.02$. With negative sign and
$a+b\le22$ the second row gives at most $19.5\cdot4+4.38\cdot18
=156.84$. The maxima follow by increasing $a$ and taking the
largest allowed $b$.

It remains that $p=89$, $xy<0$, $a+b=23$. Now $T=23p$ and $w_*$
has two entries of the same sign, both of magnitude $m/T$.
Take the nearest translate, at most half a copy of $v$ away.
It keeps both signs since $m/T>23p$, and $p\mid x$ again makes
its first coordinate a unit modulo $p$. The last row of the cost
table, using the triangle inequality and $C(v)\le168p$, gives
$$
 \frac{p}{m}\operatorname{cost}(w)
 \le \frac{22.73}{23}+\frac{84p^2}{m}<1 .
$$
This proves the proposition. The [checker](subfield.py) verifies
the constants, the integral slopes and the tie rule in small degrees.
