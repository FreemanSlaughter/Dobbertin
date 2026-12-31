# The Welch cubic and the action of the shift

Let $k=\overline{\mathbb F}_2$. In the closing-polynomial notation
$(a,j,\ell)=(3,-1,2)$, put

$$
h(z)=z^2+z+1,\qquad G(z,u)=z^3u+(z+1)^3(u+1)=1+(z+u)h(z).
$$

The two equations before eliminating $Y$ are

$$
 G(s^2,X)=G(t^2,Y),\qquad G(X,s)=G(Y,t). \tag{1}
$$

**Claim.** Over $k(s,t)$ the closing cubic has a linear and an irreducible
quadratic factor. Both components of the open collision space are defined
over $\mathbb F_2$. The one-step shift exchanges them. This gives a direct
proof of the APN property of the Welch power in every odd dimension.

## Exact factors

Abbreviate

$$
 A=h(s),\quad B=h(t),\quad r=A+B,\quad p=AB,\quad w=r^2+p,\qquad
 u=r/p,\quad v=r^2/p,\quad c=rw/p^3 .
$$

For now $s,t$ are independent. The first row of (1) says

$$
 L=A^2(X+s^2)=B^2(Y+t^2).
$$

In particular $Y=t^2+L/B^2$ is precisely the affine substitution from
the open chain. Taking $C=G(X,s)+G(Y,t)$, one obtains

$$
 C=c^2L^3+cL^2+(u^2+u)L+r(w+r).
$$

Indeed $(X+s)h(X)=(A+1+L/A^2)(A^2+L/A^2+L^2/A^4)$, and likewise for
$B$. With $Z=cL$ the factorization is

$$
 \boxed{cC=(Z+1+u+v)\big(Z^2+(u+v)Z+v(v+1)\big).} \tag{2}
$$

To prove the quadratic is irreducible, divide by $(u+v)^2$ and put
$W=Z/(u+v)$. Its equation becomes

$$
 W^2+W=\frac{w}{(r+1)^2}.
$$

Write $d=s+t$ so $r=d^2+d$. At either root of $d^2+d+1$,
$r+1$ is a uniformizer in $k(t)(d)$, and $w$ reduces to $1+B+B^2$.
This is nonzero and is not a square in $k(t)$, since its derivative
in $t$ is one. But the leading coefficient at a double pole of
$W^2+W$ for rational $W$ must be a square. This proves irreducibility
even after extension of the constant field to $k$.

## From factors to components

In (1) impose

$$
 h(s)h(t)h(X)h(Y)\,(h(s)+h(t))\,(h(X)+h(Y))\ne0. \tag{3}
$$

The last two factors exclude equal pairs and translates because
$h(x)+h(y)=(x+y)(x+y+1)$. We still allow zero and one as individual
entries. The Jacobian minor for $Y,s$, in that order, has determinant
$h(t)^2h(X)$, so this open is smooth and its geometric components
are disjoint.

After the first row has been eliminated, $C$ is primitive as a
polynomial in $L$ over $k[s,t,1/(pr)]$. Indeed a prime dividing
$c$ would divide $w$, hence could not divide $r(w+r)$. Gauss's
lemma therefore excludes any extra components over special values of
$s,t$, including $w=0$ where the leading coefficient vanishes.
The two factors in (2) give at most two components after taking (3).

The shift is

$$
 D(s,t,X,Y)=(X,Y,s^2,t^2).
$$

It preserves (1) and (3) and its square is simultaneous Frobenius.
In particular it permutes the components. On the linear factor of
(2) we have

$$
 X=s^2+B^2\lambda,\qquad Y=t^2+A^2\lambda,\qquad
 \lambda=1/r+1/w. \tag{4}
$$

To see where it goes, compute degrees at $s=\infty$ over $k(t)$
(degree means numerator degree minus denominator degree). Here $r,w$
have degrees $2,4$, so $\lambda$ has degree $-2$. Both $X$ and $Y$
have degree two, while

$$
 X+Y=s^2+t^2+r+r^2/w=s+t+r^2/w
$$

has degree one. Thus the linear component meets (3) and all coordinates
are generically nonbinary. For $r'=h(X)+h(Y)$ and
$w'=(r')^2+h(X)h(Y)$ the degrees are $2,8$. If $D$ preserved the
linear component, (4) for the shifted point would give

$$
 s^2=X^2+h(Y)^2(1/r'+1/w').
$$

The two terms on the right have degrees four and six, a contradiction.
Thus both components occur, and $D$ exchanges them. Ordinary coefficient
Frobenius fixes each, as is also clear from (2).

For comparison with [the reverse shift paper](../../../positions/reverse.tex),
the formula $P=1+3T$, $Q=1$, uses the derivative lists
$(X,s^2),(Y,t^2)$. The rows are the first equation of (1) and the
square of the second. The coordinate squaring is a universal
homeomorphism and intertwines the shifts. On restricting further
to nonbinary entries, normalization divides the four columns by the
last one. The inverse recovers the reciprocal divisor by adding the
first two normalized columns. The first pair has slope differences
$h(s)^2,h(X)^2$, giving the determinant open of
[$U_3$](../../../templates/templates.tex). Requiring the second pair
to have nonzero differences as well loses no component. Indeed projection
to its list is étale on the first-pair determinant open by the triangular
Jacobian, so that list is generic on each component. Both components
therefore survive on $U_3$.

## Direct odd-degree consequence

Let $n=2e+1$ and $X,Y\in\mathbb F_{2^n}$. Write
$s=X^{2^e}$, $t=Y^{2^e}$. A direction-one derivative equality for
$x^{3+2^e}$ is exactly the second equation of (1). Raising it to
$2^{e+1}$ gives the first. A pair with $X+Y\notin\{0,1\}$ meets (3)
since $h$ has no root in an odd-degree extension. This argument
also covers a pair containing zero. Such a point would be fixed by
$D^n$, which exchanges the two disjoint components. Hence no such
pair exists. Scaling reduces every other nonzero direction to one.

This calculation explains how a cubic with a rational linear factor
at generic parameters is compatible with the APN property. Counting
linear factors of specializations alone does not determine the action
of the one-step shift.

## The linear Gold case

For $a=1$, $G(z,u)=1+z+u$. In the chain $x_i+y_i$ is independent of
$i$, even for a negative shift. Closing gives the constant polynomial
$(s+t)^{2^{|j|}}+s+t$ in the last variable. For $j\ne0$ the
nontrivial choices of the common difference are exactly
$\mathbb F_{2^{|j|}}\setminus\mathbb F_2$. Each gives an open of
an affine space with free first list. In the original reordered rows
the common difference may undergo individual powers or inverse powers
of Frobenius, but the labels are still permuted by squaring under
$D^\ell$. No label is fixed by $D^\ell$ and hence none is fixed by
$D$. When $|j|=1$ there is no such label.

The other exceptional cubic, at inverse Gold, is treated in
[single-runs.md](single-runs.md). Run `python3 -B check_welch.py`
for independent finite checks of (1)–(4).
