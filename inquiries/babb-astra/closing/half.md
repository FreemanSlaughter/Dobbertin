# A moving bit exactly halfway around the word

**Proposition for review.** Let $m\ge3$ be odd, $h\ge1$, $Q=2^h$,
and
$$
B=3+m^2(3m^2-4m+2).
$$
If $Q>B^2$, then $X^{m+Q}$ on $\mathbb F_{Q^2}$ fails APN.
In particular $B<3m^4$ for all these $m$. For $m=11$ we have
$B=38\,844$, so $h\ge31$ suffices.

The two conjugates give a surface of collisions. We find a component
preserved by swapping the conjugates via a local calculation at the
diagonal. In contrast to [the argument for an exact third](../odd-degrees.md),
the initial form of the residual equation can have a repeated factor.
One simple factor suffices.

## The closed surface

Write $k=\overline{\mathbb F}_2$ and
$$
h_i(Z)=Z^i+(Z+1)^i,\quad
F_c(Z)=(Z+1)^m+c h_m(Z),\quad
H(x_0,x_1)=(F_{x_1}(x_0),F_{x_0}(x_1)).
$$
Here $h_0=0$. The closed scheme $V\subset\mathbb A^4$ is defined by
$H(x)=H(y)$. The simultaneous interchange
$S:(x_0,x_1,y_0,y_1)\mapsto(x_1,x_0,y_1,y_0)$ preserves $V$.
Two disjoint affine planes are given by $y=x$ and
$y=x+(1,1)$. Both are preserved by $S$ and defined over $\mathbb F_2$.

The map $H$ is dominant and generically finite. Indeed its Jacobian
at $(0,1)$ has zero diagonal and both off-diagonal entries one, so
it is étale there. Every fiber has dimension at most one since its
first equation is monic in $x_0$ of degree $m$ for each $x_1$.
Projection of $V$ to $y$ has finite fibers over a dense open by
generic finiteness of $H$. Over the complement, of dimension at
most one, the fiber bound gives total dimension at most two.
Consequently the two equations, each of degree $m$, define a pure
two-dimensional complete intersection. In particular the two planes
are components.

## Local equation at the diagonal line

Work at the generic point of the line $x_0=x_1=y_0=y_1$ and write
$$
x=(z,z+u),\qquad y=(z+t,z+t+v).
$$
All expansions are in total degree in $u,t$ after solving the first
equation, with coefficients in $k(z)$. Put
$$
E=2^{v_2(m-1)},\qquad K=m-1-E,\qquad
a=\frac{h_{m-1}(z)}{h_m(z)}.
$$
The integer $K$ is divisible by $2E$, allowing $K=0$.
The first row equals $h_{m+1}(z)+u h_m(z)$ on $x$. Hence it
determines $v$ uniquely as the following element of
$R=k(z)[u,t]_{(u,t)}$.
$$
v=V_1(z,u,t)=
\frac{u h_m(z)+h_{m+1}(z)+h_{m+1}(z+t)}{h_m(z+t)}.
$$
The denominator is a unit. The coefficient of $t^2$ in
$h_{m+1}(z+t)$ is $\binom{m+1}{2}h_{m-1}(z)$ and the linear
coefficient is zero. Thus
$$
v=u+a ut+[E>2]a t^2+O(3).
$$
The bracket is an indicator and $O(d)$ denotes terms of total
degree at least $d$.

Let $P(z,u)$ be the sum of the two rows on $x$. The solved local
ring of $V$ is $R/(\mathcal E)$, where
$$
\mathcal E=P(z,u)+P(z+t,v).
$$
Expanding the row sum gives
$$
\begin{aligned}
P(z,u)={}&z(z+u)\big(z^{m-1}+(z+u)^{m-1}\big)\\
&+(z+1)(z+u+1)\big((z+1)^{m-1}+(z+u+1)^{m-1}\big)\\
={}&u^E\big(h_{K+2}(z)+u h_{K+1}(z)\big)+u^{2E}J(z,u)
\end{aligned}
$$
for a polynomial $J$, since $(m-1)/E$ is odd. The terms involving
$J$ sum to order at least $2E+1$ on the two lists, because $v=u+O(2)$.
This is strictly greater than $E+2$. Also
$$
\begin{aligned}
h_{K+2}(z+t)&=h_{K+2}(z)+h_K(z)t^2+O(3),\\
h_{K+1}(z+t)&=h_{K+1}(z)+h_K(z)t+O(2).
\end{aligned}
$$
These follow from $4\mid K$. In $v^E+u^E$ the first possible degree
is $2E$, which contributes through degree $E+2$ only for $E=2$.
Its degree-four term then is $a^2u^2t^2$.

Combining these expansions gives
$$
\mathcal E=t u^E (A u+B_0 t)+O(E+3),\qquad
A=h_K+a h_{K+1},\qquad
B_0=
\begin{cases}
A& E>2,\\
h_K+a^2 h_{K+2}& E=2.
\end{cases}
\tag{1}
$$
All $h_i$ without arguments are evaluated at $z$. The two
coefficients are nonzero. Indeed
$$
A=\frac{h_K h_{K+E+1}+h_{K+E} h_{K+1}}{h_m}
  =\frac{(z(z+1))^K}{h_m},
$$
by expanding and using $h_E=1$. For $E=2$,
$B_0=(h_K h_{K+3}^2+h_{K+2}^3)/h_m^2$. If $K=0$ the numerator
is one. Otherwise the two pure powers of $z+1$ cancel and the
lowest term at $z=0$ is $z^K$, giving the required nonvanishing.

## The distinguished component

Let $\lambda=A u+B_0 t$. It is distinct from $u$ and $t$ and
occurs once in (1). The ring $R$ is factorial and the initial
form of a product is the product of its initial forms. There is
therefore a unique irreducible factor $f$ of $\mathcal E$ up to
units whose initial form contains $\lambda$, and this factor has
multiplicity one. We do not require the initial form of $f$ to
equal $\lambda$.

Here is the action of $S$ on the solved local ring. In the four
coordinates before elimination, it takes $z$ to $z+u$, fixes
$u,v$, and sends $t$ to $t+u+v$. After elimination, use the local
endomorphism of $R$ given by
$$
\rho(z)=z+u,\qquad \rho(u)=u,\qquad
\rho(t)=t+u+V_1(z,u,t).
$$
Every inverted denominator remains a unit, and the induced map
on $R/(\mathcal E)$ is the involution $S$ because the two original
row equations are interchanged. In particular
$\rho(\mathcal E)\in(\mathcal E)$. The map on the associated
graded ring is the identity, since $V_1=u+O(2)$ and $z+u$
reduces to $z$ in the residue field. Hence $\rho(\mathcal E)$
is a unit times $\mathcal E$. Now $\rho(f)$ divides this element
and has the same initial form as $f$. By uniqueness of the
factor accounting for $\lambda$, $f$ divides $\rho(f)$, and by
equality of orders they are associates. Thus the prime of the
solved local ring is preserved. The coefficient Frobenius
preserves it as well, since (1) and $\lambda$ have coefficients
in $\mathbb F_2(z)$.

Taking the closure gives a geometric component defined over
$\mathbb F_2$ and invariant under $S$. It differs from $y=x$,
whose local factor is $t$ since $v=u$ when $t=0$, and from
$y=x+(1,1)$, which misses the line. This supplies a third
invariant component. The argument uses a minimal prime of the
closed surface, so does not require any smoothness assertion at
the common line.

## Counting conjugate points

Choose $\alpha\in\mathbb F_{Q^2}\setminus\mathbb F_Q$ and substitute
$$
x=(x'_0+\alpha x'_1,\ x'_0+\alpha^Q x'_1),
$$
with the same substitution for $y$. This invertible linear map
is conjugated by $Q$-Frobenius into its row swap. The transformed
surface descends to $\mathbb F_Q$ and each of the three components
above descends separately. The rational points correspond exactly
to lists $(X,X^Q),(Y,Y^Q)$ with $X,Y\in\mathbb F_{Q^2}$.

Use the [closed complete intersection estimate](../../../subtraction/closed.tex)
from Slaughter's subtraction draft with two equations of degree $m$.
The total compactly supported geometric Betti number is bounded by
$$
3+m^2[T^2]\frac{1}{(1-T)(1-(m-1)T)^2}
 =3+m^2(3m^2-4m+2)=B.
$$
An ordinary Frobenius trace estimate on the reduced surface now
gives at least $3Q^2-BQ^{3/2}$ points. Indeed top compactly
supported cohomology counts the fixed geometric components with
weight $Q^2$ even when they intersect, by deleting lower-dimensional
intersections. The lower cohomology has weights at most three.
For $Q>B^2$ this exceeds $2Q^2$, the exact contribution of the
two trivial planes. Any remaining point has $Y\notin\{X,X+1\}$
and satisfies $F_{X^Q}(X)=F_{Y^Q}(Y)$. This is equality of the
direction-one derivatives of $X^{m+Q}$, proving the proposition.

[The finite checks](check_half.py) solve the first row independently
in a truncated polynomial ring and compare the residual to (1).
The calculation tests the local coefficients, leaving the
component argument and point count to the proof.
