# A cubic for every signed shift of the single-run endpoint

Fix $\ell\ge2$, $j\ne0$ and $\gcd(j,\ell)=1$. Write
$k=\overline{\mathbb F}_2$. The closing-polynomial coefficient here
is $a=-1$. Thus the power is $2^e-1$ for $\ell e\equiv j\bmod n$.
The corresponding polynomial templates have $Q=1$ and either
$P=T^j-1$ for $j>0$ or $P=1-T^{-j}$ for $j<0$, after a rotation.

**Proposition.** Except for $(j,\ell)=(1,2)$, the closing cubic is
irreducible over the function field of the open-chain parameters with
constant field $k$. The smooth collision open $U_3$ is geometrically
integral. For $(1,2)$ the cubic has a double root and a simple root,
both rational, and $U_3$ is empty.

The polynomial part also holds for **unreduced** twists, with
one further exception at $(j,\ell)=(2,2)$, where the monic cubic
is $(R+1)^3$. For unreduced twists this asserts only a result
about the chain, without the reordering used to identify $U_3$.

This strengthens the existence statement in
[Signed shifts, single-run endpoint](../../../signed/single.tex).
The APN classification for single runs is already known. The calculation
below concerns the geometry of the whole collision open.

## 1. Cut the chain

Put $H(x)=x^2+x$. The row is

$$
 G(x,X)=\frac{X}{x}+\frac{X+1}{x+1}=\frac{x+X}{H(x)} .
$$

Write $j_+=\max(j,0)$ and $j_-=\max(-j,0)$. The chain starts at
$(x_0,y_0)=(s^{2^{j_-}},t^{2^{j_-}})$ and ends at
$(x_\ell,y_\ell)=(u,v)=(s^{2^{j_+}},t^{2^{j_+}})$. Each link has a
common parameter $R_i=G(x_i,x_{i+1})=G(y_i,y_{i+1})$, giving

$$
 x_{i+1}=x_i+R_i H(x_i),\qquad y_{i+1}=y_i+R_i H(y_i).
$$

Use the first $\ell-2$ parameters as independent variables. This
is a triangular birational change from the first list's intermediate
entries since $H(x_i)$ is invertible. Put
$(x,y)=(x_{\ell-2},y_{\ell-2})$ and write

$$
 A=H(x),\quad B=H(y),\quad U=x+u,\quad V=y+v .
$$

The remaining unknown $R=R_{\ell-2}$ gives $X=x+AR$, $Y=y+BR$.
After clearing denominators the last row is the cubic

$$
 \begin{aligned}
 C(R)&=(X+u)H(Y)+(Y+v)H(X)\\
     &=AB(A+B)R^3+(B^2U+A^2V)R^2+(BU+AV)(R+1).
 \end{aligned} \tag{1}
$$

This follows from $H(X)=A(1+R+AR^2)$ and its partner.

**Specialization principle.** If the parameters $R_i$ before $R$ can
be specialized in $k$ so that (1) retains degree three and is irreducible
over $k(s,t)$, it is irreducible generically. Indeed a factorization over
the fraction field descends by Gauss's lemma to the polynomial ring
in those parameters over $k(s,t)$ after removing content. Retention
of the full degree prevents the content or either leading coefficient
from vanishing. The choices zero and one are allowed for this algebraic
test even if the specialized rows would fail an open condition.

In the following reductions set $a=H(s), b=H(t)$. We will work over
$k(a,b)$, possibly with one further independent parameter. The extension
to $k(s,t)$ has degree a power of two. An irreducible cubic stays
irreducible there, since a root in that field would give a subextension
of degree three. The same argument applies with the extra parameter.

## 2. Two rows, positive shifts

For $\ell=2$ and $j>0$ we have $A=a,B=b$ and

$$
 U=aL(a),\quad V=bL(b),\qquad
 L(z)=\sum_{i=0}^{j-1} z^{2^i-1}.
$$

After division by $ab(a+b)$, (1) becomes

$$
 R^3+fR^2+g(R+1),\qquad
 f=\frac{bL(a)+aL(b)}{a+b},\quad g=\frac{L(a)+L(b)}{a+b}.
$$

Both $f,g$ are polynomials. For $j\ge3$ put $D=2^{j-1}-1$.
Their total degrees are $D,D-1$, respectively, by their leading
homogeneous terms. A rational root must be a polynomial dividing
$g$. If its degree is $d\le D-1$, the degree $D+2d$ of $fR^2$
strictly exceeds both $3d$ and $D-1+d$, impossible. The zero
polynomial is not a root since $g\ne0$.

For $j=1$ the monic cubic is $R^2(R+1)$. At $R=1$ one has
$(X,Y)=(s^2,t^2)$ and at $R=0$ one has $(X,Y)=(s,t)$.
The first-pair slope difference in a row is

$$
 \frac{X}{s^2}+\frac{X+1}{(s+1)^2}=\frac{X+s^2}{H(s)^2}.
$$

This vanishes in the first row for $R=1$ and in the last row for
$R=0$. Hence both components are excluded from $U_3$. On the raw
reduced collision open the shift $(s,t,X,Y)\mapsto(X,Y,s^2,t^2)$
exchanges the two. This is the inverse Gold case since
$(2^{(n+1)/2}-1)(2^{(n+1)/2}+1)\equiv1\bmod (2^n-1)$ for odd $n$.

The unreduced $j=2$ has $L(z)=1+z$ and $f=g=1$, giving
$(R+1)^3$.

## 3. Two rows, negative shifts

Write $j=-m<0$, $q=2^m$. Then

$$
 A=a^q,\quad B=b^q,\qquad
 U=\sum_{i=0}^{m-1} a^{2^i},\quad V=\sum_{i=0}^{m-1} b^{2^i}.
$$

We prove irreducibility for every $m\ge1$, including even $m$ for
later specialization. Put
$c_3=AB(A+B)$, $c_2=B^2U+A^2V$, $c_0=BU+AV$.
Each is invariant under $\mathrm{GL}_2(\mathbb F_2)$ acting on $(a,b)$.
Indeed the substitutions $(b,a)$ and $(a+b,b)$ preserve these
expressions by additivity.

First there is at most one rational root. Divide (1) by $a$ and
reduce at $a=0$. This gives
$b^q(b^q R^2+R+1)$. The quadratic has no root over $k(b)$, since
such a root would make $b^q$ an Artin–Schreier difference after
multiplication by $b^q$. The elements $b^q$ and $b$ differ by
$V^2+V$, and $b$ has a simple pole. Thus a rational root must have
a pole at $a=0$. The reciprocal $W=1/R$ then reduces to zero, a
simple root of the reversed polynomial after division by $a$,
because the coefficient of $W$ reduces to $b^{2q}$. Uniqueness
of a simple lift gives at most one such $W$ in $k(b)((a))$.

Any rational root would therefore be fixed by the entire group.
Consider its reciprocal in

$$
 c_0(W^3+W^2)+c_2 W+c_3=0 .
$$

The total degrees of $(c_0,c_2,c_3)$ are $(3q/2,5q/2,3q)$.
Comparing degrees forces $\deg W=q/2$, with degree of a rational
function defined by subtracting the denominator degree. Put
$x'=a^{q/2}, y'=b^{q/2}$, and let $W_0$ be the leading homogeneous
rational function of $W$. The leading terms, divided by
$x'y'(x'+y')$, give

$$
 W_0^3+(x'^2+x'y'+y'^2)W_0+x'y'(x'+y')
 =(W_0+x')(W_0+y')(W_0+x'+y')=0 .
$$

The three possible leading terms are permuted transitively by
$\mathrm{GL}_2(\mathbb F_2)$, so none is fixed. This contradicts
invariance, which passes to the leading term since the substitutions
are invertible and linear. The cubic has no rational root.

## 4. Three rows, shifts one and two

Let $\ell=3$, $j\in\{1,2\}$. With $T=R_0$ independent, we have
$x=s+Ta$, $y=t+Tb$. Write $\rho=(1+T)/T^2$ and

$$
 A=T^2a(a+\rho),\quad B=T^2b(b+\rho),\qquad
 U=\lambda A+\mu a,\quad V=\lambda B+\mu b.
$$

For $j=1$ use $(\lambda,\mu)=(0,1+T)$, and for $j=2$ use
$(T^{-2},(1+T)^3/T^2)$. In particular $c_0=BU+AV=\mu T^2ab(a+b)$
is nonzero. With $L=(a+\rho)(b+\rho)(a+b+\rho)$, divide (1) by
$c_0$ to obtain

$$
 (T^4 L/\mu)R^3+
 \big(\lambda T^4 L/\mu+T^2(a^2+ab+b^2+\rho^2)\big)R^2+R+1.
$$

Over $k(T)[a,b]$ a rational root would have constant numerator
and denominator dividing $L$. At $a=\rho$ reduction of (1) gives
$BU(BR^2+R+1)$ with $BU\ne0$. The quadratic has no root in
$k(T,b)$ since $B=b+(Tb)^2+Tb$ differs from $b$ by an
Artin–Schreier difference. Thus a pole is necessary at $a=\rho$.
The same applies at $b=\rho$ and $a+b=\rho$ by the linear
symmetries preserving (1). Consequently the root would have to
be a nonzero constant in $k(T)$ divided by $L$. Its degree in
$a,b$ is $-3$, so all three terms involving $R$ have negative
degree and cannot cancel the constant one.

## 5. All remaining lengths

For $\ell\ge3$, setting all earlier $R_i=0$ leaves the two-row
cubic with the same $j$. This proves the result for $j<0$ and
$j\ge3$. For $j=1,2$, set all earlier $R_i$ except the last one
to zero, leaving $R_{\ell-3}=T$ free. This gives exactly the
three-row calculation in Section 4. In all these specializations
the leading coefficient remains nonzero. The coprimality
$\gcd(j,\ell)=1$ is needed for the next step alone.

## 6. From the cubic to the geometric open

For each earlier row the two entries are evaluations at $s,t$
of the same nonconstant additive polynomial over the field of
the earlier $R_i$. This follows by composition, starting from
a power of two. Hence all required nonbinary and distinctness
conditions on these earlier rows hold generically. On the base
open imposing these conditions through row $\ell-2$, the leading
coefficient $AB(A+B)$ is a unit. The quotient by (1) is free over
the base after making the cubic monic, and injects into its
generic fiber, a field. This excludes vertical components.
For $(X,Y)$ the constraints that $X,Y,X+Y$ avoid zero and one
hold generically because each is affine in $R$ with nonzero
linear coefficient. The first-pair slope conditions for $j>0$
amount to $R_i\ne1$ on open links and $X^2+u\ne0$ at the last
link. None of these conditions fails identically, since $R$
has degree three and the last expression is quadratic in $R$.
For $j<0$ the relevant difference is $1/H(x_i)$, already nonzero.

Explicitly, in the notation of [Fractional Frobenius exponents](../../../templates/templates.tex)
take a list $z$ with $z_{i+\ell}=z_i^2$. For $j>0$ order the
entries as $x_i=z_{ij}$, and for $j<0$ as $x_i=z_{(\ell-i)|j|}$
for $0\le i\le\ell$. In the latter case the row at $(\ell-i-1)|j|$
has derivative $G(x_i,x_{i+1})$ and slopes of the two columns
$1/x_i,1/(x_i+1)$. The second list is ordered identically.
These reindexings for an independent set of $\ell$ entries are
permutations followed by individual squarings, hence finite
universal homeomorphisms. They preserve components, including on
the indicated opens. Dividing the four columns by the fourth
entry in each row gives the normalized $U_3$ with inverse
obtained from the sum of the first two normalized columns.
Thus $U_3$ is nonempty and geometrically irreducible, and is
smooth by the Jacobian lemma in that paper. This yields the
claimed geometric integrality.

## Arithmetic checks

Run `python3 -B check_welch.py` to compare (1) with the original
cut-chain coefficients in 960 specializations across both signs of
$j$ and $2\le\ell\le7$, including the three-row identities. The
proof of generic irreducibility uses no numerical sampling.
