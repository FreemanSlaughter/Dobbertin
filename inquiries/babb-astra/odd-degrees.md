# One moving bit in every large odd degree

This note extends the argument of [Every position of one moving bit](../../positions/positions.tex) at revision `ffa254c`. It uses the geometric results of those drafts, including the monodromy arguments in [moving](../../moving/moving.tex) and [reverse](../../positions/reverse.tex). The extension is conditional on the correctness of the cited arguments. The new part is the treatment of a denominator dividing the field degree. At an exact third of the degree, a local cubic calculation replaces the monodromy argument.

**Claim.** Let $m\ge3$ and $n$ be odd, let $0\le b<n$, and put $A=\log_2(2m+4)$. Assume $n>100A$. Then $X^{m+2^b}$ on $\mathbb F_{2^n}$ is APN if and only if at least one of the following holds.

1. $9b\le n$ and the odd part of $m+2^b$ is Gold or Kasami with index coprime to $n$.
2. $9(n-b)\le n$ and $1+m2^{n-b}$ is Gold or Kasami with index coprime to $n$.
3. $m=3$ and $b=(n-1)/2$.

Here Gold and Kasami mean the integers $2^j+1$ and $2^{2j}-2^j+1$ with $j\ge1$. In particular the same size bound and tests as in the earlier theorem suffice when $3$, $5$ or $7$ divides $n$. This leaves even $n$ and the general two-block problem open.

## 1. Four denominators suffice

The three tests imply APN by the standard results used in [positions](../../positions/positions.tex). We prove necessity. Restriction to a subfield preserves APN. Multiplying the exponent by a power of two preserves APN as well.

We will use the following consequence of [Report III, Theorem 3](../../report-III/source/geometry.tex). In degree $D>100$, an APN positive odd integer exponent $d<2^{0.23 D}$ must be Gold or Kasami. A linear power fails, and for every other excluded $d$ the sufficient inequality there holds since
$$
2+(d-3)^2-3(d-3)\le d^2<2^{0.46D},\qquad
10(d-3)<10\cdot 2^{0.23D}.
$$
The index of either form must be coprime to $D$ by restriction to the subfield given by their common divisor.

For $s>0$, either of the integers $m+2^s$ and $1+m2^s$ can have one of these forms only if $s<A$. Indeed if $s\ge A$, the leading bit of $m+2^s$ is separated from $m$ by at least one zero. The integer has weight at least three, while a Kasami integer of weight at least three has adjacent top bits. In $1+m2^s$ the only possible form would be Kasami with index $s$ and $m=2^s-1$, again impossible for $s\ge A$.

Write $z=b/n$. If $\min(z,1-z)\le 0.22$, rotate when necessary and remove powers of two. The resulting odd integer is bounded by $(m+1)2^{0.22n}<2^{0.23n}$. The preceding observations imply test 1 or 2, including the case $b=0$.

For the rest, some reduced fraction $h/j$ satisfies
$$
|jz-h|\le c_j,\qquad
(c_2,c_3,c_4)=(0.208,0.190,0.170).
$$
Indeed on $[0.22,1/2]$ the intervals centered at $1/4,1/3,1/2$ with these radii divided by $j$ overlap consecutively. Reflect to cover the other half.

Suppose first $\gcd(j,n)=1$. Then $u=|jb-hn|$ is nonzero and coprime to $j$. The positive sign uses [moving](../../moving/moving.tex), the negative sign uses [reverse](../../positions/reverse.tex) after rotating to $1+m2^{n-b}$. The exceptional reverse case is exactly test 3. For clarity, the following refinement of their Betti estimate is needed to use these wider intervals.

The affine presentation in those proofs has $2u$ quadratics and $j$ equations each of degrees bounded by $m$ and $m+2$. The [complete intersection estimate](../../templates/templates.tex) in dimension $j$, with parameter $x=1/(8(m+2))$, bounds the total compactly supported Betti number by
$$
 B=j+1+
 \left(\frac{8m(m+2)^2}{(1-(m-1)x)(1-(m+1)x)}\right)^j
 \left(\frac{2}{1-x}\right)^{2u}.
$$
The first parenthesis is below $2^{3A}(64/49)$ and the second is at most $80/39$. Using $(64/49)^5<4$, $(80/39)^{80}<2^{83}$, $n>300$, and $A<n/100$ gives
$$
 \frac{2\log_2 B}{n}<
 0.06j+\frac{0.8j+2}{300}+4.15c_j<1
 \qquad(j=2,3,4).
$$
Thus the fixed point argument in those proofs excludes APN.

Since $n$ is odd, only $j=3$ with $3\mid n$ remains. Put $N=n/3$, so $N>100$, and write
$$
 b=hN+v,\qquad h\in\{1,2\},\quad |v|\le0.19N.
$$
On the subfield of degree $N$, for $v\ne0$ the exponent reduces up to rotation to $m+2^v$ for $v>0$ and $1+m2^{-v}$ for $v<0$. These are odd and below $2^{0.22N}$ since $A<0.03N$. Therefore APN forces $|v|<A$. We next exclude every such offset, including zero.

## 2. Three conjugate rows

For $s=|v|$ put $R=2^s$, $g(Z)=(Z+1)^m$, $h_m(Z)=Z^m+(Z+1)^m$, and $F_c(Z)=g(Z)+c h_m(Z)$. Indices below are cyclic modulo three. On triples $x$ use the map
$$
 H_i(x)=
 \begin{cases}
 F_{x_{i+1}^R}(x_i) & v\ge0,\\
 F_{x_i}(x_{i+1}^R) & v<0.
 \end{cases}
$$
Let $V$ be the open in $H(x)=H(y)$ where
$$
 \det H'(x)\prod_{i=0}^2 (x_i+y_i)(1+x_i+y_i)\ne0.
$$
It is smooth of dimension three wherever nonempty. Write $S$ for cyclic permutation of the rows. We claim that $V$ has a geometric component defined over $\mathbb F_2$ and preserved by $S$. Sections 3 and 4 establish this.

Here is why this suffices. Set $Q=2^N$ and let $k=h$ for $v\ge0$, $k=3-h$ for $v<0$. We need tuples
$$
 x_i=X^{Q^{ik}},\qquad y_i=Y^{Q^{ik}},\qquad X,Y\in\mathbb F_{Q^3}.
$$
The first row gives equality of the two direction-one derivatives at $X$ and $Y$, for the original power if $v\ge0$ and for its rotation $1+m2^{n-b}$ otherwise. The open condition makes the four inputs distinct.

To count these tuples, take $\alpha\in\mathbb F_{Q^3}\setminus\mathbb F_Q$ and the invertible Vandermonde matrix $M_{ij}=(\alpha^{Q^{ik}})^j$ for $0\le i,j\le2$. Substitute $x=Mx'$, $y=My'$. Coefficient $Q$-Frobenius permutes the rows of $M$ cyclically, so the transformed variety and the indicated geometric component descend to $\mathbb F_Q$. Its $\mathbb F_Q$-points in the new coordinates give exactly the required tuples. This change preserves geometric Betti numbers. By the ordinary Frobenius trace formula and weight bounds as in [templates, Section 3](../../templates/templates.tex), the point count is at least
$$
 Q^3-BQ^{5/2}
$$
for any upper bound $B$ on the total compactly supported Betti number. Each fixed component contributes $Q^3$ to the top trace. This argument uses the base field of size $Q$ throughout.

If $s>0$, the Jacobian is diagonal. Introduce $6s$ squaring variables and invert each diagonal factor times the two differences in its row. This gives $6s$ quadratics and three equations each of degrees at most $m$ and $m+2$ in dimension three. Using $x=1/(2(m+2))$ in the complete intersection estimate gives
$$
 B=4+(8m(m+2)^2)^3(20/9)^{6s},\qquad
 2\log_2 B<2+18A+13.86s<N.
$$
Here $s<A$, $(20/9)^{200}<2^{231}$ and $N>100A/3$.

If $s=0$, use a single inverse variable for the entire product in the open condition. Its equation has degree at most $D=3(m-1)+6+1=3m+4$, and the other three equations have degree at most $m$. The same estimate with $x=1/(2D)$ gives
$$
 B=4+(2D)^3(2m)^3(2D),\qquad
 2\log_2 B<2+8(A+2)+6A<N.
$$
In both cases $Q>B^2$, giving a collision as required.

## 3. A nonzero offset

Set $q=R^3$ and change the source coordinates by $X_i=x_i^{R^i}$ for $0\le i\le2$, with the same change on the target. These maps are finite universal homeomorphisms. Thus geometric components and dominance are unchanged. The resulting maps, with $X_3=X_0^q$, are
$$
 \mathbf H_i= F_{X_{i+1}}(X_i)\quad(v>0),
 \qquad
 \mathbf H_i= F_{X_i}(X_{i+1})\quad(v<0).
$$
The geometric statements needed here concern these reordered maps directly. The original fractional-shift theorems cannot be applied as stated because $3$ divides the exponent of $2$ in $q$.

For the reverse map the proof in [reverse](../../positions/reverse.tex) from the generic line cover onward works verbatim with $L=2$. The parity restriction on the exponent of $2$ in $q$ is used only in the $L=1$ part of the local invariant lemma. For $L=2$, the two independent parameters give the two polynomial identities in that lemma. The transitivity argument therefore yields just one component dominating the target besides the identical and translated components.

For the positive map there is one replacement in [moving](../../moving/moving.tex). The hypersurface lemma there is unavailable. The critical loci $C_j$ of the three rows are distinct irreducible divisors since each uses only its own pair of variables, depends on both, and the shift $(X_0,X_1,X_2)\mapsto(X_1,X_2,X_0^q)$ permutes them by universal homeomorphisms. The first is the graph
$$
 X_1=\beta(X_0)=g'(X_0)/h_m'(X_0),\qquad
 \mathbf H_0=\alpha(X_0)=\frac{(X_0(X_0+1))^{m-1}}{h_m'(X_0)}.
$$
The $L\ge2$ fiber argument of the critical-pair lemma in [moving](../../moving/moving.tex) concerns two points within $C_0$ and uses no separation of the different images. It shows that the map from $C_0$ to its image has separable degree two. Shifting gives the same conclusion on the other two divisors.

To distinguish the images, project $C_0$ and $C_1$ to the first two target coordinates. Their respective total degrees over that parameter plane are
$$
 2(m-1),\qquad 2(m-1)m.
$$
Indeed on $C_0$ solve $\alpha(X_0)=a_0$ and then the linear equation $F_{X_2}(\beta(X_0))=a_1$. On $C_1$ solve $\alpha(X_1)=a_1$ and then the monic degree-$m$ equation $F_{X_1}(X_0)=a_0$. The parameters are independent and the degree of $\alpha$ is $2(m-1)$. If their image closures agreed, the ratio $m$ would be a power of two, since both degrees to the common image are powers of two. This is impossible. Cyclic shifting distinguishes all pairs. This is the unequal-coefficient degree argument of [blocks](../../blocks/blocks.tex) in the case of a linear second factor.

All subsequent local ramification and inertia steps in [moving](../../moving/moving.tex) with $L=2$ use $q$ only as a power of two greater than one. The exceptional case there has $L=1$. We again obtain just one nontrivial component dominating the target.

In either direction the generic point of this component belongs to the stated open. Both lists are generic, and equality up to translation in any one row propagates around the recurrence, forwards for the positive case and backwards for the reverse case. Both the original row permutation $S$ and coefficient Frobenius preserve dominance and the two trivial components, so they preserve the unique nontrivial dominating component. Its intersection with $V$ proves the claim for $s>0$.

## 4. The exact third

For $v=0$ the closing power is one. We give a local argument independent of the nonzero-offset covers. Let $K=\overline{\mathbb F}_2$ and consider the generic point of the line $x_i=y_i=z$ for all $i$. Write
$$
 x_0=z,\quad x_1=z+u,\quad x_2=z+w,\quad y_0=z+t.
$$
Work over $K(z)$ at $t=u=w=0$. Since $h_m(z)\ne0$, the first two rows solve uniquely for $y_1,y_2$ as regular rational functions in this local ring. The final residual is
$$
 E=\frac{H_2(y)+H_2(x)}{h_m(z)}.
$$
At $t=0$ we have $y=x$, so $E=tP$ with $P$ regular. We will show that $P$ has irreducible initial homogeneous form. This gives just one geometric component through the line after removal of the diagonal. Indeed the localized polynomial ring is factorial and a factorization into two nonunits would factor the initial form.

Put $u_0=0$, $u_1=u$, $u_2=w$, $\Delta_i=u_i+u_{i+1}$, and write
$$
 G(U)=\frac{h_m(z+U)}{h_m(z)}=1+aU+dU^2+cU^3+O(U^4),
 \qquad J(U)=\frac{h_{m+1}(z+U)}{h_m(z)}.
$$
Use the identity
$$
 H_i(x)/h_m(z)=J(u_i)+G(u_i)\Delta_i.
$$
For a trial solution take $\widetilde y_i=z+t+u_i/G(t)$, so the first entry is correct. The normalized residual in each row is
$$
 J(t+u_i/G(t))+J(u_i)
 +\frac{G(t+u_i/G(t))+G(t)G(u_i)}{G(t)}\Delta_i. \tag{1}
$$
If these three trial residuals vanish through degrees below $r$, their sum in degree $r$ is the degree-$r$ part of $E$ and $E$ has no lower terms. In fact the two corrections to $y_1,y_2$ have order at least $r$, by the unit coefficients of the two linear equations. In degree $r$ each correction enters two adjacent normalized rows with coefficient one, so the corrections cancel in the sum.

For $m\equiv1\pmod4$, the second term of (1) involving $\Delta_i$ has order at least three, and the first difference has degree-two part $h_{m-1}(z)t^2/h_m(z)$. This coefficient is nonzero since $m>1$. The three rows give the same contribution, so $P$ has a nonzero linear initial form proportional to $t$.

For $m\equiv3\pmod4$, set
$$
 A_0=c+ad,\qquad B_0=c+a^3,\qquad
 C_0=\binom{m+1}{4}h_{m-3}(z)/h_m(z)
$$
with coefficients reduced modulo two. The degree-four part of the $J$ difference is $C_0t^4$, with no lower terms since $4\mid m+1$. For the other term, expand the numerator of (1) in $U=u_i$. Its constant vanishes, and through total degree three its terms are
$$
 \left(\frac{a+ct^2}{G(t)}+aG(t)\right)U
 +\left(\frac{d+ct}{G(t)^2}+dG(t)\right)U^2
 \equiv B_0 t^2 U + A_0 t U^2.
$$
The pure cubic in $U$ cancels. Dividing the summed degree-four part by $t$ gives the initial form of $P$,
$$
 A_0(u^3+u^2w+w^3)+B_0t(u^2+uw+w^2)+C_0t^3. \tag{2}
$$
Here $a,d,c$ are $h_{m-1},h_{m-2},h_{m-3}$ evaluated at $z$ and divided by $h_m(z)$, since the low three binomial coefficients are odd. Direct multiplication gives
$$
 A_0=\frac{(z(z+1))^{m-3}}{h_m(z)^2}.
$$
Also $B_0$ has order $m-3$ at $z=0$. For $m=3$ we have $h_0=0$ and $B_0(0)=1$. For $m>3$, the numerator $h_{m-3}h_m^2+h_{m-1}^3$ has leading term $z^{m-3}$ after cancellation of the two pure powers of $1+z$. Thus $A_0 B_0\ne0$. When $C_0\ne0$, we have $m>3$ and $C_0(0)=1$, so $C_0\ne B_0^3/A_0^2$.

The cubic (2) is absolutely irreducible over $K(z)$. If $C_0=0$, it is primitive linear in $t$, since the binary quadratic and cubic have no common projective zero. Otherwise it is smooth. Its $u,w$ derivatives at $t=0$ cannot both vanish at a projective point. At $t=1$ put $(u,w)=(B_0/A_0)(U,W)$. Vanishing of these two derivatives requires $W=U^2$ and $U^2+W^2=U$. The zero solution would force $C_0=0$ by the $t$ derivative. Every other solution has $U^3+U+1=0$, hence $U^2+UW+W^2=1$, forcing $C_0=B_0^3/A_0^2$. Both are impossible. A smooth projective plane cubic is geometrically irreducible.

Finally the component just obtained meets $V$. The factor $t$ does not divide $P$, since
$$
 P|_{t=0}=\frac{\det H'(x)}{h_m(z)h_m(x_0)h_m(x_1)}
$$
by differentiating the two solved equations and the closing row. This determinant is a nonzero polynomial, as seen at $x=(0,1,0)$. Nor can $P$ divide the determinant, whose initial form is independent of $t$, while the initial form of $P$ depends on $t$ in both cases. At the generic point all $h_m(x_i)$ are units, and equality $x_i=y_i$ in any row would propagate to every row by the linear recurrence, forcing $t=0$. The translated differences are units along the original line. This proves that the component meets the open. The line and diagonal are preserved by the cyclic shift and coefficient Frobenius. Uniqueness of the remaining component through the line makes it invariant under both. This proves the claim of Section 2 and completes the argument.
