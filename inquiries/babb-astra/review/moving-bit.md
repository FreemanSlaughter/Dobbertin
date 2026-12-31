# Referee report on one moving bit in all large dimensions

## Findings and revisions

I found no counterexample to the stated theorem in
[all-degrees.tex](../moving-bit/all-degrees.tex), assuming the cited
rank, monodromy and cohomological inputs. The new local arguments and
the constant 72 survive the checks below. The revised drafts address
three issues raised during review.

1. In *A third invariant component*, the uniqueness claim now concerns
   the nontrivial component dominating the target for $s>0$ outside the
   norm exception. At $s=0$ the local calculations distinguish one
   invariant component. The count only needs **at least** three invariant
   components. Unrestricted uniqueness fails in arbitrarily large even
   dimensions.
2. The exact third now includes the determinant test below.
   For $m\equiv1\pmod 4$ the residual starts with a linear form
   proportional to the diagonal
   parameter. Merely seeing an irreducible initial form would allow the
   diagonal with multiplicity two. The cited
   [third argument, §4](../odd-degrees.md) does include the necessary test.
3. In [chain.md](../closing/chain.md), *The unreduced positive exception*
   now states the dimension conditions explicitly. For $n$ odd the congruence
   $2t\equiv2e\pmod n$ forces $t\equiv e\pmod n$, giving the Gold
   integer $2^{e+1}+1$ up to reduction. Its index still needs
   $\gcd(e+1,n)=1$. For $n=2h$ there is another solution
   $t\equiv e+h\pmod n$. In the range $0<e<h$ used in the proof,
   the norm argument excludes APN on that solution.

**Counterexample to unrestricted uniqueness.** At the exact half take
$m=7$. On $x=(z,z)$ one has $H(x)=(h_8(z),h_8(z))=(1,1)$.
Thus $x_0=x_1,\ y_0=y_1$ is an entire affine plane of collisions,
a component because the surface has pure dimension two. It is fixed by
row interchange and coefficient Frobenius, maps to a point of the target,
and differs from the two trivial planes. In the solved local coordinates
of [half.md](../closing/half.md) this is the prime $(u)$, distinct from
the factor carrying $Au+B_0t$. Hence there are at least **four** stable
components. This works for every $m=2^a-1$ with $a\ge2$. For $h>1$
restriction to $\mathbb F_{2^h}$ already gives the linear power $2^a$,
consistent with the theorem.

## What follows from the earlier drafts

[Slaughter's positions theorem](../../../positions/positions.tex)
assumes $\gcd(n,210)=1$ and $n>100\log_2(2m+4)$. The present proof
uses the geometric arguments for the ordered maps in
[the positive paper](../../../moving/moving.tex) and
[the reverse paper](../../../positions/reverse.tex), then counts on
the closed collision variety. The earlier numerical theorem alone does
not give this extension. Here and below $j$ in the classification is a
denominator. I write $J$ for the signed twist called $j$ in the chain
note, $\ell$ for its length, $L=\ell-1$, and $q=2^{|J|}$.

### Noncoprime twists

For $p=2,3$ cyclic rows with nonzero offset $v$, set $s=|v|$,
$R=2^s$ and $X_i=x_i^{R^i}$, with the same change on target and
second list. Raising the $i$th equation to $R^i$ gives the ordered
rows $F_{X_{i+1}}(X_i)$ or $F_{X_i}(X_{i+1})$ according to sign,
with $X_p=X_0^{R^p}$. These coordinate maps are finite universal
homeomorphisms. Over an algebraically closed field the raised equations
recover the same vanishing sets, so dominance and component counts
transfer. This uses $(\ell,J)=(p,pv)$ directly. Reordering an original
fractional shift by indices $i|J|\bmod\ell$ would repeat coordinates.

**Positive twist.** The hypersurface lemma of the positive paper relies
on coprimality. The following checks of its replacement in the chain
note are central.

* For $\ell\ge3$ the critical divisors have different coordinate supports.
  The within-divisor calculation in the positive paper's critical-pair
  lemma uses only one divisor. Its argument compares the last rows by
  $F_c(X)=F_d(AX+B)$. With $E=2^{\nu_2(m-1)}$, centering at $1+c$
  gives coefficients $c+c^E,c+c^2$ in degrees $m-E,m-E-1$, including
  the constant when $m=E+1$. This gives $A^m=1$,
  $d+d^E=A^E(c+c^E)$ and $d+d^2=A^{E+1}(c+c^2)$. Summing successive
  squares of the last identity and comparing the linear term in
  $c+c^2$ forces $A=1$. Hence $d+c\in\mathbb F_2$, giving just the two
  translated generic points. The inseparable degree is immaterial here.
* Shift any pair of indices until both are below $L$. Projection from
  $C_i$ to the first $L$ target entries has **total** degree
  $2(m-1)m^i$. Indeed $\alpha$ has coprime numerator and denominator
  and degree $2(m-1)$. The earlier independent target entries each
  contribute degree $m$ by solving a monic row backwards. The later
  ones are linear forwards. If two image closures agreed, the degrees
  to this common projection would have ratio a power of two since the
  two maps to the image have separable degree two. A nontrivial power
  of odd $m$ cannot occur. This also accounts for inseparability.
* For $\ell=2$, $\alpha$ vanishes only at $0,1$, to order $m-1$.
  At either point the second coordinate has order $\min(q,m(m-1))$.
  These competing orders cannot be equal. Every place above the origin
  on the normalized image lifts to the parametrizing projective line.
  Thus the valuation ratio is always
  $\rho=\min(q,m(m-1))/(m-1)$, and on the shifted image it is $q/\rho$.
  Equality forces $q=(m-1)^2$ or $q=m^2$. The latter is impossible,
  and the former gives exactly $m=2^e+1,J=2e$. The separate
  coincidence case $q=m(m-1)+E$ in the positive paper lies strictly
  between $(m-1)^2$ and $m^2$, hence cannot occur for an even twist.

**Negative twist.** For $L\ge2$ the reverse paper's separation lemma
uses the independent parameters $b_{L-1},b_L$. For two rows, the step
using odd $|J|$ is generation of $k(Z)$ by $F_\zeta,J_\zeta$. The
replacement works for every $q\ge4$. A common right factor of degree
$d>1$ can be taken polynomial by Lüroth and the common sole pole.
Then $d\mid m$ and $d\mid q(m-1)-1$, hence $d\mid q+1$. A single
point in the fiber through $\zeta^q$ would force $d\mid q-1$.
Otherwise the outer zero has order dividing both $q-1$ and $q$, hence
one, so this fiber has degree at least $2q-1>q+1$. Both options are
impossible. For $q=2$ the older two-row proof is still needed outside
the [Welch factorization](../closing/welch.md).

The later ramification, transitivity and lifting arguments in the
two papers use no further coprimality once one works in ordered
coordinates. This check of how the hypotheses enter leaves those
monodromy arguments as inputs, including the primitive-group step in
the coincident positive case.

### The closing polynomial

The leading coefficient $1+\alpha_{L-1}^m$ is nonzero by the induction
on leading terms in the chain note. Freezing the entire first list,
including a putatively algebraic last coordinate, would leave $t$
transcendental. Recursion at infinity gives closing pole orders
$m q_-$ and $q_++(m-1)q_-$, unequal for $J\ne0$. Hence each factor
dominates the first list and the target. The converse uses the centered
identity above to exclude dependent parameters on a nontrivial
dominating component. The Jacobian of the second list rules out
repeated factors. For the irreducible odd-degree case this also
suffices for separability. The split cases require their own derivative
checks because the parameter field is imperfect. The pole argument
makes no assertion when $J=0$.

For the positive split write $P=2^e$ in place of the chain note's $p$.
The affine change $W$ has slope $D/h(t)$ and the degree-$P$ factor
has constant $(d+1)^P\ne0$ since $(d+1)D=(u^2+u)^P$. Its reciprocal
change gives
$$
 A^P+B A=(1+B)t+1+(u^2+u)^P,\qquad
 B=\frac{u^{2P}+u}{u^2+u},\quad 1+B=\frac{D^2}{u^2+u}.
$$
As $B,1+B\ne0$, the equation is prime by eliminating $t$ over
$k(u)$, monic in $A$, and separable by differentiation. The split
does not supply the uniqueness used for other twists. In the relevant
even case $f(X)=XN(X)^R$ over $\mathbb F_{Q^2}$, the second derivative
at $1,u$ with $u\in\mathbb F_Q$ is
$$
 (u^R+u)T(X)^R+u^{2R}+u .
$$
Since $0<v<h$, the automorphism $u\mapsto u^R$ is nonidentity.
Choosing a moved $u$ and then using trace surjectivity gives a collision
with four distinct inputs. This works without coprimality of $v,h$.

## Exact half and third

At the half the first row solves for $v$ with unit denominator in
$k(z)[u,t]_{(u,t)}$. With $K=m-1-E$ and $a=h_{m-1}/h_m$ I obtain
$v=u+a ut+[E>2]a t^2+O(3)$. The remainder terms of the row sum of
order $2E$ on each list cancel through degree $E+2$ because
$2E+1>E+2$. In $v^E+u^E$ the only contribution through this order is
$a^2u^2t^2$ when $E=2$. This gives the stated initial form
$t u^E(Au+B_0t)$ with
$$
 A=\frac{(z(z+1))^K}{h_m},\qquad
 B_0=\begin{cases}
 A&E>2,\\
 (h_K h_m^2+h_{K+2}^3)/h_m^2&E=2 .
 \end{cases}
$$
The last numerator is $1$ for $K=0$ and has order $K$ at zero
otherwise. Thus the distinguished linear factor is simple and differs
from both axes. Unique factorization gives just one prime carrying
that tangent, even if the same prime carries further initial factors.
The lifted row swap induces the identity on the associated graded
ring and sends the residual into its own ideal. Equal order then
forces association. The same reasoning on the distinguished prime,
and rationality of the tangent over $\mathbb F_2(z)$, give the two
required invariances. No smoothness of the diagonal line enters.

At the third let the normalized final residual be $tP$ after solving
the first two rows locally. By differentiating the solved rows at the
diagonal, or taking their Schur complement,
$$
 P|_{t=0}=\frac{\det H'(x)}
 {h_m(z)h_m(x_0)h_m(x_1)}\ne0 .
$$
The numerator takes value one at $(0,1,0)$, so the local rational
function is nonzero. This excludes a repeated diagonal factor even
when $\operatorname{in}(P)$ is proportional to $t$. For
$m\equiv3\pmod4$ the cubic in §4 of the third argument is primitive
linear in $t$ when $C_0=0$. Indeed at either root of
$u^2+uw+w^2=0$ the cubic $u^3+u^2w+w^3$ does not vanish in projective
coordinates. For $C_0\ne0$ the two spatial derivatives at $t=1$ force
$W=U^2$ and $U=0$ or $U^3+U+1=0$ after scaling. The last derivative
would require $C_0=0$ or $C_0=B_0^3/A_0^2$. The latter has positive
order at $z=0$ while $C_0(0)=1$. This proves smoothness in this case.
The unique residual prime through the line is therefore invariant in
both congruence classes. Neither proof requires odd $h$.

## Counting and the constant

1. The integer test uses the $b=1,c=a$ case of
   [Report III](../../../report-III/source/geometry.tex) with its
   [rank criterion](../../../report-III/source/rank.tex). These inputs
   apply also in even dimension. Treat $a=1$ separately. For $D\ge50$
   the two error ratios sum to at most $1/2+10\,2^{-38}<1$.
   For $s\ge A$ the separated high bit in $m+2^s$ excludes Kasami,
   and the low bit after the units bit in $1+m2^s$ forces index $s$.
   The endpoint cost $0.22+1/72$ is below $0.24$.
2. The three arcs overlap on $[0.22,1/2]$ and reflect to cover the rest.
   For a coprime denominator, $r=jt-bn$ is nonzero and coprime to $j$.
   The only partial common divisor occurs for $j=4,n\equiv2\bmod4$.
   Here $D=n/2$ is odd and $r'=2t-bD$ is odd with
   $|r'|\le0.170D$. Reduction of $t$ modulo $D$ preserves the needed
   congruence. The reverse Welch exception has $m=3$, already excluded
   over $\mathbb F_4$ for even $n$.
3. The closed dimension argument is valid. Over fixed target values,
   omitting one monic row leaves at most one free coordinate. The
   Jacobian supplies generic finiteness. The exceptional base for
   positive-dimensional fibers in the second list thus has dimension
   at most one less than the list length. The equations give the
   reverse dimension inequality on each component. Graph variables
   for squarings preserve this complete intersection. In the coprime
   case the [closed trace argument](../../../subtraction/closed.tex)
   uses $S^j$ equal to squaring, $n\ge j$, and $\gcd(j,n)=1$.
4. Positivity bounds the partial coefficient sum after truncation at
   degree $j$ by evaluating the product without $(1-T)^{-1}$ at
   $x=1/(8(m+2))$ and multiplying by $x^{-j}$. The estimates
   $(16/7)^5<2^6$ and $(80/39)^{80}<2^{83}$ give the advertised cost.
   With $A>83/25$, the following rational upper bounds are all strict.

   | Denominator | Offset bound as fraction of dimension | Upper bound for cost divided by dimension |
   |---|---:|---:|
   | 2 | 0.207 | $4973069/4980000$ |
   | 3 | 0.190 | $1484519/1494000$ |
   | 4 | 0.170 | $1458517/1494000$ |
   | 2 after restriction | 0.170 | $490339/498000$ |

5. For $j\mid n$, $h=n/j>18A>50$. The three values $c_j+j/72$
   are below $0.24$. Restriction to dimension $h$ thus forces
   $|v|<A$ for either sign, with $v=0$ automatic. In dimension $ph$,
   rotation for the negative sign gives $a=p-b'$ while the positive
   sign uses $a=b'$. Coefficient $Q$-Frobenius advances the row of the
   Vandermonde matrix by $a^{-1}\bmod p$, which preserves all three
   chosen components since each is invariant under a single shift.
   This count uses **ordinary** Frobenius over $\mathbb F_Q$.
6. The total-degree bound $D=m2^s<2^{2A-1}$ gives
   $B_2<3D^4$ and $B_3<10D^6$. Hence $2\log_2 B_2<16A$ and
   $2\log_2 B_3<24A$, strictly below the corresponding $h$.
   Lower-dimensional intersections do not change top compactly
   supported cohomology. The two trivial families are disjoint and
   account for exactly $2Q^p$ points. For $m=11$, the separate half
   estimate gives $B=38844$ with $2^{30}<B^2<2^{31}$, and the uniform
   theorem starts at $n=339$ since $2^{338}<26^{72}<2^{339}$.

## Reproduction and limits

From the inquiry directory run the standard-library check with assertions
enabled.

```sh
python3 -B review/moving_check.py
```

[The checker](moving_check.py) represents coefficients by binary
polynomials in $z$ and truncates only the transverse variables. For a
solved coordinate $y=N/D$ and row value $b$ it uses
$$
 N'=bD^m+(N+D)^m,\qquad D'=N^m+(N+D)^m .
$$
It compares every coefficient of the cleared final row through order
$E+2$ at the half and order two or four at the third. The denominator
is a local unit, and the extra normalization by $h_m(z)$ at the third
is included. This gives exact polynomial comparisons in the listed
finite ranges.

| Check | Result |
|---|---|
| Half, odd $3\le m\le65$ | 32 cleared residuals matched |
| Third, odd $3\le m\le33$ | 16 cleared residuals matched |
| Positive split, $P=2,4,8,16$ | 122,880 evaluations over $\mathbb F_{32}$ matched |
| Norm construction, $2\le h\le7$, all $0<v<h$ | 1,230 direct collisions verified |
| All $2\le n\le14$, odd $3\le m\le31$, all $0\le t<n$ | 1,560 triples, all 90 positive predictions APN, 232 further APN triples |

The final row deliberately tests extrapolation **outside** the size
hypothesis. Examples are $(n,t,m)=(4,2,5)$ giving Gold $9$ at the
exact half and $(9,3,5)$ giving Kasami $13$ at the exact third.
Thus dropping the dimension bound altogether would fail. Field
arithmetic is checked by a full multiplicative period in each binary
quotient ring. The split evaluations test coefficient identities after
specialization and do not prove generic irreducibility.

This review checks the new deductions and the use of the earlier
hypotheses. The older monodromy proofs, Report III's geometric bound,
the Wan–Zhang estimate and the contracting trace theorem remain
mathematical dependencies. No finite computation here certifies those
inputs or classifies powers outside the stated one-moving-bit family.
