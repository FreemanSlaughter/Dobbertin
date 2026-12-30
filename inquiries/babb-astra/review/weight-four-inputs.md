# Characteristic-two referee audit of the weight-four geometric inputs

**Verdict.** I find the remaining load-bearing characteristic-two
arguments cited in [the weight-four input list](../compression/inputs.md)
valid in their stated ranges:

* [Four distinct residues](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-four-residue/four.tex)
  and [A unit first step](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-double-step/double.tex)
  for primitive compressions with four distinct numerator residues;
* [Weighted degrees and the prime threshold](https://git.cypherstack.com/math-research/dobbertin/src/commit/dc4ff1a95b6e03e513d6f7a3508508544b71f34d/inquiries/babb-gemini/quartic-prime-bound/prime.tex)
  and [Weighted bounds for conjugate arrays](https://git.cypherstack.com/math-research/dobbertin/src/commit/28034a2e1da7bc5fefedc0ff8bf58f9e44816608/inquiries/babb-gemini/quartic-weighted-lifts/weighted.tex)
  for all-coordinate Kummer cuts and double-central-position Jacobians;
* [Subfield projection](https://git.cypherstack.com/math-research/dobbertin/src/commit/124dadba15a8af67e312d4ac3400ccb0a9c82824/inquiries/babb-gemini/quartic-projection/projection.tex)
  and [Short projections](https://git.cypherstack.com/math-research/dobbertin/src/commit/aa1120c46a21d3f1a42003c4a5f4a4e3b16578c5/inquiries/babb-gemini/quartic-short-projection/short.tex)
  for binary carry ties under subfield restriction and prescribed-residue grids.

Together with [the Welch split audit](welch-split.md) and
[the specialization and vertical-cut reviews](geometry.md), this covers
the main characteristic-two failure modes across the weight-four
synthesis. The [standalone checker](check_weight_four_inputs.py)
independently verifies the finite direction census, characteristic-two
Jacobian blocks, stratification capacities, exponent matrices, subfield
carry exclusions and symmetric-polynomial rates.

## 1. Wrapped slots and separated directions

In `quartic-four-residue` and `quartic-double-step`, let $e\ge2$ and
$0=u_0<u_1<u_2<u_3$ with $\gcd(e,u_1,u_2,u_3)=\gcd(e,n)=1$ and four
distinct residues modulo $e$. Over $k=\overline{\mathbf F}_2$,
extend coordinate lists of length $e$ by $Z_{x+e}=Z_x^2$ and
$W_{x+e}=W_x^2$. The incidence equations are
$$
 f_x(Z)=\prod_{i=0}^3 Z_{x+u_i}+\prod_{i=0}^3(1+Z_{x+u_i})
       =f_x(Z+W),\qquad 0\le x<e.
$$

**Characteristic-two Jacobian subtlety.** A coordinate $Z_{x+u_i}$ with
$x+u_i\ge e$ wraps to $Z_{(x+u_i)\bmod e}^{2^q}$ with $q=\lfloor(x+u_i)/e\rfloor\ge1$.
In characteristic two, $\partial(Z_y^{2^q})/\partial Z_y=0$ identically.
A wrapped slot therefore contributes to the row polynomial and to the
monomial exponents, but contributes **zero** to the partial derivative
with respect to $Z_y$. Because $0=u_0<u_1<u_2<u_3$, every nonzero
partial derivative $\partial f_x/\partial Z_y$ has $y=x+u_i\ge x$
without wrap. Thus the Jacobian of $f$ is upper triangular in
index order, with diagonal
$$
 \frac{\partial f_x}{\partial Z_x}
   =\prod_{i=1}^3 Z_{x+u_i}+\prod_{i=1}^3(1+Z_{x+u_i}).
$$
At $Z=0$ every diagonal entry equals $1$, even when some $u_i$ wraps
multiple times around $e$ or lands on residue $0\bmod e$. Hence $f$ is
dominant and generically étale with no extra coprimality hypothesis on
the wrapped quotients. The local transfer proof of `double.tex` relies
precisely on this distinction: differentiating with respect to $X_j$
while holding labels above $j$ fixed kills every wrapped occurrence of
labels $\le j$ in later rows, leaving clean linear equations on the
unwrapped tight moves.

**Exposed entries and direction generation.** For $r=b-a$, $s=c-a$ and
$G=I+T^r+T^s$ with $T^e=2I$, the submultiplicative weighted norm
$\|\sum z_i T^i\|=\sum|z_i|\theta^i$ ($\theta=2^{1/e}$) yields
$\|G^{-1}\|\le(\theta^s-\theta^r-1)^{-1}$ whenever $\theta^s-\theta^r>1$,
forcing $\theta^s-\theta^r\le3+2\theta^a$ via the exposed-entry
denominator bound of `quartic-infinity`. When $a\nmid e$, exposedness
of $r$ forces $a\mid r$, $a\mid b$, and $s=ir+jb+te$ with $s-te\ge r+a$.
Writing $x=\theta^a>1$ gives $x(x-1)\le3+2x$ (so $x<4$ and $a<2e$) and
$2^t x\le6$ (so $t\le2$). The remaining branch $\gcd(a,e)=1$ is excluded for $e>72$ by
`double.tex`, Theorem 1. Its direction lemma uses
$B=\{0,1,s,t\}\subset\mathbf Z/e$, $D=B-B$, and $E=D+D$.
The bound $|E|\le55$ leaves a consecutive pair $k,k+1\in\mathcal K$ outside $E$ (and
inside $(e/3,2e/3)$ when $s=2$ or $t\in\{s+1,2s\}$). Because
$\gcd(k,k+1)=1$, $\mathcal K$ generates $\mathbf Z/e$, connecting all
singleton components under the shift $\mathcal D$. Our independent
program reproduces all 302,475 finite triples for $73\le e\le339$
(134,902 with the interval constraint), totaling 17,919,169 retained
directions with minimum 10 and a consecutive pair in every case.

## 2. Double-central-position Jacobians and weighted cuts

The nine-million cutoff relies on `quartic-weighted-lifts`, Theorem 1,
which removes the need to invert Jacobian determinants by controlling
the dimension of the singular locus on the open $\Omega=\Omega_*\cup\Omega_0\cup\Omega_1$.
There is an important characteristic-two contrast between the single-
and double-central-position systems on $J=\mathbf Z/(pd)$ with $a=Ad$,
$\gcd(A,p)=1$.

**Why $X=0$ is singular in the double-central case.** For offsets
$(0,0),(0,a),(u,b),(v,c)$ with $0<u\le v$, the Jacobian of $f$ is
block upper triangular over blocks $B=(i,C_0)$ indexed by layers
$0\le i<\ell$ and residue classes $C_0\subset J$ modulo $d$. Because
$a=Ad$ acts as a single $p$-cycle on each $C_0$, row $j\in C_0$ of
diagonal block $B$ has only two entries: $\alpha_j$ in column $j$ and
$\beta_j$ in column $j+a$. In characteristic two the determinant of
this cyclic 2-sparse block is
$$
 \det J_B(X)=\prod_{j\in C_0}\alpha_j(X)+\prod_{j\in C_0}\beta_j(X),
$$
with no sign ambiguity since $1=-1$. Evaluating at $X=0$ gives
$\alpha_j(0)=\beta_j(0)=1$ for every $j$, so
$$
 \det J_B(0)=1+1=0\in\mathbf F_2.
$$
Unlike the single-central system (where $X=0$ lies in the étale locus),
the constant points $X=0$ and $X=\mathbf 1$ are **always singular**
with block nullity $\delta_B=1$ for every double-central block.
To prove generic étaleness, use Lemma 4 of
[Paired positions](https://git.cypherstack.com/math-research/dobbertin/src/commit/28034a2e1da7bc5fefedc0ff8bf58f9e44816608/inquiries/babb-gemini/quartic-lift-pairs/liftpairs.tex).
After weighting the independent variables $t_{ij}$ by $2^{i/\ell}$,
the initial form of the block determinant is
$P_{i,C}=\sum_{j\in C}(t_{ij}+t_{i,j+a})Q_{ij}$, where $Q_{ij}$ is
the product of the two future slots. Current-layer variables in
$Q_{ij}$ have even exponents. Thus the unique odd exponent separates
the contributions $t_{ij}(Q_{ij}+Q_{i,j-a})$ for different $j$.
The two monomials $Q_{ij},Q_{i,j-a}$ differ, since equality would make
their support of size at most two invariant under a permutation with
cycles of length $p\ge3$. Hence the determinant is a nonzero
polynomial. The supplementary checker expands these initial forms
as characteristic-two monomials for several small arrays.

For the singular-stratum calculation, in torus coordinates $t_j=X_{ij}/(1+X_{ij})$ and
$\lambda_j=T_{i+u,j+b}T_{i+v,j+c}$, rescaling rows and columns turns
the entries into $1+t_{j+a}\lambda_j$ and $1+t_j\lambda_j$, whose cyclic determinant is the difference of the two products.
At a singular point where both central entries in every row are
nonzero, its current differential in $t_j$, divided by their common
product, is
$$
 \frac{\lambda_{j-a}}{1+t_j\lambda_{j-a}}
 +\frac{\lambda_j}{1+t_j\lambda_j}.
$$
It is nonzero precisely when the two neighboring $\lambda$ values
differ. Constant nonzero $\lambda$ therefore requires the later-block
equality argument below. Equality of all $t_j$ is forced only in the
special case where every entry of the current block is zero.
Direct evaluation over $\mathbf F_4$ confirms that even for $p=3,d=1,\ell=1$
the block determinant vanishes at $X=0,\mathbf 1$ yet is nonzero on
18 of 64 $\mathbf F_4$-points, and an exhaustive check of all 4,096
$\mathbf F_4$-blocks verifies both the determinant identity and that
all-nonzero entries force $\delta_B\in\{0,1\}$.

**Stratification and capacity on $\Omega$.** On $\Omega_*$ (no binary
entries), a singular block with a zero entry has at most $p-\delta_B$
nonzero diagonal entries by the principal-minor cycle property, giving
$\delta_B$ independent coordinate pivots; a block with $\delta_B=p$
forces $t_j=t_{j+a}$ and hence constant nonzero $\lambda_j$, feeding
one logarithmic equality differential into its successor block $U(B)$
(which has restricted rank $p-1\ge2$ for $u<v$, or $p-p/o\ge2$ for
$u=v$ with $o=\operatorname{ord}(c-b)\ge3$ odd). On $\Omega_0$ (no
entry equal to $1$, both central derivatives nonzero), $\delta_B\le1$
everywhere; each block $B\in\mathcal B$ with all $\lambda_j=0$ forces
$z_{U(B)}+z_{V_1(B)}\ge p$ zero coordinates across its two successor
blocks, and assigning one unit to a full-zero target or half a unit to
each positive-zero target fits within total capacity
$\sum_{B\in\mathcal B}z_B+\sum_{B\notin\mathcal B}\max(0,z_B-1,\mathbf 1_{z_B>0})\ge|\mathcal B|$.
In the single-central case (3), criticality on $\Omega_*$ gives
monomial equations with exponent matrix $I+P^a+2^k P^\beta$ on each
layer. Since $\beta$ lies in the subgroup generated by $a$, no root of
unity $\omega$ of odd order dividing $p$ (or general order dividing
$pd$) can satisfy $\omega^a=1$ and $\omega^\beta=-1$ simultaneously;
hence the matrix is invertible over $\mathbf Q$, so every subset of
equations achieves full codimension even though the map may be
inseparable in characteristic two.

**All-coordinate Kummer cuts and symmetric-polynomial factor.**
In `prime.tex`, Proposition 3 removes generic vertical cuts
$z_i=t_i$ on **both** lists ($2N$ coordinates) rather than only $X$.
As in [the vertical-cut audit](vertical-cuts.md), the invariant cut
subsets under the single-cycle shift $R$ are $\emptyset$, either whole
list, or both lists; fixing both generically is empty by dominance of
$f$, while fixing one list hits a finite set in the étale locus where
the Kummer twist contributes $\pm2^n$ and fails the modulus cutoff
$L<2^n$. Crucially, this requires **no purity hypothesis** on $W$
outside the open $O$ of fixed points: `weighted.tex` Lemma 2 proves
purity on $O=V\cap(\Omega\times\Omega)$ from $\delta(X)+\delta(Y)$
upper-triangularity and shows every $R$-fixed point and every
$R$-fixed component meets $O$. Enlarging each Newton polytope to the
weighted simplex yields the factor
$C_e=h_e(1,\theta,\ldots,\theta^{e-1})/\prod_{i=0}^{e-1}\theta^i$.
Direct dynamic programming confirms $2\log_2(C_e)/e<4.115$ for
$1\le e\le34$, matching the analytic series bound in
[projection.py](../compression/projection.py).

## 3. Subfield carry ties and prescribed-residue projections

Both `quartic-projection` and `quartic-short-projection` restrict an
APN support of Pattern I $\{0,Am,t,t+Bm\}$ or Pattern II
$\{0,Am,1+Bm,t\}$ from degree $pm$ to $pM$ where $M=m/d\ge6$ and
$p\nmid d$. Two characteristic-two arithmetic checks are load-bearing:

1. **Carry uniqueness in Pattern II.** Because $p\nmid A$ and $p\nmid d$,
   $0$ and $Am\equiv AdM\pmod{pM}$ remain distinct modulo $pM$ and tie
   modulo $M$. In Pattern II, the only possible tie involving $t$ when
   $t\not\equiv0\bmod M$ is $t\equiv1+Bm\pmod{pM}$. Replacing the two
   copies of $1+Bm$ by $2+Bm$ yields $\{0,Am,2+Bm\}$ modulo $pM$.
   Because $M\ge6$, $2+Bm\equiv2\not\equiv0\pmod M$, so $2+Bm$ cannot
   collide with $0$ or $Am$; the reduced support always has weight
   three with a residue tie modulo $M$.
2. **Exclusion of cubic and Kasami ties modulo $M\ge6$.** By
   [Slaughter's cubic classification](../../../cubic-classification/classification.tex),
   there are no weight-three APN supports in even degree $pM$, and in
   odd degree $pM$ every APN support of weight three is a translate of
   $\{0,2,3\}$ or the Welch support $\{0,1,(pM-1)/2\}$.
   * For $\{0,2,3\}$, the pairwise differences are $\pm1,\pm2,\pm3$,
     none divisible by $M$ once $M\ge4$.
   * For $\{0,1,(pM-1)/2\}$, the pairwise differences $\Delta$ satisfy
     $2\Delta\equiv\pm2,\pm1,\pm3\pmod M$ (using $pM\equiv0\pmod M$),
     none divisible by $M$ once $M\ge4$. (At $M=3$, $2\Delta\equiv-3\equiv0\pmod3$
     and indeed $(3p-1)/2\equiv1\pmod3$ produces a genuine tie; hence
     $M\ge4$ is sharp for cubics.)
   * For the Kasami support $\{0,3,4,5\}$, the pairwise differences
     are $\pm1,\pm2,\pm3,\pm4,\pm5$, so $M\ge6$ is sharp (at $M=5$,
     $0\equiv5\pmod5$).

In the degenerate equal-offset boundary $u=2\ell$ of Pattern II in
`weighted.tex`, Section 2, restricting to degree $M$ collapses the
support to exponent $1+1+2+4=8=2^3$, whose derivative is constant for
every $M\ge4$.

## 4. Sharpness of the index-19 projection thresholds

We also tested whether combining our 98-multiplier cover ($p\le89$)
with optimized $\tau$ and lattice-neighbor intervals under
`quartic-dyadic` Lemma 5 ($\Phi_\tau$) lowers Babb and Gemini's
6,400,000 all-degree cutoff ($49\cdot19^4=6{,}385{,}729$) meaningfully.
It does not: the single slope $(a,k)=(4,7)$ in Pattern II at $p=19$
imposes an exact convex-duality barrier within $1.04\%$ of $49\cdot19^4$.

1. **Direct infimum.** For $S(\tau)=\sum_j A_j\tau^{2j}$ with $A_j>0$,
   $S'(\tau)$ is strictly increasing in $\tau>0$. Bracketing the unique
   sign change at $(4,7)$ between $\tau=0.11038$ and $0.11039$ certifies
   $\inf_{\tau>0}\Phi_\tau(4,7)>48.49$, so direct application of
   $\Phi_\tau$ cannot beat $48.49\cdot19^4=6{,}319{,}265.29$.
2. **Opposite-sign neighbor obstruction.** A negative-slope companion
   vector with ratio $-s$ ($s>0$) requires $\Phi_\tau(1,-s)<7+4s$.
   Dropping the terms with $\nu_0>0$ after substituting $u=\tau 2^s$
   gives a strictly smaller three-slot sum independent of $s$.
   Bracketing its minimizer in $[0.20061,0.20062]$ certifies
   $\Phi_\tau(1,-s)>4s+8.96>4s+7$ for every $s>0$ and $\tau>0$.
3. **Same-sign neighbor obstruction.** A positive-slope companion
   vector with ratio $s>0$ requires $\Phi_\tau(1,s)<|7-4s|$.
   Monotonicity in $s$ and the single term $\nu=(0,0,0,4)$ give
   $\Phi_\tau(1,s)>\max(\inf_\tau\Phi_\tau(1,0^+),4s)>\max(9.82,4s)>|7-4s|$
   for every $s>0$ and $\tau>0$.

Without the fourth-moment input, the same slope obstruction occurs in
[projection.md](../compression/projection.md) at $(4,11)$, where
$4(4.115+4\log_2(3+2^{11/4}))>68.97$ ($68.97\cdot19^4=8{,}988{,}239.37$
against $9{,}000{,}000$). Meaningful progress below $6.32\times10^6$
therefore requires either extending the prescribed-residue grid to
Pattern II at $p=19$ or tightening the fourth-moment cost itself on
conjugate arrays.

## 5. Further checks of the four-residue and double-step connection

The new [supplementary checker](check_weight_four.py) reads the two
pinned CSV blobs from Git, checks their SHA-256 digests, and evaluates
all 562 binary connections directly as sets of sites. At every step
each four-site row is tested for the occurrence of both colors. The
single designated flip makes exactly row zero monochrome. The path
finishes at the cyclic shift of the starting word. This checks the
combinatorial condition in the torus connection, including all 24
paths not given by an interval formula. The totals of the pinned
sieve partition are checked separately. The determinant sieve used
to produce that partition is covered by the original package's
verifier, already rerun in the [input record](../compression/inputs.md).
This supplementary program does not repeat that entire sieve.

There are two distinct local issues in the four-residue proof.
For the torus at zero, the character equations are interpreted on
the reduced identity component. Smith normal form measures the
codimension in characteristic two even if the original monomial
map is inseparable. In the additive charts, invert the active ratio
generators. Their exponent vectors have coefficient $-1$ at their
own tails and zero at other active tails. The localized algebra is
Laurent in these ratios over the algebra of the remaining monomials.
Those monomials have strictly positive weights at the face. Since
the algebra is finitely generated, only finitely many of its distinct
monomials have weight below any fixed bound. Its completed series
ring is a domain by the least-weight term argument. An invertible
Jacobian in the remaining variables therefore gives a unique local
component even at this potentially singular monomial base. When a
coordinate change takes powers or roots of Frobenius, pass through
finite radicial maps on reduced schemes. Such changes preserve
underlying geometric components. They do not justify differentiating
a perfect closure. The double-step proof instead differentiates in
the ordinary function field of its explicitly smooth torus.

Here is the determinant calculation used to join the double-step
families. Use step-$a$ labels, positive moves $(1,m,H)$, and lifts
$(0,p,q)$. The slot in row $j$ at move $d$ has exponent
$2^{p_d+a\lfloor(j+d)/e\rfloor}$. Keep the active site $k$ and set
the other active difference at zero. With
$R_k=k-\{0,1,m,H\}$ and $r=\min R_k$, delete the four rows $R_k$.
Replace column zero in the corresponding $Y$ minor by column $r$.
Every surviving noncentral Jacobian entry makes a strictly increasing
tight move. Consequently its determinant, divided by the product of
nonzero central entries, is the sum of paths from zero to $r$.
If $P_j$ is the product of the three noncentral $X$ slots, the
normalized recurrence is
$$
 (1+P_j)F_j=\sum_{d>0,\ p_d=0,\ j+d\le r}
          (1+X_jP_j/X_{j+d})F_{j+d},\qquad F_r=1,
$$
with the central factor omitted at $j=0$ where $P_0=1$.
The supplementary check evaluates the four original products,
differentiates only exponent-one slots, and computes this determinant
by elimination. It compares that result with the recurrence in 99
samples over $\mathbf F_{8192}$, including $a>e$ and positive lifts.
All samples have a nonzero determinant. They test the formulas,
while the source proof's propagation argument establishes generic
nonvanishing for arbitrary parameters.

In the two-move proof, at the return row $j=e-H$, the current-coordinate
derivation can fail. The wrapped $X_0^{2^{q+a}}$ in $P_j$ supplies
an independent coefficient instead. All character equations at the
source omit $X_0$, and the other active window is disjoint from the
source window. Thus $X_0$ is free on their common torus. No later
transfer row contains it: the only earlier return is by $H$, while
$e-m,e-1>r$. Equating its constant and powered coefficients gives
the same two successor sums as the derivation at other rows. Removing
this wrapped slot on the grounds that its derivative vanishes would
destroy this argument. In the three-move case, the two variables
$X_m,X_H$ remain algebraically independent over the other coordinates
up to $k$. The exceptional overlaps $m=2$, $H=m+1$, $H=2m$ are
exactly the cases where the extra interval condition ensures that
the relevant windows do not wrap. These checks support the source
proof without imposing an isolated-critical-point hypothesis.

## 6. The weighted coefficient and the prescribed multiplier

For the weighted count take $\mathcal P={}^pH^0(\mathbf Q_W[e])$,
not the whole shifted constant complex when the incidence has excess
dimension. Specializing the general system uses only the perverse
cosupport bound for $e$ equations, followed by affine direct image
and the degree-$-1$ specialization injection. The supports include
all monomials in the weighted simplex and hence all coordinate unit
vectors. The generic system is a pure complete intersection, where
the cut functor is concentrated. This addresses possible nonisolated
critical loci in the special system.

For $k$ removed coordinates, normalized simplex mixed volumes give
$$
 \frac{\prod_i d_i}{\prod_{j\notin J}w_j}
       h_{e-k}(d_1,\ldots,d_e).
$$
Summing over removed sets $J$ with multiplicity $\kappa^k$ gives
$$
 \frac{\prod_i d_i}{\prod_jw_j}
 [z^e]\frac{\prod_j(1+\kappa w_jz)}{\prod_i(1-d_iz)}.
$$
The supplementary program verifies this identity with rational
weights and degrees by independent summation over every cut set.
For the derivative, the fourfold monomial cancels in characteristic
two, leaving each row with degree at most
$d_i=\theta^i(\theta^a+\theta^b+\theta^s)$. With both lists weighted
by $\theta^i$, the product and homogeneous factors combine into
$C_eD_U^{2e}$. Squaring this error constant gives exactly
$C_e^2D_U^{4e}$. The program also checks the product formula for
$h_e(1,\theta,\ldots,\theta^{e-1})$ by arithmetic in
$\mathbf Q[\theta]/(\theta^e-2)$ for $1\le e\le16$. No numerical
approximation to $\theta$ enters these identities.

For [the projection theorem](https://git.cypherstack.com/math-research/dobbertin/src/commit/124dadba15a8af67e312d4ac3400ccb0a9c82824/inquiries/babb-gemini/quartic-projection/projection.tex),
write $d=\gcd(l,m)/p^{v_p(\gcd(l,m))}$, $M=m/d$, $L=l/d$.
The exact identity is $\gcd(L,M)=p^{v_p(\gcd(l,m))}$, including
signed $l$ and $r$. Removing $d$ does not remove any factor of $p$.
This preserves the required nonzero coefficients modulo $p$ after
subfield restriction. The supplementary program tests this identity
and the divided congruence on 86,400 signed examples.

For $23\le p\le127$, the multiplier is chosen modulo $p$ before
approximating $t/m$. The inequality $m\ge2000p$ excludes every
rational approximation denominator below 14. Centered representatives
$h=c+pj$ in a block of $d$ consecutive integers satisfy
$0<|h|\le pd/2\le3p^2$ and $p\nmid h$. This is a statement about
choosing an interval containing the multiplied marks. It does not
assume that arbitrary multiplication preserves APN. Divide by
$f=\gcd(h,pm)=\gcd(h,m)$, restrict to degree $pM$ with $M=m/f>5$,
and use the now invertible denominator $h/f$. The two-pair and
adjacent-carry cubic arguments in Section 3 establish distinctness
of these marks after restriction. The supplementary program checks
all 1,643 ratio choices and all 795,924 integer representative
windows, with exact rational span bounds and the final cost bound.

I found no counterexample or additional gcd exception to these four
requested inputs. The four-residue local tests still use the stated
character and exposure results of `quartic-infinity` and
`quartic-nonsidon`. The current argument and the finite checks here
do not constitute a new proof of every earlier theorem cited by
those packages. The weighted specialization also uses the standard
perverse and torus estimates, as identified in [the geometric review](geometry.md)
and [Wan and Zhang, Lemma 2.1.1, Lemma 3.1 and Proposition 5.4.2](https://arxiv.org/pdf/2501.12623v1).

## Checks

From `inquiries/babb-astra` with Python 3.10 or newer and assertions
enabled, run

~~~sh
python3 -B review/check_weight_four_inputs.py
python3 -B review/check_weight_four.py
~~~

The program independently verifies all 302,475 direction-generator
triples in `quartic-double-step`, 48 wrapped characteristic-two
single-central Jacobians, all 4,096 $\mathbf F_4$ double-central
$3\times3$ blocks and 64 array points, 6,208 $\Omega_0$ capacity
profiles, 1,602 single-central exponent matrices over $\mathbf Q$,
890 Pattern-II carry reductions with sharpness at $M=3,5$, the
$C_e$ symmetric-polynomial rate bound through $e=34$, the algebraic
gap bounds of `quartic-four-residue`, and exact rational brackets for
the index-19 projection duality barriers at $(4,7)$ and $(4,11)$.

The supplementary program checks 562 binary paths, the finite-sieve
partition totals, 16 algebraic product identities, 10 simplex
coefficient identities, 99 characteristic-two path determinants,
1,643 multiplier ratios, 795,924 integer windows and 86,400 signed
subfield reductions. It reads pinned CSVs from local Git objects
and never executes collaborator Python code.
