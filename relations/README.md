# Removing the last free shift in the high-divisibility problem

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Short relation](bound/) · [From nonzero to unit](unit.md) · [Checks](check.py)

## Result and scope

Let $n$ run through unbounded odd primes, $M=2^n-1$, and let $w$ be binary weight on the representatives $0,\ldots,M-1$. Write $w_\pm$ for minimum length as a sum of signed powers of two modulo $M$. Let $d$ be a unit. Set

$$
L(d)=\max_{x\bmod M}\{w(dx)-w(x)\}.
$$

Write $\lambda(d)=\min_{x\ne0}(w(x)+w(-dx))$ for the Walsh weight minimum, so $L(d)=n-\lambda(d)$. Negating and swapping the two words gives $L(d)=L(d^{-1})$. Call $d$ highly divisible when $\lambda(d)\ge(n+1)/2$. APN means that $(x+1)^d+x^d=b$ has at most two solutions in $\mathbb F_{2^n}$ for each $b$, which suffices for every nonzero direction by scaling.

**Theorem.** Fix a constant $C$ and a function $e(n)=o(n)$. Suppose

$$
 L(d)\le n/2+e(n),\qquad
 \exists h\in (\mathbb Z/M)^*:\quad w_\pm(h),w_\pm(dh)\le C.
$$

Apart from ratios of Gold powers, all such $d$, up to cyclic rotation, belong to a **finite list of fixed fractional Frobenius formulas** independent of $n$. Each formula is a scalar $c\in\mathbb Q(2^{1/\ell})$ evaluated by sending $2^{1/\ell}$ to $2^{[\ell^{-1}]_n}$, with $\ell$ fixed and $[\ell^{-1}]_n$ the inverse modulo $n$. A Gold ratio means $(1+2^i)/(1+2^j)$ up to a rotation (multiplication by a power of two), allowing $i$ or $j$ zero. The theorem requires no APN assumption.

In particular, a genuinely free shift cannot persist in a reduced non-Gold quotient. This gives $O(1)$ exceptional classes up to rotation after removing **all** Gold ratios. For APN powers the Gold-ratio classification in the [upstream project](https://github.com/FreemanSlaughter/Dobbertin) reduces those ratios to Gold and Kasami.

**Dependencies.** The proof below starts with a bounded **unit** relation. It gives a direct proof from that hypothesis, using the arithmetic result of Perucca stated below. The construction uses the stabilized ring and digit packets of the [orthogonal inquiries](https://github.com/sneurlax/Dobbertin/tree/a74cf04b91f4265846cd7670ce8f6411553bb377/inquiries/babb-orthogonal/work-in-progress/drafts). The finite sparse-input argument, primitive-angle test, dyadic forcing and equal-width calculation are given explicitly. The [companion Theorem 10](https://github.com/sneurlax/Dobbertin/blob/3390aef3adbfd50e6a8f813028391e6bacbcc0ed/inquiries/babb-orthogonal/terwilliger-sdp/bounded.tex) gives a bounded relation with a nonzero multiplier in a narrower range. A nonzero multiplier is automatically sufficient if $M$ is prime. For APN powers, the [unit appendix](unit.md) supplies a detailed proof from the nonzero relation, following the proposed PR 5 upgrade. The finite list here is ineffective. Neither a new unrestricted dimension nor a classification of the scalar formulas follows.

**Consequences for almost bent powers.** Using the [explicit relation bound](bound/) and the upstream cycle-mean criterion, we may take $\delta=1/2048$ so that for all sufficiently large prime $n$ every APN power with $\lambda(d)\ge n/2-\delta\sqrt n$ is almost bent. With the upstream Gold-ratio classification and fixed-formula tests, the number of nonstandard highly divisible APN classes up to rotation and inversion is also **eventually constant over the primes**. In particular, if such exceptions occur in infinitely many prime dimensions, a single fixed fractional Frobenius ratio gives a counterexample in every sufficiently large prime dimension. Section 9 gives the proofs and dependencies.

**Reading guide.** Sections 1–4 reduce a bounded relation to Laurent polynomials with binomial multiples. Sections 5–7 remove the last free variable, first for unequal widths using one complex root and then for equal widths using complementary blocks of digits. Section 8 converts the result into a finite list. Readers interested in the divisibility gap can start at Section 9, which invokes the [unit appendix](unit.md) only when a relation with a unit multiplier is unavailable.

## 1. Stabilization

Take any sequence as in the theorem. Write $p=dh$. Pass to a subsequence with fixed signs and numbers of terms in $h,p$. Stabilize the integer relations between their shift positions and the position $1$ by diagonal extraction. Thus each fixed relation is eventually always true or eventually always false. The generated group $\Gamma$ modulo eventually true relations is free abelian, since the growing prime moduli rule out torsion. Write

$$
 \Gamma=\mathbb Z^s\times\mathbb Z,\quad e=(0,\ell),\quad
 \theta=2^{1/\ell},\quad K=\mathbb Q(\theta),\quad
 S=K[X_1^{\pm1},\ldots,X_s^{\pm1}],\quad
 E_{(z,r)}=X^z\theta^r.
$$

Here $e$ represents the position $1$. The finite relations have a finite generating set, so the position maps $\pi_n:\Gamma\to\mathbb Z/n$ exist for all late terms and are eventually injective on any fixed finite set. Write $R$ for the subring with coefficients in $\mathbb Z[1/2,\theta]$. Evaluate $E_\gamma$ as $2^{\pi_n(\gamma)}$ modulo $M$. This evaluation is also defined eventually for any fixed elements of $S$, as each fixed nonzero integer is a unit for large prime $n$ (the order of two modulo any prime dividing $M$ is $n$).

The rational basis is $E_{(z,r)}$ for $0\le r<\ell$, by Eisenstein. Its distinct positions have cyclic separations tending to infinity, since a bounded difference would give an eventual relation by an integral multiple of $e$. Every fixed nonzero polynomial therefore evaluates to a nonzero residue eventually. Indeed clear denominators, cut the circle in a growing gap and compare the highest nonzero term with the sum of all lower terms. The integer is nonzero and smaller than $M$ in magnitude.

Cancel $p/h=P/Q$ over $S$ with $P,Q$ coprime and simultaneously clear denominators. Both $P,Q$ still evaluate to units since they divide $p,h$ respectively over $S$. For any fixed $A,B\in S$ with $PA=QB$, their evaluations satisfy $dA=B$ eventually. Multiplication of the quotient by any $E_\gamma$ just rotates the exponent. We will use this freedom throughout.

## 2. A positive multiple and a periodic test

An additive character $C:R\to\mathbb R/\mathbb Z$ is encoded by its values $C_\gamma=C(E_\gamma)$ with $C_{\gamma+e}=2C_\gamma$. Write $(VC)_\gamma=C(VE_\gamma)$, and use fractional parts in $[0,1)$. Averages below are over a period of the character under translations.

For any periodic $C$ we have

$$
 \operatorname{avg}\big(\{(PC)_\gamma\}-\{(QC)_\gamma\}^+\big)\le1/2,
 \qquad \{0\}^+=1
$$

with the usual fractional part elsewhere. To check this, replace the two terms by continuous lower and upper approximations on the circle. The weight identity $w(u)/n=\operatorname{avg}_{i\bmod n}\{2^i u/M\}$ bounds the corresponding finite average for $Pu,Qu$ by $1/2+o(1)$.

Here are details of the transfer. Tile the position circle, up to a vanishing fraction, by disjoint images of translates of any fixed large coordinate box of side divisible by the periods. Indeed the lattice $\ker\pi_n$ has covolume $n$ and shortest length tending to infinity. Its Voronoi cell contains a ball of radius $r_n\to\infty$. Axis-aligned tiles of fixed diameter $b$ lying strictly inside the cell cover its dilation by $1-2b/r_n$ about zero, by convexity. Their integer points are distinct modulo the lattice and their count equals the tiled volume. In each such box prescribe the leading binary digits of $2^{\pi_n(\gamma)}u/M$ to match those of the local periodic array, restarting at the box origin. These are distinct positions of one binary word. Matching $J$ consecutive digits along $e$ gives error at most $2^{-J}$ on the circle, also for the all-ones word represented by zero. For the finitely many shifts of $P,Q$, expanded in signed monomials, only a bounded boundary strip is lost at fixed $J$. First take $J$ large, then the box large, then $n$ large. Finally let the continuous approximations converge pointwise to the stated functions.

There are nonzero $A,B$ with nonnegative rational basis coefficients and $PA=QB$. To see this, take $-P E_{(z,r)}$ and $Q E_{(z,r)}$ for $z$ in a large cube and $0\le r<\ell$. If zero lies in their convex hull, rational coefficients suffice by rational linear feasibility, giving the claim. Neither side can vanish separately since monomials are positive at $X_i=1$. Otherwise choose an integer linear functional strictly positive on this list by strict separation. Let its basis values be $b_{z,r}$, extended periodically in $z$ with a fixed-width extra margin accommodating all shifts. For large $T$ use the periodic character

$$
 C_{(z,r+\ell j)}=2^{[j]_T}b_{z,r}/(2^T-1)\pmod1 .
$$

We may have cleared dyadic denominators in $P,Q$ beforehand. For every site in the cube the numerator for $PC$ at $j=0$ is negative and that for $QC$ positive. Averaging over $j$ gives limits one and zero respectively by the weight identity for fixed signed numerators. The boundary proportion can be made arbitrarily small, contradicting the periodic test. This also proves that $P/Q$ is positive wherever defined on the positive real torus.

## 3. A direct packet inequality

Assume $Q$ is not a Laurent unit. The following finite packet statement holds for **every** fixed pair $PA=QB$ with $A\ge0$ in the rational basis. First expand $A,B$ with integer coefficients in positions distinct modulo $\mathbb Ze$, separately for each polynomial, using any representatives. We may multiply both by a common integer as needed. Write $B=\sum b_\xi E_\xi$, and $W(A)$ for the sum of ordinary binary weights of the nonnegative coefficients of $A$. This is unchanged by absorbing powers of two into positions.

Let $T:S/QS\to\mathbb R/\mathbb Z$ be any additive character such that all the fractional parts at $E_{-\xi}$ in question lie strictly inside the indicated digit intervals. For $L\ge1$ put

$$
 N_\xi=\lfloor 2^L\{T(E_{-\xi})\}\rfloor.
$$

Whenever all $N_\xi+b_\xi$ are also in $[0,2^L)$,

$$
 \sum_\xi \big(w(N_\xi+b_\xi)-w(N_\xi)\big)\le W(A).\tag{1}
$$

Here and below $w$ on ordinary nonnegative integers is popcount.

**Proof.** Pass to a further subsequence so that for each $a\in R$, the number of cyclic bit changes of $d a$ is bounded or tends to infinity. The bounded cases form an additive subgroup $J$ since bounded changes and bounded signed weight are equivalent. Indeed a run is a difference of two powers, and adding or subtracting one power changes the number of transitions by a bounded amount by propagation along a constant run. In the all-ones ambiguity take the zero representative.

Crucially, $J\subseteq QS$. For any fixed bounded case append the shifts of the bounded signed expansion of $d a$ to the stabilized group, extracting again. The enlarged rational ring is a free $S$-module on monomials representing cosets of the old group, because the only additive relations among monomials are generated by $E_{\gamma+e}=2E_\gamma$. This follows by the same rational basis argument applied to the enlarged free group. With $b$ representing $da$, the equality $Qb=Pa$ holds in that ring by eventual nonvanishing. Projecting to the trivial coset gives $Q\mid Pa$ in $S$, hence $Q\mid a$.

Take $U$ with independent binary digits of probability $\epsilon_n\to0$ so slowly that $\epsilon_n$ times the number of changes tends to infinity for each unbounded case, by diagonal choice. The random characters $a\mapsto U d a/M\pmod1$ on $R$ converge in law to Haar probability on the annihilator of $J$. Indeed the Fourier coefficient at $a$ is the product over $i$ of $1-\epsilon_n+\epsilon_n\exp(2\pi\mathrm i\,2^i d a/M)$. Each change gives a factor of modulus at most $1-c\epsilon_n$ for an absolute $c>0$ since the leading two digits then differ. For a bounded signed expansion the sum of distances of the exponentials from one is bounded by the geometric series for one power and the triangle inequality. These coefficients thus tend to zero off $J$ and to one on $J$. This proves convergence by density of trigonometric polynomials. Characters on an additive subgroup extend to the whole group, since the circle is divisible. In particular Haar has full support on the annihilator, and its zeroth coordinate is uniform since $J$ contains no nonzero integer.

At a site $i$ the $L$ binary digits of $dU$ with leading positions $i-\pi_n(\xi)-(L-1),\ldots,i-\pi_n(\xi)$ form the ordinary integers $N_\xi$ with probability bounded below by a positive constant, simultaneously for all $\xi$. This follows by rotation invariance and the open intervals about $T$ restricted to $R$, since $J\subseteq QS$. The leading position $j$ means the first bit of $2^j dU/M$, so increasing $j$ goes toward less significant digits. The packets at each site are disjoint for large $n$ by separation. Adding $2^{-i-1}B$ increments their integers by $b_\xi$ modulo $M$ without spill, because leading position $i-\pi_n(\xi)$ has place value $2^{-i-1+\pi_n(\xi)}$ modulo $M$.

If (1) failed, choose greedily a disjoint subcollection of successful sites. Each conflicts with boundedly many others, so the expected number chosen is $\gg n$. Leave one originally zero bit untouched, losing at most one site, to prevent a final all-ones word. Add the corresponding $2^{-i-1}A$ to $U$. Input weight increases by at most $W(A)$ per site by binary subadditivity. Output weight increases by the packet gain at every site. Yet $\mathbb E w(U)=o(n)$ and $\mathbb E w(dU)=n/2+o(n)$ by the uniform limiting zeroth coordinate and rotation invariance. This contradicts the hypothesis on $L(d)$ and proves (1).

Two consequences of (1) will be useful.

* **Isolated negative coefficient.** If the image of $E_{-\xi}$ in $S/QS$ is not rationally proportional to any other inverse support monomial of $B$, then $b_\xi\ge0$. In fact this holds also if all proportionalities to it are positive. Express its class and all proportional classes as positive integer multiples $m_j v$ of a common nonzero rational vector. In this group choose $T(v)$ just above $2^{-b}$, with $2^b>\max m_j$, so the packet values are $m_j2^{L-b}$. Each negative coefficient gains $L-O(1)$ bits by borrowing, and positive coefficients lose none. For each other packet the circle value is individually uniform independent of $T(v)$ under Haar on the dual of $S/QS$, by rational independence and character extension. Choose $t$ fixed with $2^t>\sum |b_\xi|$. With positive conditional probability all outside packets accept their increments within their low $t$ bits, by the union bound. Their losses are bounded, contradicting (1) for large $L$.
* **Common positive functional.** If a rational-linear functional $F:S/QS\to\mathbb R$ is strictly positive on all inverse support monomials of $B$, all $b_\xi$ are nonnegative by the preceding argument. Taking $T=\eta F\bmod1$ for sufficiently small positive $\eta$ gives $N_\xi=0$ for all $\xi$. Therefore $W(B)\le W(A)$. Linear independence of the support is unnecessary.

The same assertions apply after any common positive integer scaling of $A,B$, keeping the same positions when desired.

## 4. The minimal binomial multiple

We include the argument for this step to specify precisely which packet hypotheses are used. Every nonunit $Q$ divides $1+E_v$ for some $v$ with nonzero transverse component.

First suppose no two monomials are negative rational multiples modulo $QS$. Fix the positive pair $A,B$ of Section 2. For every $U\in S$, the isolated-negative-coefficient argument applied after clearing denominators gives

$$
 AU\ge0\quad\Longrightarrow\quad BU\ge0 .
$$

It follows that $B$ is a nonnegative rational combination of monomial multiples of $A$. Indeed take the finite set of variables of $U$ used in the constant coefficient $[BU]_0$. Impose the finitely many inequalities $[AU]_\xi\ge0$ whose entire row support lies in that set. Any solution extends to a finitely supported solution of all the inequalities by taking sufficiently large positive values at the outside variables in rows meeting that set and zero elsewhere. Thus by the finite rational Farkas lemma the constant coefficient functional for $B$ lies in the cone of these rows. Use $[V]_\xi=[E_{-\xi}V]_0$ for basis representatives and nondegeneracy of the constant coefficient pairing. The conclusion contradicts $B/A=P/Q\notin S$.

Hence $Q$ divides $E_v+c$ with positive rational $c$. The transverse component of $v$ is nonzero. After a unimodular change of transverse basis, this binomial has form $\theta^jY^m+c$, $m>0$. Consequently $Q$ is squarefree and univariate up to a monomial, since irreducible univariate factors remain irreducible under adjoining independent Laurent variables.

Suppose $c$ is not a power of two. For a root $\alpha$ of $Q$ in $Y$, $\alpha$ and $\theta$ are multiplicatively independent by taking absolute values in $\alpha^m=-c\theta^{-j}$. Specialize the other variables at powers of two avoiding the zeros of $P(\alpha,\cdot)$, possible by coprimality. By [Perucca, Proposition 4.2](https://arxiv.org/abs/0712.2812) applied to the point $(\alpha,\theta)$ of the two-dimensional torus, there are degree-one primes of a number field containing the data at which both reductions have odd order. Here the powers of the point are Zariski dense by multiplicative independence, the positive-density set permits discarding higher residue degrees, and finitely many bad primes may be omitted. This supplies a homomorphism $f:R\to\mathbb F_p$ for odd $p$ with $f(Q)=0$, $f(P)\ne0$ and all $f(E_\gamma)$ of odd order.

Use the periodic character $C(V)=\pm f(V)/p\bmod1$. Then $QC=0$ and all coordinates of $PC$ are nonzero. Its translation orbit has odd size, so the average fractional part, equal to the average leading digit by doubling, cannot be $1/2$. Choose the sign giving the larger average. To use the periodic test, take $L\in R$ with $QL$ a nonzero sum of positive monomials, possible by Section 2 since $Q\mid A$, clearing denominators. Add $LJ_T$ to $C$, where $(J_T)_{(z,r+\ell j)}=2^{[j]_T}/(2^T-1)$ for $0\le r<\ell$. The input $QLJ_T$ has no zero coordinates for large $T$ and average fractional part tending to zero by subadditivity. The output perturbation $PLJ_T$ tends to zero in probability on the circle under uniform translates, since each of its finitely many signed terms does. The output average thus tends to that of $PC$, giving a contradiction. Absorb $c$ into the monomial.

Choose the smallest positive $m$ such that $Y^m$ is a scalar modulo $Q$. The scalar is $-\theta^{-j}$ for an integer $j$. Indeed one of its positive integer powers is minus an integral power of $\theta$, so the scalar is negative and its magnitude is a rational power of two. If $2^{a/b}\in K$ with $\gcd(a,b)=1$, then $b\mid\ell$ by the degree of $2^{1/b}$, proving the assertion. Thus the minimal normalized binomial for $Q$ is

$$
 A=1+\theta^jY^m=1+E_v.
$$

All statements apply to $P$ by inversion.

## 5. A primitive-angle test

We may remove transverse monomials separately from $P,Q$ since this only rotates $d$. They are positive on the positive torus after a common choice of sign, by Section 2 and the absence of positive roots from Section 4. If both are scalars we are done. Otherwise suppose first that $Q$ is nonconstant in $Y$, and $P$ either has smaller degree in that same direction or is constant or has a direction independent of $Y$. In the independent case write $P=P_1(X^a)$ and $Y=X^b$ with $a,b$ independent. No unimodularity of the pair is needed.

Form the polynomial

$$
 B=P A/Q.
$$

Its transverse terms can be indexed by $Y^i$ with $0\le i<m$ and, in the independent case, by a power of $X^a$ as well. No two different inverse basis monomials in this support are rationally proportional modulo $QS$. Distinct powers of $X^a$ occupy separate cosets modulo $\mathbb Z b$, different $Y$ powers contradict minimality of $m$, and distinct basis powers of $\theta$ have irrational ratio. After clearing coefficients, Section 3 therefore gives $B\ge0$.

Let

$$
 \alpha=\theta^{-j/m}\exp(\pi\mathrm i/m).
$$

Specialize $Y=\alpha$ and choose $X^a=1$ in the independent case. Such a choice exists over the complex torus by independence, or by solving independent linear equations for logarithms. All terms of $B$ are now positive multiples of points on an arc from angle $0$ through $(m-1)\pi/m$, contained in an open semicircle. Their sum is nonzero. As $BQ=PA$, it follows that **$Q(\alpha)=0$**. Real part after an appropriate phase rotation of this evaluation is strictly positive on all inverse basis monomials of $B$, whose angles lie in the reflected semicircle. This is the common positive functional needed in Section 3.

For every positive integer $H$ clearing the rational basis coefficients of $B$, we obtain

$$
 W(HB)\le 2w(H).\tag{2}
$$

All those coefficients are dyadic. To check this, multiply $B$ and $A$ first by a fixed power of two to leave an odd common denominator $D$. For $D>1$ let $L$ grow through multiples of the order of two modulo $D$ and take $H=2^L+D-1$. Then $D\mid H$ and $w(H)$ is bounded. If a coefficient $b$ still has odd denominator greater than one, $Hb$ differs from $\lfloor 2^L b\rfloor$ by a bounded integer. The eventually periodic expansion of $b$ contains both digits in its period, so its long prefixes have unbounded weight and bounded terminal runs. A bounded change affects boundedly many low digits. This contradicts (2).

Clearing dyadic denominators and taking $H=1$ after that scaling gives $W(B)\le2$. Therefore $B$ is a monomial or a sum of two monomials with unit coefficients. A monomial can be split into two equal monomials by halving. Since $A$ is a binomial of the same kind, $B/A$ gives a Gold ratio up to rotation. This covers unequal degrees (interchange $P,Q$ if needed), independent directions, and a single nonconstant polynomial.

## 6. Equal widths

Now $P,Q$ have the same positive degree in the same primitive direction $Y$, with constant terms nonzero. Write their minimal binomials as $A_P=1+\theta^kY^h$ and $A_Q=1+\theta^jY^m$. Assume $h\ge m$ by inversion.

All **interior** coefficients of $B_Q=P A_Q/Q$ are nonnegative in the rational basis by the isolated negative coefficient test. The only possible proportionalities occur between positions $0,m$, by minimality. Both endpoint coefficients are strictly positive in the real embedding by the signs of $P,Q$. The corresponding statements hold for $B_P=Q A_P/P$ of degree $h$.

Put $\alpha=\theta^{-k/h}\exp(\pi\mathrm i/h)$. If $P(\alpha)\ne0$, then $B_P(\alpha)=0$. All interior terms have strictly positive imaginary part when nonzero, so $B_P$ has just two endpoints and is proportional to $A_P$, contradicting nonconstancy of the reduced quotient. Hence $P(\alpha)=0$, and $Q(\alpha)\ne0$ by coprimality. Now $B_Q(\alpha)=0$. This is impossible when $m<h$ since its leading term then has strictly positive imaginary part and all other terms have nonnegative imaginary part. When $m=h$, all interior terms must vanish, giving $B_Q$ proportional to $A_P$. The two binomials are distinct, hence coprime. We have reduced the quotient to

$$
 d=c\frac{1+\theta^J X}{1+X},\qquad X=E_v,\qquad
 c\in K,\ c>0,\ J>0,
$$

where $X$ has nonzero transverse component. If $J$ was negative, replace $X$ by $X^{-1}$ and absorb a scalar power of $\theta$ into $c$. Here and below an equality involving $d$ denotes the eventual evaluated expression up to rotation.

## 7. Complementary packets and the final scalar

Choose any positive integer $H$ clearing the basis coefficients of $a=Hc$ and $b=Hc\theta^J$. Use $A=H(1+X)$, $B=a+bX$. Write $a_r,b_r$ for the integer basis coefficients. For the two packets belonging to $r$ at the shifts $(0,r)$ and $v+(0,r)$, the inverse monomials in the quotient by $1+X$ are $\theta^{-r}$ and $-\theta^{-r}$. The values for different $r$ can be prescribed independently because the $\theta^{-r}$ are rationally linearly independent in that quotient. Use zero-coefficient packets as well if necessary.

Put $D=2^L-1$. The starting integers in a pair can be chosen as $N,D-N$ for any $N$ in range, and the gain on incrementing by $a_r,b_r$ is exactly

$$
 w(N+a_r)-w(N-b_r).
$$

Writing $N=T+b_r$ gives $w(T+a_r+b_r)-w(T)$. Take $T=2^{L-1}$ in each pair. All increments stay in range for sufficiently large $L$. A negative sum $a_r+b_r$ gives unbounded gain by borrowing, and a nonnegative sum gives exactly its weight. Consequently

$$
 C=c(1+\theta^J)\ge0,\qquad W(HC)\le2w(H).
$$

The same bounded-weight multipliers as in Section 5 imply that $C$ is dyadic in every coordinate. There is a subtlety here. The integer $H$ above initially clears $a/H$ and $b/H$, which might require additional odd factors even after $C$ becomes dyadic. We address that next.

Let $D_0$ be an odd common denominator after clearing powers of two. Choose $L$ sufficiently large with $2^L\equiv1\pmod{D_0}$, using arbitrary $L$ for $D_0=1$. Set

$$
 H_0=\sum_{i=0}^{D_0-1}2^{iL}.
$$

This is divisible by $D_0$. Use $H=2^t H_0$ with $t$ fixed large enough to clear every dyadic denominator. Since $C$ is dyadic, the $D_0$ copies of $2^tC$ in $HC$ have disjoint digit supports. Hence $D_0W(C)\le2D_0$, so $W(C)\le2$. Applying inversion with variable $X'=\theta^J X$ gives the same conclusion for $C'=c^{-1}(1+\theta^{-J})$. Both are nonnegative in the basis, and

$$
 CC'=\theta^{-J}(1+\theta^J)^2 .
$$

Each factor is a power of $\theta$ times either $1$ or $1+\theta^u$ for some positive integer $u$. Removing the powers by the valuation $v(\theta)=1$ leaves the product $(1+\theta^J)^2$, since each remaining factor has valuation zero. This valuation exists by Eisenstein at two. If both factors are binomials with exponents $u<v'$, the valuation of their product minus one is $u$, whereas on the right it exceeds $J$. Thus both exponents exceed $J$, impossible by the positive real embedding. Equal exponents force both to equal $J$, so $c$ is a power of $\theta$ as desired.

If one factor is $1$, the other must satisfy $\theta^u=2\theta^J+\theta^{2J}$. Independence in the basis first gives $\ell\mid J$, then $2+2^{J/\ell}$ a power of two, whence $J=\ell$ and $u=3\ell$. Up to a monomial, $c=3$ or $1/3$. Inversion and replacing $X$ by $(2X)^{-1}$ interchange these two cases up to rotation. It suffices to exclude

$$
 d=3(1+2X)/(1+X).
$$

Take $A=(1+X)^2$ and $B=3+9X+6X^2$. The three inverse monomials reduce to $1,-1,1$ modulo $1+X$. At $L=7$ take packet values $9,118,9$, feasible by choosing the character value just above $9/128$. Their outputs $12,127,15$ give total weight gain $4$, strictly exceeding $W(A)=3$. This contradicts (1).

## 8. Returning to finite degrees

Every nonconstant transverse quotient is thus a ratio of two sums of two monomials up to rotation. The denominator of that expression is a unit at the late finite evaluations because every $1+2^i$ is a unit modulo $2^n-1$ for odd $n$. The result is a Gold ratio. A scalar times a monomial evaluates up to rotation in one fixed fractional Frobenius formula since $\pi_n(0,1)=[\ell^{-1}]_n$.

To obtain a finite list, enumerate all pairs $(\ell,c)$ with $c\in\mathbb Q(2^{1/\ell})$. If no finite list suffices, choose non-Gold-ratio examples escaping the first $j$ formulas up to rotation for $j\to\infty$. Each fixed example has an integer formula, so the degrees tend to infinity. Stabilization gives one scalar formula on a subsequence, a contradiction.

**A concrete one-shift consequence.** Let $F(Y)\in\mathbb Q(Y)$ be fixed, nonzero, excluding any $cY^a$ with $c\in\mathbb Q^*$ and any ratio of two sums of two terms of the form $2^jY^a$ with integer exponents. A repeated term is allowed. Then there exist $B<\infty$ and $\epsilon>0$, depending on $F$, such that for all large prime $n$, if $d=F(2^t)$ is defined with unit numerator and denominator and

$$
 jt\not\equiv b\pmod n\qquad(1\le j\le B,\ |b|\le B),
$$

then $\lambda(d)<(1/2-\epsilon)n$. Indeed otherwise choose a sequence with $B\to\infty$, $\epsilon\to0$. Stabilize using the two shifts $1,t$. They freely generate the group because no fixed relation is possible, so $\ell=1$. Clearing the fixed integer coefficients gives a bounded unit relation. Sections 2 through 7 force the original rational function to be a displayed exceptional type, a contradiction. For example $3(1+2Y)/(1+Y)$ falls under this consequence by the final packet calculation. If a relation $jt\equiv b$ does occur, $2^t$ is a fixed fractional power of two from a finite list. In particular the qualitative reduction rules out a sublinear deficit at generic shifts without relying on the companion's bounded-relation theorem.

## 9. Divisibility gaps and eventual constancy

For every fixed $C$, the theorem and the [unit appendix](unit.md) place the APN powers of odd prime degree satisfying $L(d)\le n/2+o(n)$ and admitting any nonzero relation bounded by $C$ in a finite list of fixed formulas outside the Gold ratios. Indeed, for a fixed error function, if the upgraded relation weights were unbounded in this collection, a subsequence would contradict the proposition of the appendix.

**Linear gap for bounded relations.** Fix $C$. For sufficiently large primes $n$, suppose $d$ is a unit with a relation of signed weights at most $C$, with multiplier either a unit or, in the APN case, merely nonzero. Then for some $\epsilon(C)>0$ independent of $n,d$, either

$$
 \lambda(d)\ge (n+1)/2\qquad\text{or}\qquad
 \lambda(d)\le (1/2-\epsilon(C))n.
$$

Indeed, if no such gap exists, there is a sequence with $\lambda(d)<(n+1)/2$ and $\lambda(d)/n\to1/2$. By extraction we may use a bounded unit relation throughout or apply the appendix throughout. Gold ratios are highly divisible by the quadratic Walsh argument in *High Walsh divisibility in odd degree* in the [upstream project](https://github.com/FreemanSlaughter/Dobbertin). Thus a subsequence comes from a single fixed formula up to rotation. Its cycle-mean criterion in that paper gives

$$
 \mu n\le 2\lambda(d)-n\le\mu n+O(1)
$$

for a fixed $\mu$. The evaluations are units for large prime degrees by the resultant argument. The limit forces $\mu=0$, contradicting the lower bound since $2\lambda(d)-n$ is odd and negative on the subsequence.

**Square-root gap for APN powers.** The [short-relation appendix](bound/) gives the bounded nonzero relation proposed in PR 1, Theorem 10. It gives $\delta=1/2048$ and $C=2^{2048}$ for every unit with $L(d)\le n/2+\delta\sqrt n$. Odd-degree APN powers are units. Indeed if $\gcd(d,M)>1$, then $\gcd(d,M)\ge5$ because $M$ is odd and $3\nmid M$. For each of at least four distinct nonidentity roots $\zeta$ of $x^d=1$, the input $x=1/(1+\zeta)$ solves $(x+1)^d+x^d=0$, contradicting APN.

The linear gap now implies that in every sufficiently large prime degree, each APN power satisfies either

$$
 \lambda(d)=(n+1)/2\qquad\text{or}\qquad
 \lambda(d)< n/2-\delta\sqrt n.
$$

In the first case the power is almost bent. In fact when $\lambda(d)\ge(n+1)/2$, all sums $W(u)=\sum_x(-1)^{\operatorname{Tr}(x^d+ux)}$ are divisible by $2^{(n+1)/2}$ by the Walsh weight formula. The APN second and fourth moments give $\sum_u W(u)^2(W(u)^2-2^{n+1})=0$, as recalled in the same upstream paper. Each term is nonnegative, so every nonzero sum has magnitude $2^{(n+1)/2}$, and some sum is nonzero by the second moment. This gives equality for $\lambda(d)$. The square-root gap uses no classification of Gold ratios.

**Eventual constancy.** Assume also the Gold-ratio classification of *Scaling Gold ratios by spectral duality*. Every nonstandard highly divisible APN power in prime degree is therefore a specialization of one of finitely many fixed formulas, up to rotation.

The remainder of this corollary uses three results from the [upstream project](https://github.com/FreemanSlaughter/Dobbertin) for fixed formulas. These are the eventual APN dichotomy and standardness test in the templates paper and the cycle-mean divisibility criterion in the divisibility paper. Each scalar quotient may be written with integer numerator and denominator polynomials having odd constant terms, up to rotation. In fact multiply through by common denominators, then in each nonzero element independently remove its lowest power of $\theta$ above two. In the basis each term then has nonnegative valuation, the unique lowest term becoming an odd constant after using $\theta^\ell=2$. Each specialization is a unit for large prime degrees by the resultant argument. The scalar $1$ gives a linear power and can be omitted.

Each remaining formula eventually always or eventually never gives a nonstandard highly divisible APN power along the primes. Two fixed formulas, viewed in the field for the least common multiple of their orders, are likewise eventually equivalent or eventually inequivalent. Indeed if equivalent infinitely often, fix the choice of inversion on a subsequence and stabilize the extra rotation index along with the common fractional shift. The evaluated equality becomes an identity in the enlarged rational ring by Section 1. The coset decomposition in Section 3 forces the extra rotation to lie in the original group, as both fixed scalars are nonzero. Their quotient after the chosen inversion is a power of the common $\theta$, giving equivalence for all large primes. The finite list therefore gives a constant number of classes for all sufficiently large primes. This conclusion allows a positive constant and does not establish the unrestricted conjecture.

## Reproduction

Run `python3 check.py` and `python3 bound/checks.py` in this directory. The checks cover the exceptional complementary packets, all tested stripped scalar factorizations and the sparse clearing multiplier identity. These arithmetic checks supplement the proof and do not replace it.
