# Cubic ratios left open by the local tests

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Sample selection](sample.py) · [Direct cases](direct.tex) · [Witnesses](witnesses.csv.xz) · [Verifier](verify.py) · [Counts](counts.txt)

Every one of the **16,686 additional classes** specified below has a shift-stable component. All fail the local tests of the *Local intersections* draft through the theorem on one failed comparison, in both orientations. Each has a character forced to be one on every translated intersection used by that test. The finite certificates use the prime product theorem. They give eventual exclusion of APN for these fixed formulas in admissible dimensions with unit denominator. The later [cubic draft](../cubic/) gives a general classification for fixed irrational cubic ratios with odd constant terms.

| First obstruction | Dyadic family | Other families | Total |
|---|---:|---:|---:|
| Zero weight | 11,842 | 0 | 11,842 |
| Zero link coefficient | 1,625 | 0 | 1,625 |
| A failed comparison with $m=eh$ | 581 | 0 | 581 |
| Two failed comparisons with $m<eh$ | 1,848 | 790 | 2,638 |
| Total | 15,896 | 790 | 16,686 |

## The family and the selection rule

Let $\theta^3=2$ and $R=P/Q$ with odd constants. Write $D=P-Q$ and work directly with
$$
 Y=1/(R-1)=Q/D=r+y\theta+x\theta^2.
$$
A dyadic number is an integer divided by a power of two. The four weights are $x,y,r,r+1$. Let $[s]=2^{v_2(s)}$ for $s\ne0$ and $[0]=\infty$. Use the following presentations.

1. For family D take $D=\theta^j$, $1\le j\le18$, and $Q=u+v\theta+s\theta^2$, with $u$ odd and positive and all coefficients of absolute value at most 24. Require $j>13$ or at least one coefficient of absolute value above 13.
2. For family M take $D=2^a(\theta-2^k)$ and $Q=u+v\theta$, with $[v]=2^{2k-1}$ and $2k\le a\le 2k+2$.
3. For family P take $D=2^a\theta^2(2^k\theta-1)$ and $Q=u+v\theta^2$, with $[v]=2^{2k}$ and $2k+1\le a\le2k+3$.

In M and P use $k=1,2$, $u$ odd and positive, $u,|v|\le39$, and $\gcd(N(Q),N(D))=1$. The norm of the coefficient triple $(a,b,c)$ is $a^3+2b^3+4c^3-6abc$. For all three families require $\max(|N(P)|,|N(Q)|)>5417$ and the unordered degree bound $W$ defined below to be at most $10^{11}$. The latter cutoff excludes all P cases with $k=2$. Family M contributes 548 and 93 cases for $k=1$ and 2 respectively. Family P contributes 149.

Remove rational ratios and the standard fixed cubic entries $1+\theta^i$, $1-\theta^i+\theta^{2i}$ for $i>0$, including their inverses. In an integral orientation $a+b\theta+c\theta^2$ the only possible index is $\min(3v_2(a-1),1+3v_2(b),2+3v_2(c))$, since the three valuations are distinct modulo three. Check exact equality at that index. A nonintegral orientation cannot equal either entry. Keep only the four residual types in the table and require a forced character as detailed below. Deduplicate up to inversion using reduced rational power-basis coordinates with positive common denominator.

### Disjointness from the earlier samples

Every retained pair generates the unit ideal since the two relatively prime integers $N(Q),N(D)$ lie in $(P,Q)$. This holds automatically in family D. Any integral representation of $P/Q$ is a common integral multiple of $(P,Q)$, by a Bézout relation in the cubic ring. The largest absolute norm of a coefficient vector with odd constant and coefficients of absolute value at most eight is 5,417 by direct enumeration. Multiplication cannot decrease a nonzero absolute norm. The selected classes are therefore outside the entire earlier cubic box, in either orientation.

For family D the valuation $\nu(\theta)=1$ gives $\nu(Y)=-j$. Inversion takes $Y$ to $-1-Y=-P/\theta^j$ with negative constant coefficient in the numerator. Thus another presentation from family D with positive constant has the same $j,Q$. The first selection rule excludes the earlier sample of 2,879 classes. For families M and P the norm of $D$ has an odd factor greater than one. No integral multiple of $D$ can have the norm of a power of $\theta$. This rules out any overlap with either dyadic sample.

## Local obstructions and a normal form

Write $R-1=A+B\theta+C\theta^2$, $u=[A]$, $b=[B]$, $c=[C]$, $e=\min(b,2c^2)$, $h=\min(2c,2b^2)$ and $m=\min(u,eh)$. Put $k_0=m$ for $m<eh$ and $k_0=1$ otherwise. Use rows in the power basis divided by the first slope character
$$
 Q_0=(r,y,x),\quad Q_1=(2x,r,y),\quad Q_2=(2y,2x,r),\quad P_2=(2y,2x,r+1).
$$
For the link $0\to1$ use $(d,p)=(b,c)$ and for $1\to0$ use $(d,p)=(2c,b)$. If $d<2p^2$, set $vT=dQ_j$ for the destination $j$. If $d>2p^2$, take $vT=pQ_2$ and add the extra row $P_2-2pQ_j$. At equality take $vT=pP_2$ and add $Q_2-2pQ_j$. Always add $vT-k_0Q_i$ for the source $i$, together with $(m-1)Q_i$ in the short case and $T$ otherwise.

A zero third coordinate in an extra row means a vanishing link coefficient. A zero third coordinate of $vT-k_0Q_i$ means the final comparison failed. The verifier requires a row with zero third coordinate **and both other coordinates dyadic**. For every pair of integer translation labels, the corresponding linear combination is dyadic. Hence this obstruction persists on all the translated components in that test. The verifier checks the same residual type and forced obstruction after inversion.

For both strictly direct links failing in the short case, [the normal form proof](direct.tex) gives a general characterization of the residual cases. Let $\lambda=x/y=b/m$, so $2c=m/\lambda$. The two remaining translated conditions come from multiples of $(\lambda\theta-1)Y$ differing by a dyadic unit. They obstruct the test precisely when the two coefficients of this linear polynomial are both dyadic. Normalizing at the prime above two yields the two families M and P without the finite size and norm cutoffs, with $k\ge1$ in M and $k\ge0$ in P. The proof is independent of the finite search.

[The independent reconstruction](direct.py) recovers these normal forms in both orientations for 2,373 of the 2,638 double failures. For the other 265, at least one link is indirect or tied.

| $\lambda$ | $1/4$ | $1/2$ | $1$ | $2$ |
|---|---:|---:|---:|---:|
| Strictly direct cases | 111 | 964 | 1,065 | 233 |

## Stability certificates

We use the image-torus prime product argument from *Periods of secant components* and the dimension-nine construction from *Higher fractional shifts*. For $T=a+b\theta+c\theta^2$, use multiplication rows $(a,b,c),(2c,a,b),(2b,2c,a)$. Stack those of $P$ and $Q$ to form $U$. The gcd of the twenty three-row determinants is one, checked for each class. The unordered degree is at most
$$
 W=\tfrac12\sum_{|S|=3}|\det U_S\det U_{S^c}|.
$$
Without a stable component, every odd prime supplying a regular collision in some prime-power dimension must divide a single positive integer smaller than this bound. Thus a nonempty product of distinct such primes reaching $W$ proves stability.

### Dimension nine

Represent the first three entries of a shift-fixed list in dimension nine as powers of $X$ in the eight-element field with modulus $X^3+X+1$. The shift on exponent triples modulo seven sends $(z_0,z_1,z_2)$ to $(z_1,z_2,2z_0)$. Its algebra is the field $\mathbb F_7[T]/(T^3-2)$, since two is not a cube modulo seven. At least one of the two list operators is invertible. After interchanging if necessary, form their ratio. Enumerate its graph on the 343 triples and look for equal six-coordinate sums of different unordered pairs with unequal slopes in each of the three coordinates within both pairs. The other coordinates follow by squaring. The verifier recomputes this test for all 343 operators. Exactly 288 work and give the prime factor three for 13,862 sampled classes.

### Ordinary samples

Use dimensions $5,7,11,13,17,19,23,25,29,31,37,41,43$ in order, omitting completed classes. Dimension 25 contributes only if the prime five was not used already. Put $M=2^n-1$, $\rho=2^{[3^{-1}]_n}$ and take $e=P(\rho)/Q(\rho)$ in $[1,M]$ modulo $M$, swapping the lists when necessary for a unit denominator. The verifier skips nonunit differences, samples with neither denominator usable and a list of small-field standard exponents including all rotations and inverses. This list is only a search optimization. Skipped entries supply no evidence.

Each ordinary certificate records $n,e,x,y$. Field elements are binary coefficient vectors with the low bit constant, using modulus $X^n+f(X)$ with $f$ specified by `TAILS` in [verify.py](verify.py). The verifier tests irreducibility and checks that $x,x+1,y,y+1$ are nonzero and distinct with
$$
 x^e+(x+1)^e=y^e+(y+1)^e .
$$
It also requires $\gcd(e-1,M)=1$, ensuring all four slopes differ. Records can be reused for several ratios in the same dimension. The [96,204 records](witnesses.csv.xz) supply 134,184 ordinary uses. The selection process swapped the lists on 2,026 occasions, skipped 22 samples where neither denominator was a unit and skipped 186 nonunit differences.

Four classes still needed a factor after dimension 41. All four reached their thresholds at 43.

| $P$ | $Q$ | Type | Product through 41 | $W$ |
|---|---|---|---:|---:|
| $(1,16,0)$ | $(1,16,-2)$ | Zero | 144,259,115 | 275,366,724 |
| $(1,0,32)$ | $(1,0,16)$ | Zero | 531,543,639 | 8,590,524,420 |
| $(43,22,11)$ | $(11,22,11)$ | Double | 1,249,621,165 | 2,093,497,956 |
| $(65,0,-24)$ | $(1,0,-24)$ | Zero | 62,577,182,955 | 65,435,402,626 |

## Reproduction

Run from this directory using Python 3.10 or later with assertions enabled. Verification uses only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 -B direct.py
python3 -B verify.py | cmp - counts.txt
```

The following optional commands regenerate the compressed witness table on an x86 processor with carryless multiplication. Set the source path to the companion repository's `intervals/hunt.cpp` if needed. Regeneration replaces the local CSV archive only after verification.

```sh
g++ -std=c++20 -O3 -march=native ../intervals/hunt.cpp -o /tmp/residual-finder
python3 -B verify.py --finder /tmp/residual-finder --workers 3
```
