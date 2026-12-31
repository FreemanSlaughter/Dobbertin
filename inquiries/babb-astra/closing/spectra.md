# Direct spectra for two-term exponents

The [table](spectra.csv) evaluates $d=a+2^e$ at **every** position
$0\le e<n$ for $3\le n\le19$ and every odd $-15\le a\le15$.
This covers Mythos's fractional shifts in those dimensions whenever
the denominator is coprime to $n$. To read a row for $j/\ell$ use
$e=j\ell^{-1}\bmod n$. The exponent column uses the positive residue
in $[1,2^n-1]$, with $0^d=0$ even when the residue equals $2^n-1$.

There are **2,992 parameter rows**, giving 2,167 distinct $(n,d)$.
Exactly 544 rows, accounting for 298 distinct $(n,d)$, are APN and
every one matches a standard family. The range concerns this grid only.

## What is counted

For $q=2^n$ let $r_b$ count unordered pairs $\{x,x+1\}$ with
$x^d+(x+1)^d=b$. The sparse histogram lists each multiplicity and
the number of values $b$ having it. The remaining columns give
$W=\#\{b:r_b\text{ odd}\}$, $S_2=\sum_b r_b(r_b-1)$, the largest
multiplicity, $r_1$, a regular collision count below, and a family
witness from [the direct standard test](../../../templates/standard.py).
A blank family means no standard match. Labels need not be unique in
small dimensions. The APN decision uses the full histogram, since
$S_2=0$ is necessary and sufficient by scaling the direction.

## Exactly what $4S_2$ measures

The original experiment used $4S_2/q$ to estimate a component count.
Here $4S_2$ is exactly the number of ordered quadruples
$(x,x+1,y,y+1)$ with all entries distinct and equal derivative values.
It includes pairs containing zero and pairs with coincident slopes.

Let $r'_b=r_b-[b=1]$ and let $s_b$ be the number of nonbinary pairs
in that bin satisfying $x^{d-1}=(x+1)^{d-1}$. The column
`regular` is

$$
 N=4\sum_b (r'_b-s_b)(r'_b-1).
$$

After the binary pair is removed, choose a first pair with distinct
slopes, any different second pair in the same bin and both orderings
of each. To compute $s_b$ let $g=\gcd(d-1,q-1)$. Every nontrivial
$g$th root of unity $\zeta$ gives $x=\zeta/(\zeta+1)$, paired with
$x+1$ by $\zeta\mapsto\zeta^{-1}$. The derivative value of that pair
is $b=x^{d-1}$. The implementation visits one member of each reciprocal
pair, so $\sum_b s_b=(g-1)/2$.

When $Q=1$ and the specialized $P$ gives this literal $d$, $N$ is
the exact $D^n$ fixed-point count on the smooth open
[$U_3$](../../../templates/templates.tex). Divide the quadruple by
$y+1$ to normalize its last input to one. The sum of the first two
normalized entries recovers $1/(y+1)$, so this is a bijection. The
other rows are conjugates because $\gcd(n,\ell)=1$. In particular
for $g=1$ we get $N=4S_2-8(r_1-1)$. An output Frobenius rotation
preserves the histogram but can change the slope condition. For a
negative shift represented by a rotated polynomial such as $1+aT^u$,
the fixed-point interpretation requires the rotated exponent.

Even the exact $N/q$ is a finite-field ratio. Identifying a component
count from it requires an error bound or a separate geometric proof.

## The degree-nine example

For $(a,j,\ell)=(9,3,2)$ the first nontrivial field degrees give the
following exact counts. These specialize $d$ in the actual field. The
[specialization census](survey.md) instead samples or enumerates the
two independent parameters of a closing polynomial.

| $n$ | $d$ | $W$ | $S_2$ | $\max r_b$ | $r_1$ | $N$ |
|---:|---:|---:|---:|---:|---:|---:|
| 3 | 3 | 4 | 0 | 1 | 1 | 0 |
| 5 | 25 | 16 | 0 | 1 | 1 | 0 |
| 7 | 41 | 50 | 42 | 3 | 1 | 168 |
| 9 | 73 | 0 | 8,064 | 36 | 28 | 32,040 |
| 11 | 137 | 870 | 462 | 3 | 1 | 1,848 |
| 13 | 265 | 2,588 | 2,184 | 5 | 1 | 8,736 |
| 15 | 521 | 10,864 | 6,240 | 3 | 1 | 24,960 |
| 17 | 1,033 | 41,396 | 32,844 | 5 | 1 | 131,376 |
| 19 | 2,057 | 165,890 | 131,670 | 5 | 1 | 526,680 |

**Why dimension nine behaves differently.** Here $d=73=1+8+64$
is the norm from $\mathbb F_{512}$ to $\mathbb F_8$. Write $x=z+v$
with $z=\operatorname{Tr}_{512/8}(x)$ and $v$ of relative trace zero.
Let $Q(v)$ be the sum of the three pairwise products of the conjugates
of $v$. The norm polynomial gives the derivative
$1+z^2+z+Q(v)$. Only $v=0$ has $Q(v)=0$. Otherwise the polynomial
$T^3+\operatorname{Nm}(v)$ would have $v$ as a root of degree three
and also a root in $\mathbb F_8$, since cubing is bijective there.
A trace-zero element of the base field itself must vanish. Scaling
$v$ by the base field shows that every nonzero value of $Q$ has
$(64-1)/7=9$ preimages. Each of the four absolute-trace-zero values
of $z^2+z$ gives one unordered pair of $z$'s. Consequently four
values of the derivative have $r_b=1+3\cdot9=28$ and four have
$r_b=4\cdot9=36$. The remaining 504 bins are empty. This accounts
for $W=0$ and for the large $N/512$.

**A moment tie.** For $n$ odd and $3\nmid n$, the steps
$e=3/2$ and $e'=1/2$ modulo $n$ are both units. The powers
$9+2^e$ and $3+2^{e'}$ are each of the form $1+2^b+2^{2b}$
modulo $2^n-1$. Thus [Cubic progressions and Dickson sums](../../../dickson/progressions.tex)
explains why their $S_2$ agree. Its count $N_b$ of nonbinary
displacements with a soluble collision equation equals $S_2$ here.
Each soluble displacement contributes four ordered solutions, since
the two solutions to $y+y^\sigma=c$ differ by one, both satisfy
the trace condition because $A$ has trace zero, and each lifts to
two inputs in the notation there. Summing gives $4N_b=4S_2$.
At $n=19$ both have $S_2=131670$ while $W$ is respectively
$165890$ and $167638$.

For the other specializations at $n=19$, the positive-block case
$(7,3,2)$ gives $S_2=135660$ and $N=542640$ even though
$\gcd(7,2^3-1)=7$. The reverse twist $(9,-3,2)$ gives $S_2=127680$.
The [Welch](welch.md) and [inverse Gold](single-runs.md) choices
$(3,-1,2)$ and $(-1,1,2)$ have $S_2=0$ in every tested odd degree,
although their geometric explanations differ.

Across the full grid, $4S_2$ differs from $N$ in 1,366 rows.
In 153 of those rows $S_2>0$ and $N=0$. For instance at
$(n,a,e)=(18,-1,17)$ one has $r_1=2$, $S_2=2$ and $N=0$.
There a collision uses the binary pair and is invisible on $U_3$.

## Reproduction

Run `python3 -B spectra.py` with Python 3.10+ to reconstruct the
table and compare it exactly. Use `--write` to regenerate the file.
The script checks a full primitive polynomial cycle in each dimension,
enumerates the $q/2$ pairs for each distinct exponent, and uses three
arrays with entries at least 32 bits wide. This avoids the 255 cutoff
of the earlier byte histogram. All moment sums use Python integers.
For example $a=-1,e=1,n=19$ gives the identity power, with a single
bin of multiplicity $262144$ and $S_2=68719214592$.

As a cross-check the script also tests every positive residue in each
dimension 3 through 8 (498 separate cases) by polynomial-basis
multiplication, direct exponentiation and direct enumeration of ordered
quadruples satisfying the slope test. These small checks do not use
the logarithm table or the reciprocal-pair correction.
