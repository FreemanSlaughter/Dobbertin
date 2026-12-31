# Short coprime multipliers for four points on a circle

[Read the paper](weight-four.pdf) · [Prime cover](weighted/) · [All large dimensions](projection.md) · [Descent](descent.md) · [Subfield restriction](subfield.md) · [Lift inputs](inputs.md)

**Proposed classification for every $n\ge9\,000\,000$.** Assuming
the [cited inputs](inputs.md), a four-position support is APN exactly
when $3\nmid n$ and it is a translate of $\{0,3,4,5\}$. The
[final estimate](projection.md) uses a prescribed multiplier at larger
indices and directed lattice rounding with weighted lift costs at
smaller indices. The [previous estimate](ordered.md) gives
$20\,620\,000$ without the new weighted lift bound. The [earlier descent](descent.md)
gives $n\ge10\,000\,000\,000$ without the large-index estimate.

**Weighted cover in prime degree.** The [two subdivisions](weighted/)
and a [mixed-volume estimate](weighted/sparse.py) give the classification
from prime 2003. Both calculations give 2,959 exceptions to the
weighted simplex test. Retaining the common simplex of size three
and three separate coordinate triangles resolves every one. This
proof is independent of the [fourth-moment argument](https://git.cypherstack.com/math-research/dobbertin/src/commit/115bc3af62d97c01ed85bb54343a91bc32fcd05e/inquiries/babb-gemini/quartic-dyadic/dyadic.tex)
of Babb and Gemini, which reaches all primes above 1459.

**Proposed consequence for weight four.** Write $n=2^j m$, $m$ odd.
In any of the ranges below the only APN supports of four binary
positions modulo $n$ are translates of $\{0,3,4,5\}$, the Kasami
power $57$. All ranges have $3\nmid n$.

* $m$ prime and **$m\ge4831$**.
* $m$ composite with **least prime factor at least $113$**.
* $m\ge13000$, $23000$, $50000$ or $125000$ with all prime factors at least
  $109$, $107$, $101$ or $97$, respectively.

For the 71 primes $4500\le m<5100$ the supports still needing a
decision by this method are included in
[244 triples](remaining.csv) in 30 degrees, up to translation and
reflection. Each row $(m,a,b,c)$ represents $\{0,a,b,c\}$ **and its
negative**. The largest is $(4817,338,1109,2477)$. No APN assertion is
made for a listed triple. For doubled dimensions this list refers to
the odd base of the induction.

The new result is a covering lemma and its exact finite verification.
The APN conclusion uses Babb and Gemini's
[Theorem 2 and doubling argument](https://git.cypherstack.com/math-research/dobbertin/src/commit/1c2f1cc79b35b00804c1f91cd7f7806de9c9faf6/inquiries/babb-gemini/quartic-classification/classification.tex)
and their [fiber-square estimate](https://git.cypherstack.com/math-research/dobbertin/src/commit/1c2f1cc79b35b00804c1f91cd7f7806de9c9faf6/inquiries/babb-gemini/quartic-count/count.tex).
Their original prime threshold is $7687$, with $157$ sufficient for
the least prime factor of an arbitrary composite odd part. The
geometric inputs remain subject to review.

A separate [weighted-degree result](https://git.cypherstack.com/math-research/dobbertin/src/commit/dc4ff1a95b6e03e513d6f7a3508508544b71f34d/inquiries/babb-gemini/quartic-prime-bound/prime.tex)
of Babb and Gemini now covers every prime from 3989. In particular,
all 244 triples below are accounted for by that theorem. We retain
the list to document the limits of the original size criterion and
to test the two cover programs.

## 1. The compression criterion

Work first in degree $n$ itself. A support is a four-element subset
of $\mathbb Z/n$. Multiplying by a unit $h$ and translating the
result to $\{0,a,b,s\}$ with $0<a<b<s$ gives a presentation of the
original support up to translation by positions $0,a/h,b/h,s/h$.
No invariance of APN under multiplication by $h$ is assumed.

The quoted theorem applies when $h<n$, the presentation is primitive
and $B(h,s)^2<2^n$, where
$$
 B(h,s)=4^s3^h \sum_{\substack{0\le k\le h\\k\equiv h\bmod 2}}
 [z^k](1-z)^{-2s}(1-2z)^{-h}.
$$
It forces $h=1$ and $(a,b,s)=(3,4,5)$ in the APN case. A common
factor of $h,a,b,s$ can first be divided out. This decreases both
parameters, and $B$ is increasing in each. Indeed, writing $F_h$
for the series being sampled, $[z^{k+1}]F_{h+1}\ge 2[z^k]F_h$
by the extra factor $(1-2z)^{-1}$. This also handles the parity
change. Monotonicity in $s$ follows from nonnegativity.

For any integer $r>2$, evaluating the series at $1/r$ gives
$$
 B(h,s)\le \left(\frac{3r^2}{r-2}\right)^h
            \left(\frac{4r^2}{(r-1)^2}\right)^s.
$$
Use the least integers $A_r,L_r$ strictly above $2000$ times the
binary logarithms of the two bases, respectively. Exact integer
powers give these integers. For example the first is the bit length
of $\lfloor (3r^2/(r-2))^{2000}\rfloor$. The sufficient condition is
$$
                 A_r h+ L_r s < 1000 n.                     \tag{1}
$$
We allow a different $r$ for every multiplier. The finite list is
in the coefficients function of [verify.py](verify.py).

## 2. A uniform circle cover

Fix $N,p,H$ in a row of the table. Put $D=2^{25}$.
For $1\le h\le H$ set
$$
 T_h=\max\left(0,\ \max_r
      \left\lfloor\frac{D(1000N-A_rh)}{NL_r}\right\rfloor\right),
$$
and replace $T_h$ by zero if any prime factor of $h$ is at least $p$.

**Covering lemma.** For each row, every four points of
$\mathbb R/\mathbb Z$ admit a multiplier $h$ for which their images
lie on an arc of length strictly less than $T_h/D$.

| $N$ | $p$ | $H$ | Position cubes tested | Deepest level |
|---:|---:|---:|---:|---:|
| 5100 | 5100 | 470 | 11,123,699 | 17 |
| 12769 | 113 | 250 | 3,072,310 | 14 |
| 13000 | 109 | 450 | 4,670,428 | 20 |
| 23000 | 107 | 450 | 2,368,899 | 14 |
| 50000 | 101 | 450 | 2,050,718 | 16 |
| 125000 | 97 | 98 | 1,967,072 | 20 |

Take $n\ge N$ with all prime factors at least $p$.
Scale the four positions by $1/n$. The lemma gives $h$ coprime to $n$.
Taking the endpoints at the extreme images in the arc gives an integral
span $s$ in position units. By construction
$$
 s/n<T_h/D\le (1000-A_r h/N)/L_r\le (1000-A_r h/n)/L_r
$$
for a maximizing $r$. Thus (1) holds. In the first row all $h$ are
available for every prime $n\ge5100$. In the second row $113^2=12769$
is automatic for composites with the given least prime factor.

### Proof by subdivision

Translate the point following a longest gap to zero.
Write the remaining positions in order as $x,y,z$. The three other
gaps are at most $1-z$. By reflection and translation assume
$x\le z-y$. These operations preserve the arc-length question for
each multiplier. When switching the sign back one translates the other
end of the arc to zero, obtaining a presentation for the original
support. This argument does not require reflection invariance of APN.

Start with the closed unit cube. Reject a box only if an inequality
of the chosen region fails throughout, using interval endpoints.
Otherwise write its three lower numerators as $X,Y,Z$ and common
side numerator as $w$, all in units $1/D$. For a trial $h$ let
$u,v,r'$ be the centered residues of $hX,hY,hZ$ modulo $D$.
The lifted intervals have these lower endpoints and width $hw$.
A sufficient test on the entire box is
$$
 \max(0,u+hw,v+hw,r'+hw)-\min(0,u,v,r') < T_h.
$$
It holds also when some interval crosses the cut at zero, since
these are lifts to the real line. The code compares each endpoint
to zero and the extreme intervals to each other. If no trial works,
bisect all three coordinates and visit all eight closed children.
The positive $T_h$ are nonincreasing in $h$ after deleting zero
entries, so one can stop the trial loop once $hw\ge T_h$.

[The first checker](circle.cpp) terminates with no uncovered box,
at the depths shown. All quantities in this test fit in signed
64-bit integers, with $h<1000$ and $D=2^{25}$. In particular this is
a finite covering proof including the boundaries of all boxes.

[The second checker](independent.cpp) independently subdivides the
three successive gaps. It bounds all six pairwise distances on the
circle using midpoint and radius for each consecutive gap sum. If
each distance is strictly less than $\delta=T_h/D\le1/3$, lift the
points about zero into $(-\delta,\delta)$. A span at least $\delta$
would be in $[\delta,1-\delta]$, contradicting the distance test on
its endpoints. Thus this test also certifies an arc of the required
length. The programs share the same integer thresholds.

### Why the last row needs 98 and the prime 89

Both restrictions are sharp for this approach. The bound always
requires an arc shorter than $1/4$. For the points
$\{0,1,7,40\}/89$ any such multiplier must be divisible by 89.
Indeed, up to sign and modulo 89, a nonzero multiplier must have
$1\le h\le22$ since zero belongs to the arc. Center $7h,40h$
modulo 89. Requiring both to be in $[-22,22]$ leaves just the
triples $(2,14,-9),(11,-12,-5),(13,2,-14)$. Including zero, all
three have span at least 23.

For $\{0,1,20,32\}/98$ the same calculation in $[-24,24]$ leaves
$$
 (6,22,-4),\ (9,-16,-6),\ (15,6,-10),\ (19,-12,20),\ (24,-10,-16).
$$
Every span is at least 25. Thus a uniform cover must allow $H\ge98$.
The [checker](verify.py) also computes the minimum width by taking
the complement of the largest cyclic gap for every nonzero residue.
These examples concern the continuous cover, independently of the
APN property.

## 3. The finite prime interval

For $4500\le n<5100$ prime, use $N=p=4500,\ H=560$ in the
subdivision until depth 14. A remaining interval then contains at
most one multiple of $1/n$. In a coordinate with lower endpoint
$X/D$, try $\lceil nX/D\rceil$ and check the upper endpoint.
Retain only distinct ordered triples satisfying the gap conditions.
For each such triple test (1) with its actual $n$ by the integer
bound $\max_r\lfloor(1000n-1-A_rh)/L_r\rfloor$ for each $h\le560$.
The first checker visits 18,860,394 position boxes, including 63,177
unresolved depth-14 boxes. After the grid tests 392 candidates remain.

For each candidate [exact.py](exact.py) tests the full coefficient
criterion over all denominators $1\le h<n$. The term with $k=h$
gives the lower bound
$$
 B(h,s)\ \ge\ 4^s6^h\binom{2h-1}{h}.
$$
This increases with $h$ at fixed $s$, so it suffices to try multipliers
until this lower bound already fails the size condition at $s=0$.
Success requires $s<n/4$. In that range the centered residues of
the three products modulo $n$, together with zero, give the exact
minimum span by taking the difference of the extremes. Indeed any
successful arc lifts to an interval through zero contained in
$(-n/4,n/4)$. Normalization loses nothing, since the normalized
denominator is itself in the search.

For coefficients $f_k=[z^k]F_h$, differentiation gives $f_{-1}=0$,
$f_0=1$ and
$$
 k f_k=(3(k-1)+2s+2h) f_{k-1}
       -(2(k-2)+4s+2h) f_{k-2}.
$$
This gives a fast integer evaluation. The checker compares it with
direct convolution in 174 small examples. The exact test removes
another 148 triples. The remaining 244 are exceptions to the size
test, with largest degree 4817. The next prime is 4831.
Combining this calculation with the continuous cover, then applying
the cited doubling argument to each classified odd base, proves the
proposed ranges.

## Other estimates

An earlier [signed approximation](sharp.md), with a separate
[elementary argument](approximation.md) for the largest degrees,
gives $n\ge56\,000\,000\,000$ using $q\le5p$ in the small-order
step. The [subfield restriction](subfield.md) dispenses with that
sieve and uses $q\le21p/5$ instead.

## Reproduction

Run from this directory with a C++17 compiler and Python 3.10 or later,
with assertions enabled. The first command sequence checks all seven
ranges and compares the sorted residual list byte for byte.

~~~sh
mkdir -p build
g++ -std=c++17 -Wall -Wextra -O3 circle.cpp -o build/circle
python3 -B verify.py
python3 -B descent.py
python3 -B subfield.py
python3 -B ordered.py
python3 -B projection.py
python3 -B weighted/verify.py
~~~

For a second verification use Bash with pipeline failure detection.

~~~sh
set -o pipefail
g++ -std=c++17 -Wall -Wextra -O3 independent.cpp -o build/independent
python3 -B verify.py --limits | build/independent
python3 -B verify.py --band | build/independent --band | python3 -B verify.py --check-band
~~~

For the prime band the second program uses the common thresholds at
4500 even on the individual grids. It passes 3,333 candidates to the
same exact test. The two resulting lists agree byte for byte.
