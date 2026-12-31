# Three positions and mixed volumes

**Conditional result.** For every prime $n\ge2003$, the weight-four
APN supports are the translates of $\{0,3,4,5\}$. The same holds
after successive doublings. We give a proof using the component and
coordinate-cut arguments in Babb and Gemini's
[weighted degree paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/dc4ff1a95b6e03e513d6f7a3508508544b71f34d/inquiries/babb-gemini/quartic-prime-bound/prime.tex).
It uses a continuous cover from $2600$, exact prime grids below it,
and a mixed-volume bound on the remaining supports. Their newer
[fourth-moment paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/115bc3af62d97c01ed85bb54343a91bc32fcd05e/inquiries/babb-gemini/quartic-dyadic/dyadic.tex)
gives a lower threshold, $n>1459$. The point here is a separate way
to count the effect of the missing fourfold term.

## The three distances in a compression

Let $U=\{0,a,b,s\}$, $0<a<b<s$, denote the translated positions
after multiplication by $h$, with $\gcd(h,n)=\gcd(h,a,b,s)=1$
and $0<h<n$. With $\theta=2^{1/h}$ put $w_i=\theta^i$ for
$0\le i<h$. Theorem 2 of the weighted degree paper gives the
classification for this support if
$$
 C_h^2 D_U^{4h}<2^n,\quad
 C_h=\frac{h_h(w_0,\ldots,w_{h-1})}{\prod_i w_i},
 \qquad D_U=\theta^a+\theta^b+\theta^s .
$$
Here $h_h$ is the complete homogeneous polynomial of degree $h$.
For the continuous cover we use $C_h^2<2^{4.115h}$.
To see the constant, divide all weights by their geometric mean.
Their logarithms to base two are the midpoints of the $h$ equal
parts of $[-1/2,1/2]$. The generating function for $h_h$, evaluated
at $\sqrt{2}/3$, and the midpoint inequality for the convex function
$-\log(1-2^x\sqrt{2}/3)$ give
$$
 \frac{2\log_2 C_h}{h}\le
 2\log_2 3-1+\frac{2}{(\log 2)^2}
 \sum_{j\ge1}\frac{(2/3)^j-(1/3)^j}{j^2}<4.115.
$$
This is the estimate of the weighted lift paper. Bound the tail
from $j=29$ by $3(2/3)^{29}/29^2$ and use
$\log 2>\sum_{j=1}^{20}2^{-j}/j$.

For the three normalized distances $v_i$ after taking the minimum
as origin, the sufficient test at lower endpoint $N$ is
$$
       \sum_{i=1}^3 2^{-N(L_h-v_i)/h}<1,\qquad
       L_h=\tfrac14-\frac{4.115 h}{4N}.                       \tag{7}
$$
In particular $v_i<1/4$ for every term. Increasing the degree with
these normalized distances fixed only decreases the left side.
In degree $n$ multiply each $v_i$ by $n$. The resulting integer
numerators and $h$ may have a common factor. Dividing through leaves
the three powers in $D_U$ unchanged and decreases
$4.115h+4h\log_2 D_U$. Thus the primitive presentation still passes.

The outer span condition remains necessary even in the exact test,
since $C_h\ge1$ by the term $\prod_i w_i$ and
$D_U>2^{s/h}$. For $(0,1,20,32)/98$ the smallest span after
multiplication by a nonmultiple of 98 is $25/98$. For
$(0,1,7,40)/89$ the corresponding minimum is $23/89$. Both statements
follow by checking the largest cyclic gap for every nonzero residue.
Thus the real cover cannot use only multipliers below 98 or omit
the prime 89 from their factorizations, even with three distances.
This obstruction concerns real covers. It makes no assertion about
the necessary multipliers on any particular prime grid.

## Two subdivisions

Translate a point after a largest gap to zero.
For [positions](positions.cpp) use $0\le x\le y\le z\le1$,
$\max(x,y-x,z-y)\le1-z$, $x+y\le z$. The last inequality orders
the two neighboring gaps by reflection. Both orientations are tested,
possibly with different multipliers. For [gaps](gaps.cpp) use
$A,B,C\ge0$ with $A+B+C+\max(A,B,C)\le1$, without reflection.
In each program start with the unit cube, discard boxes violating
a chamber condition throughout, and split any unresolved cube
into eight equal closed cubes.

In the first program scale by $2^{28}$. Multiply the three lower
endpoints by $h$ and take centered lifts. Their intervals have length
$h$ times the side. Include the fixed interval $[0,0]$.
The three largest upper endpoints minus the least lower endpoint
bound the three ordered distances. Indeed sorting is monotone
in every argument. For the reverse sign subtract the three least
lower endpoints from the greatest upper endpoint.

The gap program uses midpoints in units $2^{-27}$ and bounds all
six differences by adding the intervening signed gap intervals.
When the largest possible absolute difference is less than $L_h$,
the lifted gaps give consistent lifts of the four points. Try each
possible minimum in turn. For a candidate whose upper difference
to another point is negative, skip it. Otherwise (7) must hold for
the three upper differences from this candidate.

Both programs round $L_h$ down to their grid and the magnitudes
of the three nonpositive exponents down before evaluating powers.
The first program uses a step of $1/8192$ in the exponent.
The integer $281451161362437$ divided by $2^{48}$ is an upper
bound for $2^{-1/8192}$ by raising to the power $8192$.
Repeated products are rounded up. The second program uses step
$1/4096$. For fractional exponent $u$ it bounds $2^{-u}$ by
the reciprocal of the first six terms of the exponential series
at $0.693u$. Each term is rounded down, the reciprocal up.
Shifting for the integer part rounds up in both programs.
All endpoint and index products fit in signed 64-bit integers.
For example $2^{28}\cdot4000\cdot8192<2^{54}$. The first
program uses 128 bits for the product in the power table.

For $N=2600$, try $1\le h\le260$. The cover terminates at depth
15 in each case. On the three prime bands use the lower degree as
$N$, with $h\le\lfloor N/10\rfloor$. At depth 12 intersect each
remaining cube with the prime grids in that band. Each interval
contains at most one grid value for each prime, since $2600<2^{12}$.
Check chamber membership again. The first program retests the
grid point with the common threshold. The second uses the actual
prime in (7).

| Degree range | Position cubes | Gap cubes | Position grid points | Gap grid points |
|---|---:|---:|---:|---:|
| $n\ge2600$ | 5,493,201 | 14,335,195 | 0 | 0 |
| $2200\le n<2600$ | 9,247,063 | 21,354,913 | 778,666 | 1,346,476 |
| $2100\le n<2200$ | 11,341,843 | 25,017,290 | 294,727 | 474,001 |
| $2000\le n<2100$ | 14,012,095 | 29,516,445 | 868,895 | 1,322,566 |

The two outputs have 15,275 and 7,429 distinct oriented candidates.
Test all primitive presentations of each against the exact weighted
bound, with the [dyadic enclosures](../../progressions/followup/weighted.py)
for the Gaussian binomial and the three powers. The enclosures
separate every comparison. Indeed
$$
 h_h(1,\theta,\ldots,\theta^{h-1})
          =\prod_{j=1}^h\frac{2\theta^{j-1}-1}{\theta^j-1},
$$
by the finite geometric-progression formula for complete homogeneous
polynomials. For $h>n/10$, AM–GM on the monomials gives
$C_h\ge\binom{2h-1}{h}$ and $D_U\ge3$, ruling out the test by
integer comparison at the first such $h$ and monotonicity.
An arc with span below $1/4$ lifts uniquely about zero, so centering,
sorting and subtracting the minimum finds its only possible presentation.
Both lists reduce to exactly the same 2,959 oriented triples in
38 prime degrees. The largest is 2351.

## A simplex for each late slot

Use the derivative incidence in the proof of the weighted degree
paper's Theorem 2, with $h$ rows and two lists of $h$ variables.
Except for the stated Kasami case, the component input provides
at least three fixed components of dimension $h$. The two trivial
graphs already account for $2^{n+1}$ fixed points in the APN case.
The trace bound therefore contradicts APN if $E^2<2^n$, where
$E$ is the upper bound from the generic torus calculation with
all coordinate cuts.

Here we change the polytopes used **before** enlarging them to
simplices in that calculation. Scale both exponent coordinates of
site $j$ by $w_j$. Let $S$ be the unit simplex on all $2h$
coordinates and $S_j$ the coordinate triangle on the pair at $j$,
each including the origin. For row $i$ use the body
$$
       w_i\left(3 S+\sum_{u=a,b,s} q_u S_{i+u}\right),
              \qquad q_u=\theta^u-1,                          \tag{8}
$$
with subscripts modulo $h$. Take all lattice points after undoing
the scaling. This body contains every required monomial. In fact
the slot at $i+u$ contributes $w_i\theta^u$ on one coordinate,
including the wrap. Its excess over $w_i$ fits the corresponding
triangle. The fourfold product cancels, so at most three copies of
$w_i$ go to the common simplex. This works also for repeated sites.
The spaces contain constants and all unit vectors since
$3w_i>w_j$ for all $i,j$. They are closed under decreasing exponents.
These are the support properties used in the specialization, generic
projection and full-dimensional torus inequality in that proof.
By monotonicity enlarge each lattice hull to (8).

For clarity, the resulting bound sums normalized mixed volumes over
all row multiplicities $m_i\ge1$ with $\sum m_i=2h$.
The scaling of exponent space contributes $2^{1-h}$ since
$\prod w_i^2=2^{h-1}$. By multilinearity, each of the $m_i$
copies chooses the common simplex or one of three triangles.
The normalized mixed volume of the chosen unit bodies is at most
one by containment in $S$. It is zero if more than two choices
use the same site. Indeed the degree of the volume polynomial
in a summand supported on a plane is at most two, by integration
over the orthogonal projection of its other summands.
We need only these two facts.

## Three coefficient estimates

Label the private choices by $a,b,s$ and their counts by $i,j,k$
in a fixed row. First require $i,j,k\le2$ separately, and write
$d=i+j+k$. Their contribution to the row generating function,
including all possible numbers of common copies, is
$$
    \binom{d}{i,j,k}q_a^i q_b^j q_s^k
       \frac{z^d}{(1-3z)^{d+1}} .
$$
This follows by choosing the $d$ private slots among the $m$
copies, with factor $3^{m-d}$ for the others. Remove the empty
row by subtracting one. All remaining coefficients are nonnegative.

Let $T(z)_{rk}$ sum these terms with $i,j,k\in\{0,1,2\}$
and $j+r\le2$, subtracting one for $k=0$. In the scalar test
take $G(z)=\sum_k T(z)_{0k}$. The stronger test also imposes
$k_i+j_{i+s-b}\le2$ between rows, because these choices have
the same site. Traverse the permutation $i\mapsto i+s-b\bmod h$.
The incoming state is the previous count $k$, precisely the
constraint in $T$. Thus either of the two series
$$
 P(t)=\prod_i G(w_it),\qquad
 P(t)=\prod_{\text{cycles }C}
        \operatorname{tr}\left(\prod_{i\in C}T(w_it)\right)
$$
bounds the required sum via $E\le2^{1-h}[t^{2h}]P(t)$.
Each matrix product follows its cycle in order. Taking a trace
closes the last constraint, including on cycles of length one.
Other possible conflicts between private choices are discarded
only in obtaining an upper bound.

The [certificates](certificates.csv) specify the degree, the three
original oriented positions, the mode, the multiplier $h$ and a
positive rational evaluation point $k/2^{\mathrm{exp}}$.
The [checker](sparse.py) compares squares by clearing denominators.

* Mode 0 uses the scalar expression at the supplied point and
  $[t^{2h}]P(t)\le P(t)/t^{2h}$, for 2,925 triples.
* Mode 1 uses the matrix expression at that point, for 32 triples.
* Mode 2 extracts the coefficient itself, for $(2017,579,756,1357)$
  and $(2011,90,584,655)$. After shifting out the required one copy
  per row the target degree is $h$. The checker truncates each
  product there, encoding a polynomial in integer digits with radix
  greater than the product of the two coefficient sums.

All evaluations have $3w_i t<1$ in the first two modes. The code
uses upper bounds with 64 binary places for the $w_i$. In the
last mode it rounds each nonnegative coefficient upward, keeping the
specified evaluation point as a scaling of the polynomial variable
and undoing that scaling in the final comparison. The strict bounds
complete the prime case. Doubling uses the same quadratic lift theorem
as in Section 1.

## Reproduction

From this directory run the following with a C++17 compiler and
standard Python 3.10 or later. Only the proof check is required.
The candidate parameters are included in the CSV. The check uses
no floating-point optimizer.

~~~sh
python3 -B verify.py
~~~

To check just the last 2,959 rows run

~~~sh
python3 -B sparse.py
~~~
