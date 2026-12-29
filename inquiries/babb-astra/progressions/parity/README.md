# A parity test for APN powers

The fourth Walsh moment detects a collision by counting certain
partitions of binary positions. For four-term progressions, a finite
graph computes this count modulo two. It independently confirms three exclusions among the 229 pairs in the quartic progressions table
of the Gemini draft at revision `ac0276f`.

| Dimension $n$ | Step $t$ up to sign | $k$ with $kt\equiv\pm1\bmod n$ | Parity | Consequence |
|---:|---:|---:|---:|---|
| 67 | 19 | 7 | 1 | Not APN |
| 67 | 25 | 8 | 0 | Inconclusive |
| 71 | 9 | 8 | 1 | Not APN |
| 73 | 9 | 8 | 0 | Inconclusive |
| 79 | 10 | 8 | 1 | Not APN |

These are all entries of that table with $k\le8$. The test counts
collisions modulo two and does not give the field elements in a
collision. It also applies to the negative steps, since changing the
sign of the step rotates the support and applies Frobenius to the
output.

## A fourth-moment congruence

Let $q=2^n$, $n\ge4$, $M=q-1$, and $d$ a positive unit modulo $M$.
Write $F(x)=x^d$ on $\mathbb F_q$, and put $D(x)=F(x+1)+F(x)$.
For each $y$ let $m_y$ be the number of pairs $\{x,x+1\}$ on which
$D(x)=y$. The number of unordered collisions is
$C=\sum_y\binom{m_y}2$. By scaling the derivative direction to
one, $F$ is almost perfect nonlinear (APN) exactly when $C=0$.

Identify a subset of the $n$ binary positions with its mask
$\sum_{i\in S}2^i$. Let $P$ be the number of unordered partitions
into four nonempty masks $A_1,\ldots,A_4$ such that their images
$[-dA_i]_M$ also partition the positions, using least nonnegative
residues.

**Proposition.** For every such $d$ we have
$$
 C\equiv P\pmod2.
$$

The calculation uses the multiplicative Fourier expansion from
Freeman Slaughter's *Walsh residues and the APN test*, `walsh/walsh.tex`
at revision `1e8bf2f`. We include the details needed here.

Put $\chi(x)=(-1)^{\operatorname{Tr}(x)}$ using the absolute trace and
$$
 U(a,b)=\sum_x\chi(ax+bF(x)),\qquad W(a)=U(a,1).
$$
Orthogonality gives $\sum_{a,b}U(a,b)^4=q^2N$, where $N$ counts
ordered quadruples of graph points summing to zero. Group these by
the sum of the first two input coordinates. The zero direction gives
$q^2$ quadruples. For each nonzero direction, scaling gives
$\sum_y(2m_y)^2=2q+8C$. For $b=0$ only $a=0$ contributes to the
moment. Each nonzero $b$ gives the same row sum by bijectivity of
the power. Consequently
$$
 \frac{\sum_a W(a)^4}{q^2}=2q+8C. \tag{1}
$$

Let $w$ be binary weight. Write $[x]$ for the Teichmüller lift in
the unramified extension of $\mathbb Q_2$ with residue field
$\mathbb F_q$. Thus the lifts of nonzero elements form a cyclic
group of order $M$ and reduce to the elements they lift. Set
$$
 G(j)=\sum_{x\ne0}\chi(x)[x]^{-j}.
$$
For $0<j<M$ one has $G(j)=2^{w(j)}g_j$ with $g_j\equiv1\bmod2$.
Indeed $G(1)/2=-\sum_{\operatorname{Tr}(x)=1}[x]^{-1}$ reduces to
one by summing the trace polynomial times $x^{-1}$ over $x\ne0$.
Rotating bits preserves $G$ by squaring. For larger weights rotate
to $j=1+v$ with $v>0$ even. Grouping terms by the sum of their
arguments gives
$$
 G(1)G(v)=G(j)\sum_{x\ne0,1}[x]^{-1}[1+x]^{-v}.
$$
The zero-sum terms vanish since $j\not\equiv0\bmod M$. The final
factor reduces to the coefficient of $X$ in $(1+X)^{M-v}$, namely
one, by summing powers over $\mathbb F_q^*$. This proves the claim
by induction.

Write $e_j=[-dj]_M$, $\lambda_j=w(j)+w(e_j)$ and
$B_j=G(j)G(e_j)$ for $0<j<M$. Set $B_0=q$, $e_0=0$. Inverting
$\chi(x)=M^{-1}\sum_jG(j)[x]^j$ on the multiplicative group and
summing over the input gives, for $a\ne0$,
$$
 MW(a)=\sum_{j=0}^{M-1} B_j[a]^{e_j}.
$$
The constant term is $M+G(0)^2=q$ including the input zero.
Now $W(0)=0$ by bijectivity. Orthogonality on nonzero $a$ gives
$$
 M^3\frac{\sum_a W(a)^4}{q^2}
 =\frac{1}{q^2}
 \sum_{j_1+\cdots+j_4\equiv0\bmod M}
 B_{j_1}B_{j_2}B_{j_3}B_{j_4}. \tag{2}
$$

For any nonempty list of positive residues adding to zero modulo
$M$, the weight sum is at least $n$. Indeed combine repeated
binary positions by carrying cyclically until there is at most
one bit at each position. Each carry lowers the weight by one.
The final nonempty mask must be $M$. Equality holds exactly for a
partition. Apply the argument both to the nonzero $j_i$ and to
their images $e_{j_i}$. After division by $q^2$ the products
in (2) are integral. Any zero index gains another $n$ bits of
divisibility, and the all-zero term gives $q^2$.

For the remaining terms group the ordered indices into permutation
orbits.

* Four equal nonzero indices are impossible since $M$ is odd.
* With duplicates, merge two equal residues $j,j$ into $2j\bmod M$.
  This rotates the bits of $j$ and $e_j$, so the original weight
  sum has excess at least $\lambda_j\ge2$ over $2n$. A single
  repeated pair or a triple has orbit size $12$ or $4$, respectively.
  With two pairs perform both merges, gaining at least four bits.
  All these orbits contribute zero modulo $16$.
* Distinct indices give orbit size $24$. An orbit contributes zero
  modulo $16$ unless both weight sums attain $n$. In the latter
  case its contribution is $8$ modulo $16$, since the normalized
  Gauss sums all reduce to one. These orbits are exactly those
  counted by $P$.

Thus (2) is congruent to $8P\bmod16$. By (1), $M$ odd and $n\ge4$,
it is also congruent to $8C\bmod16$, proving the proposition.

## Four-term progressions

Suppose now $n\ge5$ is odd, $\gcd(t,n)=1$ and
$$
 d=\sum_{r=0}^3 2^{rt\bmod n}.
$$
This is a unit since $d\equiv(1+2^t)(1+2^{2t})\pmod M$ and $n$
is odd. Replace $t$ by $-t$ if necessary so that $kt\equiv1\bmod n$.
Order the binary positions as $it\bmod n$, $i\in\mathbb Z/n$.
The next more significant binary position after $it$ now has
index $i+k$ in this order.

For a labelled partition, write $a_i$ for the color of position $it$.
Let $r_{ic}$ be the multiplicity of color $c$ in
$(a_{i-3},a_{i-2},a_{i-1},a_i)$. These are the raw digits in
$dA_c$. Let $b_{ic}$ be the bits of $[dA_c]_M$. The negative
product is their bitwise complement since the product is nonzero.
Thus a partition of the negative products means that each row of
$b$ contains three ones.

For each color the ordinary cyclic carries $u_{ic}$ are uniquely
defined nonnegative integers satisfying
$$
 r_{ic}+u_{ic}=b_{ic}+2u_{i+k,c}. \tag{3}
$$
Indeed $\sum_{j=0}^{n-1}2^j(r_{i+jk,c}-b_{i+jk,c})$ is a multiple
of $M$ by rotating the product congruence. It is greater than
$-M$ because the rotated product bits represent an integer less
than $M$. Dividing by $M$ gives $u_{ic}$, and shifting the sum
proves (3). Conversely summing (3) with those weights recovers
this formula.

Set $U_i=\sum_c u_{ic}$. Then $4+U_i=3+2U_{i+k}$, forcing
$U_i=1$ by periodicity. So the incoming carries at each position
are described by one color $p_i$. The multiset
$$
 (a_{i-3},a_{i-2},a_{i-1},a_i,p_i)
$$
has exactly one pair to carry, meaning the sum of the floors of
the four multiplicities divided by two equals one. The multiplicity
pattern is $(2,1,1,1)$ or $(3,1,1,0)$ up to permutation. The repeated
color is $p_{i+k}$, and the residual multiplicities are the three
one bits of $b$.

Conversely these local rules on a cyclic sequence recover a labelled
partition of the required kind. A color absent from all $a_i$ could
never be produced as an outgoing carry. Its bit would therefore be
zero in every row of $b$. Then each other color would have all ones
in $b$, hence its source mask would be zero modulo $M$ by (3) and
the unit condition. This would leave only one source color, impossible
under the local rule. Thus all colors occur, and each mask is proper
and nonempty. Equation (3) now gives exactly the product bits.

## Transfer count

The vertices of the directed graph are words of $k+3$ colors
$$
 (a_{i-3},a_{i-2},a_{i-1},p_i,\ldots,p_{i+k-1}).
$$
Try the four choices of $a_i$. Each valid choice determines
$p_{i+k}$ and advances both queues by one. Closed walks of length
$n$ with a specified starting time correspond bijectively to labelled
partitions by the preceding proof. Time zero is position zero.
There is **no division by cyclic rotation**. Permuting the four
color names acts freely on these walks.

The program [parity.cpp](parity.cpp) uses the following reductions.

1. Keep only edges within a strongly connected component. Discard
   components in which each edge reverses the parity of the search
   tree depth, since their closed walks all have even length.
   Within a strongly connected component this test detects precisely
   the bipartite case, since any two-coloring must alternate along
   the tree paths from its first visited vertex.
2. Take one starting vertex from each orbit under color permutation
   by naming its colors in order of first appearance. A vertex with
   at least three colors has trivial stabilizer. A two-color vertex
   has stabilizer of order two, interchanging the other two names,
   so the number of closed walks there must be divided by two.
   One-color vertices have no valid step.
3. At each representative take the diagonal entry of the $n$th
   power of the adjacency matrix. Add its low bit for a vertex with
   trivial stabilizer, or its second bit for a two-color vertex.
   This gives $P\bmod2$. The implementation propagates basis vectors
   by repeated matrix-vector multiplication, packing 128 starts into
   one word. In the two-bit calculation it adds two pairs of low
   bits first, accounting for both carries and the final carry
   when adding their partial sums.

| $k$ | Retained vertices | Trivial stabilizer representatives | Two-color representatives |
|---:|---:|---:|---:|
| 7 | 479,232 | 19,920 | 96 |
| 8 | 776,892 | 32,295 | 151 |
| 9 | 7,667,712 | 319,296 | 384 |
| 10 | 30,626,016 | 1,275,700 | 768 |

The last two rows are **graph sizes only**. The growth from 7 to 8
does not persist. Before trimming, $k=15$ would require $4^{18}$
rows of four 32-bit indices, already one TiB without widening indices
or storing traversal data. The trace computation makes many sweeps of
the graph for different batches of starting vertices.

A [three-dimensional carry quotient](quotient.md) gives a transfer
over $\mathbb F_2$ without division by 24. It has a finite prefix
that names the colors, followed by an unrestricted suffix. The
[checker](quotient.py) verifies the resulting formula on small
examples. This has yet to produce a large-dimension exclusion.

## Reproduction

Run from this directory with GCC supporting `unsigned __int128`,
Python 3.10 or later and assertions enabled. No external field or
graph package is needed.

```sh
g++ -O3 -Wall -Wextra -std=c++17 -march=native parity.cpp -o parity
python3 -B verify.py ./parity
./parity 9 --stats
./parity 10 --stats
python3 -B quotient.py --six
```

The [verifier](verify.py) runs the transfers through $k=8$ and
checks the five large entries. It also tests the fourth-moment
congruence on all 760 unit exponents in dimensions 4 through 9 by
enumerating partitions and derivative collisions. For $n=5,7,11,13$ and every unit
step up to sign it independently enumerates the set partitions
and counts derivative collisions by direct polynomial-basis
arithmetic. It compares both parities with the transfer output.
The transfer arguments are $k$ and the maximum dimension. Each
output row contains $k,n,t,P\bmod2$ in that order.
