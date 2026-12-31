# A three-dimensional carry space

The [partition criterion](README.md) expresses the parity of the
number of unordered derivative collisions as a count of four-block
partitions of the binary positions. For the quartic progression
there is a smaller transfer over $\mathbb F_2$. A quotient reduces
each carry space from dimension four to three. Normalizing the
source words before summing lets us work in characteristic two
throughout.

This note gives a formula and small checks. It makes no new
large-dimension exclusion. The [larger computations](parity.cpp)
use a separate labelled graph and a different symmetry reduction.

## Fixing the source word

Use odd $n\ge5$, $k\ge1$ with $\gcd(k,n)=1$ and choose the sign
of the progression step $t$ so that $kt\equiv1\bmod n$. Write
$d=\sum_{j=0}^3 2^{jt\bmod n}$, $M=2^n-1$. This $d$ is a unit
modulo $M$. A word $a_i\in\{0,1,2,3\}$ gives the colors of binary
positions $it\bmod n$. All subscripts are cyclic. The color
classes have masks $A_c$.

Recall the carry rule. At step $i$ count the colors in the window
$$
 w_i=(a_{i-3},a_{i-2},a_{i-1},a_i)
$$
together with an incoming color $p_i$. The five multiplicities
must have pattern $(2,1,1,1)$ or $(3,1,1,0)$. The unique repeated
color becomes $p_{i+k}$. For a word using all four colors there is
one cyclic carry assignment precisely when $[-dA_c]_M$ also
partition the bits. Otherwise there is none. In fact a cyclic
assignment forces all four colors to occur, by the argument after
equation (3) of [the original note](README.md).

Let $E=\mathbb F_2^4$ with basis $e_0,\ldots,e_3$. Write $M(w)$ for
the matrix taking input basis vectors to the output prescribed by
the window, or to zero when the step is invalid. Counting the
five multiplicities gives the following complete table.

| Window pattern | Notation | $M(w)$ |
|---|---|---|
| $(1,1,1,1)$ | | $I$ |
| $(2,1,1,0)$ | $r$ repeated, $u$ absent | $e_r(e_r+e_u)^{\mathsf T}$ |
| $(3,1,0,0)$ | $r$ repeated, $u,v$ absent | $e_r(e_u+e_v)^{\mathsf T}$ |
| $(2,2,0,0)$ or $(4,0,0,0)$ | | $0$ |

Each matrix preserves the line $L=\langle(1,1,1,1)\rangle$.
The identity acts on it as one and every other window kills it.
All windows cannot have four distinct letters, since successive
ones would imply $a_{i+4}=a_i$, impossible for odd $n$.
Consequently the product around the carry cycle acts as zero on
$L$. Its trace equals the trace on
$$
 V=E/L,\qquad \bar e_3=\bar e_0+\bar e_1+\bar e_2 .
$$
The quotient step $\overline M(w)$ is thus specified by three
columns of three bits each. Individual steps have rank zero, one
or three.

For a fixed word, take the trace
$$
 \epsilon(a)=
 \operatorname{tr}_V\left(
 \overline M(w_{(n-1)k})\cdots
 \overline M(w_{2k})\overline M(w_k)\overline M(w_0)
 \right). \tag{1}
$$
The order here follows the **carry** around the cycle. The trace
on $E$ counts compatible starting carries modulo two. Since a
nonidentity step is present, all surviving carries merge there,
so at most one assignment closes. Hence the bit $\epsilon(a)$
is also the exact indicator for that word.

There are only 26 matrices needed for these products. Besides zero
and the identity they are the 24 maps
$\bar e_r(e_u+e_v)^{\mathsf T}$ for $u<v$ and arbitrary $r$,
where the linear forms descend since they vanish on $L$.
All occur in the table, and a product of two rank-one maps is
zero or another such map. This makes (1) easy to evaluate on small
words.

## A cyclic queue and the normalization

Let $S$ be the vector space with the 64 ordered triples of colors
as basis. The transfer space is
$$
 \mathcal H_k=S\otimes V^{\otimes k}.
$$
For each next letter $a$ define $T_a$ on pure tensors by
$$
 (b,c,d')\otimes v_0\otimes\cdots\otimes v_{k-1}
 \longmapsto
 (c,d',a)\otimes v_1\otimes\cdots\otimes v_{k-1}
 \otimes \overline M(b,c,d',a)v_0 .
$$
Here $d'$ denotes a color. Define the unrestricted transfer
$T=T_0+T_1+T_2+T_3$ and the binary transfer $B=T_0+T_1$.

For a fixed word the trace of $T_{a_{n-1}}\cdots T_{a_0}$ is (1).
Closing the triple register fixes each triple to the preceding
three letters. In the carry register each output at time $i$ is
connected to the input at $i+k\bmod n$. Expanding in basis indices
gives a single cyclic matrix contraction since $\gcd(k,n)=1$.
This works also for $k>n$, as passing through the end of the
word just identifies the corresponding queue indices.

The trace of $T^n$ alone counts each unordered partition $4!$
times and therefore loses the desired bit. Name the colors in
order of first occurrence starting at position zero. The first
letter must be 0. If the first 2 is at index $d_0$, the preceding
$d_0-1$ positions after the initial 0 use only 0 and 1 and must
include a 1. All later choices are unrestricted. A word missing
3 contributes zero, so this counts exactly one representative
of each desired partition. Positions are never taken modulo
word rotation.

There is a short bound on the initial binary segment,
$$
 B^{k+4}=0 .
$$
Indeed any binary window sends $V$ into
$\langle\bar e_0,\bar e_1\rangle$ and kills that same subspace,
as is seen from the $(3,1,0,0)$ row and the two zero rows of
the table. After appending $k+4$ binary letters numbered
$0,\ldots,k+3$, the windows ending at $3$ and $3+k$ act
consecutively on the same carry factor and their composite
vanishes. This holds for every initial triple and tensor.

Thus with
$$
 A_d=T_2\left(B^{d-1}+T_0^{d-1}\right)T_0
$$
the parity sought is
$$
 P\bmod2=\sum_{d=2}^{\min(n-1,k+3)}
      \operatorname{tr}\left(T^{n-d-1} A_d\right).
 \tag{2}
$$
Here $d$ is the position of the first 2. The extra $T_0^{d-1}$
cancels the all-zero prefix. For $n\ge k+4$ this becomes
$$
 W_k=\sum_{d=2}^{k+3}T^{k+3-d} A_d,\qquad
 P\bmod2=\operatorname{tr}\left(T^{n-k-4}W_k\right).
 \tag{3}
$$
In particular $W_k$ is independent of the dimension $n$.

## Rank of an unrestricted stretch

For $0\le h\le k$, only $h$ input carry factors are read in
the first $h$ steps. The remaining $k-h$ are transported
unchanged. Let $G_h$ take an initial triple and $h$ input carry
factors to the final triple and $h$ emitted factors, summing
over all $h$ letters. Up to permutations of tensor factors,
$T^h$ is $G_h$ tensored with the identity on the unread
factors. Therefore
$$
 \operatorname{rank}_{\mathbb F_2}(T^h)=r_h3^{k-h},
 \qquad r_h=\operatorname{rank}_{\mathbb F_2}G_h .
$$

The [checker](quotient.py) starts with the basis of $S$.
Given a basis of $\operatorname{im}G_h$, append each of the
three possible fresh input basis vectors and apply one
unrestricted step. These outputs span $\operatorname{im}G_{h+1}$
by linearity, so binary Gaussian elimination gives the next basis.
The computed ranks are

| $h$ | 0 | 1 | 2 | 3 | 4 | 5 | 6 |
|---:|---:|---:|---:|---:|---:|---:|---:|
| $r_h$ | 64 | 72 | 152 | 366 | 932 | 2,488 | 7,014 |

For example, $k=9$ has dimension $64\cdot3^9=1\,259\,712$
and its sixth power has rank $7\,014\cdot3^3=189\,378$.
These figures concern the unrestricted suffix. They give a
rank bound on all later powers and a recurrence bound by
Cayley–Hamilton on $\operatorname{im}T^h$. More precisely the
sequence $\operatorname{tr}(T^{a+h}W_k)$ for $a\ge0$ has a
linear recurrence of order at most $r_h3^{k-h}$.
Only indices meeting the dimension and coprimality conditions
in (3) have the stated partition interpretation.

The ranks do not give a sparse matrix for that recurrence,
or an efficient evaluation of the large trace. The quotient
preserves parity per word and does not in general recover
counts modulo four. In particular it cannot be combined with
division by the order of a two-color vertex stabilizer after
taking traces modulo two.

## Reproduction

Run in this directory with Python 3.10 or later. The second
command includes the larger rank computation.

```sh
python3 -B quotient.py
python3 -B quotient.py --six
```

The script checks all 256 windows on all four incoming colors.
For $n=5,7,9,11$ it compares the sum of the individual bits
in (1), taken as integers, with the direct mask enumeration
`verify.partitions` for every $1\le k\le15$ coprime to $n$.
There are 49 checks, reusing identical residues of $k$ modulo
$n$. It also builds the actual queue matrices for $k=1,2,3$
to check (2), binary nilpotence and the rank formula.

| $n$ | $k$ modulo $n$, up to sign | Unordered partitions |
|---:|---|---:|
| 5 | 1, 2 | 10 |
| 7 | 1, 2, 3 | 0 |
| 9 | 1 | 111 |
| 9 | 2 | 129 |
| 9 | 4 | 183 |
| 11 | 1, 2, 3, 4, 5 | 77 |
