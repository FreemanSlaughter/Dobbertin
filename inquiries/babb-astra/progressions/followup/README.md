# Vertical cuts and a cutoff at 113

We start from the [75 pairs](input.csv) left in revision
[e70659b](https://git.cypherstack.com/math-research/dobbertin/commit/e70659be81a7d9b39aa903f01659d868649c873e).
The new inputs are direct witnesses and a sharper geometric estimate.
The latter also gives a short way to lower the cutoff of Section 3
to 113 independently of the 229-pair census.

## Vertical cuts

Use Babb and Gemini's [vertical-cut theorem](https://git.cypherstack.com/math-research/dobbertin/src/commit/f39e68081c7f9b870c53338229435c1764dffc1c/inquiries/babb-gemini/quartic-vertical/vertical.tex).
It removes a line $x_i=t_i$ at each site. This fixes one list in the
full intersection. The projection to that list can have large fibers.
The extra geometric input in their paper is the vanishing of the
selected trace from positive perverse cohomology, using the critical
locus and $\gcd(n,3s\ell)=1$. A generic-line estimate alone would
not justify specializing the direction of every cut.

With the notation of the separate-box calculation, each uncut site
has the usual four possibilities in the torus decomposition.
For a vertical cut the terms with only $y_i$ and with neither
coordinate cancel against the corresponding uncut terms. Thus
$x_i$ is always retained and $y_i$ is optional with sign $-1$ for
deletion. Inactive sites give $X_i(Y_i-1)$. When $y_i$ is tight
the factor is $X_i$, and when $x_i$ is tight it is $Y_i-1$.
Use the same determinants and objectives as in Section 2.

Our recomputation replaces each moment table $M(S)$ for the second
list by $\sum_{R\subset S}(-1)^{|S|-|R|}M(R)$, including $R=S$.
This is just the expansion of the shifted factors. It can be done
with one subtraction per subset containing a chosen bit, successively
over the bits. [The program](vertical.py) reproduces the following
integer values from the relation alone. Each passes $E_{\rm v}^2<2^n$.

| $n$ | $t$ | $\ell$ | $s$ | $E_{\rm v}$ |
|---:|---:|---:|---:|---:|
| 67 | 25 | 8 | 1 | 10,906,299,772 |
| 67 | 29 | 7 | 2 | 12,079,199,734 |
| 83 | 25 | 10 | 1 | 2,279,971,036,702 |
| 83 | 35 | 7 | 4 | 3,014,683,529,272 |
| 97 | 9 | 11 | 2 | 378,215,072,440,899 |
| 97 | 10 | 10 | 3 | 366,799,883,996,858 |
| 127 | 11 | 12 | 5 | 12,740,687,434,150,306,491 |

Both dimension-67 rows already had explicit witnesses. This accounts
for five of the 75, including all three near misses of Section 2.
The [data](vertical.csv) are the original table from the cited paper.
The last column records the authors' minor counts for provenance.
Our check concerns the Euler values.

## Completing the range above 113

The polygon proof of Section 3 handles every $n>127$. For
$114\le n\le127$ apply the same reduction to unit steps and the
same polygon test. Of 505 steps up to sign, 481 pass directly.
The [checker](cutoff.py) assigns the other 24 as follows.

* Eleven have $3\mid n$ or $4\mid n$. Restriction to degree three
  gives exponent $1$ modulo seven. In degree four the four positions
  are distinct and the function is constant on nonzero elements.
  Either restriction violates APN.
* Twelve reduce to a subfield of degree $11,17,23,25,59$ or $61$.
  Ten [direct witnesses](subfields.csv) suffice after reduction of
  the step and change of sign. These rows come from the earlier
  progression draft at
  [ac0276f](https://git.cypherstack.com/math-research/dobbertin/src/commit/ac0276fb160c259711b9bc7a36237ddfef3334c5/inquiries/babb-gemini/quartic-progressions/witnesses.csv).
  We test each modulus and collision independently. In degree 25
  this includes excluding factors of degree five.
* The only remaining pair is $(127,11)$, covered by the last
  vertical row.

This proves the proposed cutoff assuming the cited geometric inputs.
No information about the pairs below 114 enters this deduction.

## Direct witnesses and limits of the searches

The [Gemini rows](gemini.csv) are copied from Babb and Gemini's
ongoing work on extra progression witnesses. We select rows in the
75-pair list and independently verify each with binary polynomial
arithmetic. These include all ten remaining cases in each of
dimensions 71 and 73, as well as $(79,29)$. Eight more [algebraic search results](algebra.csv)
from their [certificate table](https://git.cypherstack.com/math-research/dobbertin/src/commit/efef9c3f3cff0a6fa5eee7a6ed52d1598f79d992/inquiries/babb-gemini/quartic-prog-algebra/witnesses.csv) cover $(79,9),(79,30),(79,33),(79,36),(83,15)$,
$(89,16),(89,37),(97,15)$. Two fixed differences each in Section 5
settle $(79,8)$ and $(83,8)$. These certificates do not depend on
the analytic proof. The separate [parallel generator](../orbits/parallel.md)
is an optional experiment.

We repeated the algebraic search for $(97,15)$ with $(\ell,s)=(13,1)$.
The Gemini certificate has difference 10. Differences 12 and 14 gave
[two more certificates](repeats.csv). We check all three against the
original derivative and count the pair once. For $(83,32)$, the same
relation and differences 2, 6, 14 gave no witness. For $(79,30)$ at
$(8,3)$ the original run reached its monomial limit. Raising the
staircase threshold from 2000 to 2300 yielded no witness at
differences 8, 10, 14. Gemini found a collision with difference 24 for this last pair. A failed trial alone has no mathematical implication.

For each of the 75 pairs we also minimized the projective coefficient
$A+2B$ over every admissible $\ell$ from $2$ to $n-1$.
In the trace for $A$, staying at state $(2,2,2)$ contributes $2^{6s}$.
Another lower bound is any diagonal entry of $M_0^\ell$, since all
increments are nonnegative. The two bounds reduce 3,889 primitive
least-residue choices to 163 exact evaluations. Any larger absolute
residue has $s\ge n/2$ and gives at least $2^{3n}$, exceeding each
recorded minimum. [None of the minima](relations.csv) passes the
projective inequality. This does not rule out sharper affine estimates.

For two sites, [clipping the cancelled corner](clip.md) gives a strict
improvement at $s=7,9$. Even after vertical cuts it leaves
$(79,36),(83,38),(107,49)$ above threshold. Repeated sites require a
weighted projection of the four slot indicators. Dividing by the
combined width of a repeated site can cut away actual support points.

## Testing all weighted compressions of the remaining pairs

Babb and Gemini's [weighted-degree criterion](https://git.cypherstack.com/math-research/dobbertin/src/commit/dc4ff1a95b6e03e513d6f7a3508508544b71f34d/inquiries/babb-gemini/quartic-prime-bound/prime.tex),
Theorem 2, requires $R=C_e^2 D_U^{4e}/2^n<1$. Here
$\theta=2^{1/e}$, $U=\{0,a,b,s\}$ is the normalized set of
multiplied positions, $D_U=\theta^a+\theta^b+\theta^s$, and
$$
 C_e=2^{-(e-1)/2}\prod_{i=1}^e
         \frac{2\theta^{i-1}-1}{\theta^i-1}.
$$
All 13,445 primitive presentations of the [39 pairs at 451f003](../campaign/input.csv) give
$R\ge16$. Only three give $R<64$.

| $n$ | $t$ | $e$ | $U$ | $\lfloor\log_2 R\rfloor$ |
|---:|---:|---:|---|---:|
| 83 | 38 | 2 | $0,7,14,21$ | 5 |
| 103 | 9 | 1 | $0,9,18,27$ | 5 |
| 107 | 49 | 2 | $0,9,18,27$ | 4 |

The [checker](weighted.py) tries every unit $1\le e<n$ and all four
choices of origin, retaining $\gcd(e,a,b,s)=1$. We take the least residues.
Any other nonnegative lifts have span at least $n$. Since the complete homogeneous polynomial
in the numerator of $C_e$ contains the product of all $e$ variables,
$C_e\ge1$. Therefore $4s\ge n+6$ already implies $R\ge64$.
For the other 412 presentations we enclose $\theta$ between consecutive
multiples of $2^{-64}$ by integer powers. We round the products and
quotients outward, using $\theta^e=2$ exactly. Integer bit lengths then
give the stated bounds. This rules out only this sufficient test.

## Reproduction

Run from the progression directory with Python 3.10 or newer. The
vertical calculation is the slowest. The last row uses several GiB.

~~~sh
python3 -B verify.py
python3 -B followup/cutoff.py
python3 -B followup/relations.py
python3 -B followup/weighted.py
python3 -B followup/clip.py --raw
python3 -B followup/vertical.py
~~~

The source of the selected Gemini witnesses is a snapshot of
`inquiries/babb-gemini/quartic-progressions-extra/build/witness/`
in the working tree. These were uncommitted search outputs at the
time of collection. The five columns here are complete certificates
and require no access to that directory. The second source is the linked algebraic table at `efef9c3`, projected onto the five witness columns after omitting three overlaps. The original 75-pair table
and the 229-pair input are both pinned by SHA-256 in the verifier.

The additional trials used a snapshot of the same package's `search.cpp`
with SHA-256 `324b774dacd73983af29f0e0684447df9fe97b239a2e83b00799fbc790cd4ea5`.
For the two successful trials compile with `-DDEG=97 -DTAIL=65`
and run with arguments `13 12 1` and `13 14 1`.
