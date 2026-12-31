# Orthogonal approaches to Dobbertin's conjecture

Research notes based on [the results guide](../../RESULTS.md) at `32ce757`.
The general classification remains open. This index distinguishes proof,
finite verification and questions under investigation.

| Package | Research question | Status |
|---|---|---|
| [cfsg-cosets](cfsg-cosets/) | Which lifts of the action on unordered secants can have the [two fixed sheet counts](../../periods/cosets.tex)? | [Paper](cfsg-cosets/cosets.pdf) and 112 distinct fiber inputs |
| [digital-discrepancy](digital-discrepancy/) | Which binary carry patterns and higher Walsh residues obstruct the prescribed spectra? | [Paper](digital-discrepancy/discrepancy.pdf) and 227 masks |
| [terwilliger-sdp](terwilliger-sdp/) | Which additional correlations distinguish the [formal enumerators](../../walsh/walsh.tex) from power rows? | [Paper](terwilliger-sdp/terwilliger.pdf) and six complete censuses |
| [birational-symmetries](birational-symmetries/) | What do relative norms and the affine symmetries of monomial graphs force? | [Paper](birational-symmetries/norm_splitting.pdf) and 2,035 graph orders |
| [lean4](lean4/) | Which algebraic and discrete steps can be checked independently in Lean? | [Proof companion](lean4/formalization.pdf) and 195 Lean theorems |

The [quadratic classification](../../quadratic/) is the starting point for
higher orders. The [higher-order census](../../higher/) gives finite checks.
We exclude the sibling work on weight-four estimates, progressions and moving
offsets. Distinguishing almost bent from APN and formal spectra from realized
ones is essential throughout. A sampled cycle type alone cannot identify a
geometric monodromy group.

All generated files belong in local ignored build directories. Package checks
use `sha256sum -c SHA256SUMS` and `python3 -B verify.py` with assertions
enabled. Each package records any further reproduction commands.

## Signed secants and cubic differences

[The paper](cfsg-cosets/cosets.pdf) gives three necessary and sufficient
alternatives for a primitive action to admit a transitive signed lift
with the two fixed-sheet counts. The alternating obstruction for $N\ge5$
includes the zero and diagonal kernels. An exhaustive check enumerates
66 labelled small lifts through degree four.

Theorem 3 proves shift stability for $a-bT^u$ in order three when
$a\ge5$ is one modulo four, $b\ge3$ is odd, $\gcd(a-1,b)=1$,
$u\ge2$ and $3\nmid u$. Sections 3 and 4 give geometric groups and
coset distributions for the standard templates, including Gold and
Kasami at all positive indices in every order $\ell\ge3$. Two-row Welch and
four-row Niho have the same projected group of order 72 with respective
flip ranks eight and nine. The [cycle data](cfsg-cosets/samples.csv)
illustrate the formulas.

[Theorem 5](cfsg-cosets/tangent.tex) proves shift stability in every
order $\ell\ge3$ with $v_\theta(P/Q-1)=1$ if the action on $N\ge4$
unordered secants is doubly transitive. Its [arithmetic checks](cfsg-cosets/tangent.py)
replay 7,749 determinant tests and a regular collision in degree seven.
Determining which other primitive actions arise from secant maps remains open.

The [trace-word companion](cfsg-cosets/transfer.pdf) proves a divisibility
rule from degree $D^4$ for a binary matrix representation of order at most
$D$. For $\theta^3=2$, the power $1+\theta-\theta^2$ is APN exactly
in degree five among $n\ge2$ coprime to three. The [certificate](cfsg-cosets/carries.py)
uses two matrix identities and [16 smaller degrees](cfsg-cosets/cubic.csv).

## Digital discrepancy and higher Walsh layers

[Propositions 1–3 and Theorems 4–7](digital-discrepancy/discrepancy.pdf)
separate the valuation test from almost bentness. For odd $n=2k+1$
a unit with $\lambda=k+1$ can fail APN. The smallest counterexample
is $n=9,d=11$. The paper proves an exponential bound on the number
of units with $\lambda\ge k$, evaluates all ratios of Gold exponents,
and counts the minimizing masks by weight for the four almost bent families.

The [227 masks](digital-discrepancy/masks.csv) certify upper bounds in
every dimension from 31 through 257. Theorem 9 and Proposition 10 yield
[four fourth- or fifth-bit obstructions](digital-discrepancy/layers.csv).
Proposition 11 and Theorem 12 apply proper subfields to high-weight
units, including four explicit examples in dimensions 51 and 57.
[Proposition 13 and Theorem 14](digital-discrepancy/minimum.tex) use
triple sums of minimizing masks. The powers $13/3$, $3\cdot2^{k-1}-1$
and $2^{2u+1}-2^{u+1}+1$ with $u=\lfloor n/4\rfloor$ have
$\lambda=k+1$ in every odd degree from five on. Each is APN exactly
at five and seven in this range. The [finite graph proof](digital-discrepancy/minimum.py)
checks matrix recurrences for all lengths. Detecting small valuation
alone does not settle the APN question.

## Trace correlations and formal Walsh spectra

[Theorem 1](terwilliger-sdp/terwilliger.pdf) characterizes labeled power
rows by two additive correlation identities. Theorems 3 and 5 constrain
trace labels and assignments in every prime degree from 17 on. Theorem 6
excludes **all** assignments with the prescribed unit-trace bit and
histogram in degrees 17, 19, 23, 29, 31 and 37.
The [census](terwilliger-sdp/classes.csv) and [exact dual](terwilliger-sdp/dual.csv)
include the degree-17 survivor of the first sieve. Its signed correlation
is 1,664 and the histogram requires 2,752. The Gram certificate uses the
power phases. Exclusion by Hamming constraints alone remains open.

[Theorems 8–12](terwilliger-sdp/terwilliger.pdf) add a covering condition,
a bound on the number of highly divisible exponents, a bounded relation
in signed binary digits and a valuation gap for APN powers. In particular,
[Theorem 11](terwilliger-sdp/limit.tex) excludes the **unlabeled** formal
histogram for every sufficiently large prime degree. The proof gives no
numerical cutoff, leaving an unresolved finite range above 37.

## Relative norms and graph stabilizers

[Theorem 1](birational-symmetries/norm_splitting.pdf) classifies
$N_{\mathbb F_{q^r}/\mathbb F_q}(x)\,x^{\pm 2^s}$, extended by zero,
for $q=2^m$, $m\ge2$, $r\ge3$. The APN cases have the minus sign,
$r=5$ and $s\equiv1\pmod m$. The argument uses a reciprocal cubic,
a quintic pencil, two binary transfer matrices and
[2,512 polynomial certificates](birational-symmetries/polynomials.csv)
plus [26 direct witnesses](birational-symmetries/collisions.csv).
The full classification uses earlier results at the base revision and
a cohomological bound for the tied subfield reduction. The two matrix
identities use only finite algebra.

[Section 6](birational-symmetries/affine.tex) specializes
[Dempwolff's classification](https://doi.org/10.1515/jgth-2023-0071)
and gives separate proofs for translations, quadratic graphs, tensor
cones and prime degrees. The [finite table](birational-symmetries/affine.csv)
computes the ambient group for every positive exponent through dimension
ten, including 297 APN cases and 1,738 controls. The two dimension-five
examples $7,13$ have inverse-quadratic symmetries and fail the swap test.

## Machine-checked statements

The [Lean 4.34.1 library](lean4/README.md) has 21 modules, 195 theorems
and 53 definitions. It proves the twisted orbit identity, the full
alternating obstruction including the small degrees, the complement
and extremum identities for binary weights, the zero-derivative pair
count and both gcd restrictions, subfield inheritance, Walsh
correlations and norm reductions.

The formalized large-fiber theorem applies to every function that is
affine over the binary field separately on each norm class, in relative
degree at least three. In every nonzero direction one fiber has size
at least $q+4$. This includes all positive norm twists.
The [audit](lean4/Audit.lean) examines all 248 declarations. The
[recorded dependencies](lean4/axioms.txt) use only propositional
extensionality, classical choice and quotient soundness. The library
does not formalize the full geometric and computational papers.
