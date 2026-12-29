# Orthogonal approaches to Dobbertin's conjecture

Research notes based on [the results guide](../../RESULTS.md) at `32ce757`.
The general classification remains open. This index distinguishes proof,
finite verification and questions under investigation.

| Package | Research question | Status |
|---|---|---|
| [cfsg-cosets](cfsg-cosets/) | Which lifts of the action on unordered secants can have the [two fixed sheet counts](../../periods/cosets.tex)? | [Paper](cfsg-cosets/cosets.pdf) and 112 fiber checks |
| `digital-discrepancy` | Which binary carry patterns and higher Walsh residues obstruct the prescribed spectra? | Planned |
| `terwilliger-sdp` | Which additional correlations distinguish the [formal enumerators](../../walsh/walsh.tex) from power rows? | Planned |
| `birational-symmetries` | What do relative norms and the affine symmetries of monomial graphs force? | Planned |
| `lean4` | Which algebraic and discrete steps can be checked independently in Lean? | Planned |

The [quadratic classification](../../quadratic/) is the starting point for
higher orders. The [higher-order census](../../higher/) gives finite checks.
We exclude the sibling work on weight-four estimates, progressions and moving
offsets. Distinguishing almost bent from APN and formal spectra from realized
ones is essential throughout. A sampled cycle type alone cannot identify a
geometric monodromy group.

All generated files belong in local ignored build directories. Package checks
will use `sha256sum -c SHA256SUMS` and `python3 -B verify.py` with assertions
enabled. Each package will record any further reproduction commands.

## Signed secants and cubic differences

[The paper](cfsg-cosets/cosets.pdf) gives three necessary and sufficient
alternatives for a primitive action to admit a transitive signed lift
with the two fixed-sheet counts. The alternating obstruction for $N\ge5$
includes the zero and diagonal kernels. An exhaustive check enumerates
66 labelled small lifts through degree four.

Theorem 3 proves shift stability for $a-bT^u$ in order three when
$a\ge5$ is one modulo four, $b\ge3$ is odd, $\gcd(a-1,b)=1$,
$u\ge2$ and $3\nmid u$. Sections 3 and 4 give geometric groups and
coset distributions for the standard templates. Two-row Welch and
four-row Niho have the same projected group of order 72 with respective
flip ranks eight and nine. The [cycle data](cfsg-cosets/samples.csv)
illustrate the formulas. Determining which other primitive actions
arise from secant maps remains open.
