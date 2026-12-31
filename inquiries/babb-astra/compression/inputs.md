# Inputs to the weight-four argument

The [paper](weight-four.pdf) combines our estimates with results from
Freeman Slaughter and the Babb–Gemini inquiry. The statements below
specify the dependencies so that a reviewer can separate the numerical
checks from the geometric proofs. These are research drafts.

## The circle cover

* [Counting on a derivative fiber square](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-count/count.tex), Theorem 1, gives the coefficient $B$.
* [Classification in large prime degrees](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-classification/classification.tex), Theorem 2, gives the criterion for a primitive compression. Its proof obtains the required component at auxiliary primes. Its Corollary 5 supplies the model for our descent.
* The four-residue case uses [Four distinct residues](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-four-residue/four.tex) and [A unit first step](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-double-step/double.tex). In the range $0<a<b<c$, $\gcd(e,a,b,c)=\gcd(e,n)=1$, $n>14e+6c$, the first treats $2\le e\le128$ and requires $\gcd(a,e)=1$ beyond this range. The second forces $a>1$ and $a\mid e$ for $e>72$. The contradiction applies for four distinct numerator residues. This combination is already Corollary 4 of the latter draft. It does not give a compression of arbitrary size in the target degree.
* [Quadratic lifts](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/weight-four-reduction/reduction.tex), Theorem 1, handles doubling once the base is classified, and also excludes index two in the descent.

The smaller prime threshold here comes from covering a real three-dimensional region plus a finite prime interval. This part of the argument needs none of the odd-index lift results below.

## Additional inputs for the all-degree bound

The weight-three classification is [Slaughter's theorem](../../../cubic-classification/classification.tex).
For the lifting steps the references are as follows.

| Case | Input |
|---|---|
| Kasami 57 | [Lifts of the Kasami support](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-kasami-lifts/lifts.tex), Theorem 1 |
| Two pairs and three of the six one-bit splits | [Paired positions](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-lift-pairs/liftpairs.tex), Section 1, Corollaries 2 and 6 |
| Two further splits of the weight-three Kasami power | [Splitting a Kasami bit](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-split-lifts/split.tex), Theorems 1 and 3 |
| Adjacent carry | [An adjacent carry over a subfield](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-lift-single/single.tex), Section 1 and Corollary 2 |
| Triple with a step of one | [Three coincident positions](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-triple-rise/triple.tex), Theorem 1, and [Three coinciding positions](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-lift-triples/triples.tex), Theorem 1 including the affine relabeling convention |
| Middle bit of the Welch support | [Splitting the middle Welch bit](https://git.cypherstack.com/math-research/dobbertin/src/commit/f81c15e6f50dc99bde22a5cd4e76eb1f2ff35c2e/inquiries/babb-gemini/quartic-welch-split/welch.tex), Theorem 1, as specified below |

The lattice calculation in [Short relations for a lift of a Gold power](https://git.cypherstack.com/math-research/dobbertin/src/commit/60fc61d65b90fbc5ddc4a6ec95869b691a2a35ca/inquiries/babb-gemini/quartic-approximation/approx.tex)
is the source of the gauge and the dual vector in the
[subfield argument](subfield.md). The new step removes the part of the
common divisor coprime to the index before applying the geometric count.
The [earlier estimate](sharp.md) uses their sieve approach. We check the sieve directly, with
the last finite budget reduced to 12 primes, and use a separate
[elementary estimate](approximation.md) beyond $2^{42}$. Babb and Gemini's
concurrent [all-large-dimensions argument](https://git.cypherstack.com/math-research/dobbertin/src/commit/bf6f35f5eec81aea9205f1534abfd23dcf30c54d/inquiries/babb-gemini/quartic-all-large/large.tex)
also uses descent through a prime-index lift and gives
$n\ge250\,000\,000\,000$. Our proof uses its own threshold calculations.

**Welch dependency.** The required statement is that for odd $m\ge33p$,
odd prime $p\le89$, the support $\{0,am,bm,(m-1)/2+cm\}$ with
$0,a,b$ distinct modulo $p$ fails APN in degree $pm$. We checked the
cited package `quartic-welch-split` with manifest SHA-256
`1f2f1359f62af1df26745e9e2242d59a4cc7b84e67e4f2ece56d1098342b9ab2`.
The endpoint verifier checks 39,066 classes and 79,132 endpoints,
and the Betti calculation compares 4,878 coefficients. The [referee note](../review/welch-split.md) now checks local
irreducibility, connection of the components and the trace argument.
A [separate verifier](../review/check_welch.py) reconstructs the
certificate and lifts sample jets in the original equations.

## Newer results on projection and weighted degrees

For the cutoff $20\,620\,000$ use Babb and Gemini's
[projection paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/124dadba15a8af67e312d4ac3400ccb0a9c82824/inquiries/babb-gemini/quartic-projection/projection.tex),
Theorem 2 for $23\le p\le89$. Its proof compresses a support with two
pairs or an adjacent carry by choosing the multiplier in a prescribed
residue class. The same paper gives the subfield restriction for signed
relations and the ordering of the lifts. It gives $33\,000\,000$ with
its own estimates. We reran the checks of 1,643 ratios, 795,924
multiplier windows, 360,000 subfield examples and 320 prime steps.
Our [earlier calculation](ordered.py) checks the different constants used
here, including ordered lifts with multiplier at most 98. Without this
large-index theorem the earlier [ten-billion argument](descent.md)
still applies.

Babb and Gemini's [weighted-degree bound](https://git.cypherstack.com/math-research/dobbertin/src/commit/dc4ff1a95b6e03e513d6f7a3508508544b71f34d/inquiries/babb-gemini/quartic-prime-bound/prime.tex)
gives the current comparison for primes, including every entry of
our residual list. We reran its 400 coefficient checks, 96 chamber
and symmetric-polynomial checks, and volume estimates. The nine-million
cutoff uses their subsequent [weighted lift paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/28034a2e1da7bc5fefedc0ff8bf58f9e44816608/inquiries/babb-gemini/quartic-weighted-lifts/weighted.tex),
Theorem 1(1b), (2), (3) and Corollary 2. These results use the
weighted-degree count, the component constructions for pairs and
adjacent carries, and the length-one point estimate from the Kasami
lift paper. In particular the positive sign in (4) is used only for
an adjacent carry. The two-pair case at index 19 is handled separately.
We reran the checks of 250,560 matrices over the field of order four,
1,088 spaces of differentials, 50,362 block transfers, 893,952 count
patterns, 1,524 integer determinants and 1,728 shift permutations.
The [signed lift calculation](projection.py) verifies the revised
constants independently. The new projection argument uses the
earlier paper's method and gives its own bounds for the prescribed
multipliers. It does not require the numerical result of its Theorem 2.

## Three positions and the comparison with fourth moments

The [prime proof through the two subdivisions](weighted/) uses the
component input and full-dimensional specialization of the weighted
degree paper, with a different mixed-volume bound. The three
triangles in (8) retain the cancellation in each row. The proof
works with all coordinate cuts, including both lists. The numerical
tests of this section are independent of the
[fourth-moment paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/115bc3af62d97c01ed85bb54343a91bc32fcd05e/inquiries/babb-gemini/quartic-dyadic/dyadic.tex).
We reran that verifier separately on 11,336,395 cubes, 1,318,911
prime points, 1,991 scalar certificates and six grouped certificates.

## Verification record

The local review included the verification scripts for the four-residue,
unit-step, counting and compressed-classification packages. The latter's
manifest audit checked 194 files from 25 packages. For the lift inputs
we ran the individual checks in the Kasami, pair, adjacent, split,
triple-rise and remaining-triple packages, the approximation checks
and the Welch endpoint test. The triple-rise test verifies 159,240
certificates with two Jacobians each. The [characteristic-two referee audit](../review/weight-four-inputs.md)
and its [standalone checker](../review/check_weight_four_inputs.py)
independently check the four-residue/unit-step wrapped Jacobians and
direction census, double-central-position blocks and $\Omega_0$
capacities, subfield carry-tie exclusions and index-19 projection
duality barriers. These test mathematical identities, finite lists
and numerical bounds. They leave the cited general theorems as
assumptions of this synthesis.

Rebuild the paper here with Pandoc 3 and TeX Live including pdfLaTeX.

~~~sh
python3 -B paper.py
~~~
