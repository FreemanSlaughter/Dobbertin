# Dobbertin research notes for review

The general Dobbertin conjecture remains open. The updated notes use the repository through revision `32ce757` and the CypherStack progression draft at `ac0276f`. The moving-bit and closing-polynomial notes use revision `7e480dd` and the unfinished Mythos experiments. The original two-block and rank notes use revision `1f71b95`.

## General Dobbertin conjecture: suborbit criteria and structural obstructions

[Read the synthesis](general/) · [Verification script](general/check_general.py)

For the general conjecture (which remains open), this note proves a
suborbit obstruction for thin signed-secant cosets with nondiagonal
flip kernel ($\dim_{\mathbb F_2}W\ge2$): inner shifts ($h\in P$),
doubly transitive projected groups on $N\ge2$ letters (without local
valuation restrictions), and groups with any unique subdegree always
admit a shift-stable collision component. This contrasts
$\mathrm{AGL}_1(9)$ ($1+8$, no thin coset) with the Welch/Niho
projected group $S_3\wr S_2$ ($1+4+4$, outer swap gives exact thin
lifts of flip ranks 8 and 9). It also certifies the exponential
Weil-window template entropy gap, explicit weight-five circle-cover
obstructions through prime 401 alongside the measure bound
$H\ge4^{w-1}/w$, and full moment-rank $W(d)$ censuses in prime degrees
7, 11 and 13.

## Weight four in large dimensions

[Read the paper](compression/weight-four.pdf) · [Circle cover](compression/) · [Final estimate](compression/projection.md) · [Descent](compression/descent.md) · [Lift inputs](compression/inputs.md) · [Welch split review](review/welch-split.md) · [Weight-four inputs review](review/weight-four-inputs.md) · [244 exceptions to one size test](compression/remaining.csv)

**Conditional on the cited geometric results**, for every $n\ge9\,000\,000$ the only APN powers of weight four are translates of the Kasami exponent 57 when $3\nmid n$. There are none when $3\mid n$. The [subfield restriction](compression/subfield.md) removes all prime factors other than the lift index from the approximation cost. The [final estimate](compression/projection.md) combines the 98-multiplier cover with a shorter projection argument, directed lattice rounding and Babb and Gemini’s weighted lift estimates. The [earlier argument](compression/ordered.md) gives $20\,620\,000$ without those weighted estimates. This is a research draft.

The [three-position proof](compression/weighted/) reaches primes from 2003 by two independent subdivisions and 2,959 mixed-volume certificates. A [separate argument](compression/) covers composite odd parts with least prime factor at least 113. Babb and Gemini's [fourth-moment paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/115bc3af62d97c01ed85bb54343a91bc32fcd05e/inquiries/babb-gemini/quartic-dyadic/dyadic.tex) extends the prime range down to 1471. Their [short projections](https://git.cypherstack.com/math-research/dobbertin/src/commit/aa1120c46a21d3f1a42003c4a5f4a4e3b16578c5/inquiries/babb-gemini/quartic-short-projection/short.tex) give a separate all-degree threshold of 6,400,000.

## Four-term progressions

[Read the paper](progressions/progressions.pdf) · [Proofs and verification](progressions/) · [Coverage](progressions/coverage.csv) · [Open cases](progressions/remaining.csv)

**Proposed reduction from 229 to 17 pairs.** For positions $0,t,2t,3t$, the [uniform proof](progressions/geometry/cutoff.md) and [vertical-cut extension](progressions/followup/) exclude all steps in every dimension above 113. The table records 72 pairs with direct witnesses, including 29 independently checked from Babb and Gemini. Every step through eight is settled. All unresolved pairs have prime dimensions from 89 to 113. See the [referee note](review/geometry.md) for the geometric comparison, [vertical cuts](review/vertical-cuts.md) for the critical-locus argument, [new carry quotient](progressions/parity/quotient.md) for the parity method and [parallel generator](progressions/orbits/parallel.md) for optional searches.

## Positive quadratic ratios

[Completed local fiber and a larger denominator family](positive-ratios/) · [Arithmetic checks](positive-ratios/check.py)

Slaughter's [classification](../../quadratic/classification.tex) now covers the irrational quadratic ratios with odd constant terms up to the stated standard families. Our additional argument proposes double transitivity on the local sheets at a critical intersection. It also treats odd denominators admitting two compatible roots on a Fermat curve. The numerical checks include nine regular collisions in two examples.

## One moving bit

[Eleven plus one moving bit](moving-bit/eleven.pdf) · [General odd coefficients](moving-bit/all-degrees.pdf) · [Proofs and verification](moving-bit/)

**Proposed classification for $11+2^t$.** For $n\ge12$ and $0\le t<n$, the power is APN precisely for $t=0$, or $t=1$ in odd dimension. The paper lists the ten additional positions in smaller dimensions. This rules out any weight-four APN support containing a cyclic translate of $\{0,1,3\}$ once $n\ge12$.

The proof accounts for all 125,249 positions in dimensions 2 through 500 with exact tests and 349 individual derivative collisions, then treats larger dimensions analytically. A small table of 42 polynomials over $\mathbb F_{128}$ proves the needed component statement for any number of rows and any signed twist. Appendix A and the [standalone checker](moving-bit/check_chain.py) give the argument without the general monodromy calculation.

**Proposed uniform extension.** For every odd $m\ge3$ and $n>72\log_2(2m+4)$ the three tests in [Every position of one moving bit](../../positions/) should classify $m+2^t$ for every position, including even and composite dimensions. This improves the earlier [odd-degree note](odd-degrees.md). The main points for review are the [unreduced twists](closing/chain.md) and [the exact half](closing/half.md). This proof uses the monodromy arguments in Slaughter's drafts. The [referee report](review/moving-bit.md) explains the correction at $m=7$, where the exact half has an additional invariant plane. The count only uses a lower bound on components.

## Finishing the two-term experiment

[Guide to the closing polynomial](closing/) · [Welch factors](closing/welch.md) · [Finite certificates](closing/survey.md) · [Direct spectra](closing/spectra.md)

The closing polynomial at $(a,j,\ell)=(9,3,2)$ really does have an unusually high mean root count over $\mathbb F_{4096}$. Two independent counts agreed on the total. The [group calculation](closing/chain.md) gives geometric group $\mathrm{PGL}_2(8)$ and explains why the limiting mean is still one. A separate [cubic argument](closing/single-runs.md) treats the single-run endpoint and inverse Gold. The computations include 1,819 polynomial specializations in 602 groups, plus full derivative histograms for all positions and odd coefficients from $-15$ to $15$ in dimensions 3 through 19.

## Two positive blocks at every position

[PDF](two-blocks.pdf) · [Main proof](two-blocks.tex) · [Negative difference case](negative-tie.tex) · [Checks](check_blocks.py)

**Proposed extension.** For odd $a,b\ge3$ and odd $k>0$, the formula $a+bT^k$ with $T^2=2$ has a shift-stable geometric component. Combined with [Two moving blocks](../../blocks/) and the argument in [A local test](../../poles/), this gives a classification of $a+b2^t$ at **every** position when $\gcd(n,210)=1$ and $n>100\log_2(2a+2b+2)$. Only the two endpoint tests for Gold or Kasami in Corollary 2 survive. The bound still requires the blocks to be short compared with $n$.

The key step is Lemma 4. One suitable inertia action, together with the calculation of the automorphisms of the line cover, gives an invariant orbit on ordered sheets. A proof of transitivity on all the nontrivial sheet pairs would imply more than is needed here. Sections 4–5 distinguish ordinary branches. Sections 6–8 treat the cases where the critical values alone may lose information.

For a concrete test, [the earlier example](../../blocks/blocks.tex) $5+3\sqrt2$ has six critical points over a generic branch value. Section 6 gives a fiber over $\mathbb F_{256}$ where the local invariant has values 24, 132 and 172, one per translation pair. The script computes them directly by solving the first row as a formal series. It also checks 52 expansions in 13 parameter cases over $\mathbb F_{2^{20}}$ and the degree-13 certificate for $(9,3,3)$.

The main review questions are whether the passage from one local action to an invariant orbit works for each possible block size, and whether the separation arguments account for every branch over the same generic value. The assertion concerns existence of one component. Geometric integrality at denominator two remains open here.

## Other results for discussion

* [One moving bit in every large odd degree](odd-degrees.md) extends the three tests for $m+2^b$ in [Every position of one moving bit](../../positions/) to odd $n>100\log_2(2m+4)$ for odd $m\ge3$. The proof reduces the issue to thirds of the degree, descends to three conjugate rows, and computes a local equation at an exact third. The [checks](check_odd.py) reproduce the rational bounds and compare 992 truncated expansions with the prediction.
* [When derivative multiplicities have a Poisson limit](rank.md) corrects the proposed asymptotic ceiling in §2.1 of the note on CypherStack branch `babb-gemini/inquiries` at 7277a7c. Already $-5$ has limiting density $77/240>(1-e^{-1})/2$ by [Report IV](../../report-IV/source/negative.tex). The note proves uniform moment estimates in a growing-degree range, including an argument for negative powers beyond the Sidon hypothesis. The [checks](check_rank.py) cover the numerical constants, two local expansions and sampled exclusions of inverse runs.

The [work-in-progress packages](compression/experimental/) preserve a proposed conditional cutoff of 6,282,776, exact prime-band experiments and the interrupted fixed-difference progression search. They are submitted separately for draft review and are excluded from the ready snapshot.

## Reproduction

For the moving-bit and closing-polynomial results use [these checks](moving-bit/README.md) and [these experiments](closing/README.md). For the earlier work, from this directory with Python 3.10 or newer and assertions enabled, run

```sh
sha256sum -c SHA256SUMS
python3 -B general/check_general.py
python3 -B review/moving_check.py
python3 -B review/check_welch.py
python3 -B review/check_vertical.py
python3 -B review/check_weight_four_inputs.py
python3 -B positive-ratios/check.py
python3 -B check_blocks.py
python3 -B check_odd.py
python3 -B check_rank.py
```

For the earlier two-block and pole checks run

```sh
python3 -B ../../blocks/verify.py
python3 -B ../../poles/verify.py
```

Rebuild the two-block paper with

```sh
mkdir -p build
pdflatex -output-directory=build -halt-on-error two-blocks.tex
pdflatex -output-directory=build -halt-on-error two-blocks.tex
```

The checks validate finite arithmetic, sample identities and file integrity. The geometric, group-theoretic and asymptotic arguments require independent mathematical review. The earlier papers and the stability checker are unchanged.
