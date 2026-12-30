# Dobbertin

## [Dobbertin’s Conjecture on APN Power Functions Holds Through Dimension 42 and all Even Dimensions up to 80](00-paper/main.pdf)

Joshua Babb<sup>1</sup>, Brandon Goodell<sup>1,2</sup>, and Freeman Slaughter<sup>3</sup>

<sup>1</sup> Cypher Stack<br>
<sup>2</sup> Metropolitan State University of Denver, Denver CO, USA<br>
<sup>3</sup> University of South Florida, fslaughter@usf.edu

**[Read the paper (PDF)](00-paper/main.pdf)** · [LaTeX source](00-paper/main.tex) · [Bibliography](00-paper/references.bib) · [Build instructions](00-paper/) · [All 76 dimensions](coverage/dimensions.csv)

The six known families account for every APN power function in dimensions 3 through 42, in dimension 45, in every even dimension through 80 and in 16 further even dimensions up to 180. This extends the previously reported list from 36 to 76 dimensions. The first gaps are 43 overall and 82 for even dimensions.

**New exhaustive classifications.** [Dimension 45](dim45/) gives 27 classes under rotation and inversion. The successive quadratic extensions in [dimension 90](dim90/) and [dimension 180](dim180/) give 24 and 48 rotation classes, respectively.

## Research reports and verification

Research drafts on Dobbertin’s conjecture for APN power functions over binary fields. The general conjecture remains open. The directories give the arguments, supporting data and verification instructions. The reports record successive stages of the work. Later reports may resolve questions left open in earlier ones.

[Dimension coverage](RESULTS.md#which-dimensions-are-covered-for-every-exponent) · [All powers in dimension 41](dim41/) · [Full dimension table](coverage/dimensions.csv) · [All powers in dimension 39](dim39/) · [All powers in dimension 37](dim37/) · [Guide to the results and remaining gaps](RESULTS.md) · [Weight-three classification](cubic-classification/) · [Affine invariance for all triples](all-triples/) · [Fixed formulas](templates/) · [Fixed order four](quartic/) · [Fixed order five](fifth/) · [Walsh divisibility through 45](walsh-census/) · [Arbitrary order](cross/) · [Fixed cubic ratios](cubic/) · [Quadratic classification](quadratic/) · [Fixed-order density theorem and cubic calculator](paths/) · [Stability checker](stability/) · [Secant criterion](periods/) · [Prime interval searches](intervals/) · [Moving subtraction](subtraction/)

| Report | Focus | Verification |
| --- | --- | --- |
| [I](report-I/Dobbertin.pdf) | Progressions, cubic and quartic exponents | [Files and instructions](report-I/) |
| [II](report-II/Dobbertin-II.pdf) | Even dimensions 44 through 60, quadratic extensions and a moment criterion | [Files and instructions](report-II/) |
| [Smaller fields](projection-bases/bases.pdf) | Independent checks in 18 previously reported dimensions, including every even degree from 32 through 42 | [Verification and witnesses](projection-bases/) |
| [Dimension 31](dim31/dim31.pdf) | Independent verification of 34,636,834 classes, including the input used for 62 | [Search and verifier](dim31/) |
| [Dimension 35](dim35/dim35.pdf) | All exponents, with 27 classes under rotation and inversion, all standard | [Checks and reproduction](dim35/) |
| [Dimension 37](dim37/dim37.pdf) | All exponents in prime degree 37, with 38 standard classes under rotation and inversion | [Search, collision checks and class list](dim37/) |
| [Dimension 39](dim39/dim39.pdf) | All exponents, 26 standard classes under rotation and inversion, and a general intersection count near the inverse | [Verification and witnesses](dim39/) |
| [Dimension 41](dim41/dim41.pdf) | All 26,815,350,378 classes under rotation and inversion, with 42 standard survivors | [Search, collision checks and class list](dim41/) |
| [Dimension 45](dim45/) | Cubic trace witnesses and two direct collisions leave 2,385 standard powers | [Witness verifier](dim45/verify.cpp) |
| [Dimension 90](dim90/) | All 452,088,000 admissible lifts give 24 standard survivors | [Rows and checks](dim90/) |
| [Dimension 180](dim180/) | Two calculations give 48 rotation classes and 8,640 powers | [Audits and reproduction](dim180/) |
| [Dimension 62](dim62/dim62.pdf) | All lifts from the independently checked degree-31 list, with 29 surviving rotation classes | [Code and results](dim62/) |
| [Dimension 66](dim66/dim66.pdf) | All exponents, with independent checks in the three maximal subfields | [Code and results](dim66/) |
| [Dimension 70](dim70/dim70.pdf) | All exponents via the degree-35 result and subgroups of the norm-one group | [Code and results](dim70/) |
| [Dimension 74](dim74/dim74.pdf) | All lifts from the standard degree-37 list, including three exclusions by two-bit power sums | [Verification and witnesses](dim74/) |
| [Dimension 78](dim78/dim78.pdf) | All lifts from the standard degree-39 list and two further subfield checks | [Verification and results](dim78/) |
| [Eleven quadratic extensions](projections/projections.pdf) | A Kasami derivative image test and complete Gold and Kasami lift tables for eleven even bases | [Checks, results and dependencies](projections/) |
| [Six more quadratic extensions](wide-lifts/wide.pdf) | Complete checks of dimensions 80, 88, 104, 116, 120 and 148 with 276 standard rotation classes | [Counts and replay](wide-lifts/) |
| [Dobbertin lifts](dobbertin-lifts/lifts.pdf) | A trace criterion and inverse for the derivative permutation, an obstruction for polynomial fractions and complete classifications in dimensions 100 and 140 | [Checks and transcripts](dobbertin-lifts/) |
| [Kasami lifts](kasami-lifts/kasami.pdf) | Restrictions on small fractions modulo the order of the norm-one group, including inverse Kasami restrictions and a positive density bound | [Proof and checks](kasami-lifts/) |
| [Quartic norms](norm4/norm4.pdf) | Exclusion of all quartic norm powers divided by Frobenius powers and a trace monomial lemma in every dimension at least six | [Proof and checks](norm4/) |
| [Quintic norms](norm5/norm5.pdf) | Classification of every power of a quintic norm divided by a square, including the inverse Dobbertin case | [Proof and 1,227 witnesses](norm5/) |
| [Gold powers on subgroups](gold-cycles/cycles.pdf) | Cyclic Frobenius maps, a uniform subgroup bound and classification of Gold powers multiplied by powers of relative norms in degrees at least 10 | [Proof and 1,304 witnesses](gold-cycles/) |
| [Returns to corners](gold-returns/returns.pdf) | A sharper subgroup estimate and the classification of relative norm products in degree nine | [Proof and 24 word tests](gold-returns/) |
| [Gold powers on the trace-one half](gold-even/even.pdf) | A trace construction for even dimensions and classification of Gold products in relative degree eight | [Proof and checks](gold-even/) |
| [Gold shifts](gold-shifts/shift.pdf) | Uniform exclusion for agreement with a Gold power on a large subgroup, including relative norm products in degrees at least 20 | [Proof and checks](gold-shifts/) |
| [III](report-III/Dobbertin-III.pdf) | Rank defects in odd prime dimensions and single runs through dimension 509 | [Files and instructions](report-III/) |
| [IV](report-IV/Dobbertin-IV.pdf) | Density results, bounded support and single runs through dimension 1021 | [Files and instructions](report-IV/) |
| [V](report-V/Dobbertin-V.pdf) | Single-run classification for n ≥ 3 and six candidate rank maximizers for primes n ≥ 4,096 | [Proof and verification](report-V/) |
| [Derivative note](derivative-note/derivatives.pdf) | Decomposition of even-degree derivative polynomials and ranks for a class of nonruns | [Proof and verification](derivative-note/) |
| [Width-four note](width-four/six.pdf) | An exact incidence identity and the remaining trace conditions for the six candidates | [Proof and verification](width-four/) |
| [Twelve positions](twelve/twelve.pdf) | Bounded binary support in every odd prime dimension | [Proof and verification](twelve/) |
| [Trinomial spectra](trinomial-spectra/spectra.pdf) | Kernel distributions for all 12,055 three-element supports in prime dimensions 7 through 31 | [Tables and verification](trinomial-spectra/) |
| [Affine counterexample](affine-counterexample/proof.pdf) | Dimension 17 disproves affine invariance for four positions | [Two checks and census](affine-counterexample/) |
| [Moore triples](moore-triples/triples.pdf) | Three-element Moore sets in every prime dimension and an asymptotic classification at each fixed size | [71,113 witnesses and proof](moore-triples/) |
| [Cubic denominator](cubic-ratios/ratios.pdf) | APN classification of (2^b + 1)/3 in every odd degree | [559 witnesses and proof](cubic-ratios/) |
| [Cubic progressions](dickson/progressions.pdf) | Proof of the progression moment formula and both exponential sum identities for coprime steps in odd degree | [Identities and checks](dickson/) |
| [Spectral curves](spectral/spectral.pdf) | Affine invariance for triples and the six extremal non-APN single runs for primes ≥ 83 | [Proof and finite checks](spectral/) |
| [Gold ratios](cubic-ratios/large.pdf) | Ratios of Gold exponents when one index a satisfies n > 52a + 125 in prime degree | [Proof](cubic-ratios/) |
| [Weight three](weight-three/weight.pdf) | Kasami and Welch classification in prime dimension | [Proof and 203,642 collisions](weight-three/) |
| [Jacobi matrices](jacobi/jacobi.pdf) | Joint Gold and inverse trace distributions in characteristic two | [Proof and checks](jacobi/) |
| [Gold-ratio classification](gold-duality/selfdual.pdf) | All ratios of Gold exponents in every odd degree | [Proof and 43 additional witnesses](gold-duality/) |
| [All cubic powers](cubic-classification/classification.pdf) | Weight-three classification in every dimension, including composite degrees | [Proof, software and certificates](cubic-classification/) |
| [All triples](all-triples/affine.pdf) | Full affine invariance for triples over any finite base field and the binary Moore triple classification in every degree | [Proof and checks](all-triples/) |
| [Fractional Frobenius](templates/templates.pdf) | Effective dichotomy for fixed formulas, standard-family test and an exclusion for a moving binary position | [Proof, classifier and 59 certificates](templates/) |
| [Small fields](secants/secants.pdf) | A product criterion for stable components and a linear search interval for new APN powers | [Proof and 11,106 certificates](secants/) |
| [One moving position](moving/moving.pdf) | Stable components for m + T^a with every odd m > 1 and every positive a coprime to ℓ ≥ 2 | [Proof and explicit bound](moving/) |
| [All positions](positions/positions.pdf) | APN classification of m + 2^b for every b, odd m ≥ 3, gcd(n,210) = 1 and n > 100 log₂(2m+4) | [Proof](positions/) |
| [Two moving blocks](blocks/blocks.pdf) | Geometric integrality for a + bT^k with odd a,b ≥ 3 and ℓ ≥ 3 coprime to positive k, plus part of ℓ = 2 | [Proof and integer verification](blocks/) |
| [Local test](poles/poles.pdf) | A single prime can force stability. All positions for odd a,b from 3 through 15 in the stated dimension range | [Proof and 113,314 triples](poles/) |
| [Signed shifts](signed/signed.pdf) | Stable components in both directions and classification of 2^b − r for every position in large degrees coprime to 210 | [Proof and explicit bound](signed/) |
| [Stability checker](stability/) | Apply the results to a supplied ratio and test signed triples through denominator eight | [Code and 434 certificates](stability/) |
| [A shared fractional shift](neighbors/neighbors.pdf) | Stable components for (a + T^u)/(b + T^u) with ℓ = 2, u odd and a power of two between odd constants a > b ≥ 3 | [Files](neighbors/) |
| [Periods of secant components](periods/periods.pdf) | Cyclic quotient, intrinsic degree bound and an exact fixed-sheet test | [Files](periods/) |
| [A sharp cutoff for standard powers](cutoff/cutoff.pdf) | Optimal leading constant 4 and a conditional search in (4t,8t] | [Files](cutoff/) |
| [Two searches for nonstandard APN powers](intervals/intervals.pdf) | Every prime dimension for signed fractions through height 127, and six further collisions in dimensions 1,543 to 2,741 | [Files](intervals/) |
| [Subtracting a moving power of two](subtraction/subtraction.pdf) | All positions for m − 2^b with odd m ≥ 3, including prime n > 32 log₂(2m+16) | [Proof and calculator](subtraction/) |
| [Derivative densities from secants](density/density.pdf) | The complete histogram for fixed formulas and a Poisson limit for two moving blocks | [Files](density/) |
| [The middle interval for two moving blocks](positive/positive.pdf) | All positions for positive odd a,b ≥ 3 when gcd(n,210) = 1 and n > 100 log₂(2a+2b+2) | [Files](positive/) |
| [Quadratic ratios and secant degrees](projective/projective.pdf) | Exact degree for irrational quadratic ratios and stability certificates through height 1,024 | [Files](projective/) |
| [Symmetry of the secant test](orbitals/orbitals.pdf) | Conference matrix obstruction and a density theorem for cycles of components in every fixed order | [Files](orbitals/) |
| [Walsh residues and the APN test](walsh/walsh.pdf) | Formal code distributions, a low-bit inequality and 4,895 exclusions in two valuation ranges | [Files](walsh/) |
| [Negative quadratic ratios](negative/negative.pdf) | Pointwise stability for every negative irrational quadratic ratio with odd constant coefficients | [Files](negative/) |
| [Higher fractional shifts](higher/higher.pdf) | 1,452,955 nonstandard classes in orders three through seven | [Files](higher/) |
| [Shift stability for quadratic ratios](quadratic/quadratic.pdf) | Classification for fixed irrational quadratic ratios with odd constant terms, including the final repeated cases | [Files](quadratic/) |
| [Fractional coefficients on the moving term](fermat/fermat.pdf) | Stability for 1 + (b/q)√2 with either sign of b and reduced odd denominator q > 1 | [Files](fermat/) |
| [Quadratic proof audit](quadratic-audit/) | Signed critical fibers, simultaneous specializations and a short independent certificate | [Checks](quadratic-audit/) |
| [Cyclic grids](grids/grids.pdf) | Two simultaneous specialization tests in every fixed order, including a cubic congruence test | [Files](grids/) |
| [Local intersections](paths/paths.pdf) | Density one for shift stability in every fixed order at least three, with explicit cubic tests | [Files](paths/) |
| [Cubic ratios at a short return](short/short.pdf) | Repeated ramification invariants, including 340 double failures in the earlier box | [Files](short/) |
| [Fixed order five](fifth/fifth.pdf) | Classification of irrational ratios with odd constant coefficients. Gold and Kasami are the exceptions up to inversion | [Proof and 258 collisions](fifth/) |
| [Fixed order four](quartic/quartic.pdf) | Classification of fixed irrational quartic ratios with odd constants. The exceptions are Gold, Kasami, Welch and Niho up to inversion | [Proof and 8,680 collisions](quartic/) |
| [Two quartic planes](planes/planes.pdf) | Common tangent hyperplanes and the two exceptional planes | [Derivations and checks](planes/) |
| [Tied paths](ties/lines.pdf) | Higher variations for the tied order-four families | [Three proofs and algebra checks](ties/) |
| [Two shifts](twostep/twostep.pdf) | A second argument for the contracted family, with a specialization in arbitrary order | [Proof and checks](twostep/) |
| [Order-four reduction](orderfour/orderfour.pdf) | Exact list of failures of the adjacent comparison and dyadic restrictions from translated intersections | [Symbolic checks and samples](orderfour/) |
| [Scaled Kasami differences](scaled/scaled.pdf) | Classification of $1+c(S^2-S)$ for rational two-adic units in every order from four onward | [Proof and derivative checks](scaled/) |
| [High Walsh divisibility](divisibility/divisibility.pdf) | All almost bent powers through odd dimension 39, a quartic family in every odd dimension and a carry criterion for fixed ratios | [Census and 46 collisions](divisibility/) |
| [Walsh census through degree 45](walsh-census/) | High-divisibility units in odd degrees 41, 43 and 45 | [Lists and audit](walsh-census/audit.py) |
| [Short signed relations](relations/) | Reduction to finitely many fixed formulas apart from Gold ratios, under bounded signed relations near the divisibility threshold | [Explicit bounds](relations/bound/) |
| [Signed secant actions](secant-action/) | Binary shift action on a distinguished set of sheets and the doubly transitive case | [Valuation two](secant-action/valuation-two/) |
| [Two-coefficient test](cross/cross.pdf) | A local criterion at every order, including tied shortest paths and zero sums | [7,788 coefficient checks](cross/) |
| [Exceptional lines](lines/lines.pdf) | Connected orders at least five have at most $O_{\ell,\varepsilon}(B^{1+\varepsilon})$ distinct failures of the translated test | [Proof and finite comparisons](lines/) |
| [A shortest cycle of arbitrary order](cycle/cycle.pdf) | Two classifications, including every single moving coefficient with odd numerator and denominator in orders at least three | [Proof and 9,249 collisions](cycle/) |
| [Low Walsh bits](phase/phase.pdf) | Conditional finite-dimensional rank bounds and an obstruction for a single minimizing orbit | [Derivations and checks](phase/) |
| [Classification of fixed cubic ratios](cubic/cubic.pdf) | Complete case split for irrational ratios with odd constants. Gold and Kasami are the exceptions up to inversion | [Calculator and checks](cubic/) |
| [Four equal odd parts](equal/equal.pdf) | Deformations and boundary permutations, including the last seven double failures | [Files](equal/) |
| [Zero sums](zeros/zeros.pdf) | Classification for cubic ratios when at least one critical weight vanishes | [Files](zeros/) |
| [Full return](full/full.pdf) | A failed sum comparison with nonzero link, including 321 residual classes | [Three series checks](full/) |
| [Simultaneous failures](simultaneous/simultaneous.pdf) | A divided difference at two critical divisors | [Files](simultaneous/) |
| [Residual cubic search](residuals/) | 16,686 additional stable ratios including 2,638 double failures | [96,204 records and verifier](residuals/verify.py) |
| [Critical surfaces](tropical/tropical.pdf) | Second proof of cubic density one by specializing to a binomial divisor | [Files](tropical/) |
| [Cubic exceptions to the local test](cubic-search/) | 2,879 further stable classes beyond the earlier box | [17,040 records and verifier](cubic-search/check.py) |

Kaimin Cheng and Jie Hu [prove the single-run classification for all odd degrees](https://arxiv.org/abs/2612.01066v1). The Moore triples and subsequent notes use their cancellation argument for roots of Frobenius.

The drafts have not undergone external peer review. The checksums verify file integrity. The mathematical arguments require separate review. To check a package, enter its directory and run `sha256sum -c SHA256SUMS`, then follow its README with Python assertions enabled.
