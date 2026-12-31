# Dobbertin research inquiries

These drafts extend the [upstream results](../../RESULTS.md). All work here is provisional research with internal proof review and independent computational checks. Dobbertin’s general conjecture remains open.

## Main results

* The [short projection theorem](quartic-short-projection/short.pdf) classifies **every dimension n ≥ 6,400,000**, including even n. For weight four, the APN orbit is Kasami 57 when 3 does not divide n. There are no weight-four APN powers when 3 divides n. A [proof guide](quartic-all-large/) includes an audit of 34 companion papers.
* The [latest prime classification](quartic-ruled-cover/) gives the unique Kasami orbit 57 in all dimensions 2ʲp with j ≥ 0 and p = 1,213 or any prime p ≥ 1,223. One candidate beyond Kasami remains at each of 1,201 and 1,217. The [weighted count](quartic-prime-bound/prime.pdf) and [large-prime classification](quartic-classification/) also cover composite degrees with least prime factor at least 137, degrees at least 40,000 with least prime factor at least 131 and their successive doublings. The [quadratic lift](weight-four-reduction/) also covers all degrees at least 14 with odd part at most 53.
* The [signed-block theorem](signed-blocks/) classifies two signed blocks at every fractional order with a coprime shift. It also gives a uniform test for arbitrary positions in degrees coprime to 210.
* The [odd-offset theorem](offset-all-odd/) handles every fractional Frobenius order. The [binomial classification](binomial-valuations/) handles arbitrary nonzero signed integral coefficients at half Frobenius. The [Welch case](half-frobenius/) explains the component exchange.
* The [rank census](admissible-ranks/) covers all composite degrees from 4 through 24. The [signed-fraction bound](signed-ranks/) and [half-Frobenius moments](half-moments/) give explicit positive proportions of exact double fibers in infinite families.
* The [moving-position rank bound](block-density/) covers odd absolute coefficients at least three of either sign, with explicit distances from the ends and middle in prime degree. The [two-negative-block law](negative-density/) gives both signs, sharp leading proportions and the eventual maximum, including coefficients of absolute value one.
* For two blocks of opposite signs with odd absolute coefficients at least three, the [forward](mixed-block-forward/) and [reverse](mixed-block-reverse/) calculations give the rank bound in both orders. The [sheet sign](mixed-block-flips/), [pair sign](mixed-block-letters/) and [arithmetic shift](mixed-block-shift/) determine the main term of the derivative histogram at fractional order at least three with a coprime positive shift.

The table records the individual steps. Later results strengthen earlier bounds and close some of the cases left open in their original papers.

| Result | Paper | Reproduction | Verified finite coverage |
| --- | --- | --- | --- |
| Odd offsets for every fractional Frobenius order, all derivative moments and rank comparison | [PDF](offset-all-odd/offset.pdf) | [Proof and checks](offset-all-odd/) | 346 witnesses and 28 APN cases |
| Positive odd moving coefficients at half Frobenius, including the two Welch components | [PDF](half-frobenius/half.pdf) | [Proof and checks](half-frobenius/) | 315 witnesses and 36 APN cases |
| Positive odd half-Frobenius binomials with both coefficients at least three | [PDF](binomial-families/positive.pdf) | [Proof and checks](binomial-families/) | 4,916 collisions and 489 APN cases |
| Signed half-Frobenius binomials with one coefficient of absolute value one | [PDF](binomial-signed/signed.pdf) | [Proof and checks](binomial-signed/) | 1,315 collisions and 138 APN cases |
| The weight-four product of two Gold exponents in every dimension | [PDF](weight-four-structured/product.pdf) | [Proof and checks](weight-four-structured/) | 194 collisions and 7 rank-900 matrices |
| Weight-four powers with a bit added to 7 or 13 in every dimension, plus an effective theorem for general fixed non-Gold offsets | [PDF](moving-offset/moving.pdf) | [Proof and checks](moving-offset/) | 737 collisions through degree 171 |
| Composite ranks, exact secant formulas and cubic-character classification | [PDF](admissible-ranks/ranks.pdf) | [Proof and checks](admissible-ranks/) | 26,305 orbit rows and 7 collisions |
| Signed rational exponents, exact double fibers and a Poisson limit for growing coefficients | [PDF](signed-ranks/signed.pdf) | [Proof and checks](signed-ranks/) | 3,043 collisions and 529 APN cases |
| Quadratic lifts and subfield gluing for weight four | [PDF](weight-four-reduction/reduction.pdf) | [Proof and checks](weight-four-reduction/) | 39,867 collisions and 11 periodic state proofs |
| The remaining two-prime support in the gluing theorem | [PDF](quartic-grid/grid.pdf) | [Proof and checks](quartic-grid/) | 88 collisions through degree 1,875 |
| Two independent short congruences for every weight-four APN support in prime degree | [PDF](quartic-prime/prime.pdf) | [Proof and checks](quartic-prime/) | 175 Betti comparisons and 822 Jacobian tests |
| Signed half-Frobenius binomials with both coefficients of absolute value at least three | [PDF](binomial-general/general.pdf) | [Proof and checks](binomial-general/) | 2,583 collisions and 231 APN cases |
| Four-term arithmetic progressions in the support | [PDF](quartic-progressions/progressions.pdf) | [Proof and checks](quartic-progressions/) | 196 collisions and 19,503 degree lists |
| One-parameter weight-four supports with four distinct slopes | [PDF](quartic-lines/lines.pdf) | [Proof and checks](quartic-lines/) | 4,455 approximation boxes, 33,990 paths and 14 full Jacobians |
| Fixed paired coefficients, including equal and unequal Gold pairs | [PDF](quartic-pairs/pairs.pdf) | [Proof and checks](quartic-pairs/) | 1 overlap witness, 3,204 triangles and 2,040 degree lists |
| Three slopes with one fixed rational gap | [PDF](quartic-three-slopes/three.pdf) | [Proof and checks](quartic-three-slopes/) | 1,860 approximation boxes, 177,120 characters and 72 Jacobian tests |
| Two slopes and a finite decision theorem in prime degree | [PDF](quartic-two-slopes/two.pdf) | [Proof and checks](quartic-two-slopes/) | 1,200 determinants, 108 Betti series and 300 Jacobian tests |
| Weight four in degrees whose prime factors all exceed `2^1024` | [PDF](quartic-rough/rough.pdf) | [Proof and checks](quartic-rough/) | 51,360 Ramanujan sums, 715 unit approximations and 15,368 reductions |
| Moving positions over subfields of odd prime index | [PDF](quartic-torsion/torsion.pdf) | [Proof and checks](quartic-torsion/) | 75 Betti series, 386 shift actions, 460 Jacobian tests and 364,192 equations |
| Half-Frobenius binomials with arbitrary nonzero signed integer coefficients | [PDF](binomial-valuations/valuations.pdf) | [Proof and checks](binomial-valuations/) | 4,284 collisions and 420 APN cases for 192 additional pairs |
| A finite test for the weight-four classification in every degree | [PDF](quartic-decision/decision.pdf) | [Proof and checks](quartic-decision/) | 1,984 Betti bounds, 172,584 cycle actions and 79,280 finite-field inputs |
| Denominator restrictions on fixed rational weight-four templates | [PDF](quartic-fixed/fixed.pdf) | [Proof and checks](quartic-fixed/) | 900 Betti series, 2,080 exit graphs, 231 Jacobian checks and 6,084 minors |
| Classification for two unequal Gold gaps in every sufficiently large degree | [PDF](quartic-unequal/unequal.pdf) | [Proof and checks](quartic-unequal/) | 7,821 conjugate collisions, 196,896 shifts and 1,275 Betti bounds |
| Distinct numerator residues for rational templates in weight four | [PDF](quartic-distinct/distinct.pdf) | [Proof and checks](quartic-distinct/) | 6,192 character tests, 78,960 exit matrices and 336 Jacobians |
| A cyclic trace bound for singular intersections and four-term progressions | [PDF](quartic-cycle-bound/cycle.pdf) | [Proof and checks](quartic-cycle-bound/) | 125 exclusions by 605 comparisons of 119 multidegrees |
| Uniform denominator bounds for rational weight-four supports | [PDF](quartic-repeated/repeated.pdf) | [Proof and checks](quartic-repeated/) | 900 Betti lists, 14,989 pairs, 4,267 triples and 255 Jacobians |
| A numerator bound, all denominators 2 through 7 and the two-residue case | [PDF](quartic-infinity/infinity.pdf) | [Proof and checks](quartic-infinity/) | 86,750,827 normalized triples, 28 path certificates and 21 curve specializations |
| A mixed-volume bound for equations with separate inputs | [PDF](quartic-zonotope/boxes.pdf) | [Proof and checks](quartic-zonotope/) | 6 new progression exclusions and 403,634 nonzero minors |
| Shortest paths for templates with three numerator residues | [PDF](quartic-geodesics/geodesics.pdf) | [Proof and checks](quartic-geodesics/) | 14 lattice shapes, 134,195 directions and 576 finite-field comparisons |
| Exclusion of all rational templates with repeated residues and reduced denominator above one | [PDF](quartic-three-residue/three.pdf) | [Proof and checks](quartic-three-residue/) | 6,837,321 candidates, 53 paths, 22 junctions and 18,902 coefficient checks |
| Vertical cuts in the cyclic trace bound for progressions | [PDF](quartic-vertical/vertical.pdf) | [Proof and checks](quartic-vertical/) | 7 additional exclusions and 845,986 nonzero minors |
| All derivative moments for odd moving coefficients at half Frobenius | [PDF](half-moments/moments.pdf) | [Proof and checks](half-moments/) | 595 multiplication traces, 5,432 Betti series, 98 distributions and 14 threshold rows |
| Two residue classes and character independence for four distinct residues | [PDF](quartic-nonsidon/windows.pdf) | [Proof and checks](quartic-nonsidon/) | 4,006,980 support selections, 9,544 character matrices and 2,352 Jacobians |
| Shortest paths with four Sidon residues | [PDF](quartic-paths/paths.pdf) | [Proof and checks](quartic-paths/) | 5,984 chain bounds, 460,303 grid cases, 15,607 directions and 112 determinants |
| Four distinct residues through denominator 128 and reduction to three multiples | [PDF](quartic-four-residue/four.pdf) | [Proof and checks](quartic-four-residue/) | 601,811 gap pairs, 2,899 candidates, 562 torus paths and 15,184 schedules |
| Exclusion of all remaining large denominators in weight four | [PDF](quartic-double-step/double.pdf) | [Proof and checks](quartic-double-step/) | 302,475 triples of parameters, 17,919,169 directions and 987 Jacobians |
| Perverse point count on the full derivative fiber square, with excess components allowed | [PDF](quartic-count/count.pdf) | [Proof and checks](quartic-count/) | 7 exact volume bounds, 1,440 series checks and 4,004 monomial determinants |
| Classification of all weight-four supports in large prime degrees, rough composite degrees and their doublings | [PDF](quartic-classification/classification.pdf) | [Proof and checks](quartic-classification/) | 652,050 projections, 672 torsion checks and a 25-package audit |
| Kasami 57 over extensions of arbitrary index p ≥ 2 | [PDF](quartic-kasami-lifts/lifts.pdf) | [Proof and checks](quartic-kasami-lifts/) | 255 exact cutoffs, 89,976 configurations and 150,544 colorings |
| A local branch for paired positions and three of the six splittings of cubic powers | [PDF](quartic-lift-pairs/liftpairs.pdf) | [Proof and checks](quartic-lift-pairs/) | 165 Betti comparisons, 80,036 shifts and 1,800 initial forms |
| A positive and negative approximation test for an adjacent carry over a subfield | [PDF](quartic-lift-single/single.pdf) | [Proof and checks](quartic-lift-single/) | 144 Betti checks, 2,475 initial forms, 7,461 cycles and 5,268 differentials |
| Two splittings of the cubic Kasami support in odd prime index | [PDF](quartic-split-lifts/split.pdf) | [Proof and checks](quartic-split-lifts/) | 254 cutoffs, 430 tangent cones and 2,354 trinomials |
| Three positions over one subfield residue and the fourth over its successor | [PDF](quartic-triple-rise/triple.pdf) | [Proof and checks](quartic-triple-rise/) | 159,240 certificates and 318,480 Jacobian tests through index 113,401 |
| The small-index exceptions for three coincident positions | [PDF](quartic-lift-triples/triples.pdf) | [Proof and checks](quartic-lift-triples/) | 30 line factorizations, 810 determinants and 1,228 relabelings |
| A uniform short-relation theorem for lifts of Gold powers | [PDF](quartic-approximation/approx.pdf) | [Proof and checks](quartic-approximation/) | 3 exhaustive sieve bounds, 1,500 endpoint checks and 18,633 lattice tests |
| Splitting the middle Welch bit in odd prime index through 151 | [PDF](quartic-welch-split/welch.pdf) | [Proof and checks](quartic-welch-split/) | 41,290 certificates, 79,132 endpoints, 4,878 Betti coefficients |
| Weight four in all sufficiently large dimensions, with no restriction on the prime factors | [PDF](quartic-all-large/large.pdf) | [Proof and checks](quartic-all-large/) | 8,590 possible orders and 26,618,744 simultaneous label changes |
| Weighted degree bound and a smaller prime cutoff | [PDF](quartic-prime-bound/prime.pdf) | [Proof and checks](quartic-prime-bound/) | 400 exact coefficient bounds, 2,048 triangles and 65 unbounded rectangles |
| Smaller uniform cutoff by subfield projection and simultaneous approximation | [PDF](quartic-projection/projection.pdf) | [Proof and checks](quartic-projection/) | 1,643 ratios, 795,924 multiplier windows, 360,000 signed subfield examples |
| Quotient of the second difference for four-term progressions | [PDF](quartic-prog-algebra/progressions.pdf) | [Proof and checks](quartic-prog-algebra/) | 11 collisions through degree 97 and 12,480 identity checks |
| Weighted point counts for lifts with two coincident positions | [PDF](quartic-weighted-lifts/weighted.pdf) | [Proof and checks](quartic-weighted-lifts/) | 250,560 matrices over the field of order four, 893,952 zero patterns and 1,524 exponent matrices |
| A square coefficient in the progression trace calculation | [PDF](quartic-progression-slices/slices.pdf) | [Proof and checks](quartic-progression-slices/) | 16 exact moments and 30,880 nonzero minors |
| Signed binomials at all fractional orders and an arbitrary-position test | [PDF](signed-blocks/blocks.pdf) | [Proof and checks](signed-blocks/) | 24 complete order-three classifications, 796 collisions and 46 APN cases |
| Joint powers in a cyclic trace bound | [PDF](quartic-progression-powers/powers.pdf) | [Proof and checks](quartic-progression-powers/) | 5 analytic exclusions and 2,249,174 nonzero minors |
| Fourth moments for four positions | [PDF](quartic-dyadic/dyadic.pdf) | [Proof and checks](quartic-dyadic/) | 11,336,395 boxes, 1,318,911 exact tests and 1,997 witnesses |
| Short projections of four positions | [PDF](quartic-short-projection/short.pdf) | [Proof and checks](quartic-short-projection/) | 1,929,089 dyadic boxes, 1,969 grid minima and 288 signed slopes |
| Inertia for two blocks of opposite signs | [PDF](mixed-block-density/mixed.pdf) | [Proof and checks](mixed-block-density/) | 4 polynomial certificates, 12,150 signed settings and 916 local checks |
| A negative initial block and a positive moving block | [PDF](mixed-block-reverse/reverse.pdf) | [Proof and checks](mixed-block-reverse/) | 12 rows of thresholds, 6,075 different estimates |
| Full derivative law and maximum for two negative blocks | [PDF](negative-density/density.pdf) | [Proof and checks](negative-density/) | 16 complete histograms and 5 nine-pair fibers |
| Rank comparison for two moving blocks of either sign | [PDF](block-density/rank.pdf) | [Proof and checks](block-density/) | 3,638 lattice certificates, 84,480 signed settings and 3,408 degree series |
| Contractions along a path for four positions | [PDF](quartic-prime-sharpening/sharpen.pdf) | [Proof and checks](quartic-prime-sharpening/) | 13,493,513 boxes, 6,067 scalar comparisons and 71 path certificates |
| A positive initial block and a negative moving block | [PDF](mixed-block-forward/forward.pdf) | [Proof and checks](mixed-block-forward/) | 13,883 settings for the ramification comparison |
| Geometric and arithmetic signs on ordered solutions for opposite signs | [PDF](mixed-block-flips/flips.pdf) | [Proof and checks](mixed-block-flips/) | 3,004 coefficient comparisons, 6 Pell cases and 56,619 infinity factors |
| Geometric sign on translation pairs and the last two derivative moments | [PDF](mixed-block-letters/letters.pdf) | [Proof and checks](mixed-block-letters/) | 10 series records, 1,632 quadratic transfers and 110,592 threshold checks |
| Arithmetic sign on translation pairs when the geometric sign is trivial | [PDF](mixed-block-shift/shift.pdf) | [Proof and checks](mixed-block-shift/) | 10 fibers with 20,636 translation pairs |
| Short geometric sign tests at shifts two and four | [PDF](mixed-block-transfer/transfer.pdf) | [Proof and checks](mixed-block-transfer/) | 11,869 comparison rows, including the Pell cases |
| Projective torus bound for four positions and the progression at (89,12) | [PDF](quartic-toric/toric.pdf) | [Proof and checks](quartic-toric/) | 14,923,418 mixed cells in the independent subdivision |
| Three-state bound for the remaining class at 1,439 | [PDF](quartic-toric-bound/bound.pdf) | [Proof and checks](quartic-toric-bound/) | 3 integer matrices for denominator 75 |
| Three linear forms per row and the remaining class at 1,409 | [PDF](quartic-arrangement/arrangement.pdf) | [Proof and checks](quartic-arrangement/) | 3 integer matrices giving 186 external changes of basis |
| A cut adapted to three powers at 1,367 and 1,291 | [PDF](quartic-marked/marked.pdf) | [Proof and checks](quartic-marked/) | 424 edge matrices and one nine-state transformation |
| Weight four for primes from 1,291 and their doublings | [PDF](quartic-prime-cover/cover.pdf) | [Proof and checks](quartic-prime-cover/) | 10,778,425 cubes, 4,610,543 points and 59,910 signed cases |
| Characteristic cycles for four positions | [PDF](quartic-depth/depth.pdf) | [Proof and checks](quartic-depth/) | 216 row identities, 600 exceptional contributions and 2 supports at 1,289 |
| Weight four for primes from 1,231 and their doublings | [PDF](quartic-depth-cover/cover.pdf) | [Proof and checks](quartic-depth-cover/) | 12,052,649 cubes, 3,443,811 points and 101,753 signed cases |
| A single cut on a ruled surface and an exclusion at 1,229 | [PDF](quartic-ruled/ruled.pdf) | [Proof and checks](quartic-ruled/) | 352 matrices and 726 ruled-surface comparisons |
| Weight four at prime 1,213, at every prime from 1,223 and at their doublings | [PDF](quartic-ruled-cover/cover.pdf) | [Proof and checks](quartic-ruled-cover/) | 12,770,433 cubes, 2,282,612 points and 115,218 signed cases, with 2 unresolved |

Among positive odd half-Frobenius coefficients, only (1,1) and (1,3) give APN powers in unbounded odd degrees. The positive tables cover all odd coefficients through 31. The signed unit table runs through 21. For odd signed coefficients with one of absolute value one and at least one negative, precisely 3−T and −1+T are APN in unbounded odd degrees, where T is the half Frobenius. The powers with offsets 7 and 11 and the half-Frobenius power with moving coefficient 5 are each APN in precisely the odd dimensions 5 and 7, starting at dimension 3.

The product and moving-offset papers cover all three proposed structured families. In degrees at least 14 their only APN case is a rotation of 57, attained by adding a bit at position n−3 to 7 when 3 does not divide n. The moving-offset appendix extends the exclusion to every fixed odd non-Gold coefficient greater than one, with an explicit bound and a finite test for surviving signed shifts.

The signed-fraction theorem gives W < 0.383q and more than q/40 exact double fibers when √q ≥ 64N³, with N and the coefficient restrictions in the [paper](signed-ranks/signed.pdf). If the larger coefficient grows and the product has logarithm o(n), the same theorem’s classes have a Poisson limit of mean 1/2.

A weight-four APN support in degree 2m, m ≥ 14, has four distinct positions modulo m. A reduction to the Kasami support lifts only to that same support up to rotation. This proves the classification whenever the degree is at least 14 and its odd part is at most 53. It reduces the general weight-four problem to odd degrees ≥ 55. The subfield theorem isolates one extra support shape in gluing from two prime-index subfields.

For distinct odd primes p,q and n = pqh, the remaining support {0,1,u,v} with u and v of orders p and q is excluded whenever h ≥ 9pq. For p = 3 and q = 5 it is excluded for every h.

In prime degree n, at most O(n) ordered triples of positions can be APN. After translating one bit to zero, two independent congruences of coefficient size at most 16,384 are necessary. This reduces the search in large prime degrees to finitely many families with one free position.

Combining the five half-Frobenius results gives a dichotomy for all fixed odd signed coefficients a,b. Precisely 1+T, 1+3T, −1+T and 3−T are APN in unbounded odd dimensions. The final signed supplement treats all 108 pairs with both absolute values between 3 and 13 and at least one minus sign.

For a support {0,t,2t,3t}, all composite degrees n ≥ 4 are excluded. Outside the first paper’s [229 remaining pairs](quartic-progressions/remaining.csv), all with n prime between 67 and 173, the only APN cases are unit shifts in degrees 5 and 7. The list records gaps in the proof, with no assertion of APN.

When all four positions move at distinct rates, APN requires the parameter to be a fixed rational from an effectively bounded list. Together with the congruence theorem, this gives at least one bounded rational difference between two positions in every weight-four APN support of sufficiently large prime degree.

For paired Gold exponents with fixed gaps r and s, the shift is restricted to an explicit finite list in large prime degree. For equal gaps r ≥ 2 and n > 25(10+5r), the APN shifts are exactly zero modulo n with gcd(r,n) = 1. The paired-coefficient paper also treats unequal odd fixed coefficients greater than one in composite degree.

For three distinct slopes among the four positions the same conclusion on the parameter holds for every fixed nonzero rational gap, with an explicit bound of 2²⁴H⁷ in terms of the denominator and coefficient ranges.

The two-slope proof closes the reduction to a fixed finite list. In every prime degree n > 2²³⁵ all weight-four APN supports up to translation have the form {0,u/e,v/e,w/e} with 0 < u < v < w ≤ 2²⁶⁶ and 1 ≤ e ≤ 2²⁶⁴, n ∤ e. The list of APN orbits is constant at all primes above `2^(2^271)`. This test is theoretical. The later [classification](quartic-classification/) identifies the eventual list as the single Kasami orbit 57.

The rational list also covers degrees all of whose prime factors exceed `2^1024`. A Kasami match on any subfield of degree greater than one lifts to the full degree in this range. The proof gives a separate approximation theorem with no restriction on the prime factors.

For odd n = pm with p prime, two carries modulo m leave two shapes with a free shift t. Both satisfy a + bt ≡ 0 modulo n for bounded integers a,b whenever the support is APN. The bound depends only on p and the proof allows p to divide m.

All fixed half-Frobenius binomials with nonzero integer coefficients are now covered. Reduce by output Frobenius to a + 2ᵏbT with a,b odd. For k ≥ 1 only (a,b) = (1,1) and (1+2^(2k+1),−1) persist, and both work exactly for gcd(n,2k+1) = 1 in odd dimensions n ≥ 3. For k = 0 the two additional persistent pairs are (1,3) and (−1,1).

The **all-degree decision theorem** reduces the entire predicted weight-four classification for n ≥ 14 to a finite test in odd degrees. It allows common factors of the denominator and n and treats singular intersection strata. The theoretical upper bound is far beyond enumeration. The test remains unexecuted.

For normalized numerators 0 < u₁ < u₂ < u₃ with common denominator e coprime to n and n > 14e + 6u₃, an APN support requires e ≤ 2¹⁰⁸ or some pairwise difference of reduced denominator at most 64. A sharper threshold applies in the absence of short ratios.

For unequal positive gaps r,s and n > 36(10+5 max(r,s)), the only APN support with four distinct positions {0,r,t,t+s} is the usual Kasami orbit when 3 does not divide n. The paper also classifies the shifts with overlaps and proves a separate criterion for collisions between conjugates outside the quadratic subfield in the stated ranges.

Under the hypotheses of the denominator theorem, a denominator greater than 2¹⁰⁸ forces an integral difference between two positions. This sharpens the earlier restriction to a difference of denominator at most 64.

The cyclic trace estimate excludes 125 of the 229 progression pairs from the first paper. Its [104 remaining pairs](quartic-cycle-bound/remaining.csv) are in prime degrees 67 to 127. Each exclusion uses a single coefficient in the block degrees. The verifier computes these coefficients independently in a truncated polynomial ring.

The repeated-residue paper gives e ≤ 2³⁶ for every normalized APN template with gcd(n,e) = 1 and n > 14e + 6u₃. For one, two or three distinct residues among 0,u₁,u₂,u₃ modulo e the respective bounds are 1, 6 and 98,571.

For e ≥ 2, gcd(n,e) = 1 and n > 14e + 6u₃, the paper on points at infinity proves that an APN support must have u₃ ≤ e + 6e(7 + 3 log₂ e). It excludes every normalized template for e = 2 through 7. Combined with the denominator bounds, it excludes all templates using exactly two numerator residues.

The mixed-volume calculation removes six further progression pairs from the 104 listed by the cyclic estimate. The steps are 9 and 10 in degree 83, 28 in degree 101, 10 and 47 in degree 107, and 51 in degree 113, together with their negatives.

Under the same size and coprimality hypotheses, the shortest-path argument reduces the upper bound on e in the three-residue case from 98,571 to 24.

The classification of the remaining three-residue templates for e = 8 through 24 completes the repeated-residue argument. Every APN support of normalized rational positions with e ≥ 2, gcd(n,e) = 1 and n > 14e + 6u₃ must have four distinct residues modulo e.

Cutting just the first input excludes seven more progression pairs. Together the three cyclic trace calculations leave 91 of the original 229 pairs, all in prime degrees from 67 through 113, before additional direct searches.

For 1 + mT at half Frobenius with odd m ≥ 5, the geometric action on the m² pairs is alternating exactly when m+1 is a power of two and symmetric otherwise. The action on representatives gives the sharp eventual maximum fiber, all binomial moments and the limiting rank. For m = 5 there is a short bound W < 0.39q at all odd n ≥ 41, with more than q/24 exact double fibers for odd n ≥ 43.

The two-class theorem excludes any normalized template occupying exactly two classes modulo a divisor of e at least 9 under the same size and coprimality hypotheses. For e > 72 the character calculation handles repeated differences using disjoint windows, with only the two-class and arithmetic-progression exceptions already excluded.

If all twelve ordered differences of the four numerators are distinct modulo e, an APN support requires e ≤ 352 whenever gcd(e,n) = 1 and n > 14e + 6u₃. The proof includes the cases where different paths tie and where one positive numerator is a sum of smaller ones.

The four-residue sweep excludes every normalized denominator from 2 through 128 when gcd(e,n) = 1 and n > 14e + 6u₃. At larger denominators, APN would require gcd(e,u₁) = 1 and u₂ equal to 2u₁, 3u₁ or 4u₁. This uses the additive chart to compare components as sets of active ratios change.

The unit-step theorem and the finite four-residue sweep together exclude every normalized rational template with e ≥ 2, gcd(n,e) = 1 and n > 14e + 6u₃. The two- and three-residue arguments supply the repeated cases. For four distinct residues, the new argument excludes e > 72, overlapping the finite result through 128.

The fiber-square count gives a sufficiently small coprime compression for every support in prime degrees at least 7687 and composite degrees with least prime factor at least 157. The error bound uses the squaring and collision equations alone. A separate argument must supply a stable component away from the two trivial sections.

The classification uses auxiliary primes to prove that every fixed reduced rational support except the integral Kasami pattern has the extra geometric component. The new count then gives the classification in prime degrees at least 7687. In every degree n ≥ 24649 a hypothetical exception must pass through a lift of odd prime index at most 151 over a subfield of degree at least n/156.

A lift of the four distinct Kasami positions modulo m in degree pm is APN for m ≥ 24p only when the original support was already Kasami up to translation and 3 does not divide pm. The sharper table uses a plane curve after projection, including m ≥ 117 at index five and m ≥ 164 at index seven.

For odd extension index p, the paired-position theorem gives a signed test for two pairs and treats three specific lifts of three-bit powers. It allows nonunit approximating multipliers. At index three the sufficient strict bounds on the subfield degree for these three lifts are 97, 138 and 152.

For four positions 0, Am, 1 + Bm and t in degree pm with odd p and A coprime to p, either sign of a short relation lt ≡ ±r modulo m now gives an exclusion with explicit costs. The negative orientation uses a chart at infinity and checks the missing differentials after taking purely inseparable roots.

For odd prime index p, splitting the middle or last bit of {0,2,3} into two copies of its predecessor cannot give an APN lift when the subfield degree is at least 15p. Together with the paired-position calculation this covers all three splittings of the cubic Kasami support for subfield degree greater than 39p.

For three coincident residues with the last position one step ahead, two smooth points specialize from different irreducible families and lie on a common component. The certificate set covers prime, prime-power and two-prime index ranges with 17 explicit omissions. The strict bound on the subfield degree is eight times the extension index.

The small-index calculation handles all 17 omitted orbits in the previous two-site theorem. Together the two papers exclude every threefold lift over one residue with the fourth bit over its successor when the extension index is an odd prime at most 151 and the base degree exceeds eight times the index. They also cover the specified prime-power and two-prime lifts.

For odd index p between 3 and 127 and subfield degree m ≥ 1,920,000,000, the short-relation theorem excludes the two-pair lift with unit differences. In the adjacent case the remaining position must have additive order at most 5p modulo m. The proof allows even m and common factors of p and m.

The remaining Welch splitting is excluded for odd base degree m ≥ 33p over odd primes p ≤ 151, including primes dividing m. The proof treats singular endpoints by local irreducibility. With the earlier paired-position result this accounts for every splitting of the Welch support in this prime range for m > 63p.

The first uniform weight-four theorem combines the prime-index lift results and the volume argument without any inductive assumption on subfields. For a complete classification in all degrees n ≥ 14 it suffices to check the odd degrees from 55 to 249,999,999,999 outside the proven ranges. The residual test has not been executed.

The weighted count on the derivative fiber square sharpens the classification to every prime degree at least 3,989 and every composite degree with least prime divisor at least 137. It also covers degrees at least 40,000 with least prime divisor at least 131. All three results extend to successive doublings.

The projection argument reduces the sufficient cutoff to 33,000,000 with no prime factor restrictions. For a full classification starting at 14, only odd degrees from 55 to 32,999,999 outside the established ranges still need consideration. In particular the remaining prime degrees are below 3,989.

The second-difference calculation gives two trace conditions on a quotient equation for an arithmetic progression in any dimension. Its [11 witnesses](quartic-prog-algebra/witnesses.csv) exclude further pairs on the list after the vertical cuts, including three in degree 89 and one in degree 97.

For two pairs and an adjacent carry, respectively, the common-factor bounds improve to p d (10.455 |l| + 4 |r|) and p d (12.115 |l| + 4 |r|), where l t ≡ r modulo m and d = gcd(l,m). The subfield projection of the preceding paper removes the part of d coprime to a prime index p.

Retaining the square coefficients at one row excludes the four-term arithmetic progression with degree 97 and step 22. The bound 387,692,311,118,271 has square strictly less than 2⁹⁷. The two independent calculations produce the same table of 16 moments.

For every order ℓ ≥ 3 and shift u coprime to ℓ, the signed two-term formula a + bTᵘ with nonzero odd a,b has a stable collision component except at (1,1). For arbitrary moving positions and gcd(n,210) = 1, the proof gives a necessary and sufficient APN test above 32 log₂(√8 M), where M = max(a,−3a) + max(b,−3b).

Keeping the common power of both lower terms excludes the progression steps 18 and 37 in degree 97, 16 and 19 in degree 103, and 23 in degree 107. All five inequalities hold after exact integer squaring.

The fourth-moment estimate lowers the prime threshold to 1,471 and gives two smaller coefficients, 9.4375 and 10.726, in the lift estimates. The final six supports in the covering argument use weighted contractions verified entirely with integers.

Using a multiplier at most 98 and treating the remaining prime indices individually proves the weight-four classification for every degree at least 6,400,000. The largest product in the last lifting estimate is 6,385,729 at index 19.

For opposite signs and odd absolute coefficients at least three, in fractional order at least three with coprime positive shift, every connected component of the inertia supports contains at least five translation pairs and exceeds the local index by at least two. A gonality argument handles long paths for index two.

For −B + A·2ᵗ with odd A,B ≥ 3 and ℓt ≡ u modulo n, ℓ ≥ 3, u ≥ 1 and both u and n coprime to ℓ, the geometric action is transitive on ordered sheets above distinct translation pairs. The resulting moment identities give a rank coefficient at most 28673/90720 and a Poisson limit when the sheet count tends to infinity with u + ℓ log₂(A+B) = o(n).

For −A − B·2ᵗ, including A or B equal to one, the negative-block paper determines both permutation signs, the limiting histogram and the eventual maximum at every order ℓ ≥ 3 and coprime positive shift. The sharp leading bounds are 45877/145152 above the odd proportion and 10869/143360 below the exact double proportion. Both are attained for A = B = u = 1, ℓ = 3. The first degree with nine pairs in one fiber there is 28.

For a + b·2ᵗ with odd absolute coefficients at least three, put α = log₂(1536 (|a|+|b|)⁴). In a prime degree n ≥ 27α, if t and 2t are both at distance at least 4α from multiples of n, then W < 0.35·2ⁿ < 0.39·2ⁿ < W(15). The proof counts within each connected component of the inertia supports and also gives a sufficient comparison test for composite degrees.

The [path bound](quartic-prime-sharpening/) left two possible additional translation classes at primes from 1,409. The [torus bound](quartic-toric-bound/) excludes {0,329,464,828} at 1,439. The [three-form calculation](quartic-arrangement/) excludes −{0,50,396,459} at 1,409. For four-term progressions the [projective torus calculation](quartic-toric/) also excludes 7t ≡ ±5 modulo n for n ≥ 89 coprime to 7. Its independent mixed-volume sum is 18,575,470,885,291.

The [marked cut](quartic-marked/), [characteristic cycle](quartic-depth/) and [ruled surface](quartic-ruled/) give successive prime thresholds of [1,291](quartic-prime-cover/), [1,231](quartic-depth-cover/) and [1,223](quartic-ruled-cover/). The final subdivision also settles 1,213. Among primes p ≥ 1,201 the two unresolved classes up to translation are −{0,89,101,335} modulo 1,201 and {0,141,153,636} modulo 1,217. In their successive doublings any additional APN support must reduce to the corresponding class.

In the opposite-sign results, write ℓt ≡ u modulo n, with ℓ ≥ 3, u ≥ 1, n ≥ ℓ and both u and n coprime to ℓ. The forward order A − B·2ᵗ now has the same bound 28673/90720 on the leading rank coefficient as the reverse order. The two signs determine the last two normalized moments and give a main term of period dividing two. The [short sign tests](mixed-block-transfer/) cover the paper’s cases at q = 2 and q = 4 through D = 2047, and at ℓ = 3 without that size restriction. The general local procedure may require symbolic elimination. The programs check the stated finite calculations.

The [initial synthesis](00-frontier-synthesis-and-attack-map.md) and [diagnostic code](code/) record the starting point. The proposed Poisson ceiling in that synthesis is false. In the odd-offset paper, the coefficient for offset 3 at order two is 77/240. In twice-prime degrees a cubic character gives the larger limiting ratio 1501/4374. The general comparison outside single runs, the full weight-four classification and the stable-component question for general fractional Frobenius templates remain open.
