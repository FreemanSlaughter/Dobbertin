# Guide to the results

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

**Dobbertin’s conjecture remains open.** The question is whether every almost perfect nonlinear (APN) power belongs, up to rotation and inversion when defined, to the Gold, Kasami, Welch, Niho, inverse or Dobbertin families. The drafts here give proofs for several classes. They have not undergone external peer review. The computational certificates verify finite steps in the proofs.

## From the two Moore manuscripts to the current results

The two manuscripts are *Two families of APN exponents and one Moore code* and *APN power functions and Moore exponent sets*. The numbering below distinguishes them. The research notes in this repository record successive stages and retain their original statements of open problems.

| Question | Current result in these drafts | Where to check |
| --- | --- | --- |
| Does affine dilation preserve the entire kernel distribution for all supports? Conjecture 6 in the first manuscript and Conjecture 5 in the second | False. At $n=17$ the maximum nonzero nullity drops from 6 to 5 under $S=\{0,2,5,13\}\mapsto 8S+1=\{0,1,3,7\}$. Both supports fail the Moore condition. | [Counterexample and independent census](affine-counterexample/) |
| What about triples? Conjecture 15 in the first manuscript | The full distribution is invariant for triples in every dimension over any finite base field. This implies the stated binary point-count identity. | [All triples, Theorem 1 and Corollary 7](all-triples/affine.pdf) |
| Which binary Moore triples exist? | Exactly the three-term progressions with step coprime to the dimension. This also classifies their complementary supports. | [All triples, Corollary 8](all-triples/affine.pdf) |
| Which powers of binary weight three are APN? Theorem 44 in the first manuscript gives the polar criterion. | For $n\ge3$, exactly the rotations of $13$ and $2^{(n-1)/2}+3$ in odd dimensions $n\ge5$. | [Weight-three classification, Theorem 1](cubic-classification/classification.pdf) and [checks](cubic-classification/) |
| Does the progression sum satisfy $\Sigma_b=\mathcal K-1$? Conjecture 61 in the first manuscript | The identity holds for the coprime steps in odd degree. The same argument proves the permutation property in Observation 15 of the second manuscript. | [Progressions](dickson/) and [joint trace distributions](jacobi/) |
| Are the six candidate single-run ranks equal? | In prime degree at least 83 the six lengths $4,-3,1/4,-1/3,4/3,3/4$ modulo $n$ tie for the largest rank among non-APN single runs. The gap to every other non-APN run exceeds $2^n/10000$. | [Spectral curves, Sections 7 and 8](spectral/spectral.pdf) |

The single-run APN classification itself is independently known. Kaimin Cheng and Jie Hu [give the odd-degree proof](https://arxiv.org/abs/2612.01066v1) and cite Göloğlu’s even-degree result. [Report V](report-V/) contains a separate argument. No priority claim is intended.

## Why the two questions about triples differ

For a support $S$, the Moore problem asks how large a kernel a nonzero linearized polynomial supported on $S$ can have. The APN problem concerns the power with exponent $\sum_{i\in S}2^i$. Those two questions use different equations. The affine symmetry of the first problem does not imply affine symmetry of the second.

The [all-triples proof](all-triples/) gives a matrix presentation on a torus. Its determinant has a triangular Newton polygon. The three sides define filtrations of the space of sections on the torus. The Frobenius condition forces each step to change the order at exactly one boundary point. This is why noninvertible differences between positions can be handled, even when the boundary is singular. Tensoring by a line bundle then compares two generators while preserving the fiber dimension.

The [weight-three proof](cubic-classification/) has to solve an inhomogeneous equation. It uses the affine action on the solution space after marking the plane of two homogeneous solutions. A finite cyclic index records tied positions when the short multiplier shares a factor with the dimension. The error in the fixed point estimate then depends on that common factor. The proof includes this loss. The induction uses compatibility of the two possible positive patterns on overlapping subfields.

## Other families and the general problem

* [Ratios of Gold exponents](gold-duality/) are classified in every odd degree. For $n\ge3$ odd, the power $(2^b+1)/(2^a+1)$ is APN exactly when at least one of $a,b$ is a unit modulo $n$ and either an index is zero or one is congruent to plus or minus three times the other.
* [Fractional Frobenius exponents](templates/) give a way to look for entire families. Fix $\ell,P,Q$ as in that paper, take $e=\ell^{-1}\bmod n$ and consider $P(2^e)/Q(2^e)$. For large $n$ coprime to $\ell$, failure, including a nonunit denominator, is equivalent to divisibility by one of finitely many integers. The classifier in this directory tests agreement with the standard families. For the example $13+2^{(n+1)/2}$, the only APN odd dimensions $n\ge3$ are 3, 5 and 7.
* [Moore sets at fixed cardinality](moore-triples/triples.pdf) are classified for sufficiently large primes at each fixed size $k\ge3$, with a sufficient bound $n>(18k)^k$. This is a result about linearized polynomial codes.
* [Small fields and stable components](secants/) gives a bound on the product of all bad odd prime dimensions in the absence of a stable component. This forces a counterexample in a prime interval linear in the formula size if a nonstandard formula has no stable component. All 11,106 nonstandard representatives in the four specified coefficient ranges have a stable component.
* [A moving binary position](moving/) extends the stable component theorem to all odd m > 1 and positive a coprime to ℓ ≥ 2 for P = m + T^a. A multiple critical fiber occurs at m = 91, a = 13 and ℓ = 2. The proof treats it by primitivity and excludes that formula in every odd dimension from 151 on.
* [Every position of one moving bit](positions/) proves the reverse-shift theorem and combines both signs using the nine residues 0, b, …, 8b. For odd m ≥ 3, gcd(n,210) = 1 and n > 100 log₂(2m+4), every APN exponent m + 2^b is Gold, Kasami or Welch up to rotation. The paper gives necessary and sufficient tests.
* [Two moving blocks](blocks/) handles arbitrary odd coefficients a,b ≥ 3, including common factors, when ℓ ≥ 3 and k is a positive unit modulo ℓ. For ℓ = 2 the proof has additional hypotheses. The six-point critical fiber of 5 + 3√2 illustrates why.
* [The local test](poles/) certifies a + bT^k for ℓ = 2, all odd a,b from 3 through 255 and odd k from 1 through 13. For a,b through 15 it covers all positive odd k. For arbitrary odd a,b ≥ 3 with gcd(n,210) = 1 and n > 100 log₂(2a+2b+2), any new APN power a + b·2^t must satisfy |2t−n| ≤ 2 log₂(8(a+b−1)(a+b+1)²).
* [Signed shifts](signed/) proves stability for T^u − r and 1 − rT^u when r ≥ 3 is odd, ℓ ≥ 2 and u > 0 is coprime to ℓ. For gcd(n,210) = 1 and n > 100 log₂(6r+4), every APN power 2^b − r is inverse, Gold or Kasami up to rotation.
* [The stability checker](stability/) handles cancellations, reciprocal formulas, and shift denominator reduction. All 434 nonstandard signed three-term formulas in the range 3 ≤ ℓ ≤ 8 with coefficients ±1 and indices 0 < i < j < ℓ have a stable component.
* [A shared fractional shift](neighbors/) proves stability for (a + T^u)/(b + T^u) when ℓ = 2, u is positive and odd, b ≥ 3 is odd and a − b is a power of two at least 2. It uses the local action on unordered secants and a separate argument to lift to ordered secants.
* [Periods of secant components](periods/) lowers the sufficient product of distinct odd prime degrees with regular collisions to half the ordered secant degree. The image torus removes common factors. One integer at most 2^(4L+2ℓ) controls eventual bad dimensions by gcd. A stable component exists exactly when the shift coset on the image torus contains a permutation fixing at least four ordered sheets.
* [A sharp cutoff for standard powers](cutoff/) proves exact recognition above 4(L+ℓ) with unit denominator and gives a sharper bound from weighted coefficients. The leading constant 4 is optimal already in prime dimension. If a nonstandard formula has no stable component, some prime in (4t,8t] gives a new APN power for every integer t ≥ ⌈L+ℓ⌉.
* [Prime interval searches](intervals/) classify APN powers in every prime dimension for signed fractions through height 127. All 22,940 fraction–prime pairs in the short intervals for 3,318 nonstandard representatives are excluded by explicit collisions or the signed fraction bound. Six separate negative-shift cases give explicit collisions at primes from 1,543 through 2,741.
* [Subtracting a moving power of two](subtraction/) gives exact APN tests for m − 2^b in every position for odd m ≥ 3, gcd(n,210) = 1 and n > 32 log₂(2m+16). All APN occurrences there are inverse, Gold or Kasami up to rotation. With gcd(n,30) = 1 or gcd(n,6) = 1 the respective sufficient constants are 36 and 69.

## Two gaps in a general proof

1. **The extremal rank argument needs a comparison outside single runs.** Write $r_b$ for the number of pairs $\{x,x+1\}$ with derivative value $b$. The moment matrix rank $W(d)$ counts the $b$ for which $r_b$ is odd. APN is equivalent to $W(d)=2^{n-1}$. To use the single-run maximum in prime dimensions at least 83 one still needs an upper bound for every nonstandard power with more than one run. Composite degrees require their own argument.
2. **The fixed-formula argument still needs a general existence theorem.** For nonstandard formulas the product and local tests can certify a shift-stable component. By the [permutation test](periods/cosets.tex), it would suffice to rule out the following behavior for every nonstandard ratio. In the shift coset on ordered secants of the image torus, exactly half the permutations have no fixed sheets and the others each fix two. No proof in this repository rules this out in general. For instance the all-position result for sums of two blocks leaves a central interval for general coefficients. With a proof for all fixed formulas, a further problem would remain. The field-size bounds depend on the input and need not hold when an arbitrary exponent is encoded in one dimension.

Each linked directory has a README with the verification procedure. Counts in different papers can overlap and should not be added as a count of distinct exponents.
