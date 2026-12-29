# Testing a fractional Frobenius formula

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Checker](stability.py) · [Finite proof and tests](check.py) · [Collision data](triples.csv) · [Fixed-formula definitions](../templates/) · [Product theorem](../periods/) · [Short interval](../cutoff/)

Use Python 3.10 or later with assertions enabled. Pass ℓ and two JSON lists giving the coefficients of P and Q from constant term upward. Both constant terms must be odd. The following commands run in this directory.

```sh
python3 -B stability.py 2 '[1,3]' '[1]'
python3 -B stability.py 3 '[1,0,1]' '[13,1,11]'
python3 -B stability.py 8 '[1,0,0,-1,0,1]' '[1]'
python3 -B stability.py 3 '[3,2,-1]' '[1]' --search 23
python3 -B stability.py 8 '[1,-1,1,1,1]' '[1,1,0,-1]'
python3 -B stability.py 3 '[3,-1]' '[1]' --search 0
python3 -B stability.py 4 '[13,0,16]' '[5,0,16]' --search 0
```

These examples return a standard Welch formula, the reciprocal of a moving-bit formula, a signed triple, two product certificates, a negative moving term and a ratio with a common moving term.

## Reading the result

* **standard** means the number field test in [the fixed-formula paper](../templates/templates.pdf) succeeds. The formula agrees with a standard power in every sufficiently large prime dimension. This excludes a shift-stable component of the collision open.
* **stable** means the available arguments certify a shift-stable geometric component. The result includes a source directory and a conservative threshold for failure in dimensions coprime to ℓ. A nonunit denominator counts as failure. Individual papers often give smaller thresholds.
* **open** means that the checker did not establish stability. The [prime interval](../cutoff/) (4t,8t] with t = ⌈s + ℓ log₂ H + ℓ⌉ printed in this case is conditional on the absence of a stable component. No counterexample is implied. Failure to find a collision in the sampled inputs never counts as evidence of APN.
* **outside domain** means P and Q have equal evaluations. This gives the linear exponent one whenever the denominator is invertible.

The checker first applies the exact [standard-family test](../templates/standard.md). It then tries the arithmetic and geometric results below. Finally, for formulas outside those results it looks for a product certificate. It checks matching rows in the witness files in this directory, [secants](../secants/) and [poles](../poles/) with the field moduli of [secants](../secants/moduli.txt). It also tests additional inputs at the listed degrees through 17 by default. Supply `--search N` to change the limit on new computations, through 43. Supply zero to disable all sampling. The search tests at most 262,143 input pairs per degree and can be slow in the larger fields. The affine bound uses the identity and its negative. For ℓ ≤ 8 the checker also computes the complementary minors of the two multiplication matrices, removes the squared kernel order from the affine bound and takes the smaller bound for the ordered degree on the image. The exact formula is in [Periods of secant components](../periods/), Sections 3 and 4. Above eight it uses just the affine bound to limit the cost. Each verified prime power contributes its underlying odd prime at most once. A nonempty set of witnesses with twice the prime product at least the reported K proves stability.

## A case decided by the stronger test

For ℓ = 8 take P = 1 − T + T² + T³ + T⁴ and Q = 1 + T − T³. The [seven witnesses](example.csv) use dimensions 9, 11, 13, 17, 19, 23 and 25. The prime product is 15,935,205. The affine bound gives 36,741,600,000, while the complementary sum gives 20,155,024 with kernel order one. Twice the prime product exceeds the latter bound. This certifies a stable component for this formula. The regression test verifies the witnesses and checks that multiplication of both polynomials by three changes the kernel order to 3⁸ without changing the complementary bound on the image.

## Why formula transformations work

Write θ = 2^(1/ℓ). The tests are invariant under equality of the ratios in the number field and under taking reciprocals. They also allow passing from a denominator parameter ℓ to a divisor ℓ′ by substituting T′ = T^(ℓ/ℓ′).

Indeed clearing denominators gives an identity modulo the monic polynomial T^ℓ − 2, which specializes in every admissible prime dimension. The evaluation of the substituted variable is exactly the prescribed root for ℓ′. All nonzero numerator and denominator values become units in every sufficiently large prime dimension by the norm argument. Inversion of a permutation exchanges the graph coordinates and preserves APN. Thus these transformations preserve failure in all sufficiently large prime dimensions. By [the fixed-formula dichotomy](../templates/templates.pdf) this is equivalent to having a stable component. The final threshold is computed for the original formula using [the linear estimate](../secants/), with log₂ H rounded upward.

* For proportional coefficient lists the nonstandard rational case follows from [Report III, Theorem 3](../report-III/source/geometry.tex) after reducing the fraction, moving the larger absolute value to the numerator and making the denominator positive.
* For ratios of two Gold expressions the [Gold-ratio classification](../gold-duality/) implies that any APN specializations at large odd primes must be standard.
* For a binomial the code solves P = aQ + B·T^j Q exactly in the power basis. The two columns are independent since 0 < j < ℓ. It absorbs powers of two from B into the shift and reduces the denominator parameter. It applies [moving](../moving/), [positions](../positions/), [signed](../signed/), [blocks](../blocks/), [poles](../poles/) and [subtraction](../subtraction/) with their respective hypotheses.
* For a shared moving term with even ℓ the checker solves for the rational coefficients of 1 and √2 in Q/(P−Q). It checks the power-of-two difference and both constant terms in [A shared fractional shift](../neighbors/) by exact cross multiplication, in either orientation.
* The finite coefficient boxes use [the exhaustive certificates](../secants/). The additional signed triples are proved below.

## Signed triples through denominator eight

**Proposition.** Take 3 ≤ ℓ ≤ 8, Q = 1 and P = a + bT^i + cT^j where 0 < i < j < ℓ and each coefficient is either 1 or −1. Exactly 14 of the 448 formulas match the standard families. Every one of the other 434 has a shift-stable geometric component.

| ℓ | Standard | Certified nonstandard |
|---|---:|---:|
| 3 | 1 | 7 |
| 4 | 2 | 22 |
| 5 | 2 | 46 |
| 6 | 2 | 78 |
| 7 | 3 | 117 |
| 8 | 4 | 164 |

**Proof by finite certificates.** The independent enumeration in `check.py` loops over the two indices and all eight sign choices. Apply the number field test to each. For every unmatched formula, compute K from Theorem 1 of [Small fields and stable components](../secants/secants.pdf) with the identity matrix. For each eligible prime power degree with a verified collision, include its underlying prime once. In all 434 cases four times the product exceeds K². The theorem therefore supplies the claimed component.

The 2,721 rows of `triples.csv` use the [secant data format](../secants/README.md). The check verifies all field moduli, four distinct inputs, each derivative equality and the slope condition. It invokes the secant verifier directly for the proof, independently of the new checker's recognition of this range. It also exercises cancellation, reciprocal tests and degree reduction.

```sh
sha256sum -c SHA256SUMS
python3 -B check.py
```

The parameter counts in these tables overlap the other papers. They count formulas before identifying coincident ratios or rotation classes.
