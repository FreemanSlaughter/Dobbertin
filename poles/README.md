# A local test for stable components

[Paper](poles.pdf) · [Proof](poles.tex) · [Verifier](verify.py)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The pole orders of a separable cover can make a **single prime** enough to force a shift-stable component from one regular collision. The proof combines a bound on the permutation normalizer of local inertia with [the secant argument](../secants/). Controlling strictly more than half the sheets suffices.

## Consequences

* For ℓ = 2, P = a + bT^k and Q = 1 with odd a,b ≥ 3 and odd k > 0, put C = 8(a+b−1)(a+b+1)². Stability holds whenever k > 2 log₂ C, by using [the two-block theorem](../blocks/) with a different denominator.
* Stability holds for every odd a,b from 3 through 255 and odd k from 1 through 13. These powers fail APN in all odd degrees from 181 on.
* For odd a,b from 3 through 15, stability holds for **every positive odd k**. The paper also classifies a + b·2^t for all positions t when gcd(n,210) = 1 and n > 100 log₂(2a+2b+2).
* Under the same dimension bound with arbitrary odd a,b ≥ 3, any new APN power of this form requires |2t−n| ≤ 2 log₂ C.

The finite part covers 112,903 triples in the first coefficient range and 411 additional triples with k ≥ 15. All other shifts in the smaller coefficient range follow from the unbounded-k theorem. Distinct triples can give the same polynomial after reduction.

## Reproduce

Run `sha256sum -c SHA256SUMS` and `python3 -B verify.py` with Python 3.9 or newer and assertions enabled. Rebuild the paper with two runs of `pdflatex -halt-on-error poles.tex`.

The verifier imports the field arithmetic from [the secant verifier](../secants/verify.py). It regenerates the two finite ranges, matches each triple to a prime and a collision, checks all 33,418 distinct witnesses and verifies the pole conditions. The field degrees are primes from 5 through 53. Each line of `moduli.txt` lists the degree and the low terms of a monic binary field modulus. Each line of `witnesses.csv` gives p, the exponent and two inputs, all in decimal with binary polynomial basis encoding.

The verifier handles the finite arithmetic. The local field and geometric proofs require separate mathematical review.
