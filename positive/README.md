# The middle interval for two moving blocks

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Draft](positive.pdf) · [Source](positive.tex) · [Local checks](verify.py)

The supplied CypherStack `babb-astra` draft *Two binary blocks at every position* proposed this extension of [the earlier local test](../poles/). The paper credits its reduction to an orbit, its automorphism argument, and its local calculations. It gives an alternative proof of separation using orders and fractional linear functions. The original draft and its scripts are not redistributed here.

The result concerns positive odd a,b ≥ 3, with no coprimality condition on the coefficients. For every odd positive k it gives one shift-stable component for a + bT^k with T² = 2. The stronger transitivity used for the [rank estimate](../density/) remains open at this level of generality.

For gcd(n,210) = 1 and n > 100 log₂(2a+2b+2), the last corollary classifies a + b·2^t at every position 0 ≤ t < n. Only the two endpoint tests for Gold or Kasami survive. This does not cover arbitrary blocks whose lengths are comparable to n.

## Reproduction

Run `python3 verify.py`. The independent calculation solves the first equation as a finite power series and expands the second. It checks 54 translated pairs for 18 parameter and branch choices, and 11 pole valuations. For the delicate case where leading terms cancel, some checks use the corresponding principal branch with a common factor, as explained in the script. The computations test local identities and leave the global proof to mathematical review.

Run `sha256sum -c SHA256SUMS` to check file integrity and `pdflatex positive.tex` three times to rebuild the draft.
