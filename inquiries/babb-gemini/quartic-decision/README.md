# A finite test for weight four in all dimensions

[Theorem 1](decision.pdf) gives an explicit finite decision procedure for the predicted classification of weight-four APN power functions. Let C(n) mean that the only orbit in degree n is the Kasami support {0,3,4,5} when 3 does not divide n, with no such APN powers when 3 divides n.

Put `H = 2^48000`, `d = H(3H+2) 2^(2H)` and `B = 2^(16 d^2)`. If C(n) holds in every odd degree from 55 through B, it holds in every degree at least 14.

**The finite test has not been executed.** Its bound is far beyond direct enumeration. The theorem leaves open whether the predicted classification holds.

## Proof outline

1. The [quadratic lift](../weight-four-reduction/), [large-prime-factor result](../quartic-rough/), [prime-index carry theorem](../quartic-torsion/) and [weight-three classification](../../../cubic-classification/) force bounded congruences on a first exception.
2. For a fixed pattern `e s_i = a_i + l_i n`, writing `n = ek − z` gives a single algebraic system carrying two commuting maps. This formulation handles every common divisor of e and n.
3. Successive intersections of geometric components give disjoint pieces, including singular intersections. A twisted trace estimate on each piece turns collision existence into a finite union of congruences on k.
4. An inclusion–exclusion argument transfers any first exception beyond the bound to a smaller degree. The final section gives an alternative test that chooses one degree per specified residue class above a smaller threshold.

## Reproduction

Run these commands from this directory using Python 3.10 or later with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The standard-library verifier checks numerical inequalities, 1,984 hypersurface Betti bounds, 172,584 cycle actions and 13,888 examples of the sieve and congruence transfer. It independently compares the original derivative with every row in 202 fixed systems on 79,280 inputs in degrees 4 through 10. Of these systems, 79 have a noninvertible multiplier. These tests check the formulas in [decision.tex](decision.tex).

Rebuild with TeX Live using the following commands.

~~~sh
mkdir -p build
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build decision.tex >"build/pass$pass.txt" || exit 1
done
cp build/decision.pdf decision.pdf
~~~

The distributed PDF checksum can differ after recompilation because of timestamps.
