# Negative quadratic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](negative.pdf) · [Source](negative.tex) · [Integer checks](verify.py)

**Theorem 2 of the draft proves stability for every negative irrational ratio** (a + b√2)/(c + d√2) with a,c odd, after cancellation in the quadratic ring. This excludes the resulting powers from being APN in all sufficiently large odd dimensions with unit denominator. The threshold may depend on the ratio. This does not resolve all positive ratios or classify the powers in any one dimension.

Theorem 1 bounds the number of geometric orbits on ordered pairs of distinct unordered secants by 2(gcd(a,b) gcd(c,d))² − 1 for primitive presentations. This gives a shorter argument for coprime coefficient pairs and an independent density proof.

* [Two specializations](walls.tex) force a single orbit across two sets of letters. A hypothetical failure then requires a signed conference matrix on the blocks.
* [The remaining unit multiples](split.tex) would force a polynomial decomposition incompatible with the coefficients at the two ends of a Laurent expansion. This section includes an abstract example showing why the shift alone is insufficient.
* [Negative norm product](minus.tex) requires counting inseparable residual degrees. An odd number of blocks makes the orthogonality condition impossible.
* [An alternative proof](units.tex) uses the [critical-curve test](../quadratic/) and the odd size of a local orbit to handle the unit multiples as well.

Run `python3 verify.py` for exact arithmetic checks of the valuation inequalities and integer identities on 113,320 primitive negative presentations. Run `python3 -B wallcheck.py` to check the specialization arithmetic on 11,194 further oriented tuples of positive norm product and all 26,260 oriented tuples of negative norm product within that box. The calculations count presentations, before dividing by units and inversion, and do not verify the general monodromy proofs. Rebuild the paper with three runs of `pdflatex negative.tex`.
