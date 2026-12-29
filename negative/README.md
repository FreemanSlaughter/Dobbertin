# Negative quadratic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](negative.pdf) · [Source](negative.tex) · [Integer checks](verify.py)

For primitive irrational ratios (a + b√2)/(c + d√2) with odd a,c and negative real value, the draft gives a geometric bound of 2(gcd(a,b) gcd(c,d))² − 1 on the number of orbits on ordered pairs of distinct unordered secants. This is independent of the sizes of the coefficient pairs after dividing out their respective gcds.

* If both gcds are one, the formula has a shift-stable component.
* For AC positive, [two simultaneous specializations](walls.tex) prove stability even with arbitrary contents unless both entries divided by their contents are units and |E|/(g_P g_Q) divides g_P in the orientation EΔ positive. Here A and C are the norms, E = ac − 2bd and Δ = ad − bc.
* In every case a single regular collision at a prime above that bound suffices. A sum criterion handles several smaller coprime dimensions.
* The proportion with a stable component tends to one among negative irrational quadratic ratios ordered by [quadratic height](../projective/), up to inversion, by combining the bound with the [density dichotomy](../orbitals/).

The statement concerns formulas. The field-size threshold for excluding APN powers can depend on the formula.

Run `python3 verify.py` for exact arithmetic checks of the valuation inequalities and integer identities on 113,320 primitive negative presentations. Run `python3 -B wallcheck.py` to check the specialization arithmetic on 11,194 further oriented tuples within that box. The calculations count presentations, before dividing by units and inversion, and do not verify the general monodromy proofs. Rebuild the paper with three runs of `pdflatex negative.tex`.
