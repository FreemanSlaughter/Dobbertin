# Symmetry of the secant test

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](orbitals.pdf) · [Main file](orbitals.tex) · [Permutation arguments](coset.tex) · [Coordinate counts](density-test.tex) · [Projection primes](projection.tex) · [Density theorem](sieve.tex)

## What the paper proves

The shift acts on the geometric components of the regular collision space on the image torus. These components are the orbits on ordered pairs of sheets over distinct unordered secants. A fixed component is the geometric criterion in [Periods of secant components](../periods/).

* For a nonstandard formula of unordered degree at least three, the projected shift belonging to the geometric group on unordered secants suffices for stability.
* Under double transitivity, failure forces two components exchanged by the shift and a symmetric conference matrix of size 2 modulo 4. A parity condition gives tests on small torsion groups and strong restrictions on primes dividing either projection degree. An abstract matrix example shows why the permutation argument alone needs geometric input.
* Without a transitivity hypothesis beyond that of the original cover, fix any positive k and L. In a proportion tending to one, either there is a stable component or the shift has at least k cycles of components of pairwise coprime lengths greater than one, using only primes above L. This works in coefficient boxes for any fixed ℓ and by [quadratic height](../projective/) when ℓ = 2. Thus the simultaneous failure of stability and any fixed bound on the number of unordered pair orbits has density zero in the ambient count.

The last assertion leaves open how often the group has many orbits. It does not show that stability has density one or prove Dobbertin’s conjecture.

## Checks

Run `python3 check.py` with assertions enabled. It checks all 20 ordered rows for the basic field-of-16 test, an example in which lifting introduces a factor of 89, and the abstract matrix examples over the prime fields of orders 5, 13 and 17. The last examples are permutation groups only. They give no counterexample among powers. The script does not verify the general geometric or density arguments.

Check the files with `sha256sum -c SHA256SUMS`. Rebuild with three runs of `pdflatex orbitals.tex`.
