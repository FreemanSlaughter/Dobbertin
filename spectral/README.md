# Affine invariance for trinomial supports

[Research draft](spectral.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

The main theorem gives equality of the kernel distributions under affine transformations of a triple whose pairwise differences are units modulo the dimension. This includes every triple in prime dimension. It also gives joint invariance of the trace and nullity in a normalized family. Section 7 proves rank equality for the six lengths from Report V.

The argument uses a spectral curve and rank-one torsion-free sheaves. It is independent of the [Moore classification by monodromy](../moore-triples/). The [counterexample with four positions](../affine-counterexample/) limits the scope of this symmetry.

Run the following in this directory with Python 3.10 or later and assertions enabled.

```sh
python3 verify.py > /tmp/trinomial-check.log
cmp /tmp/trinomial-check.log results.log
```

The check enumerates the entire joint distribution of spectral polynomial and nullity for all allowed parameters in odd dimensions 3 through 13. Run `pdflatex spectral.tex` three times to rebuild the paper with `ranks.tex` and `tworuns.tex` in the same directory.
## Extremal rank bound

Section 8 of [the PDF](spectral.pdf) lowers the threshold for the single-run comparison to prime dimensions of at least 83. It uses the Grothendieck–Ogg–Shafarevich formula and [the homogeneous monodromy theorem](../moore-triples/). Run `python3 bound.py` to check the 4,938 exact inequalities for primes from 83 through 251.
## Two intervals

Section 9 proves the same rank-distribution symmetry for any affine image of a union of two intervals in prime dimension. This covers all four-element supports with a repeated nonzero ordered difference. Run `python3 check_intervals.py` and compare to `intervals.log` for sample joint distributions and tests of two examples with nonreduced vertical components.
