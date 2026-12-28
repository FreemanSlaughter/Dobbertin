# Affine invariance for every triple

[Research draft](affine.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

For three positions over **any finite base field**, the distribution of kernel dimensions is unchanged by every affine permutation of the positions. The paper treats all dimensions, even when none of the three differences is invertible. In particular the binary point-count assertion in Conjecture 15 of the longer supplied paper follows from Corollary 7.

The proof uses the three edge filtrations of a periodic recurrence. Lemma 4 shows why they come from ordinary orders of vanishing at smooth points of a partially normalized curve. This allows the use of Lang’s theorem even in composite degrees. Corollary 6 gives joint invariance for several extensions at once.

Corollary 8 uses the [single-run classification](../report-V/) to show that a binary Moore triple is precisely a three-term progression with **unit step**, in every dimension. It also classifies the complementary supports. This is a classification of linearized polynomial codes. For APN monomials with the same three positions, see the [weight-three classification](../cubic-classification/). The symmetry for arbitrary supports fails by the [dimension-17 example](../affine-counterexample/).

## Checks

The argument is independent of the numerical tests. Run with Python 3.10 or later and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 check_triples.py > /tmp/all-triples.log
cmp /tmp/all-triples.log check_triples.log
```

The test covers all supports containing zero and all coefficient lists up to output scaling for n = 4, 6 and 8. It separately checks the joint spectral determinant and nullity for nonzero coefficients modulo rescaling. For n = 30 it tests the support {0, 2, 27} for all eight unit multipliers, taking coefficients in the subfields of degrees 10 and 15. These are samples in degree 30. The script records the determinant at the coefficient period, two edge norms up to conjugacy, and the binary nullity in degree 30.

Run `pdflatex affine.tex` three times to rebuild the PDF.
