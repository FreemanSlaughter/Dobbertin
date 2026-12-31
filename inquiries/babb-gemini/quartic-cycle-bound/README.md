# A cyclic trace bound for weight four

The [paper](cycle.pdf) bounds the error in a point count on a pure
affine intersection with one cyclically shifted block of two variables
per equation. It also treats singular intersections. The cost is a
single coefficient in the block degrees of the defining equations.
Generic hyperplanes in the blocks give the relative cohomology group.
The cyclic action removes the contributions of all proper nonempty
subsets of the cuts after selecting the relevant eigenvalues.

Applied to the geometric results of the
[progression paper](../quartic-progressions/progressions.pdf),
the bound excludes 125 of its 229 unresolved pairs. The degree range
of the 104 entries in [remaining.csv](remaining.csv) is 67 to 127.
These entries are gaps in this particular test. No APN assertion
is made for them.

## Reproduction

Run from this directory with standard Python 3.9 or later and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier reads [bounds.csv](bounds.csv) and the remaining list.
It reconstructs the earlier list in canonical order and checks the
original digest. For each choice of the length and positive residue
in the paper it computes the coefficient exactly in a truncated
polynomial ring. There are 605 comparisons and 119 distinct lists
of multidegrees. The verifier can run independently of the generator
and the earlier package.

The columns in `bounds.csv` give the degree `n`, progression step `t`,
cycle `length`, least positive absolute residue `s` of `length*t`
modulo `n` and the integer `bound`. Its square is strictly less than
`2**n`. The generator uses a 27-state matrix and takes the
[input list](../quartic-progressions/remaining.csv) from its sibling
directory. To regenerate the tables and the paper, run

```sh
python3 generate.py
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build cycle.tex
done
cmp build/cycle.pdf cycle.pdf
sha256sum -c SHA256SUMS
```

Byte equality for the PDF assumes the same TeX distribution and fonts.
The proof uses the stable component and full dimension results of
the earlier paper, Proposition 2 and Lemma 3. Their role is independent
of the integer verification here.
