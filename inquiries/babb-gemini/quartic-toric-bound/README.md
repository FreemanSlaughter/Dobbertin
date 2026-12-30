# Three-state bounds in degree 1439

[Paper](bound.pdf) · [LaTeX](bound.tex) · [Certificate](bases.csv) · [Verifier](verify.py)

For all primes `p > 1409` and all `j >= 0`, the only APN supports of
weight four in degree `2^j p` are the translates of `{0,3,4,5}`.

The new exclusion is `{0,329,464,828}` in degree 1439. The proof uses
[Projective torus bounds](../quartic-toric/toric.pdf), the component
argument of [Weighted degrees](../quartic-prime-bound/prime.pdf),
[Path bounds](../quartic-prime-sharpening/sharpen.pdf) and the
[quadratic lift theorem](../weight-four-reduction/reduction.pdf).
The possible additional class in degree 1409 from the path paper
remains outside this proof.

The calculation first limits each mixed multiplicity to three, then
enlarges the polytopes. It uses the compression `e = 75` with
numerators `{0,212,223,264}`. Three integer matrices in
[bases.csv](bases.csv) certify the resulting inequality.

## Verify

From this directory, run Python 3.10 or newer with assertions
enabled. The proof checker uses only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The script checks the compression, group incidences, all 154 matrix
changes, and the exact product inequality. Its ratio rounded down to
parts per million is 1,330,154.

## Reproduce the witness search

[generate.py](generate.py) is optional. This numerical search uses
NumPy 1.26.4 for matrix scaling. Floating-point rounding in other
versions can change individual entries, and all proof comparisons
are performed independently by the integer verifier.

```sh
mkdir -p build
(cd build && OPENBLAS_NUM_THREADS=1 python3 ../generate.py)
cmp bases.csv build/bases.csv
```

## Rebuild the paper

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build bound.tex
done
cmp bound.pdf build/bound.pdf
```

The byte comparison assumes matching TeX and font versions.
