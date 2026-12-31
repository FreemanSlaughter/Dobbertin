# Three linear forms in each row

[Paper](arrangement.pdf) · [LaTeX](arrangement.tex) · [Integer certificate](bases.csv) · [Verifier](verify.py)

For `n = 2^j p`, `j ≥ 0`, and a prime `p ≥ 1409`, the only APN
supports of weight four are translates of `{0,3,4,5}`.
The added case is the exclusion of `−{0,50,396,459}` in degree 1409.

The argument uses a characteristic-zero lift of three powers
with linear coefficients. The signed Euler characteristic is a
coefficient of four-variable row polynomials modulo the cubes
of the variables. Proposition 2 gives the general test and
Section 4 evaluates it at denominator 86.

The proof uses the
[component transfer](../quartic-classification/classification.pdf),
[cyclic trace estimate](../quartic-cycle-bound/cycle.pdf),
[specialization comparison](../quartic-zonotope/boxes.pdf),
[path bound](../quartic-prime-sharpening/sharpen.pdf),
[degree-1439 exclusion](../quartic-toric-bound/bound.pdf)
and [quadratic lift](../weight-four-reduction/reduction.pdf).

## Verification

From this directory run Python 3.10 or newer with assertions enabled.
The verifier uses only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The three integer matrices in `bases.csv` determine 186 external
changes of basis between 14 paths. The verifier checks the expanded
row coefficients against their defining identity and uses only
integer arithmetic to bound the square of the resulting coefficient.
The ratio rounded down to parts per million is 6,919,234,247.

## Optional search

The search uses NumPy 1.26.4. Other numerical libraries can give
different rounded matrices. All inequalities are checked separately
by `verify.py`.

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
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build arrangement.tex
done
cmp arrangement.pdf build/arrangement.pdf
```

The byte comparison assumes matching TeX and font versions.
