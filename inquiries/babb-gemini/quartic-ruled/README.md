# A single cut and a ruled surface

[Paper](ruled.pdf) · [LaTeX](ruled.tex) · [Verifier](verify.py) · [Certificate](edges.csv) · [Optional generator](generate.py)

Theorem 1 bounds a middle cohomology group for equations with a
distinguished linear slot and coefficients raised to a common
power of two. Projection along one coordinate of each plane
is semismall after deformation. Compactification on a product
of ruled surfaces gives the row factor
`W + W(W-z)/(1-W/h)`. Here `z` marks the linear slot and `h`
is the common power. This sharpens the
[earlier characteristic-cycle estimate](../quartic-depth/depth.pdf).

Corollary 2 applies the estimate to weight-four powers.
Section 7 excludes the support `-{0,12,431,668}` modulo 1229.
It uses 352 integer matrices in `edges.csv`, one per row and
slot. Two applications of Cauchy–Schwarz reduce the comparison
to three transfers with nine positions carrying pairs of bits.

## Verification

Use Python 3.10 or newer with assertions enabled. The checker
uses only the standard library. It checks 726 row identities
in the ruled-surface calculation, then checks every matrix and
all three transfers in integer arithmetic.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The group totals are 5745680618, 5754136627 and 5737758595.
The final ratio in parts per million is 1216449, above 1000000.

## Optional regeneration

The search uses floating-point arithmetic to suggest matrices.
The final certificate is checked independently. The following
commands reproduced the file with NumPy 1.26.4 and OpenBLAS.

```sh
mkdir -p build
OPENBLAS_NUM_THREADS=1 python3 -B generate.py >build/fresh.csv
cmp edges.csv build/fresh.csv
```

## Rebuild the PDF

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build ruled.tex
done
cmp ruled.pdf build/ruled.pdf
```

Byte comparison assumes matching TeX and font versions.
