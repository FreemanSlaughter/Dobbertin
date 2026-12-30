# A characteristic-cycle estimate for four positions

[Paper](depth.pdf) · [LaTeX](depth.tex) · [Verifier](verify.py) · [Two explicit certificates](bases.csv)

Theorem 1 bounds a middle cohomology group of a pure affine complete
intersection in characteristic two. Each row is linear in one plane,
and its three coefficients are powers with a common exponent `h`
that is a power of two. In the multidegree generating series,
an occurrence of degree `m >= 2` has a factor `h^(2-m)`.
The proof uses a finite radicial chart to compute the characteristic
cycle and its local multiplicities, including the wild contribution.

Corollary 2 gives the resulting APN test. The inputs may include
coincident residues modulo the denominator. The last section applies
the test to `{0,370,483,867}` and `{0,13,264,367}` in degree 1289.
The two rows in `bases.csv` supply explicit small integer matrices,
in the order specified in the paper. The proof is confined to these
two examples in that degree.

## Verification

Use Python 3.10 or newer with assertions enabled. The checker uses
only the standard library. It recomputes 216 row identities in two
formal variables modulo `z^3` and `D^11`, with 600 contributions from
singular strata. The general identities are proved in Section 4.
For the two examples, it checks the support transformations and
all matrix, root and norm comparisons in exact arithmetic.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The final two ratios in parts per million are `72290856` and
`3103655793`, both above `1000000`.

## Rebuild the PDF

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build depth.tex
done
cmp depth.pdf build/depth.pdf
```

Byte comparison assumes matching TeX and font versions.
