# Prime degrees from 1231

[Paper](cover.pdf) · [LaTeX](cover.tex) · [Verifier](verify.py)

For every prime `p >= 1231` and `j >= 0`, the APN supports of binary weight
four in degree `2^j p` are exactly the translates of `{0,3,4,5}`.

The proof uses the [characteristic-cycle estimate](../quartic-depth/depth.pdf),
the [previous prime threshold](../quartic-prime-cover/cover.pdf),
[scalar fourth moments](../quartic-dyadic/dyadic.pdf) and the
[quadratic lift theorem](../weight-four-reduction/reduction.pdf).

## Certificates

The checker subdivides the chamber for all eight primes from 1231
through 1289. It visits 12,052,649 cubes and tests 3,443,811 exact
points. This leaves 101,753 signed points.

| Test | Cases | Data |
| --- | ---: | --- |
| Scalar fourth moments | 95,802 | [moments.csv.gz](moments.csv.gz) |
| Single vertices | 5,927 | [bases.csv.gz](bases.csv.gz) |
| Paths | 22 | [bases.csv.gz](bases.csv.gz) |
| Prior exclusions at 1289 | 2 | [Section 5](../quartic-depth/depth.pdf) |

[cover.csv](cover.csv) gives the subdivision totals by depth. The verifier
reconstructs the complete set of exceptions and checks every integer matrix
and norm inequality.

## Verify

Use Python 3.10 or newer with assertions enabled. The verifier uses the
standard library and runs independently of both generators.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

## Regenerate the certificates

The optional regeneration uses C++20 with 128-bit integers and NumPy.
The reference search used NumPy 1.26.4 and one OpenBLAS thread. Floating
point guides the search, and other library versions can give different
integer witnesses. Every inequality in the checker uses exact arithmetic.

```sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra generate.cpp -o build/generate
(cd build && ./generate && OPENBLAS_NUM_THREADS=1 python3 -B ../generate.py)
cmp cover.csv build/cover.csv
cmp moments.csv.gz build/moments.csv.gz
cmp bases.csv.gz build/bases.csv.gz
```

## Rebuild the PDF

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build cover.tex
done
cmp cover.pdf build/cover.pdf
```

The byte comparison assumes matching TeX and font versions.
