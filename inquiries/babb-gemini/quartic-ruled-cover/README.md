# Five more prime degrees

[Paper](cover.pdf) · [LaTeX](cover.tex) · [Verifier](verify.py)

For `p = 1213` and every prime `p >= 1223`, the APN supports of binary
weight four in degree `2^j p`, `j >= 0`, are exactly the translates of
`{0,3,4,5}`.

For the other two primes in this range the argument leaves one
unresolved support each, up to translation. An additional APN
support in degree `2^j p` must reduce modulo `p` to such a translate.

| Degree | Unresolved support |
| ---: | --- |
| 1201 | `-{0,89,101,335}` |
| 1217 | `{0,141,153,636}` |

The proof uses the [ruled-surface estimate](../quartic-ruled/ruled.pdf),
the [previous prime threshold](../quartic-depth-cover/cover.pdf),
[scalar fourth moments](../quartic-dyadic/dyadic.pdf) and the
[quadratic lift theorem](../weight-four-reduction/reduction.pdf).

## Certificates

The checker subdivides the chamber for the five primes from 1201
through 1229. It visits 12,770,433 cubes and tests 2,282,612 exact
points. This leaves 115,218 signed points.

| Test | Cases | Data |
| --- | ---: | --- |
| Scalar fourth moments | 106,093 | [moments.csv.gz](moments.csv.gz) |
| Single vertices | 9,094 | [bases.csv.gz](bases.csv.gz) |
| Paths | 28 | [bases.csv.gz](bases.csv.gz) |
| Prior exclusion at 1229 | 1 | [Section 7](../quartic-ruled/ruled.pdf) |
| Unresolved | 2 | Table above |

[cover.csv](cover.csv) gives the subdivision totals by depth.
The verifier reconstructs the complete set of exceptions and
checks every integer matrix and norm inequality. The optional
generator prints one line starting with `Check` for each unresolved
support and compares their set with the expected cases.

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
