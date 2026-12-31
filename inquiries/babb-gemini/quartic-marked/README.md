# A cut adapted to three powers

[Paper](marked.pdf) · [LaTeX](marked.tex) · [Edge matrices](edges.csv) · [Pair matrix](pair.csv) · [Verifier](verify.py)

Theorem 1 improves the point-count estimate of
[Three linear forms in each row](../quartic-arrangement/arrangement.pdf).
It keeps one coefficient equal to the chosen cut and one equal to
the line at infinity. Sections 3 and 4 check specialization across
the first line and the local cohomology at their intersection.

Corollary 2 excludes two weight-four supports.

| Prime degree | Support | Denominator | Certificate ratio in parts per million |
| ---: | --- | ---: | ---: |
| 1367 | −{0,15,408,526} | 104 | 25,378,025 |
| 1291 | {0,13,264,420} | 108 | 1,009,951 |

The proof also uses the
[cyclic trace estimate](../quartic-cycle-bound/cycle.pdf)
and the [trait comparison](../quartic-zonotope/boxes.pdf).

## Verification

Use Python 3.10 or newer with assertions enabled from this directory.
The verifier uses only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The 424 entries in `edges.csv` specify three-state changes of basis.
The verifier checks each matrix by exact integer multiplication.
In the second case the nine-state transformation in `pair.csv`
is applied to eight pairs of neighboring external edges. The two
displayed ratios are rounded down.

## Reproduction

The optional search uses NumPy 1.26.4. The proof uses the integer
witnesses. Different numerical libraries may change the search output.

```sh
mkdir -p build
(cd build && OPENBLAS_NUM_THREADS=1 python3 -B ../generate.py)
cmp edges.csv build/edges.csv
cmp pair.csv build/pair.csv
```

Rebuild the paper with three passes. Byte-for-byte comparison assumes
matching TeX and font versions.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build marked.tex
done
cmp marked.pdf build/marked.pdf
```
