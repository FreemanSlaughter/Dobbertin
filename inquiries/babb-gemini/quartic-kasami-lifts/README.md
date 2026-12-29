# Lifts of the Kasami support 57

[Read the paper](lifts.pdf) · [LaTeX](lifts.tex) · [Base degree cutoffs](cutoffs.csv)

For n = pm and any extension index p ≥ 2, Theorem 1 excludes APN
for every nontrivial lift

    {0, 3 + Am, 4 + Bm, 5 + Cm}

when m ≥ 24p. The lift is nontrivial if at least one of A, B, C
is nonzero modulo p. The sharper sufficient condition
2^(m+1) > 3 · 56^(4p) gives m ≥ 117 for p = 5 and m ≥ 164 for p = 7.
There is no coprimality assumption on p and m. Corollary 2 allows
descent through a smaller extension index. Theorem 4 gives an
exclusion criterion for other supports with four distinct offsets.

The proof constructs a geometric collision component at infinity,
then counts points after descent to the base field. The estimates
use [Cafure and Matera, Sections 3, 6 and 7](https://arxiv.org/html/math/0405302v1).
The table records sufficient bounds. The proof makes no general
assertion about smaller base degrees.

## Reproduce

Run the following commands in this directory with Python 3.9 or
later, GNU coreutils and pdfLaTeX.

```sh
mkdir -p build
sha256sum -c SHA256SUMS
python3 generate.py >build/cutoffs.csv
cmp build/cutoffs.csv cutoffs.csv
python3 verify.py
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build lifts.tex >"build/pass$pass.log" || exit 1
done
```

The generator uses repeated integer doubling. The independent
verifier checks all 255 rows by exact integer inequalities, tests
9,999 plane and curve comparisons, and expands the collision equations
in four formal slots. It checks exposed axes for all 89,976 nontrivial
lifts with 2 ≤ p ≤ 24. A separate graph traversal checks all 150,544
permitted colorings of 24 sample graphs, including parallel constraints.
These tests supplement the uniform proof. Assertions must be enabled.
