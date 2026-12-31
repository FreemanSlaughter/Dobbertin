# Path bounds for four positions

[Paper](sharpen.pdf) · [LaTeX](sharpen.tex) · [Integer checker](verify.py)

For every prime `p > 1439`, and also for `p = 1423, 1427, 1429, 1433`,
the only weight-four APN supports in degree `2^j p`, `j >= 0`, are
translates of `{0,3,4,5}`.

For the other two primes at least 1409 the argument leaves one
possible additional translation class in each degree.

| Prime | Remaining representative |
|---|---|
| 1409 | `-{0,50,396,459}` |
| 1439 | `{0,329,464,828}` |

These are unresolved cases. The certificates make no claim that either
one is APN.

## Method

The argument uses the geometric component and trace results of
[Weighted degrees](../quartic-prime-bound/prime.pdf) and
[Fourth moments](../quartic-dyadic/dyadic.pdf) and the
[quadratic lift theorem](../weight-four-reduction/reduction.pdf).
It keeps the separation of the two input lists on the largest two slots
of selected rows. Five states suffice to integrate the resulting volume
on each path. Changes of basis and Cauchy–Schwarz bound the remaining
contraction by products of squared norms.

The chamber subdivision covers 13,493,513 cubes. Among 300,965 exact
points tested, 6,140 signed points require closer examination.
The 6,067 scalar fourth-moment tests and 71 path tests leave the two
rows above. At degree 1459 a separate lower-bound computation shows
that the all-split coefficient exceeds the threshold at a compression
where the path bound succeeds.

## Verify

Run here with Python 3.10 or later, standard library only, with
assertions enabled. The full check can take several minutes.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The checker reconstructs the complete finite search and verifies
[cover.csv](cover.csv), [moments.csv](moments.csv) and
[paths.csv](paths.csv). It neither imports nor calls the generators.
The arithmetic proving the inequalities is integral or rational.

## Regenerate the CSV files

The chamber generator uses a C++20 compiler with 128-bit integers.
The optional matrix search uses NumPy. The reference run used
NumPy 1.26.4. Floating point is used to select witnesses, and a
different library may round a witness differently. The integer checker
is authoritative for every comparison.

```sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra generate.cpp -o build/generate
(cd build && ./generate && OPENBLAS_NUM_THREADS=1 python3 ../paths.py)
cmp cover.csv build/cover.csv
cmp moments.csv build/moments.csv
cmp paths.csv build/paths.csv
```

The intermediate `build/need.csv` lists the 73 signed cases given to
the matrix search.

## Rebuild the PDF

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build sharpen.tex
done
cmp sharpen.pdf build/sharpen.pdf
```

The byte comparison assumes matching TeX and font versions.
