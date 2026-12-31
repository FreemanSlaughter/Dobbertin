# Separate monomials in a cyclic trace bound

The [paper](boxes.pdf) sharpens a [cyclic estimate](../quartic-cycle-bound/cycle.pdf)
when each equation is a sum of one polynomial in the first input and
one in the second. We lift this separated family to characteristic
zero with a specialization inequality for generic hyperplane cuts.
A formula for mixed volumes of joins of boxes uses only minors,
linear forms and factorials.

Applied to [four-term progressions](../quartic-progressions/), this
excludes six further pairs of dimension and step from the
[previous list](../quartic-cycle-bound/remaining.csv).

| Dimension | Excluded steps |
| ---: | --- |
| 83 | 9, 10 |
| 101 | 28 |
| 107 | 10, 47 |
| 113 | 51 |

All these steps also admit their negatives modulo the dimension,
since this just translates a progression. The other 98 entries on
the previous list require separate arguments.

## Reproduction

Use standard Python 3.10 or later, with assertions enabled. Run in
this directory.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The [table](cases.csv) records the dimension, step, cycle length,
positive absolute residue, integer bound and number of nonzero minors
including the empty minor. The standalone verifier uses unbounded
integers. It constructs all nonzero minors by extending row sets and
chooses the last nonzero cofactor for the generic cost. It recomputes
both polynomial factors by direct multiplication for all 1,990
nonzero minors in length seven and for sample minors at greater lengths.
The complete sums in all lengths use eight-state matrices. Finally,
it checks the strict squared inequalities.

To regenerate the CSV using GCC and the independently written
first-row determinant recursion and forward cost ordering, run

```sh
mkdir -p build
g++ -std=c++20 -Wall -Wextra -O3 -ftrapv generate.cpp -o build/generate
build/generate >build/cases.csv
cmp build/cases.csv cases.csv
```

To reproduce the paper with pdfLaTeX, run

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build boxes.tex
done
cmp build/boxes.pdf boxes.pdf
```

Byte equality assumes the same TeX distribution and fonts.
