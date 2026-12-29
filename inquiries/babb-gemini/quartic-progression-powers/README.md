# Joint powers in a cyclic trace bound

[Theorem 1](powers.pdf) excludes the following four-term arithmetic progressions, their opposite steps and all translates.

| Binary degree | Excluded steps |
| ---: | --- |
| 97 | 18, 37 |
| 103 | 16, 19 |
| 107 | 23 |

The [paper](powers.tex) retains a common power for the two lower terms in a lifted derivative row. The [graph identity](graph.tex) treats a vanished equation and a coordinate projection as well as ordinary slices. The [transfer calculation](transfer.tex) reduces the signed Euler characteristic to exact integer operations.

The [five certificates](cases.csv) give the degree, step, cycle length, absolute residue, selected-row mask, nonzero minor count and integer bound. Bit i of the mask selects row i, numbering from zero. The comparison is strict after squaring in every case.

This applies the component argument of [Four-term progressions](../quartic-progressions/), the perverse trace bound of [Vertical cuts](../quartic-vertical/), and the generic Euler formula of [Separate monomials](../quartic-zonotope/). It extends the graph calculation of [Square coefficients](../quartic-progression-slices/).

## Verification

Use Python 3.10 or later with assertions enabled. The verifier uses the standard library and reads the paper table and CSV directly.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier uses reverse cost and last-row determinant expansion. For every sign chamber it constructs the local assignment arrays, factors them into outer products over the integers, and checks those products by reconstruction. It uses arbitrary-precision arithmetic for the final sums. The largest case has over two million nonzero minors and can take several minutes.

## Regeneration

The C++20 generator uses forward cost and first-row determinant expansion. It combines its transfers modulo 2^64. The independent verifier recovers the exact integers and checks that they fit.

~~~sh
mkdir -p build
g++ -std=c++20 -Wall -Wextra -O3 -ftrapv generate.cpp -o build/generate
build/generate > build/cases.csv
cmp cases.csv build/cases.csv
~~~

Use the same TeX distribution and fonts for a byte comparison.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build powers.tex
done
cmp powers.pdf build/powers.pdf
~~~
