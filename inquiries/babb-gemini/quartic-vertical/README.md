# Vertical cuts for four-term progressions

The [paper](vertical.pdf) bounds a cyclic trace by cutting only the first input of a derivative collision. Higher perverse cohomology of that projection is supported on the critical locus. Its filtered trace vanishes under the stated coprimality conditions. The proof uses the incidence results of [Four-term progressions](../quartic-progressions/), the [cyclic trace calculation](../quartic-cycle-bound/), and the mixed-characteristic argument and volume calculation of [Separate monomials](../quartic-zonotope/).

The [seven exact comparisons](cases.csv) exclude the following progression steps and their negatives. Each row gives the dimension, step, cycle length, absolute residue, integer bound and number of nonzero minors including the empty one.

| Dimension | Excluded steps |
| ---: | --- |
| 67 | 25, 29 |
| 83 | 25, 35 |
| 97 | 9, 10 |
| 127 | 11 |

## Reproduction

Use standard Python 3.10 or later with assertions enabled. The verifier evaluates all seven bounds in arbitrary precision using reverse lexicographic cost and iterative determinants. It checks each factor against direct polynomial multiplication at length seven and at samples through length twelve.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The C++ generator uses forward lexicographic cost and recursive determinants. Both programs adapt the corresponding algorithms in [Separate monomials](../quartic-zonotope/) to the new column conditions.

~~~sh
mkdir -p build
g++ -std=c++20 -Wall -Wextra -O3 -ftrapv generate.cpp -o build/generate
build/generate > build/cases.csv
cmp cases.csv build/cases.csv
~~~

To reproduce the PDF with the same TeX distribution and fonts, run three passes of pdfLaTeX.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build vertical.tex
done
cmp vertical.pdf build/vertical.pdf
~~~
