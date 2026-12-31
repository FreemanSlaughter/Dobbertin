# Projective torus bounds for four positions

The [paper](toric.pdf) uses a projective chart for an APN collision. Theorem 1 gives a mixed-volume bound for a general four-position template under the stable-component hypothesis. The argument uses the [cyclic trace estimate](../quartic-cycle-bound/) and [mixed-characteristic specialization](../quartic-zonotope/).

For four-term progressions the stable component is supplied by [Proposition 2](../quartic-progressions/). The [integer certificate](cases.csv) gives a bound of 18,575,470,885,291 for length seven and residue five. Its square is below 2⁸⁹. Consequently if n ≥ 89 and gcd(n, 7) = 1, the support {0, t, 2t, 3t} and its translates are excluded whenever 7t ≡ ±5 modulo n. This includes n = 89 and t = 12.

## Reproduction

Use standard Python 3.10 or later with assertions enabled. The independent verifier enumerates mixed cells with different integral heights, checks the pivot conditions and recomputes both sums in the CSV. The last column is the determinant sum with the cut weights omitted. Allow several gigabytes of memory for the visited bases.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The generator uses C++20 with signed 128-bit integer support. Its traversal visits 14,954,972 mixed vertices. The two subdivisions need not have the same number of vertices.

~~~sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra generate.cpp -o build/generate
build/generate > build/cases.csv
cmp cases.csv build/cases.csv
~~~

To reproduce the PDF with the same TeX distribution and fonts, run three passes of pdfLaTeX.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build toric.tex
done
cmp toric.pdf build/toric.pdf
~~~
