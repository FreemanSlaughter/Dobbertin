# Square coefficients in a cyclic trace bound

[Theorem 1](slices.pdf) excludes the four-term arithmetic progression of step 22 in binary degree 97, its opposite and all translates. The proof retains the square coefficients of two summands in row 2 of the length-nine system. Introducing the two graphs keeps the equations generic for their sparse supports. Lemma 3 eliminates each graph variable from the signed Euler characteristic by slicing the scaled Newton polytopes.

The [source](slices.tex) uses the component argument for [four-term progressions](../quartic-progressions/), the filtered trace calculation of [vertical cuts](../quartic-vertical/), and the toric Euler formula of [separate monomials](../quartic-zonotope/).

The [16 moments](moments.csv) give the exact bound 387692311118271. Its square falls below 2^97 by 8150996928302439544537871231. This is an analytic exclusion certificate.

## Reproduction

Run standard Python 3.10 or later with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
mkdir -p build
python3 generate.py > build/moments.csv
cmp moments.csv build/moments.csv
~~~

The generator uses first-row determinant expansion, forward cost and a recursion assigning subsets of columns to each row. The verifier uses last-row expansion, reverse cost and cyclic transfer matrices. Both evaluate all 30,880 nonzero augmented minors in exact integers. The verifier additionally checks the two loss integrals by rational arithmetic and samples transfer factors against direct polynomial multiplication.

With the same TeX distribution and fonts, reproduce the PDF with three passes.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build slices.tex
done
cmp slices.pdf build/slices.pdf
~~~
