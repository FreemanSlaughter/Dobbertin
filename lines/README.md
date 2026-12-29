# Exceptional lines in arbitrary order

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](lines.pdf) · [Source](lines.tex) · [Transfer lemma](transfer.tex) · [Graph checks](check.py) · [Counts](counts.txt)

The draft gives a stronger necessary condition for failure of the [path method](../paths/). Fix an order ℓ and count distinct ratios of integer polynomials with odd constant terms and coefficients of absolute value at most B.

* In every connected order ℓ ≥ 5, at most $O_{\ell,\varepsilon}(B^{1+\varepsilon})$ ratios escape the sufficient test. The earlier upper bound was $O_\ell(B^4)$.
* In order four, at most $O_\varepsilon(B^{2+\varepsilon})$ escape.
* Using the [quadratic](../quadratic/) and [cubic](../cubic/) classifications, the same bounds hold for irrational ratios including disconnected graphs, with exponent $2+\varepsilon$ when four divides ℓ and $1+\varepsilon$ otherwise.
* Counting presentations, including rational ones, the number without a stable component is $O_\ell(B^\ell)$ for each ℓ ≥ 4.

[The two-coefficient test](../cross/) and the [maximal path argument](links.tex) give formal nonvanishing for every comparison distance. The appendix uses matroid partition to study return terms in the earlier method. Two genuinely different distances cut the earlier exceptional planes down to affine lines or points in the coordinates of $1/(R-1)$. Averaging over pairs of translated divisors restricts the denominator ideals on those lines. All implied constants depend on the order. The exceptional formulas still require separate analysis.

## Reproduction

Run in this directory with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
pdflatex -halt-on-error lines.tex
pdflatex -halt-on-error lines.tex
python3 -B check.py | cmp - counts.txt
~~~

The supplementary checker enumerates all 29,504 nonempty choices in orders three through nine with each residue represented by its least positive length, that length plus the order, or no step. It compares complementary binary minors with the graph criterion and checks the coset conclusion. A complete ordered graph gives a counterexample to the simpler conjecture that two paths with disjoint interiors suffice for transfer independence. The counts distinguish ordinary vertex deletion and deletion after the parity transformation. The general proof uses no finite search.

## Exact comparison on the earlier boxes

The [box checker](box.cpp) applies only the identity-component part of the [two-coefficient criterion](../cross/) to all the nonstandard classes in [Higher fractional shifts](../higher/), which already have stability certificates. The [log](boxes.txt) counts disconnected graphs separately. No translates or further theorems are used to reduce the last column.

| Order | Nonstandard | Disconnected | Identity test succeeds | Connected and unresolved by this test |
|---:|---:|---:|---:|---:|
| 3 | 993,908 | 0 | 989,780 | 4,128 |
| 4 | 352,053 | 112 | 351,750 | 191 |
| 5 | 53,616 | 0 | 53,604 | 12 |
| 6 | 48,587 | 52 | 48,530 | 5 |
| 7 | 4,791 | 0 | 4,788 | 3 |

For direction 0 to j the code projects every Laurent exponent modulo the rational span of the two slope characters by integral minors. This detects equality on the connected kernel. Dynamic programming multiplies every term by the same denominator, including factors at skipped intermediate distances. Equal monomials cancel in pairs. Direction j to 0 is equivalent to direction 0 to −j by cyclic shift and Frobenius. The program takes the gcd of the successful separations with the order. Trying the inverse as well did not change any decisions here. The file for each order contains the remaining reduced coefficient numerators in increasing order, the common denominator and the final gcd.

~~~sh
set -e
g++ -O3 -std=c++20 -Wall -Wextra box.cpp -o /tmp/lines-box
for p in "3 8 24" "4 3 12" "5 2 5" "6 1 6" "7 1 3"
do
    /tmp/lines-box $p > /tmp/lines-${p%% *}.csv
done 2>/tmp/lines-run
cmp boxes.txt /tmp/lines-run
~~~
