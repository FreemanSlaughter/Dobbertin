# Higher fractional shifts

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](higher.pdf) · [Proof](higher.tex) · [Verifier](verify.cpp) · [Counts](counts.txt)

The five orders 3 through 7 give 1,452,955 nonstandard irrational classes counted up to inversion within each order. All have a shift-stable component. This includes 325,517 cases for which the large-prime restriction on projection degrees in [Symmetry of the secant test](../orbitals/) is inconclusive. The search makes no group transitivity assumption beyond that of the generic cover. The same ratio may appear at different orders.

For each of the two polynomials of degree below the order, require odd constant term and apply the following bounds.

| Order | Max absolute coefficient | Max sum of absolute coefficients | Standard | Certified nonstandard |
|---:|---:|---:|---:|---:|
| 3 | 8 | 24 | 12 | 993,908 |
| 4 | 3 | 12 | 11 | 352,053 |
| 5 | 2 | 5 | 12 | 53,616 |
| 6 | 1 | 6 | 7 | 48,587 |
| 7 | 1 | 3 | 9 | 4,791 |

A dimension-nine test on triples of nonzero elements of the eight-element field supplies an additional factor of three when the ordinary specialization is unavailable at every power of three. This test applies whenever the order is divisible by three but not by nine.

## Reproduction

Run in this directory using C++20 and XZ Utils with assertions enabled.

```sh
sha256sum -c SHA256SUMS
g++ -O3 -std=c++20 -Wall -Wextra verify.cpp -o /tmp/higher-check
xz -dc ../projective/witnesses.csv.xz extra.csv.xz | /tmp/higher-check 2> /tmp/higher-counts.txt
cmp counts.txt /tmp/higher-counts.txt
```

The checker reads 757,761 shared records plus 386,437 additional records. It verifies irreducibility and the field equalities, independently enumerates every box, checks the dimension-nine test and the running prime products, and reports intermediate counts. The [record format](../projective/) uses the least cyclic rotation of the exponent for the power equality. The slope condition uses the actual exponent. The checks require no assumptions about completeness of the collision finder.

Rebuild the paper with two runs of `pdflatex higher.tex`. These are stability certificates for formulas. They do not claim APN classification in all small dimensions.
