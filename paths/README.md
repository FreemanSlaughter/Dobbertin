# Local intersections for fractional Frobenius powers

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](paths.pdf) · [Local lemma](paths.tex) · [Path calculation](paths-test.tex) · [Density proof](count.tex) · [Sharper count](sharper.tex) · [Translated intersections](translates.tex) · [Cubic test](cubic.tex) · [Inversion](inversion.tex) · [One determinant](oneside.tex) · [Final comparison](tied.tex) · [Calculator](cubic_test.py)

Fix an order ℓ ≥ 3, let θ = 2^(1/ℓ), and write R = P(θ)/Q(θ), where P and Q have degree below ℓ, odd constant coefficients and all coefficients bounded in absolute value by B. For a proportion tending to one as B grows, the draft proves that R has a shift-stable component. This holds for both presentations and distinct ratios. The fixed point estimate in the paper gives an explicit dimension threshold for excluding APN exponents from these formulas when the denominator is a unit and the dimension is coprime to ℓ.

The argument compares ramification at two divisors inside a single completed cover. A shortest path computation gives the coefficients needed to perform the comparison. For a strongly connected graph, failures put 1/(R−1) in one of Oℓ((log(2B))^ℓ) affine planes of dimension two. A refined estimate at the prime above two shows that at most Oℓ(B⁴) distinct ratios with a connected graph escape. In the cubic case even the presentations missed number at most O(B⁴) out of order B⁶.

For ℓ = 3 the test reduces to comparisons of rational numbers. The program uses the exact [higher-order census](../higher/verify.cpp) up to inversion and checks both orientations. It covers 980,970 of the 993,908 nonstandard irrational classes there. Allowing zero sums and translating the two critical divisors covers a further 8,797. Theorem 13 adds 1,322 by proving that one passing comparison suffices when the return loop is strictly shorter and the four weights and both link coefficients are nonzero. The combined local tests cover **991,089 of 993,908 classes**. All classes in that box have independent finite certificates.

| First remaining obstruction | Classes |
| --- | ---: |
| A weight is zero | 1,586 |
| A link coefficient is zero | 565 |
| A comparison fails with m = eh | 321 |
| Both comparisons fail with m < eh | 347 |
| Total | 2,819 |

The [separate search](../cubic-search/) checks 2,879 more classes outside that box where the first test fails. The later local tests cover 1,274. The search gives finite certificates for all 2,879.

## Test a formula

From this directory, pass the numerator and denominator coefficients in increasing powers of θ. A constant denominator can be given as one integer. Both constants must be odd.

    python3 -B cubic_test.py 13 20 1 43

This example certifies stability of (13 + 20θ + θ²)/43 using Theorem 13. The dimension bound is 235 for dimensions coprime to three with unit denominator. An inconclusive result leaves the input undecided.

The later [classification of fixed cubic ratios](../cubic/) treats the remaining order-three cases and provides a [new calculator](../cubic/classify.py). The passage to arbitrary exponents remains unresolved. A failed sufficient test supplies no evidence by itself that an exponent is APN.

## Reproduce

Run these commands from this directory with assertions enabled.

```sh
sha256sum -c SHA256SUMS
pdflatex -halt-on-error paths.tex
pdflatex -halt-on-error paths.tex
pdflatex -halt-on-error paths.tex
g++ -std=c++20 -O3 -Wall -Wextra census.cpp -o /tmp/path-census
/tmp/path-census /tmp/path-misses.csv | cmp - counts.txt
python3 -B translates.py /tmp/path-misses.csv /tmp/path-remaining.csv | cmp - translated-counts.txt
python3 -B coefficients.py | cmp - coefficients-counts.txt
python3 -B jets.py
python3 -B extra.py /tmp/path-remaining.csv --output /tmp/residual.csv --search-output /tmp/search-residual.csv | cmp - extra-counts.txt
python3 -B check_cli.py /tmp/path-misses.csv /tmp/residual.csv /tmp/search-residual.csv
```

The optional output from the C++ program records a,b,c,d,code for each failed class, with R = (a+bθ+cθ²)/d and d positive. Counts 1 through 5 are the first failed comparisons in the order of the paper. The symbolic verifier coefficients.py checks every specialization direction for the 16 cases in the fifth-degree comparison. As a separate check, jets.py solves the equations through degree 24 at a point over the field of 256 elements for five examples. The first coefficient that prevents F from being a series in G occurs in degree five or six. The script check_cli.py also verifies that 800 standard Gold and Kasami orientations remain inconclusive. The other scripts verify examples and enumeration. The density theorem requires the mathematical argument.
