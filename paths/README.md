# Local intersections for fractional Frobenius powers

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](paths.pdf) · [Local lemma](paths.tex) · [Path calculation](paths-test.tex) · [Density proof](count.tex) · [Sharper count](sharper.tex) · [Translated intersections](translates.tex) · [Cubic test](cubic.tex) · [Inversion](inversion.tex)

Fix an order ℓ ≥ 3, let θ = 2^(1/ℓ), and write R = P(θ)/Q(θ), where P and Q have degree below ℓ, odd constant coefficients and all coefficients bounded in absolute value by B. For a proportion tending to one as B grows, the draft proves that R has a shift-stable component. This holds for both presentations and distinct ratios. The fixed point estimate in the paper gives an explicit dimension threshold for excluding APN exponents from these formulas when the denominator is a unit and the dimension is coprime to ℓ.

The argument compares ramification at two divisors inside a single completed cover. A shortest path computation gives the coefficients needed to perform the comparison. For a strongly connected graph, failures put 1/(R−1) in one of Oℓ((log(2B))^ℓ) affine planes of dimension two. A refined estimate at the prime above two shows that at most Oℓ(B⁴) distinct ratios with a connected graph escape. In the cubic case even the presentations missed number at most O(B⁴) out of order B⁶.

For ℓ = 3 the test reduces to comparisons of rational numbers. The program uses the exact [higher-order census](../higher/verify.cpp) up to inversion and checks both orientations. It covers 980,970 of the 993,908 nonstandard irrational classes there. Allowing zero sums and translating the two critical divisors covers a further 8,797, for a total of 989,767. The [separate search](../cubic-search/) checks 2,879 more classes outside that box for which this test fails.

These are research drafts. This result leaves both the exceptional formulas and the passage to arbitrary exponents unresolved. A failed sufficient test supplies no evidence by itself that an exponent is APN.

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
```

The optional output file records a,b,c,d,code for each failed class, with R = (a+bθ+cθ²)/d and d positive. Counts 1 through 5 are the first failed comparisons in the order of the paper. The finite checks verify examples and enumeration. The density theorem requires the mathematical argument.
