# The arithmetic sign on translation pairs

[Research draft](shift.pdf) · [LaTeX source](shift.tex) · [Ten fibers](fibers.csv)

Theorem 1 gives the shift sign on translation pairs for both orderings of odd coefficients of opposite signs and absolute value at least three. It assumes $J\ge4$ and trivial geometric sign on the pairs. Under these hypotheses the answer uses integer comparisons and parities and determines the next-to-last normalized moment of the derivative. Together with the [sheet sign](../mixed-block-flips/flips.pdf) it determines the last one. The [geometric sign criterion](../mixed-block-letters/letters.pdf) tests the hypotheses.

The ten checks over the field with 32 elements cover 20,636 translation pairs. The largest permutation has 8,010 letters, and one example uses a four-slot shift. The table, coefficient encoding and sign calculation are in [checks.tex](checks.tex). The proof of the general theorem is independent of these examples.

## Reproduction

Run from this directory. The verifier needs Python 3 with assertions enabled and only the standard library. It uses approximately 230 MB in the largest case.

```sh
sha256sum -c SHA256SUMS
mkdir -p build
python3 verify.py
```

The optional C++20 search interpolates resultants. Trial diagnostics on standard error are expected. The Python verifier uses direct substitution in quadratic algebras and ranks of matrices over the field with 32 elements.

```sh
g++ -std=c++20 -O3 -Wall -Wextra -Wpedantic generate.cpp -o build/generate
build/generate > build/recreated.csv
cmp fibers.csv build/recreated.csv
```

To rebuild the paper with pdfLaTeX, run

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build shift.tex >build/pass-$pass.txt || exit 1
done
```
