# Fourth moments for four positions

[Paper](dyadic.pdf) · [LaTeX](dyadic.tex) · [Integer verifier](verify.py) · [Witness generator](generate.cpp)

For a prime `m > 1459` and any `j >= 0`, the weight-four APN supports
in degree `2^j m` are exactly the translates of `{0,3,4,5}`. The
first prime in the range is 1471. The statement leaves smaller odd
parts outside its scope.

Theorem 2 gives an individual test in arbitrary degree. With the
compression convention of [Weighted degrees](../quartic-prime-bound/prime.pdf),
its cost is `23 e / 16 + 4 e log2(sum(2^(u/e) for u in U))`. The sum
includes zero's term. Corollary 3 gives the two subfield lift costs
`9.4375 |l| + 4 |r|` and `10.726 |l| + 4 |r|`, with the factor
`p gcd(l,m)` and the hypotheses stated in the paper.

The proof uses the component and trace arguments of
[Weighted degrees](../quartic-prime-bound/prime.pdf), characteristic-zero
specialization in [Separate monomials](../quartic-zonotope/boxes.pdf),
the [conjugate array incidence](../quartic-weighted-lifts/weighted.pdf),
and the [quadratic lift theorem](../weight-four-reduction/reduction.pdf).
A product of triangles bounds the monomial supports. Fourth moments
bound a coefficient of the resulting mixed-volume polynomial.

## Verify

Run in this directory with Python 3.10 or later, standard library only.
Assertions must be enabled. A full run takes about a minute of CPU time.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The script checks the 351 symmetric coefficient ratios and reconstructs
the entire cover using integer masks for the six pairwise distances.
It checks all 11,336,395 visited boxes against the 17 depth totals in
[cover.csv](cover.csv) and tests 1,318,911 exact points of prime
denominator on the remaining boxes. Both circle orientations are covered.

The outstanding signed points must agree exactly with the disjoint
witness lists. For [moments.csv](moments.csv), the 1,991 scalar rows
give a compression multiplier and the numerator of a scale in units
of 1/16. For [groups.csv](groups.csv), six rows give a multiplier,
the signed weight magnitude in hundredths, four radius numerators
in thousandths and a list of selected columns. Their construction
appears in Section 5. The checker uses integer polynomial contractions
to verify the six strict inequalities.

## Regenerate the three CSV files

A C++20 compiler supporting 128-bit integers is sufficient. Run the
generator in the ignored build directory to leave the certificates
in place for comparison. The C++ cover uses direct interval endpoints.
Only the scalar candidate search uses floating point. The Python
proof checker uses integer and rational arithmetic throughout and
does not invoke the generator.

```sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra generate.cpp -o build/generate
(cd build && ./generate)
cmp cover.csv build/cover.csv
cmp moments.csv build/moments.csv
cmp groups.csv build/groups.csv
```

## Rebuild the paper

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build dyadic.tex
done
cmp dyadic.pdf build/dyadic.pdf
```

The byte comparison assumes the same TeX and font versions.
