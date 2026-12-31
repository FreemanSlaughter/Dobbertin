# Inertia for two blocks of opposite signs

[Theorem 1](mixed.pdf) bounds the size of every connected component of
the selected inertia supports on letters by at least
`max(5,J+2)`, where `J=min(2^v2(a−1),2^u)`. The coefficients
have opposite signs and odd absolute values at least three, the
fractional order is at least three, and the positive shift and order
are coprime. The proof uses the critical-image analysis of
[Signed blocks](../signed-blocks/).

The argument computes the wild different along a generic path. For
index two a second argument uses gonality to exclude a component of
at most four letters. A letter is the pair of sheets related by
translation by one. The theorem gives a lower bound on component
size and leaves transitivity of the full set of letters open here.

## Reproduction

From this directory run the standard-library verifier with Python 3.9
or newer, with assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The four certificates in [bounds.csv](bounds.csv) give integer
coefficients in the binomial basis. The verifier checks them against
the paper and evaluates the polynomial identities at rational points.
It also checks 12,150 signed settings, including 3,030 gonality
comparisons, and tests 376 critical expansions and 540 comparisons
of tied derivative terms over the field with 64 elements.

The optional generator uses integer differences. Regenerate and
compare the certificate, then build the paper inside the ignored
directory.

```sh
mkdir -p build
python3 generate.py >build/bounds.csv
cmp bounds.csv build/bounds.csv
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build mixed.tex || exit 1
done
```
