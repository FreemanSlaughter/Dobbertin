# Second differences of four-term progressions

[The paper](progressions.pdf) proves the skew-polynomial quotient and its two trace conditions for four distinct positions in arithmetic progression. It handles both signs of the short relation and even degrees. The finite corollary gives 11 direct failures of APN in degrees 79, 83, 89 and 97. Translation and reversal of the support preserve each result.

## Verify

Run these commands from this directory with Python 3.9 or later and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The standard-library checker verifies the field modulus and the two unequal derivative pairs in each [certificate](witnesses.csv). It evaluates the original power by binary exponentiation. It also checks the quadratic identity on 12,480 small-field inputs and compares every trace fiber in the small-field tests.

The first six CSV columns use decimal integers. The final two use hexadecimal coordinates in the polynomial basis of the quotient by the polynomial whose binary encoding is `(1 << n) + tail`. A row uses the progression with positions `0, t, 2*t, 3*t` modulo `n`, the relation `ell*t = ±s` modulo `n`, and increment `z = x XOR y`.

## Reproduce the search

The optional search uses GCC with C++20 support and an x86-64 processor with PCLMULQDQ. It can take several minutes per trial. The search schedule specifies lengths, shifts and increments independently of the certificate coordinates.

```sh
mkdir -p build
python3 reproduce.py > build/witnesses.csv
cmp witnesses.csv build/witnesses.csv
```

The search uses polynomial reduction and a sampled multiplication-matrix recurrence. A trial returning no candidate is inconclusive. The finite result uses only the direct checks in `verify.py`.

## Rebuild the paper

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build progressions.tex
done
cmp build/progressions.pdf progressions.pdf
```
