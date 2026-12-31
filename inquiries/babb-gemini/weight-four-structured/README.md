# A weight-four product of two Gold exponents

[Draft](product.pdf) · [LaTeX](product.tex) · [Certificates](product.csv)

For 2 ≤ t ≤ n−2 and n ≥ 4, the exponent 3(2ᵗ+1) is APN exactly in the following rows. Reflection of t about n/2 gives the same class.

| n | min(t,n−t) |
| --- | --- |
| 5 | 2 |
| 7 | 2 or 3 |
| 9 | 3 |

The paper constructs a component of a cyclic incidence scheme using plane cubic curves. It counts points with a common-divisor correction, then treats even dimensions by a trace argument. The exceptional checks are part of the proof. The draft has had an internal adversarial review and awaits external peer review.

## Verification

Run from this directory with Python 3.10 or later. Keep assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier uses only the standard library and the included `bridge.py`. It checks 50 base cases, all 1,578 pairs in the finite reduction, the thresholds including the complete homogeneous series, 194 collision certificates through dimension 155, and the seven rank-900 calculations proving smoothness for the three-edge paths. In the CSV, n, t and the low part of the modulus are decimal. The two field elements are hexadecimal. Bit i represents the coefficient of the degree-i monomial.

## Regeneration

The optional generator needs GCC with C++20 and PCLMULQDQ on x86-64. The Python driver obtains parameters from `jobs.py`, runs independent copies of the generator and compares the sorted output against the CSV. Use fewer jobs to reduce memory use.

```sh
mkdir -p build
g++ -O3 -std=c++20 -march=native search.cpp -o build/search
python3 reproduce.py --jobs 4
cmp product.csv build/regenerated.csv
```

To rebuild the PDF with LaTeX, use the following commands. The generated metadata may differ.

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build product.tex || exit 1
done
```
