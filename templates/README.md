# Fractional Frobenius exponents

[Research draft](templates.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

Fix a positive integer ℓ and integer polynomials P and Q with odd constant terms and distinct nonzero evaluations at θ = 2^(1/ℓ). For dimensions n coprime to ℓ, put e = ℓ⁻¹ modulo n and use the exponent P(2^e)/Q(2^e) modulo 2^n − 1.

* **Theorem 1** gives an effective dichotomy for each fixed formula. Either it fails in every sufficiently large admissible dimension or it gives APN powers in all sufficiently large prime dimensions. More generally, failure beyond an explicit threshold is equivalent to divisibility by a member of a finite list. A nonunit denominator counts as failure.
* **Theorem 6 and Proposition 8** give an exact algebraic test for whether such a formula agrees with one of the six standard families up to rotation and inversion in large dimensions. The test allows varying Gold and Kasami indices.
* **Theorem 9** constructs a shift-stable component for the exponents m + 2^e with m > 1, m ≡ 1 modulo 4 and ℓ ≥ 2. This excludes all sufficiently large admissible dimensions with a bound in Section 4.
* **Corollary 10** classifies 13 + 2^((n+1)/2) for every odd n ≥ 3. The only APN dimensions are 3, 5 and 7.

The fixed-formula bound depends on ℓ and the size of the polynomials. This dependence prevents a deduction for arbitrary exponents in a specified dimension. No nonstandard APN example is claimed.

## Verification and use

Run with Python 3.10 or later and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 standard.py --self-test
python3 standard.py 2 '[13,1]' '[1]' --n 7 --n 127 --show-d
python3 verify_offset.py
```

[Classifier instructions](standard.md) explain the exact arithmetic and the command line. The classifier tests membership in the six families. It does not enumerate the geometric components of a general formula. The last command checks the bound 126, three positive cases and all 59 collisions in dimensions 9 through 125. It uses no search code.

The optional generator uses a degree-170 polynomial, as explained in Section 6.5. Run it with a C++20 compiler on x86-64 supporting PCLMULQDQ.

```sh
g++ -O3 -std=c++20 -march=native find13.cpp -o /tmp/find-offset
cut -d, -f1,2 offset13.csv | tr ',' ' ' | /tmp/find-offset > /tmp/rebuilt-offset.csv
cmp /tmp/rebuilt-offset.csv offset13.csv
```

Run `pdflatex templates.tex` three times to rebuild the paper. The point count uses the [fixed point argument](../moore-triples/) and the [complete intersection estimates](../cubic-ratios/).
