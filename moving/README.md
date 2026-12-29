# A moving binary position

[Paper](moving.pdf) · [Source](moving.tex) · [Definition of the collision space](../templates/)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

For every odd m > 1, ℓ ≥ 2 and positive a coprime to ℓ, the formula P = m + T^a, Q = 1 has a shift-stable geometric component. Given n ≥ ℓ coprime to ℓ, let b in [0,n−1] solve ℓb ≡ a mod n. The power m + 2^b fails APN if

    2^n > B²
    B = ℓ + 1 + (8m(m+2)²)^ℓ (20/9)^(2a).

The proof uses local inertia on translation pairs. The exceptional case ℓ = 2 and 2^a = m(m−1) + 2^v₂(m−1) with m−1 not a power of two requires a different argument. Several critical points then have the same critical value. Primitivity and the Liebeck–Saxl bound replace the single ramified pair argument.

## Verification

The proof is theoretical. Rebuild with two runs of `pdflatex -halt-on-error moving.tex` and check the distributed files with `sha256sum -c SHA256SUMS` before rebuilding. The fixed point estimate and its references are in Section 3 of [Fractional Frobenius exponents](../templates/templates.pdf).

The numerical example in the last section can be checked exactly with Python.

```python
from fractions import Fraction
m, ell, a = 91, 2, 13
assert 2**a == m*(m-1) + ((m-1) & -(m-1))
assert (m**ell + 2**a - 1)//2 == 8236
B = ell+1 + (8*m*(m+2)**2)**ell * Fraction(20,9)**(2*a)
assert 2**150 < B**2 < 2**151
```

The formula has a positive shift. Rotating a negative shift results in a different formula with constant coefficient one.
