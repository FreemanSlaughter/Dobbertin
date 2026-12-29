# Signed blocks at higher fractional orders

[Paper](blocks.pdf) · [Source](blocks.tex) · [Independent checks](verify.py) · [796 collision witnesses](witnesses.csv)

For odd nonzero integers a,b, let ℓ ≥ 2, u ≥ 1 and gcd(ℓ,u) = 1. In degree n ≥ 3 coprime to ℓ, take ℓt ≡ u modulo n. The exponent is a + b·2ᵗ.

**Theorem 1** proves existence of a shift-stable geometric collision component for every ℓ ≥ 3 when both coefficients are negative, or when their signs differ and both absolute values are at least three. The proof uses the genus of a generic row to control rational symmetries. It separates critical images even with common factors and accounts for the branches at the boundary.

**Theorem 2** combines this with the [positive case](../../../blocks/), the two directions of a moving bit ([forward](../../../moving/) and [reverse](../../../positions/)), [signed shifts](../../../signed/), [subtraction](../../../subtraction/) and the [order-two classification](../binomial-valuations/). The following are the only cases without a stable component.

| ℓ | u | (a,b) | APN criterion |
| --- | --- | --- | --- |
| Any | Any | (1,1) | Gold, gcd(t,n) = 1 |
| 2 | Any | (1 + 2ᵘ,−1) | Kasami, gcd(t,n) = 1 |
| 2 | 1 | (1,3) | Welch, every odd n |
| 2 | 1 | (−1,1) | Inverse Gold, every odd n |

Write M = max(a,−3a) + max(b,−3b). For every other choice, APN fails if n > (6 + 4 log₂ M)ℓ + 4u. The [weighted degree estimate](../quartic-prime-bound/) gives a sharper test for individual formulas.

**Corollary 3** gives an explicit necessary and sufficient APN test for every moving position with gcd(n,210) = 1 and n > 32 log₂(√8 M). There is no restriction on the signs. Remove individual factors of two from the coefficients by adjusting the position and applying an output rotation.

## Complete order-three examples

The last section classifies 24 formulas for every n ≥ 3 with 3 not dividing n. The rows of [examples.txt](examples.txt) are u, a, b, and the first degree above the analytic bound. The cutoffs range from 41 through 64.

From this directory run Python 3.10 or later with assertions enabled and only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The checker brackets the positive cube root of two by rationals and expands the weighted coefficient independently. It checks all 842 residual cases, comprising 796 collisions (416 already in proper subfields) and 46 positive cases by exhaustive enumeration. It checks every printed table entry against these computations. Other checks cover 12,034 signed degree comparisons, 706 local expansions over the field of order 8,192 and 17,346 lattice approximations.

A witness row lists u, a, b, n, t, subfield degree m, modulus tail, x and y as decimal integers. The implicit leading term of the binary modulus is Xᵐ. Its irreducibility and the original derivative equality are checked directly.

## Optional regeneration

The generator uses GCC with C++20, OpenMP and x86-64 PCLMULQDQ. It is deterministic. The four search threads can take several minutes.

```sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra -march=native -fopenmp search.cpp -o build/search
OMP_NUM_THREADS=4 build/search < examples.txt > build/regenerated.csv
cmp witnesses.csv build/regenerated.csv
```

For a byte comparison of the PDF use the same TeX distribution and fonts.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build blocks.tex
done
cmp blocks.pdf build/blocks.pdf
```
