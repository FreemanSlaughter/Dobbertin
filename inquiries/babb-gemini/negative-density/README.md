# Derivative densities for two negative blocks

[Theorem 1](density.pdf) determines the full derivative histogram, up
to a square-root error for fixed parameters, for

```text
d = −A − B·2ᵗ  (mod 2ⁿ−1),        ℓt ≡ u (mod n),
A,B positive odd,  ℓ ≥ 3,  u ≥ 1,  gcd(ℓ,u) = gcd(ℓ,n) = 1,  n ≥ ℓ.
```

The coefficients may coincide, share factors or equal one.
Write `Q = 2ⁿ`. A fiber counts unordered pairs `{x,x+1}` giving
the same derivative output. Set

```text
M = max(A^ℓ, 2ᵘ B^ℓ)          m = min(A^ℓ, 2ᵘ B^ℓ)
N = 2^(ℓ−1) M + (−1)^(ℓ−1) m
J = min(2^v₂(A+1), 2ᵘ).
```

Choose a random permutation of `N` letters and independently mark a
uniform even subset. The leading law counts fixed unmarked letters.
For `J = 2` use all permutations. For `J ≥ 4` use the permutations
with sign `εⁿ`. When `A^ℓ > 2ᵘ B^ℓ` the sign `ε` is negative exactly
for `u = 2`. When `A^ℓ < 2ᵘ B^ℓ` it is negative exactly for
`A ≡ 3 (mod 8)`.

## Consequences

* The rank coefficient is at most `45877/145152`. The leading
  proportion of fibers with exactly two pairs is at least
  `10869/143360`. Both extrema occur precisely for `A = B = u = 1`
  and `ℓ = 3`. Corollary 2 gives an explicit threshold for rank below
  `0.35 Q` and more than `Q/20` double fibers.
* Under `u + ℓ log₂(A+B) = o(n)` the rank and exact-double bounds apply
  to the upper and lower limits. If `N` also tends to infinity, the
  whole histogram approaches Poisson with mean one half.
* Theorem 16 gives the sharp eventual maximum. When odd permutations
  are required the bound is `N−2`. Otherwise it is `N`, with a possible
  extra pair at output one determined by a finite permutation order.
  For `A = B = 1` the bound is always `N`.
* At order three with `A = B = u = 1` the first degree attaining
  the nine-pair upper bound is 28. All eligible multiples of 28
  also attain it.

## Certificates and checks

[histogram.csv](histogram.csv) gives the complete histogram in the
16 eligible degrees below 28. [nine.csv](nine.csv) gives five full
fibers, in degrees 28, 32, 34, 35 and 37. Each tail denotes the
polynomial whose binary encoding is `(1 << n) + tail`. Coordinates
use the polynomial basis, low bit first, written in decimal.

Use standard-library Python 3.10 or later with assertions enabled.
Run from this directory.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier rebuilds the small histograms by polynomial division,
Euclidean inversion and Frobenius orbits on the original pairs.
It covers 57,521,880 pairs and checks the large examples by direct
exponentiation. It also recomputes 63,504 boundary settings, 2,430
Betti estimates, 101 kernel permutation signs, 78 complete leading
permutations on 822,973 labels and all 92,897,280 permutation and
marking choices for nine letters.

## Reproducing the data and PDF

The optional generator uses C++20 with PCLMULQDQ on x86-64.
It enumerates trace-zero elements in a normal basis. In witness mode
the last argument bounds the number of retained output counters by
a power of two. A missing witness in that mode alone is inconclusive.

```sh
mkdir -p build
g++ -std=c++20 -O3 -mpclmul -msse4.1 nine.cpp -o build/nine
build/nine >build/histogram.csv
cmp histogram.csv build/histogram.csv
{
  echo 'n,t,tail,b,x1,x2,x3,x4,x5,x6,x7,x8,x9'
  build/nine 28 3 29
  build/nine 32 141 29
  build/nine 34 27 29
  build/nine 35 5 29
  build/nine 37 63 29
} >build/nine.csv
cmp nine.csv build/nine.csv
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build density.tex || exit 1
done
cmp build/density.pdf density.pdf
```

The PDF comparison assumes the same TeX installation.
