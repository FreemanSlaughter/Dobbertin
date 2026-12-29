# Binary rank for two signed blocks

[Theorem 4](rank.pdf) is an explicit moving-position test. Take odd
integers `a,b` with `|a|,|b| ≥ 3`, put `H = |a| + |b|` and set
`α = log₂(1536 H⁴)`. In a prime degree `n ≥ 27α`, let `D` be the
smaller of the distances of `t` and `2t` to the nearest multiple of `n`.
Then

```text
D ≥ 4α  ⇒  W(a + b·2ᵗ) < 0.35·2ⁿ < 0.39·2ⁿ < W(15).
```

For fixed coefficients this leaves bounded intervals at the two ends
and the middle. Individual powers may also satisfy the test of Theorem
3 with a shorter relation. The comparison uses the curve calculation
for 15 in the [odd-offset paper](../offset-all-odd/).

## Scope and proof

Theorem 3 allows composite degrees and either sign. For
`ℓ ≥ 3, u ≥ 1, gcd(ℓ,u) = gcd(n,ℓ) = 1, n ≥ ℓ, ℓt ≡ u (mod n)`
it gives three explicit upper bounds on the rank. Along a sequence
with `u + ℓ log₂ H = o(n)` the upper limit of `W/2ⁿ` is at most
`28673/90720`. If in addition `ℓ + u + H` tends to infinity, the upper
bound becomes `(1−exp(−1))/2`. The paper also gives the corresponding
prime-degree limits directly in terms of the moving position.

For opposite signs we count lists of translation pairs within the
same connected component of a graph defined by local inertia. The
argument only needs a lower bound on the size of each component.
It gives an upper bound on the odd proportion without determining
the whole histogram. For the other signs the inputs are the
[positive-block theorem](../../../density/) and
[the law for negative blocks](../negative-density/).
The [inertia calculations](../mixed-block-density/) supply the
local different estimates for opposite signs. The separate
[negative-first theorem](../mixed-block-reverse/) goes further in
one order of the signs.

## Verification

Run from this directory with standard-library Python 3.10 or newer
and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

[positions.csv](positions.csv) gives `H,n,t,h,r` with `ht ≡ r (mod n)`.
A negative `r` calls for rotating the exponent and exchanging the two
coefficients. For each row of the paper's threshold table the checker
reconstructs the first eligible prime and all its qualifying positions.
It enumerates lattice vectors independently and checks the final
third-moment bound with fractions for all 3,638 positions. It checks
11,016,960 signed permutations and the two split actions in degrees
5 through 8, the inertia estimates at 84,480 signed settings, and
3,408 complete-intersection degree series.

Regenerate the table and paper with

```sh
mkdir -p build
python3 generate.py >build/positions.csv
cmp positions.csv build/positions.csv
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build rank.tex || exit 1
done
cmp rank.pdf build/rank.pdf
```

The PDF comparison assumes the same TeX installation.
