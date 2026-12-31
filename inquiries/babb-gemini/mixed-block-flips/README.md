# Flip parity for two blocks

[Theorem 1](flips.pdf) determines the sign on ordered sheets
for exponents `a + b·2^t` with opposite signs, odd
`|a|, |b| ≥ 3`, `ℓ ≥ 3`, `u ≥ 1`, `gcd(ℓ,u) = 1` and
`ℓt ≡ u (mod n)`. The derivative law uses `n ≥ ℓ` coprime to `ℓ`.
The two cases are `(a,b) = (A,−B)` and `(−B,A)`.

* For `u ≥ 2`, an odd permutation occurs in the geometric group only
  in forward order, exactly when `|A−1−2^u B| = 2` or when
  `u = 2` and `A = 2B+1`.
* For `u = 1`, the local principal-part test works at any height.
  The short classification in Section 7 applies for all path
  lengths when `B ≤ 511` forward or `A ≤ 511` in reverse.
  In particular `|(A−1)^2−2B^2| = 2` suffices in forward
  order at every height.
* When the geometric sheet permutations are even, formula (1)
  determines the arithmetic shift sign. Its proof uses weighted
  Laurent series and a trace calculation over the binary and
  infinite limits of the derivative system.

Corollary 2 gives the entire derivative histogram main term
when `J = min(2^u, 2^v₂(a−1)) = 2`. This includes every
case with `u = 1`. For larger `J` the letter permutation
sign still enters the last two moments.

The underlying group results are in [inertia for opposite signs](../mixed-block-density/),
[forward order](../mixed-block-forward/) and [reverse order](../mixed-block-reverse/).

## Verification

Run from this directory with standard-library Python 3.10 or newer
and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The [certificate](coefficients.csv) has one row per comparison
in Theorem 9. Each records the two local exponents, number of
strict increases, sign of the exponent difference, pole-order
limit, and number of surviving terms. A dash means the
corresponding length is unavailable in reverse order.
The verifier reconstructs both ranges independently and
traverses the congruences in the opposite direction from
the generator. It checks 1,590 forward and 1,414 reverse
comparisons, plus six separate Pell cases. An additional
series calculation checks the arithmetic formula on 4,320
settings with 56,619 infinity factors.

To regenerate the certificate and compile the paper, use
the ignored build directory.

```sh
mkdir -p build
python3 generate.py >build/coefficients.csv
cmp coefficients.csv build/coefficients.csv
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build flips.tex || exit 1
done
```
