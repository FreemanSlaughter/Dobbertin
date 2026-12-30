# A positive initial block and a negative moving block

[Theorem 1](forward.pdf) gives the geometric degree for
`A − B·2^t` and proves transitivity on ordered pairs of sheets
above distinct translation pairs. The hypotheses are odd
`A,B ≥ 3`, `ℓ ≥ 3`, `u ≥ 1`, `gcd(ℓ,u) = 1` and `ℓt ≡ u (mod n)`.
The proof builds on [inertia for opposite signs](../mixed-block-density/).
It bounds the different of a possible intermediate cover by
comparing ramification indices at each target value. A local
calculation at the binary boundary gives a stronger restriction
when `A = 2B + 1`.

Corollary 2 applies for `n ≥ ℓ` and `gcd(n,ℓ) = 1`. It computes
the normalized factorial moments through `N−2` for `N` letters.
It bounds the rank density by `28673/90720` and gives explicit
sufficient conditions for rank below `0.39·2^n`, `0.317·2^n`
and `0.316061·2^n`. The paper also gives a Poisson limit for
growing letter counts. The [reverse order](../mixed-block-reverse/)
has its own degree and boundary calculations.

## Verification

From this directory, run standard-library Python 3.9 or newer with
assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The [certificate](bounds.csv.gz) records all 13,883 settings
in the finite comparison. Each row gives the coefficients,
path length, shift numerator, letter count, termination type and
successive bounds on the inner degree and different. The verifier
constructs the two required ranges separately. It recovers local
orders by a recurrence, validates every pass by rational comparisons
and checks the arithmetic constants in the analytic estimates.

To regenerate the certificate and compile the paper, use the ignored
build directory.

```sh
mkdir -p build
python3 generate.py >build/bounds.csv.gz
cmp bounds.csv.gz build/bounds.csv.gz
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build forward.tex || exit 1
done
```
