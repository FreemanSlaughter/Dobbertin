# A negative initial block and a positive moving block

[Theorem 1](reverse.pdf) gives the geometric sheet count and transitivity
on ordered pairs of sheets above distinct letters for
`−B + A·2^t` with odd `A,B ≥ 3`, `ℓ ≥ 3`, `u ≥ 1`,
`gcd(ℓ,u) = 1` and `ℓt ≡ u (mod n)`. The proof uses the
[generic path and inertia calculations](../mixed-block-density/).
It compares the different over one and the wild excess over zero and
infinity with the minimum size of an inertia orbit.

Corollary 2 determines the normalized factorial moments through
`N−2` for `N` letters. It gives the rank density upper bound
`28673/90720`, explicit sufficient thresholds for rank below
`0.39·2^n`, `0.317·2^n` and `0.316061·2^n`, and the Poisson limit
for growing letter counts in the stated range. The hypotheses on
dimensions include `n ≥ ℓ` and `gcd(n,ℓ) = 1`.

## Reproduction

Run from this directory with standard-library Python 3.9 or newer
and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The [twelve threshold examples](bounds.csv) record the first integer
dimension satisfying each numerical sufficient inequality, before
the coprimality test. They do not claim optimal cutoffs for the ranks.
The verifier enumerates the boundary patterns, checks the ordered
degree and integer thresholds, and tests the different estimates
on 6,075 parameter settings including small exceptional
coefficients.

To regenerate the examples and compile the paper, use the ignored
build directory.

```sh
mkdir -p build
python3 generate.py >build/bounds.csv
cmp bounds.csv build/bounds.csv
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build reverse.tex || exit 1
done
```
