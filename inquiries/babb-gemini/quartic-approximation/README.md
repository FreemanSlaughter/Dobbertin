# Short relations for a lift of a Gold power

[Paper](approx.pdf) · [Source](approx.tex) · [Independent checks](verify.py)

Let `n = pm`, with odd `3 ≤ p ≤ 127` and `m ≥ 1,920,000,000`.
For a support of four distinct positions, assume `gcd(A,p) = 1`.

* Two pairs `{0, Am, t, t + Bm}` with `gcd(B,p) = 1` cannot be APN.
* An adjacent carry `{0, Am, 1 + Bm, t}` can be APN only if the additive order of `t` modulo `m` is at most `5p`.

There is no condition on the factorization or parity of `m`.
The cost estimate comes from [two pairs](../quartic-lift-pairs/) and [an adjacent carry](../quartic-lift-single/). The lattice proof either uses its shortest vector directly or chooses a complementary vector with a first coordinate coprime to `m`.

## Reproduction

Use Python 3.10 or later with assertions enabled, standard library only.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The checker exhausts the residue-cover recursion at lengths 34, 46 and 300,
checks both parity bounds for arbitrarily many primes, and compares all
1,500 endpoint expressions by integer or rational arithmetic. It also
tests the changes of basis in 18,601 small examples and finds 32 direct
relations near the threshold.

Rebuild in this directory with the same TeX distribution and fonts.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for i in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build approx.tex
done
cmp build/approx.pdf approx.pdf
```
