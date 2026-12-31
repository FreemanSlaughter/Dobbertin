# Weighted bounds for conjugate arrays

[Corollary 2](weighted.pdf) treats `n = p m` with `p ≥ 3` odd.
Suppose `l t ≡ r mod m` with `l r ≠ 0` and put `d = gcd(l,m)`.
For distinct positions and `gcd(A,p) = 1`, either row excludes
APN above the strict bound on `m`.

| Positions modulo `n` | Additional condition | Bound on `m` |
| --- | --- | --- |
| `{0,A m,t,t+B m}` | `gcd(B,p) = 1` | `p d (10.455 abs(l) + 4 abs(r))` |
| `{0,A m,1+B m,t}` | None | `p d (12.115 abs(l) + 4 abs(r))` |

Theorem 1 gives the full coefficient test and treats two unequal
future offsets and higher shifts. Corollary 5 gives inclusive
bounds `19p`, `30p`, `35p` for three lifts from weight three.
At index 3 the bounds are `57`, `83`, `97`.

The proof uses the components from the papers on
[paired positions](../quartic-lift-pairs/) and
[adjacent carries](../quartic-lift-single/).
It controls the singular fibers of the cyclic Jacobian blocks
and applies the [weighted degree bound](../quartic-prime-bound/)
on the original equations. At length one the
[direct descent estimate](../quartic-kasami-lifts/) also applies.

## Reproduction

Run from this directory with Python 3.10 or later, the standard
library and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The exact checks include the logarithmic inequalities and the
table of thresholds. The verifier also tests local configurations
in 250,560 matrices over the field of order four, 1,088 differential
spaces, 50,362 permutations with marked blocks, 893,952 patterns
of zero counts with both successor permutations, 1,524 monomial
exponent matrices and 1,728 shift cycles. These tests illustrate
the general arguments in [weighted.tex](weighted.tex).

To reproduce the PDF, use TeX Live with matching fonts and versions.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build weighted.tex
done
cmp build/weighted.pdf weighted.pdf
~~~
