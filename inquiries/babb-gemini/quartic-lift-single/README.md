# An adjacent carry over a subfield

The [paper](single.pdf) treats `S = {0,A m,k+B m,t}` of size four
modulo `n = p m`, with `p ≥ 3` odd, `gcd(A,p) = 1` and `k ≥ 1`.
Take `d | m`, `M = m/d` and positive `ℓ,u` with `gcd(ℓ,M) = 1`.
Either row of this table excludes APN under its stated hypotheses
when `m` strictly exceeds the indicated bound.

| Condition modulo M | Auxiliary s | All odd p | Alternative at p = 3 |
| --- | --- | --- | --- |
| `k = 1` and `ℓt ≡ u` | `max(ℓ,u)` | `p d²(19ℓ+5s)` | `d²(41ℓ+14s)` |
| `ℓt ≡ −u` | `u+kℓ` | `p d²(14ℓ+5s)` | `d²(43ℓ+14s)` |

The argument uses the [conjugate arrays and twisted point count](../quartic-lift-pairs/).
For the positive sign a local chart at zero gives equations for
radicals along cycles. For the negative sign a chart at infinity
also gives purely inseparable roots. Derivatives in the base
coordinates recover the rank needed for the lift.

## Verification

Use Python 3.10 or later with the standard library and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier compares 144 Betti coefficient lists and checks the
constants for the count at infinity. It expands the four-slot products
on 2,475 examples, with exact rational representatives of the weight
intervals in the proof. It checks 7,461 cycles and 5,268 pairs of
binary differential matrices. These samples test formulas used in
the general proof.

## Document build

Use TeX Live with pdfLaTeX. Byte-for-byte comparison assumes
matching fonts and TeX versions.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build single.tex
done
cmp build/single.pdf single.pdf
~~~
