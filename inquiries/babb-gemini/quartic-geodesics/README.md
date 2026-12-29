# Three residues and shortest paths

The [paper](geodesics.pdf) improves the three-residue part of
[Repeated residues in weight four](../quartic-repeated/repeated.pdf)
from `e ≤ 98,571` to `e ≤ 24`.

Use positions `uᵢ/e` modulo `n` with
`0 = u₀ < u₁ < u₂ < u₃`, `gcd(e,u₁,u₂,u₃) = 1`,
`gcd(n,e) = 1` and `n > 14e + 6u₃`. If exactly three different
numerator residues occur modulo `e`, then an APN power with these
positions requires `e ≤ 24`. This applies in prime and composite
dimensions. The paper leaves the smaller denominators open.

The proof compares components of a collision variety using
shortest paths on a cyclic group. It treats cancellation in a
sum over tied paths by differentiating on a torus. The lattice
of shortest representatives bounds the number of directions
lost in this comparison. The only remaining finite checks in the
proof are small enumerations of lattice shapes and residues.

## Verification

Run the following in this directory with Python 3.10 or later,
the standard library, and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier checks the arithmetic in the proof, including all
14 exceptional cut shapes in the last table. It compares 900
Betti coefficient lists and tests 134,195 usable directions on
small circles, including 46,342 with multiple shortest paths.
For 576 examples over the field of order `2^17` it evaluates
the ungrouped equations, checks the two Jacobian calculations,
and compares the path sum against a determinant computed by
elimination. Of these examples 234 involve tied paths.
The local examples test the formulas in the general proof.

## Document build

Use TeX Live with pdfLaTeX. Byte-for-byte comparison assumes
matching fonts and TeX versions.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build geodesics.tex
done
cmp build/geodesics.pdf geodesics.pdf
```
