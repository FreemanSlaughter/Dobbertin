# Repeated residues in weight four

The [paper](repeated.pdf) bounds the reduced denominator of a fixed
weight-four APN template. Use positions `uᵢ/e` modulo `n` with
`0 = u₀ < u₁ < u₂ < u₃`, `gcd(e,u₁,u₂,u₃) = 1`,
`gcd(n,e) = 1`, and `n > 14e + 6u₃`.

Theorem 1 gives the following necessary conditions for APN.

| Distinct residues of the four numerators modulo `e` | Upper bound on `e` |
| ---: | ---: |
| 1 | 1 |
| 2 | 6 |
| 3 | 98,571 |
| 4 | 2³⁶ |

The bounds hold in composite and prime dimensions. Classification
within these bounds remains open in this paper.

For repeated residues [repeated.tex](repeated.tex) groups coincident
coordinates into odd powers and constructs a stable component of
the derivative coincidence variety. The last section, in
[denominator.tex](denominator.tex), sharpens the distinct-residue
bound using short paths and integer relations. See the companion
papers on [three slopes](../quartic-three-slopes/three.tex),
[fixed templates](../quartic-fixed/fixed.tex),
[distinct residues](../quartic-distinct/distinct.tex), and
[four-term progressions](../quartic-progressions/progressions.tex)
for the cited results.

## Verification

Run these commands in this directory with Python 3.10 or later,
the standard library, and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier checks 900 Betti coefficient lists, 14,989 coprime
step pairs, 4,267 primitive triples, and 18,045 character tests.
It checks 255 finite-field configurations, split into 102 with
two residues, 45 with a unique shortest step sequence, and 108
with equal costs. For each it tests the incidence equations and
Jacobian ranks at the active family and at the intersection, then
a Jacobian minor at the torus specialization. These small examples
test the local constructions. The universal bounds follow from the
proofs in the paper.

## Document build

Use TeX Live with pdfLaTeX. Byte-for-byte comparison assumes
matching fonts and TeX versions.

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build repeated.tex
done
cmp build/repeated.pdf repeated.pdf
```
