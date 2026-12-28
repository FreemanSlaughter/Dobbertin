# Signed shifts and stable components

[Paper](signed.pdf) · [Source](signed.tex) · [Local rotations](rotations.tex) · [Passage to the component](component.tex) · [Reversed shift](reversed.tex) · [Single runs](single.tex)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Let r ≥ 3 be odd, ℓ ≥ 2 and u > 0 coprime to ℓ. Theorem 1 constructs a shift-stable component for **both T^u − r and 1 − rT^u**. Set

    M = 3r + 2
    B = ℓ + 1 + (8M³)^ℓ (20/9)^(2u)

If n ≥ ℓ is coprime to ℓ and ℓb ≡ u modulo n, the powers 2^b − r and 1 − r·2^b fail APN whenever 2^n > B². The proof isolates a single cycle in a permutation group with the same orbits on ordered pairs as the geometric monodromy group.

## Consequence for every position

For 0 ≤ b < n, gcd(n,210) = 1 and n > 100 log₂(6r+4), the power 2^b − r is APN exactly when 9b ≤ n and its signed odd part is −1, Gold or Kasami, with index coprime to n for the last two forms. The paper also treats r = 1 separately at the level of fixed formulas.

## Verification

Check the distribution with `sha256sum -c SHA256SUMS`. Run `pdflatex -halt-on-error signed.tex` twice to rebuild. There is no finite enumeration in this proof.

The paper uses the primitive cycle theorem of Jones, the [fixed point estimate](../templates/), the [integer and signed fraction bound](../report-III/source/geometry.tex), and the [short approximation argument](../positions/). The single-run endpoint uses [Moore triples](../moore-triples/).
