# Subtracting a moving power of two

[Paper](subtraction.pdf) · [Main source](subtraction.tex) · [First shift](minus.tex) · [General shift](minus-power.tex) · [Reverse](reverse.tex) · [Point estimate](closed.tex) · [Classification](allpositions.tex) · [Calculator](classify.py)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

For odd m ≥ 3 and 0 ≤ b < n, the paper gives necessary and sufficient conditions for the power m − 2^b to be APN whenever any one row holds.

| Coprimality | Strict lower bound on n |
|---|---|
| gcd(n,210) = 1 | 32 log₂(2m+16) |
| gcd(n,30) = 1 | 36 log₂(2m+16) |
| gcd(n,6) = 1 | 69 log₂(2m+16) |

Every APN case is inverse, Gold or Kasami up to rotation. Corollaries 5 and 6 give the exact tests. For example, at n = 149 and m = 3, the position b = 75 gives Kasami, while b = 74 fails APN.

The geometric statements apply for all shift denominators ℓ ≥ 2 and positive u coprime to ℓ. The formula mT^u − 1 always has a shift-stable component. For m − T^u the only exception is ℓ = 2 and m = 2^u + 1. The proofs use the [secant criterion](../secants/) and the lifting argument of [A shared fractional shift](../neighbors/). The last section applies Minkowski’s convex body theorem to choose the shift parameters.

## Reproduce

```sh
sha256sum -c SHA256SUMS
python3 -B classify.py 3 75 149
python3 -B classify.py 3 74 149
python3 -B classify.py --check
pdflatex -halt-on-error subtraction.tex
pdflatex -halt-on-error subtraction.tex
```

The calculator accepts m, b and n in that order and uses integer comparisons for the size conditions. The check compares all in-range positions for odd m from 3 through 255 at the eight listed dimensions in the code against the standard families, including rotations and inverses. The 111,142 comparisons have 431 standard occurrences. These checks test the classification against known families. Failure of APN for the other cases relies on the proof in the research draft.
