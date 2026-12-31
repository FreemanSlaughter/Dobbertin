# Weight four with four distinct slopes

[Research draft](lines.pdf) · [LaTeX](lines.tex) · [Bounds calculator](bounds.py) · [Independent tests](verify.py)

Fix four integer constants cᵢ, distinct integer slopes bᵢ and a common positive denominator D. At a prime n consider the four positions (cᵢ + bᵢt)/D modulo n. Theorem 1 gives an explicit M such that for n > M an APN support requires p + qt ≡ 0 modulo n with |p| ≤ M and 1 ≤ q ≤ M. This leaves a fixed finite list of rational parameters.

Together with the [two-relation theorem](../quartic-prime/), this implies that in prime degrees n > 2²³⁵ every APN support of size four contains two positions whose difference is a rational with numerator and denominator of absolute value at most 2²³⁵. The large bound makes the finiteness assertion explicit. The classification of the remaining templates is open.

The proof puts the two derivative input lists equal outside separated sets of sites. Multiplicative relations create intersecting families, and a change of Frobenius powers recovers full row rank at the intersections. The argument treats coincident orders of terms by a recurrence in characteristic two.

## Verification and bounds

Use Python 3.10 or newer in this directory with assertions enabled. Only the standard library is needed.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
python3 bounds.py 2 0 0 1 0 0 2 3 4
```

The calculator reads D, the four constants and the four slopes in that order. The example gives 549755813888. The verifier checks the two forms of the Betti bound on 108 lists, the four corners of 4,455 rational approximation boxes, and 33,990 choices of terminal label. It also constructs 14 full transformed Jacobians over the field of order 2¹³ and checks their ranks using every entry, including the extra entries allowed by rounding. These finite checks supplement the general proof. The theorem uses no unverified search for collisions.

## Rebuild

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build lines.tex || exit 1
done
```

PDF metadata can differ between builds. These results have undergone internal adversarial review. External peer review is pending.
