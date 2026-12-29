# Binary ranks for signed fractions

[Research draft](signed.pdf) · [LaTeX](signed.tex) · [Finite classifications](certificates.csv)

For coprime odd a > b ≥ 1, reduce a signed fraction modulo 2ⁿ−1 when b is invertible. The negative sign is covered unless b = 1 and a + 1 is a power of two. For the positive sign take b > 1 and gcd(n,v₂(a−1)) = 1. This last condition is automatic at prime n with 2ⁿ > a and unnecessary if gcd((a−1)/2,(b−1)/2) = 1.

Let N = ab for the negative sign and N = b(a−1)/2 for the positive sign. For q = 2ⁿ the main theorem excludes APN when √q ≥ 10N². When √q ≥ 64N³, the binary rank is below 0.383q and more than q/40 derivative values have exactly two unordered input pairs. In prime degree this gives a strict comparison with the run of length four.

The proof uses one rational function on a line, a transitivity argument for its geometric group and a separate indecomposability theorem for the odd-degree derivative quotient. For either sign under the theorem’s hypotheses, if a → ∞ and log₂(ab) = o(n), the fiber sizes converge in distribution to Poisson with mean 1/2. For a fixed negative Gold exponent the paper gives an exact finite correction to the rank coefficient.

The classification table covers negative integers of the theorem through magnitude 127 in every degree n ≥ 2 and both signs for 3 ≤ b < a ≤ 31 in every prime degree with invertible denominator. The 3,572 rows consist of 3,043 explicit collisions and 529 APN cases. All APN cases have degree at most 13. There has been an internal adversarial review. External peer review is pending.

## Verification

Run Python 3.10 or newer in this directory with assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The independent verifier checks the constants by integer and rational arithmetic. It also tests the rational parametrization in three small fields, reconstructs the list of finite cases and checks each modulus and derivative directly. Columns give the signed numerator, denominator, degree, low part of the polynomial modulus, result and optional field elements x and y. All entries are decimal. Bit i is the coefficient of Zⁱ. For a collision, x and y belong to different input pairs with identical derivatives at one. For each APN row the verifier enumerates every input pair.

## Optional regeneration

The generator uses C++20 and PCLMULQDQ on x86-64. In a fresh build directory the search takes several minutes.

```sh
mkdir -p build
g++ -O3 -std=c++20 -mpclmul -march=native search.cpp -o build/search
build/search > build/regenerated.csv
cmp certificates.csv build/regenerated.csv
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build signed.tex || exit 1
done
```

PDF metadata can differ between builds.
