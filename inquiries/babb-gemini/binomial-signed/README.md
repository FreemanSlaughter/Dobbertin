# Signed half-Frobenius binomials with a unit coefficient

[Draft](signed.pdf) · [LaTeX](signed.tex) · [Finite section](finite.tex) · [Classification table](classifications.csv) · [Witnesses](witnesses.csv)

Write \(T=2^{(n+1)/2}\) for odd \(n\ge3\). For odd integer coefficients with \(\min(|a|,|b|)=1\) and at least one negative sign, only \(3-T\) and \(-1+T\) are APN in unbounded odd dimensions. Both are APN in every odd dimension considered. Theorem 1 treats the six remaining families, with \(-1-T\) obtained from \(1-T\) by reciprocity. The latter two powers are APN precisely in dimension 5.

The finite section classifies all 60 coefficient pairs in the six rows of Theorem 1 through \(m=21\). Each classification row gives the two signed coefficients, the cohomology bound, the first excluded dimension from the analytic estimate, the number of witnesses and the complete space-separated list of APN dimensions.

## Independent verification

Use Python 3.10 or newer with assertions enabled from this directory.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The standard-library verifier recomputes the 60 cutoffs using two exact formulas, checks 1,315 non-APN witnesses, and verifies 138 APN cases by exhaustive derivative enumeration. It also checks symbolic local identities, Laurent orders and pole arithmetic. Each witness row gives the signed coefficients, odd dimension, modulus tail and two inputs in decimal. Bits encode polynomial coefficients from low to high degree. The verifier checks irreducibility of the monic modulus, distinctness up to translation, and equality of the two derivatives using the positive exponent representative.

## Optional regeneration

A C++20 compiler on x86-64 with PCLMULQDQ is required. The generator writes a separate report of small APN cases to standard error. The proof uses the witnesses and independent positive checks.

```sh
mkdir -p build
g++ -O3 -march=native -std=c++20 search.cpp -o build/search
build/search > build/regenerated.csv
cmp witnesses.csv build/regenerated.csv
```

To recompile the PDF, run the following commands. PDF metadata can change on recompilation.

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build signed.tex || exit 1
done
```

The proof and finite certificates have had an internal adversarial review. External peer review is pending.
