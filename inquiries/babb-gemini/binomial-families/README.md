# Positive binomials in the square root of Frobenius

[Draft](positive.pdf) · [LaTeX](positive.tex) · [Classification table](classifications.csv) · [Witnesses](witnesses.csv)

Theorem 1 excludes \(a+b\,2^{(n+1)/2}\) from being APN for all sufficiently large odd \(n\) when \(a,b\ge3\) are fixed odd integers. The argument gives geometric irreducibility of the normalized collision surface and an explicit threshold. Outside cases I–III, the rank corollary gives \(W\le q/3+O_{a,b}(\sqrt q)\) with an explicit constant and a cutoff for \(W<0.39q\).

The finite section lists all APN dimensions for every ordered pair of odd coefficients from 3 through 31 and for the pair \((51,35)\). The classification table gives the coefficients, the cohomology bound, the exclusion cutoff, the rank cutoff where applicable, the number of witnesses and the complete space-separated list of odd APN dimensions at least three. The largest APN dimension in this list is 19, for \((31,31)\).

## Independent verification

Use Python 3.10 or newer with assertions enabled from this directory.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The standard-library verifier recomputes all 226 bounds using two exact formulas, checks 4,916 collision witnesses, and verifies 489 APN cases by exhaustive derivative enumeration. It also checks symbolic local identities, Laurent expansions, divisor cancellation and different arithmetic. Each witness row gives the two coefficients, odd dimension, modulus tail and two inputs in decimal. Bits encode polynomial coefficients from low to high degree. The verifier checks irreducibility of the monic modulus, distinctness up to translation and equality of the derivatives.

## Optional regeneration

A C++20 compiler on x86-64 with PCLMULQDQ is required. Generation took about 31 minutes on one core in the development environment. The generator reports small APN cases on standard error. The proof uses the witnesses and independent positive checks.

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
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build positive.tex || exit 1
done
```

The proof has had an internal adversarial review. External peer review is pending.
