# Signed binomials in the square root of Frobenius

[Draft](general.pdf) · [Main LaTeX file](general.tex) · [Classification table](classifications.csv) · [Witnesses](witnesses.csv)

Fix odd \(n\ge3\) and put \(T=2^{(n+1)/2}\). Theorem 1 gives a geometric collision component preserved by the shift and an explicit APN exclusion threshold for every fixed odd \(a,b\) of absolute value at least three with at least one negative sign.

Combined with the [moving offsets](../offset-all-odd/), [half-Frobenius powers](../half-frobenius/), [positive pairs](../binomial-families/) and [signed unit cases](../binomial-signed/), Corollary 2 classifies all fixed odd binomials \(a+bT\) in unbounded odd dimensions. The four survivors are \(1+T\), \(1+3T\), \(-1+T\), and \(3-T\). Each works in every odd dimension considered.

## Proof guide

- [Orbits](orbits.tex) gives the normalizer argument on the full set of sheets, with a local Artin–Schreier coefficient test.
- [Boundary branches](boundary.tex) includes the pole counts and the obstruction to a partition into blocks of two pairs.
- [Positive first coefficient](first-sign.tex) uses boundary characters and the existing Gold-ratio classification in one subfamily.
- [Interior characters](characters.tex), [two negative coefficients](negative.tex) and [opposite signs](mixed.tex) compare the parametrized critical images and their quadratic characters.
- [The exceptional pair](exception.tex) gives a degree-ten quotient for \((-3,3)\).
- [Counting](count.tex) accounts for singular and non-dominant components. [The finite supplement](finite.tex) describes the remaining checks and search.

## Independent verification

Use Python 3.10 or newer with assertions enabled from this directory.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The finite supplement covers the 108 ordered odd pairs with \(3\le |a|,|b|\le13\) and at least one negative sign. Each classification row contains the signed coefficients, cohomology bound, first dimension excluded by the analytic estimate, number of witnesses and complete space-separated list of odd APN dimensions at least three.

The standard-library verifier checks all 108 cutoff and Betti calculations, 2,583 collision witnesses and 231 positive cases by exhaustive enumeration. Each witness row gives the coefficients, odd dimension, modulus tail and two inputs in decimal. Bits encode polynomial coefficients from low to high degree. Verification checks irreducibility of the monic modulus, distinctness up to translation and equality of the two derivatives with the positive exponent representative. The script also checks symbolic local identities, representative Laurent orders, the degree-ten quotient and integer branch arithmetic on 65,536 absolute coefficient pairs.

## Optional regeneration

The generator uses C++20 on x86-64 with PCLMULQDQ. It shares the elimination method with the signed unit package and prints small APN cases to standard error. The finite proof uses direct witness verification and exhaustive positive checks.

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
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build general.tex || exit 1
done
```

The mathematical proof and finite certificates have had an internal adversarial review. External peer review is pending.
