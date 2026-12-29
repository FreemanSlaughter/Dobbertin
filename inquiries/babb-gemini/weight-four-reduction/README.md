# Quadratic lifts of weight-four APN powers

[Research draft](reduction.pdf) · [LaTeX](reduction.tex) · [Collision certificates](witnesses.csv) · [Period checks](moments.py)

In degree 2m with m ≥ 14, an APN four-bit exponent has four distinct positions modulo m. If it restricts up to rotation to 57 on the subfield of degree m, the original exponent is itself a rotation of 57. Thus the weight-four classification in all degrees ≥ 14 reduces to odd degrees. In particular it holds when the odd part of the degree is at most 53.

The paper proves the carry and parity tests, a trace obstruction and a power-sum obstruction on the conjugation-stable input pairs. Equality of the full recurrence states verifies all eleven infinite families of power sums. The proof uses the [all-degree weight-three theorem](../../../cubic-classification/).

For two distinct primes p,q dividing n with n/(pq) ≥ 7 the paper gives a gluing theorem conditional on the classifications at n/p and n/q. The only extra possibility has an adjacent pair and two positions of orders p,q. With three distinct prime factors, the three corresponding subfield classifications suffice. The final section bounds the Betti numbers for a general prime-degree support. Starting at degree 9,779 there is always a compression meeting the size inequality. The existence of a third stable component for that compression is a separate hypothesis.

## Verification

Run in this directory with Python 3.10 or newer and assertions enabled. No external Python packages or C++ tools are needed for verification.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier checks both recurrence periods and nonzero outputs, compares with direct field sums at three small degrees, and checks the Betti series and volume calculation with exact arithmetic. It tests every weight-four orbit in degrees 4 through 13 directly. It then verifies one collision for each orbit in degrees 14 through 27 and odd degrees 29 through 53, omitting only the positive Kasami cases. There are 39,867 rows. The list of support representatives and its size are recomputed independently.

In each decimal row `n,a,b,c,m,tail,x,y` the support is {0,a,b,c} in degree n. The witness field has degree m dividing n, with binary modulus Zᵐ plus the low coefficients encoded by `tail`. Bit i represents the coefficient of Zⁱ. Inputs x and y belong to different pairs under addition of one and have equal derivatives.

## Optional regeneration

The deterministic search uses C++20, PCLMULQDQ and OpenMP on x86-64. The largest degrees dominate the run time. Allow several hours depending on memory bandwidth and thread count.

```sh
mkdir -p build
g++ -O3 -std=c++20 -march=native -mpclmul -fopenmp search.cpp -o build/search
(seq 14 27; seq 29 2 53) | OMP_NUM_THREADS=6 build/search >build/witnesses.csv
cmp witnesses.csv build/witnesses.csv
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build reduction.tex || exit 1
done
```

PDF metadata can vary across builds. These results have undergone internal adversarial review. External peer review is pending.
