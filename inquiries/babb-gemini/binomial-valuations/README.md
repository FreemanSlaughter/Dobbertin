# Binomials with unequal two-adic valuations

[Paper](valuations.pdf) · [LaTeX source](valuations.tex) · [Classification table](classifications.csv) · [Collision witnesses](witnesses.csv)

Let \(T=2^{(n+1)/2}\) in odd dimension \(n\ge3\). Corollary 2 gives the persistence classification for every binomial with two fixed, nonzero signed integer coefficients. Remove common factors of two. If the constant coefficient is then even, multiply by \(T/2\), using \(T^2=2\) modulo \(2^n-1\). The reduced power has exponent \(a+2^k bT\) with \(a,b\) odd and \(k\ge0\).

| \(k\) | \((a,b)\) | Family up to output Frobenius | APN dimensions among odd \(n\ge3\) |
|---|---|---|---|
| Any | \((1,1)\) | Gold | \(\gcd(n,2k+1)=1\) |
| Any | \((1+2^{2k+1},-1)\) | Kasami | \(\gcd(n,2k+1)=1\) |
| \(0\) | \((1,3)\) | Welch | All |
| \(0\) | \((-1,1)\) | Inverse Gold | All |

For every other choice only finitely many odd dimensions work. Theorem 1 proves the geometric and effective exclusion for \(k\ge1\), with an explicit threshold for each pair. The statement for \(k=0\) uses [the odd-coefficient theorem](../binomial-general/) and its companion papers.

## Proof guide

- [Generic levels](geometry.tex) and [local inertia](local.tex) give a sufficient condition for a component of the collision surface to be preserved by both the shift and ordinary Frobenius.
- [The first coefficient one](unit.tex) uses the character of a branch over a constant value.
- For \(2^{v_2(a-1)}<2^{2k+1}\), [the critical images](small.tex), [quadratic case](matching.tex), [projective symmetry](projective.tex) and [integer conditions](arithmetic.tex) separate the local characters except in one family. [A chart at double infinity](residual.tex) handles it by connecting residue pairs on two boundary curves.
- The other range needs [a different local calculation](large-local.tex), [like-sign comparisons](large-like.tex), [opposite-sign comparisons](large-opposite.tex) and [constant values](large-equal.tex).
- [Counting](count.tex) uses the original coefficient list and allows singular fibers. [The finite supplement](finite.tex) describes the witness search and independent checks.

## Finite classifications

The two CSVs use the actual coefficient \(c=2^k b\). The grid has \(1\le |a|\le13\) odd and \(2\le |c|\le14\) even, with signs independent. Four pairs follow the Gold or Kasami criterion in the table above. These are \((1,2)\), \((1,4)\), \((1,8)\), and \((9,-2)\). The other 192 rows list the coefficients, Betti bound, analytic cutoff, witness count and complete space-separated list of odd APN dimensions.

Each of 4,284 negative cases below its cutoff has a row giving \(a,c,n\), the modulus tail and two inputs in decimal. Bits, from low to high, give polynomial coefficients, and the implicit leading term of the modulus is \(X^n\). The standalone verifier checks irreducibility, distinctness up to translation and the two derivatives by direct exponentiation. It checks the 420 positive cases by exhaustive enumeration over verified fields. It recomputes all cutoffs using both the original and shifted Wan–Zhang series. It also tests the normalization of exponents, arithmetic in the projective argument, interval bounds and identities at double infinity.

Run from this directory with Python 3.10 or newer and assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

## Regeneration

The optional generator needs C++20 on x86-64 with PCLMULQDQ. It emits the witness file to standard output and the classification table to standard error.

```sh
mkdir -p build
g++ -std=c++20 -O3 -march=native search.cpp -o build/search
build/search >build/regenerated.csv 2>build/classifications.csv
cmp witnesses.csv build/regenerated.csv
cmp classifications.csv build/classifications.csv
```

To recompile the paper, use three passes. The PDF metadata can change.

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build valuations.tex || exit 1
done
```

The argument and the finite certificates have received an internal adversarial review. External peer review is pending.
