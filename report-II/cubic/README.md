# Cubic exponents in dimensions 7 through 256

The only APN exponents of binary weight three in this interval, up to cyclic rotation of the n bits, are 13 and 3 + 2^((n−1)/2) for odd n. These are the Kasami and Welch families. The search covers every triple of positions. Frobenius equivalence is the only equivalence used.

## Independent verification

Run `python3 verify.py` from this directory, or `python3 verify.py 7 64` to check a smaller interval. Python 3.10 or later suffices. The verifier uses direct evaluations of the monomials from scratch and requires no C++ compiler. It tests the defining polynomials for irreducibility, enumerates representatives, checks all stored witnesses, and matches the counts. The mathematical exclusions and standard positive families below are handled by their respective theorems.

| Category in order applied | Representatives |
|---|---:|
| All representatives | 921,222 |
| Even n with 3 not dividing the exponent | 349,500 |
| Norm to the subfield of index three | 83 |
| Two patterns in degree seven over a subfield | 68 |
| Standard APN families | 250 |
| Direct collision witnesses | 571,321 |
| Unresolved | 0 |

Multiplication of the exponent by two modulo 2^n−1 squares the output and preserves APN. Each orbit has a least exponent d = 1 + 2^i + 2^j with 0 < i < j < n. It is enough to compare the three rotations placing a 1 in position zero, since any minimum is odd.

* In even dimension, if 3 does not divide d, restriction to the field of order 4 is additive, so its derivative at 1 is constant on that field.
* The norm with n = 3i and j = 2i has derivative image size at most 2^i, less than 2^(n−1).
* For n = 7g with g ≥ 3 and (i,j) = (g,3g) or (2g,3g), apply the accompanying common-divisor theorem for cubic exponents. The degree-seven case alone suffices. These 68 cases are the only exclusions relying on that theorem. The g = 2 cases have direct witnesses.
* 13 is the Kasami exponent with parameter 2, coprime to n when n is odd. The other positive family is Welch with n = 2k + 1, d = 3 + 2^k.

## Certificate layout

In dimension n, use the quotient by T^n + p(T). The integer encoding of p is in the tail column of `counts.csv`. Bit r stands for the coefficient of T^r. For every representative remaining after the mathematical cases, `witnesses/NNN.bin` contains a pair (a,x), in order of increasing j and then i. Each number has ceil(n/8) little-endian bytes. With f(z)=z^d, the verifier checks a outside {0,1} and

    f(x) + f(x+1) = f(x+a) + f(x+a+1).

This gives four distinct inputs sharing a derivative value. The generator's direction choices cannot affect the validity of these certificates.

## Generating the witnesses

Use a fresh directory containing the source files and field table. On x86-64 with PCLMULQDQ and GCC with OpenMP run

    mkdir -p witnesses
    g++ -std=c++20 -O3 -march=native -fopenmp cubic.cpp -o cubic
    OMP_NUM_THREADS=3 ./cubic 7 256 cert < fields.dat > counts.csv
    python3 verify.py

The optional command `python3 fields.py 7 256 > fields.dat` regenerates the original field table.

Let S(z)=z^(2^i), R(z)=z^(2^j), L(z)=z+S(z)+R(z), Q(z)=z S(z)+z R(z)+S(z) R(z). The derivative at 1 is 1+L+Q. Its polar in direction a is

    B(a,x) = (a+S(a))(x+R(x)) + (a+R(a))(x+S(x)).

For fixed a outside {0,1}, binary elimination solves B(a,x)=L(a)+Q(a). With g=gcd(n,i,j)>1, the generator usually searches an entire affine family of directions over K=GF(2^g) simultaneously. It solves

    B(a,x) + lambda Q(a) + nu = L(a)
    mu^2 + mu = lambda nu

with lambda, nu, mu in K, a outside K and lambda nonzero. The returned direction is lambda a + mu. Indeed B is K-bilinear, vanishes on K in either argument, and Q(lambda a + mu)=lambda^2 Q(a)+mu^2. The generator may skip valid solutions in underdetermined systems. Every claimed exclusion is independently verified.

For j=n/2 with 4g dividing n, choose a in GF(2^(2g)) outside K. Then B(a,x)=(a+S(a))(x+R(x)) has image GF(2^j), which contains L(a)+Q(a). For n=14 the program uses the direct binary equation.

The columns trials and max_trials report search diagnostics only. They are outside the mathematical certificate.
