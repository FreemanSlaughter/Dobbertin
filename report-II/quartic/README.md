# Weight-four monomial search

For every n from 35 through 44 inclusive, and also n = 46 and 48, the only APN exponent of binary weight four up to cyclic shift is 57 when 3 does not divide n. When 3 divides n there is no such exponent in these dimensions. The positive case is the Kasami exponent with parameter 3.

## Verification

Use Python 3.10 or later from this directory.

    python3 verify.py

To check a smaller range, supply the largest odd and even dimensions, such as `python3 verify.py 37 40`. The verifier enumerates all rotations of all exponents with positions 0,i,j,k where 0 < i < j < k < n. It also checks the orbit count with Burnside's formula. For every orbit except the known Kasami case, a witness consists of a divisor m of n and two field elements x,y in GF(2^m) satisfying

    x+y outside {0,1},
    x^d + (x+1)^d = y^d + (y+1)^d,
    d = 1 + 2^i + 2^j + 2^k.

This suffices since the subfield embeds in GF(2^n), and all four inputs are distinct. The checker verifies each modulus T^m+p(T) for irreducibility and directly evaluates the four powers using polynomial arithmetic. Element and polynomial encodings use bit r for the coefficient of T^r. In `witnesses.csv`, m = n. In `even.csv`, m is specified explicitly. Trial counts are diagnostics only.

| n | Direct witnesses | Known Kasami orbit |
|---|---:|---:|
|35|1495|1|
|36|1641|0|
|37|1784|1|
|38|1946|1|
|39|2109|0|
|40|2289|1|
|41|2469|1|
|42|2670|0|
|43|2869|1|
|44|3090|1|
|46|3552|1|
|48|4060|0|
|Total|29974|8|

## Search method

For even n the program first tests collisions in degrees 2 and n/2. Full-field searches use Frobenius symmetry. Let D(x) be the derivative in direction 1. If D(x)=D(y)^(2^r), then replacing y by y^(2^r) gives a direct collision whenever the two derivative pairs differ.

To identify likely matches efficiently, choose a binary linear functional h such that the coordinate vector A(z) with entries h(z^(2^r)) is invertible as a function of z. Squaring rotates this vector. Form B by multiplying neighboring entries of A, and compute the binary cyclic correlation of A and B. This is invariant under simultaneous rotation. A table indexed by a hash of the correlation stores previous inputs. Every prospective match is checked for a true equality after a rotation. The table can overwrite entries. The search is conclusive only because every claimed exclusion has a directly checked witness.

To regenerate the tables in a fresh directory with the sources and field tables, use GCC on x86-64 with PCLMULQDQ and OpenMP.

    g++ -std=c++20 -O3 -march=native -fopenmp quartic.cpp -o odd
    g++ -std=c++20 -O3 -march=native -fopenmp even.cpp -o even
    OMP_NUM_THREADS=2 ./odd < fields.dat > witnesses.csv
    ./even < even.dat > even.csv
    python3 verify.py
