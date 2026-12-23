# Exhaustive APN power classification in eight even dimensions

The search covers every positive exponent in dimensions 44, 46, 48, 50, 52, 54, 56 and 60. In each dimension it leaves the Gold and Kasami exponents and, where the dimension is divisible by five, the Dobbertin exponent. The proof in the accompanying paper explains the reductions. There is no dependence on earlier unpublished searches.

## Full recomputation

Run `bash run.sh` here, using Python 3.10 or later and GCC with C++20 and OpenMP. The script writes recomputed logs and binaries to a fresh temporary directory and compares every output with its reference log. It defaults to two threads. The largest calculation uses about 3 GiB of memory at this setting. Allow several minutes on a modern processor with carryless multiplication. The source includes a slower portable multiplication path.

For a quick audit, run `python3 verify.py` and `python3 crosscheck.py`. These commands check surviving cases, field polynomials, direct witnesses and a small full lift. Reproducing the large exclusions requires the C++ loops.

## Proof dependencies

1. `base.cpp` enumerates all powers of degrees 9 through 15 directly. In degrees 23, 25 and 27 it uses Frobenius and inverse representatives, plus restriction to dimension 9 for dimension 27. Any unexcluded nonstandard representative causes failure. The resulting logs are `base.log`, `small10.log` and `extra.log`.
2. `lifts.cpp` uses these classifications to check degrees 18, 20, 22, 24, 26, 28 and 30. It then checks degrees 44 through 56 in steps of two. Dimension 54 also uses the degree-18 answer. Each `lM.log` records the computation for dimension 2M. Question marks mark nonstandard exponents for separate resolution.
3. `sixty.cpp` resolves dimension 60 via degrees 30, 20 and 12. The two auxiliary subfields leave 2,417,430 candidates across eight residue classes before the conjugate derivative test. This variant stores a subset of the subfield derivative image and iterates a short recurrence per surviving candidate. It produces `l30.log`.
4. `verify.py` checks that every subfield class occurs in each lift log, that the final standard orbits match the family formulas and that all extra survivors have one of the three stated exclusions. For each direct witness in `witnesses.dat` the five columns are n, p, d, x, y. The binary modulus is T^n+p(T), with bit i denoting the coefficient of T^i. The checker verifies irreducibility and computes the four original powers at x, x+1, y and y+1.
5. `crosscheck.py` independently recomputes the first lift, from dimension 9 to 18, in Python. It works directly in the quadratic extension with the equation g^2+c g+1=0 and evaluates powers at conjugate pairs without the table recurrence.

## Reading the C++ implementation

The function `standard` includes inverse orbits for odd dimensions, even when checking them as smaller fields. It takes the least cyclic rotation of each orbit. In a quadratic lift, e denotes the normalized residue modulo 2^m−1 and t the residue modulo 2^m+1 with the sign identified by the output Frobenius of degree m. The program reconstructs d=e+r(2^m−1), where r=(e−t)/2 modulo 2^m+1. The table test runs before the final rotation of d.

The field modulus tail is stored in `field.hpp`. The search finds a multiplicative generator by checking its order using all prime divisors. Multiplication uses two folds of the polynomial product modulo the field polynomial. The degree bound checked by the constructor ensures that this suffices. For large lookups, powers of the generator are split into low and high bits to keep the two power tables short. In the base cases a derivative collision is detected by an exact Frobenius orbit identifier. Array entries carry the current exponent as a tag, so separate trials cannot collide.
