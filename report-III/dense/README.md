# Dense exponent samples

The six columns of `samples.csv` give n, d, signed a, positive b, rotation u and raw score S. The congruence is a = 2^u d b modulo 2^n - 1. The six columns of `collisions.csv` give n, field polynomial low part, d, x, y and the number of input pairs tried. Binary words in x,y encode coefficients of field elements in the polynomial basis, low bit first.

Verify the 400 candidates, scores and witnesses without compiling any C++ code.

```
python3 verify.py
```

Recompute all samples and witnesses on x86-64 Linux with PCLMUL and a C++20 compiler. Both programs are single threaded. Keep assertions enabled.

```
g++ -O3 -std=c++20 score.cpp -o score
./score > samples.new
cmp samples.new samples.csv
g++ -O3 -std=c++20 -march=native -mpclmul collide.cpp -o collide
./collide <samples.new > collisions.new
cmp collisions.new collisions.csv
```

The C++ score calculation uses signed 128-bit integers. The unsigned product of a remainder and its corresponding convergent denominator is bounded above by the modulus, so the raw score is below its square. The sampler masks Mersenne Twister 64-bit outputs to n low bits and rejects nonunits, including zero and the all-ones word. It accepts 30,000 units per dimension before removing duplicates and applying the weight filter. Each dimension uses seed 20260608+n. Ties are broken by smaller orbit representative.

The derivative search constructs a binary coordinate vector from a linear functional evaluated on every Frobenius conjugate. It hashes a cyclic correlation with adjacent bit products, invariant under rotation. One slot per hash bucket is retained and each possible match is checked by direct field computation and Frobenius conjugation. The table may miss collisions, which has no effect on the certificates. The independent Python verifier checks exact field arithmetic on the reported pairs.
