# Maximizing the sufficient bound for a single run

For each listed prime n we chose the smallest t in 3 through floor(n/2) maximizing

    min over ell >= 1 and integer k of ell (21 ell + 12 |ell t - k n| + 19).

For each ell use the nearest integer k. The lower bound ell (21 ell + 19) permits stopping as soon as this reaches the best known value. The verifier checks the maximum by independently testing each ell up to sqrt((40+12t)/21), using the candidate ell=1, k=0 to justify this cutoff. It reports the number of ties.

In hard.csv, p is the integer encoding the low terms of the field modulus T^n + p(T). The coefficient of T^i is bit i. The words x (decimal) and y_hex (hexadecimal) represent field elements with the same bit convention. The final columns give ell, k, the signed remainder r = ell t - k n, and the minimum score.

The generator tests candidate field polynomials and forms the columns T^(j 2^t) by successive multiplication by T^(2^t). For each small even x it computes b = (x^(2^t)+x)/(x^2+x) and applies binary elimination to the linear map z -> z^(2^t)+bz^2+(1+b)z. A kernel element y independent of 1,x certifies a derivative collision.

Run the independent verifier with Python 3.10 or newer, with assertions enabled. It checks primality of n, irreducibility of the modulus, all distinctness conditions, and the cross-multiplied derivative identity by repeated squaring. It uses neither the generator nor its linear solver.

    python3 verify.py

To regenerate on x86 with PCLMUL and OpenMP, run the following. The program uses two threads. Sorting removes scheduling dependence.

    g++ -std=c++20 -march=native -O3 -fopenmp hard.cpp -o hard
    ./hard > raw.csv
    (head -n 1 raw.csv; tail -n +2 raw.csv | sort -t, -k1,1n) > fresh.csv
    python3 verify.py fresh.csv
    cmp hard.csv fresh.csv

Each certificate excludes just its chosen run and, by adjunction, the reflected length. We optimized the sufficient bound. The certificates leave the exact ranks undetermined.
