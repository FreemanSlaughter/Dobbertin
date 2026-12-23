# Four additional searches in odd dimension

## Results and audit

Run `python3 verify.py` from this directory with Python 3.10 or later. No other packages are needed. The checker reconstructs the target sets, including every cyclic shift equivalence, identifies classical APN cases and checks every exclusion directly using polynomial arithmetic. The verifier accepts file names to limit the check, for example `python3 verify.py p47.csv prod.csv`.

| Exponents | Dimensions | Rotation orbits | Standard | Collisions |
|---|---|---:|---:|---:|
| Weight 4 | 45, 47 | 7,106 | 1 | 7,105 |
| Weight 5 | 35, 37, 39, 41, 45 | 81,249 | 5 | 81,244 |
| 2^a + 2^b − 1, 1 ≤ a < b < n | 35, 37, 39, 41, 43, 45, 47 | 5,383 | 257 | 5,126 |
| (2^a + 1)(2^b + 1), 1 ≤ a < b ≤ 26 | 53 | 325 | 0 | 325 |

The 93,800 collision checks cover 93,550 different pairs of dimensions and rotation orbits. There are 250 exclusions reported in two rows. Known APN orbits in the first two rows are Kasami powers 57 in dimension 47 and 241 in all five listed odd dimensions respectively. The signed family includes high-weight exponents. Its positive cases are the intersection with the classical families and their modular inverses up to rotation.

## File layouts

The CSV files contain decimal integers without headings. Each row specifies two distinct input pairs {x,x+1} and {y,y+1} with equal derivative values in the field of degree m. If m is omitted, m = n. In the field of degree m, the modulus is T^m + p(T). The integers x,y,p give binary coefficients in ascending order from bit zero. If m divides n, a witness in degree m proves the exclusion in degree n.

* `p37.csv`, `p41.csv`, `p47.csv` each contain n, weight, p, i, j, k, l, x, y, sample index.
* `c.csv` contains n, weight, m, p, i, j, k, l, x, y.
* In these four files the exponent is 1 + 2^i + 2^j + 2^k and an additional 2^l for weight five. At weight four the unused l is zero.
* `signed.csv` contains n, m, p, least rotated exponent, x, y.
* `prod.csv` contains n, p, a, b, x, y for the product family.

## Optional search replay

Run `bash regenerate.sh` with Bash and GCC on x86-64 with PCLMULQDQ and OpenMP. This regenerates the witnesses in a temporary directory and compares them with the supplied data. It takes substantially longer than verification. The default is two threads. The search uses no external services.

The programs first test selected subfields in composite dimensions. In full fields they compare derivative values up to Frobenius conjugacy. For a binary linear functional h, the binary word with bits h(z^(2^r)) rotates when z is squared. The code chooses h with an invertible coordinate map and hashes the cyclic correlation between that word and the word of adjacent products. A candidate match is followed by direct comparisons after successive squarings. Overwriting a table entry may miss a match. This cannot affect the proof, which relies only on explicit witnesses and the independently enumerated classes. For the signed family the common denominator x^2+x of the derivative allows one batch inversion to serve many exponents.
