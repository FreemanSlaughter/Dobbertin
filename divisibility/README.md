# High Walsh divisibility in odd degree

[Research draft](divisibility.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

Put λ(d) = min wt(a) + wt(−da) for nonzero residues a modulo 2ⁿ−1. For unit exponents in odd degree, λ(d) ≥ (n+1)/2 is the high-divisibility condition on the binary Walsh spectrum. It includes the almost bent powers.

* In every odd dimension from 19 through 39 the entire high-divisibility list, up to rotation and inversion, consists of the Gold ratios and five further classes. The five are Welch, Niho, 13/3, 1 + 3·2^((n−3)/2), and 2^(2a−1) − 2^a + 1 with a = ⌈n/4⌉. At n = 39 the list contains 195 classes.
* The three latter powers are APN precisely at 5 and 7 among odd dimensions n ≥ 3. For the last power the proof uses 46 explicit collisions and the [product criterion](../secants/) together with the [fixed-point estimate](../templates/). It covers all odd dimensions.
* Every highly divisible APN power in odd dimension at most 39 is equivalent to a Gold, Kasami, Welch or Niho power. The deductions use the [signed fraction bound](../report-III/), [weight-three classification](../cubic-classification/) and [Gold-ratio classification](../gold-duality/).
* The carry criterion decides high divisibility in large prime dimensions for any fixed ratio of fractional Frobenius polynomials. All five isolated formulas have exact λ = (n+1)/2 for every odd n ≥ 5. Proposition 5 gives exact minimum weight counts, including identical Fibonacci counts for the last two formulas.

The same list beyond 39 is a question. The general APN classification would also have to treat exponents with lower Walsh divisibility. The results are conditional on the mathematical inputs from companion drafts. The scripts verify only the finite steps.

## Verification

Run in this directory with Python 3.10 or later, assertions enabled, and a C++20 compiler supporting unsigned 128-bit integers. The full census takes a few minutes on a recent x86-64 processor. The two Python verifiers require only the standard library.

```sh
set -e
sha256sum -c SHA256SUMS
python3 -B carry.py
python3 -B verify.py
out=$(mktemp -d)
g++ -O3 -fopenmp -march=native -std=c++20 census.cpp -o "$out/census"
OMP_NUM_THREADS=4 python3 -B census.py "$out/census" > "$out/census.log"
cmp "$out/census.log" census.log
```

The small-degree lines in [census.log](census.log) give the dimension, the number of highly divisible unit classes and the canonical representatives of those passing the derivative test. Starting at dimension 19, the columns give the dimension, the number of Gold-ratio classes including the linear class and the total number of highly divisible unit classes.

In [quartic.csv](quartic.csv) each row contains a decimal dimension n followed by hexadecimal words f, x, y. The modulus is Zⁿ + f(Z), and x and y give distinct derivative pairs for 1 + ρ² − ρ³ with ρ = 2^(4⁻¹ mod n). The independent [checker](verify.py) validates every row directly.

## Optional regeneration

The collision search requires x86-64 with PCLMULQDQ. To repeat the search and regenerate the paper, run the following.

```sh
set -eo pipefail
out=$(mktemp -d)
g++ -O3 -std=c++20 -mpclmul eliminate.cpp -o "$out/eliminate"
cut -d, -f1 quartic.csv | "$out/eliminate" > "$out/quartic.csv"
cmp "$out/quartic.csv" quartic.csv
pdflatex -halt-on-error divisibility.tex
pdflatex -halt-on-error divisibility.tex
```
