# Four-term progressions in binary APN powers

The [draft](progressions.pdf) treats the powers with support
`{0,t,2t,3t}` modulo `n`, including translates. The function is the
product of the four Frobenius images even if indices coincide.

* Every composite degree `n >= 4` is excluded. The even-degree proof
  uses a forced permutation over the index-two subfield and a power sum.
* For `n > 300` a twisted-cycle argument gives an unconditional exclusion.
  Exact bounds and [196 direct witnesses](witnesses.csv) reduce the
  cutoff to 173.
* For `n >= 4`, outside [229 unresolved pairs](remaining.csv), the only
  APN cases are `n = 5, 7` with `gcd(t,n) = 1`. The unresolved degrees
  are all prime and lie between 67 and 173. The table uses the smaller
  residue up to sign. Inclusion in the table makes no APN claim.

## Verification

Run these commands from this directory with Python 3.10 or later
using only the standard library. Assertions must be enabled.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier checks the small fields, exact constants, both Wan–Zhang
coefficient formulas on 19,503 lists, and the 4,143 cases surviving
subfield tests. It checks every witness using polynomial multiplication
and long division, and regenerates the unresolved list. For the
even-degree argument it also checks 541 small power sums by expanding
the polynomial independently of the coefficient identities. The
geometric arguments and general power-sum proof are in the draft.

Witness rows use decimal `n,t,tail` and hexadecimal `x,y`. The bits of
`tail` give the coefficients below the leading monomial of the field
modulus. The last two columns give two field elements with equal
derivative outside a common pair under translation by one.

## Optional search

For exact regeneration use GCC with C++20 and PCLMULQDQ on x86-64.
The largest comparison table uses 1 GiB. The search is deterministic.
It uses an orbit comparison adapted from
`report-II/quartic/engine.hpp`. The verifier does not use that comparison.

```sh
mkdir -p build
g++ -O3 -march=native -std=c++20 search.cpp -o build/search
python3 verify.py --tasks >build/tasks
echo n,t,tail,x,y >build/witnesses.csv
build/search <build/tasks >>build/witnesses.csv
cmp build/witnesses.csv witnesses.csv
python3 verify.py --remaining >build/remaining.csv
cmp build/remaining.csv remaining.csv
```

## Document build

Use a standard TeX Live installation. The main source includes
`purity.tex`, `bounds.tex`, `even.tex` and `finite.tex`.

```sh
mkdir -p build
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build progressions.tex
done
```
