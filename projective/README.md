# Quadratic ratios and secant degrees

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](projective.pdf) · [LaTeX source](projective.tex) · [Period and permutation criterion](../periods/)

For a primitive irrational ratio $P/Q=(a+b\sqrt2)/(c+d\sqrt2)$ with odd $a,c$, count up to inversion using

$$H=\max(|ac-2bd|,\sqrt2\,|ad-bc|).$$

The paper computes the exact ordered secant degree for both signs. For negative ratios the mixed volume gives a closed formula. For positive ratios a finite sum uses the intersections of four binomial curves. The ordered degree is between two thirds and four times the squared height, with optimal constants. The only degree-two classes are the Gold ratio 1 + √2 and its reciprocal. All other irrational classes have ordered degree at least six. It also gives an asymptotic count by height. Through $H=1024$, all 3,523,020 nonstandard classes pass the shift-stability test. The other 16 classes are standard. This finite result leaves the unbounded stability question open.

## Reproduce the checks

Run from this directory with C++17, XZ Utils and Python 3.9 or later. Keep assertions enabled. The main checker takes about 10 seconds on the development machine.

```sh
sha256sum --check SHA256SUMS
g++ -O3 -Wall -Wextra -std=c++17 verify.cpp -o verify
xz -dc witnesses.csv.xz | ./verify
python3 interval.py
python3 exact.py
python3 exact.py 3 1 1 0
```

The degree calculator accepts the coefficients a b c d of a primitive irrational formula. With no arguments it checks 4,312 tuples in four directions against the mixed volume results.

The final pass of the main check should report `n=37 rows=5 remaining=0`, followed by `Complete.`. The separate interval check covers 391 first-prime specializations in dimensions 23, 29 and 37.

## Certificate format

Both files use decimal rows `n,k,x,y` with no header. Binary coefficients start at the low bit. The low terms of each field polynomial are listed in `verify.cpp` and their irreducibility is verified there. For example the tail 63 in dimension 37 represents $X^{37}+X^5+X^4+X^3+X^2+X+1$.

- `witnesses.csv.xz` has 757,761 distinct exponent records. The checker enumerates all normalized ratios itself. It looks up the least cyclic rotation of the exponent in each eligible orientation. It verifies derivative equality for every stored pair and tests slope separation at the actual exponent whenever that condition is needed. The output counts are successive passes over the supplied witnesses. A class remaining after a particular pass may admit a different witness.
- `interval.csv` uses the actual exponent, with one direct witness per normalized nonstandard class satisfying $\max(|a|+|b|,c+|d|)\le8$. These are the first primes in the [shorter interval](../cutoff/) of the corresponding linear formulas. To repeat the search, compile [the collision finder](../intervals/hunt.cpp) on an x86 processor with carryless multiplication and run the following commands.

```sh
g++ -O3 -std=c++20 -march=native ../intervals/hunt.cpp -o hunt
python3 interval.py
python3 exact.py
python3 exact.py 3 1 1 0 --jobs | ./hunt > regenerated.csv
cmp interval.csv regenerated.csv
```

The main certificate uses the same finder on canonical exponents, reusing each result across ratios. No completeness assumption on the finder is needed. Rebuilding the paper takes two runs of `pdflatex projective.tex`.
