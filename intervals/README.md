# Two searches for nonstandard APN powers

[Paper](intervals.pdf) · [Main source](intervals.tex) · [Signed fractions](short.tex) · [Six large witnesses](witnesses.csv) · [Short-interval certificates](short.csv)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

## Checking the witnesses

From this directory with Python 3.10 or newer, run

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
python3 -B verify_short.py
```

Both verifiers use Python integers for field arithmetic. The large-field verifier also imports the number field test from [templates](../templates/standard.py). It tests all six prime dimensions in the table below from the [original interval](../secants/). The specialized exponent is m − 2^e with e the inverse of ℓ modulo p.

| p | ℓ | m | Tail | Seed x |
|---:|---:|---:|---:|---:|
|1543|2|11|6387|2|
|1693|3|3|2871|18|
|1931|2|13|2215|8|
|1973|3|5|603|6|
|2213|4|3|655|6|
|2741|5|3|113|6|

The columns in `witnesses.csv` are p, ℓ, m, modulus tail, x and y. Only x and y are hexadecimal. The table above uses decimal throughout. Each row certifies a collision between the pairs {x,x+1} and {y,y+1}, and each prime is large enough by itself to certify a shift-stable component. These six tests do not enumerate other exponents at those primes. The search eliminates successive variables by taking norms of quadratic residues.

## Signed fractions in the short interval

For constant reduced fractions with odd entries, take the representative $a/b$ with $1\le |b|<a\le127$ and $a>0$. This uses simultaneous negation and modular inversion. Both entries are checked to be units in every tested field. Remove Gold and Kasami integers at $b=1$. All 3,318 remaining representatives have a nonstandard exponent and a derivative collision at the first prime in $(4t,8t]$, where $t=\lceil1+\log_2 a\rceil$.

| Range | Representatives | Prime samples in the interval |
| --- | ---: | ---: |
| $a\le63$ | 817 | Every prime |
| $65\le a\le127$, $\lvert b\rvert\le31$ | 845 | Every prime |
| $65\le a\le127$, $\lvert b\rvert>31$ | 1,656 | 37 only |

The first two rows account for 11,348 samples. For the last row the remaining interval primes 41, 43, 47, 53, 59 and 61 are unchecked. An additional 3,310 samples in degrees 31 and 29 outside the intervals certify the prime-product criterion for the last row. The [cyclic quotient bound](../periods/) therefore gives a shift-stable geometric component for all 3,318 representatives. No nonstandard APN example occurred in these checks.

Run `python3 -B verify_short.py` with Python 3.9 or newer. It needs only the standard library. The verifier regenerates the sample list in order and checks all 16,314 rows of `short.csv`. Each decimal row gives the signed numerator and denominator, prime field degree, and two derivative inputs. Bit $i$ of an input gives the coefficient of $X^i$ in the polynomial basis. The field modulus is $X^n$ plus the binary polynomial specified in `FIELDS`. The verifier checks irreducibility. It evaluates the four powers directly, checks the slope condition and tests all standard representatives in the finite dimension. The search method for larger degrees is given in `short.tex`.

## Reproducing example searches

The C++20 programs are for the indicated test ranges on a 64-bit Linux machine with PCLMULQDQ. The fast search programs assume the supplied field parameters and limited trial ranges. An unsuccessful trial gives no APN conclusion. Check any resulting witnesses independently with the Python code.

```sh
g++ -O3 -march=native -std=c++20 -DDIM=1693 search.cpp -o /tmp/large-search
/tmp/large-search 3 3 2871 18 1
g++ -O3 -march=native -std=c++20 hunt.cpp -o /tmp/small-search
echo '13 27 8188' | /tmp/small-search
g++ -O3 -march=native -std=c++20 poly.cpp -o /tmp/poly-search
echo '41 9 63 -5' | /tmp/poly-search
pdflatex -halt-on-error intervals.tex
pdflatex -halt-on-error intervals.tex
```

The first command uses the field degree at compile time. Its arguments are ℓ, m, tail, starting seed and number of trials, advancing by two. The second program takes n, tail, exponent in decimal through n = 37 in this search. The third takes n, tail, a, signed b in decimal for the larger primes in the short interval. It prints n, a, b, x, y. The two small-field programs expect verified moduli from `verify_short.py`. The distributed certificates are independent of the search algorithms.
