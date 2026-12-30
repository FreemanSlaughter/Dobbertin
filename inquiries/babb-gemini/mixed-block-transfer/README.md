# Two short geometric sign tests

[Research draft](transfer.pdf) · [Source](transfer.tex) · [11,869 comparison rows](records.csv.gz)

Theorem 1 determines the geometric sign on ordered solutions at shift two and on translation pairs at shift four, for odd coefficients of opposite signs and absolute value at least three. Use $C=A-1$, $D=B$ forward and $C=B+1$, $D=A$ in reverse. Require $q\mid C$. At $q=4$ the path length parameter $\ell$ is odd.

The closed formulas apply whenever $D\le2047$ or every candidate in the paper has at most two increases or has an odd number of increases at $q=4$. In particular they apply to both shifts at $\ell=3$ with no bound on the coefficients. Proposition 5 proves the odd-increase comparison at $q=4$ by splitting the recurrence at its midpoint. Proposition 6 uses [Bennett’s cube-root estimate](https://personal.math.ubc.ca/~bennett/paper7.pdf) for two increases.

Outside these ranges, the integer comparison in Lemma 3 still applies. The [sheet](../mixed-block-flips/flips.pdf) and [letter](../mixed-block-letters/letters.pdf) papers give the general finite local tests. The [shift paper](../mixed-block-shift/shift.pdf) gives the arithmetic sign on translation pairs when needed.

## Reproduction

Run from this directory with Python 3.10 or later and assertions enabled. Both scripts use only the standard library.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
```

The checker reconstructs the admissible comparisons by integer bisection. It traverses rows in increasing order using congruences modulo $C$, verifies both signs, checks the eight exceptional records per order, and recomputes the norm and cubic bounds. The run takes about 80 seconds on the reference machine.

The optional generator traverses the recurrence backwards modulo $D$. It writes a compressed CSV in its working directory. Regenerate separately and compare the uncompressed streams.

```sh
mkdir -p build
(cd build && python3 -B ../generate.py)
gzip -dc records.csv.gz > build/original.csv
gzip -dc build/records.csv.gz > build/regenerated.csv
cmp build/original.csv build/regenerated.csv
```

The last two columns count records for forward and reverse order. A dash means the corresponding path length is impossible. The letter P marks the eight Pell rows handled analytically.

To compile the paper with pdfLaTeX, run

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build transfer.tex >build/pass-$pass.txt || exit 1
done
```
