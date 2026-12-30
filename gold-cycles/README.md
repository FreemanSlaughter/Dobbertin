# Gold powers on multiplicative subgroups

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](cycles.pdf) · [LaTeX source](cycles.tex) · [Finite verification](audit.py)

Let $q=2^n$ and $h=(q-1)/\gcd(q-1,d-2^b-1)$. This is the index of the subgroup on which $x^d$ agrees with the indicated Gold power. The draft gives two results.

* If $h>1$ and $n\ge9\log_2 h+33$, then $x^d$ is not APN. This argument is theoretical. The bound holds uniformly in $b$ and complements [the earlier bound](../gold-shifts/) of $18\log_2 h+16$.
* If $n=km$ with $k\ge10$, a map $x^{2^b+1}N(x)^a$ on nonzero elements, extended by zero, is APN exactly when $2^m-1$ divides $a$ and $\gcd(b,n)=1$. Here $N$ is the norm to the field of order $2^m$. The earlier result covered $k\ge20$.

Both are restrictions on exponents. They leave the general conjecture open. The proof uses cyclic maps whose second through fifth iterates give Frobenius. Cutting a cycle at one coordinate reduces a vanishing question to paths of hyperplanes. For the square root, specialization at a marked line limits the characters that can contribute in degree three.

## Check the norm calculation

The finite step uses [the earlier classifications](../RESULTS.md) in dimensions 3, 5, 7–15, 21, 22, 25, 26, 30, 33, 35 and 39. The verifier regenerates their standard lists. It then checks four [two-half moments](../dim74/) in dimensions 110 and 130 and verifies 1,304 derivative collisions in dimensions 55 and 77 by direct field arithmetic.

Run these commands in this directory using Bash and Python 3.9 or newer.

```bash
set -eo pipefail
sha256sum -c SHA256SUMS
python3 -B audit.py | cmp - audit.log
```

The rows of [witnesses.txt](witnesses.txt) are $n,b,a,x,y$ in decimal. The low bit is the constant coefficient of a field element. The paper specifies the two irreducible polynomials. The verifier checks both and requires one collision for every unresolved odd-dimensional entry.

## Optional regeneration

The independent verifier above does not rely on the search algorithm. The search uses a fractional linear equation over the larger field to process all shifts at once. The implementation requires an x86-64 processor with PCLMULQDQ and GCC supporting C++20.

```bash
set -eo pipefail
g++ -std=c++20 -O3 -mpclmul find.cpp -o find-collisions
python3 -B audit.py --requests | ./find-collisions > regenerated.txt
cmp regenerated.txt witnesses.txt
```

Build the draft by running `pdflatex -halt-on-error cycles.tex` twice.
