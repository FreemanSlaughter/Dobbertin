# Unequal gaps in weight four

[Paper](unequal.pdf) · [LaTeX source](unequal.tex) · [Conjugate collisions](witnesses.csv) · [Verifier](verify.py)

## Exponents with two unequal gaps

For positive integers \(r<s\), let \(C=10+5s\). Theorem 1 classifies

\[
          d=1+2^r+2^t(1+2^s),\qquad t\in\mathbb Z/n
\]

in every dimension \(n>36C\). With four distinct positions, the power is APN precisely for a translate of \(\{0,3,4,5\}\) with \(3\nmid n\). The theorem gives the full shift list and gcd conditions when positions overlap too. For \(r>s\) exchange the gaps and negate the shift. Equal gaps are treated in [Two pairs of powers](../quartic-pairs/).

The proof uses short relations on subfields, [untwisted cycles](untwisted.tex), [quadratic subfields](two.tex) and [lifting the exceptional shifts](orders.tex). It also uses the geometric results for [positive binomials](../binomial-families/) and [unequal two-adic valuations](../binomial-valuations/).

## Collisions outside the quadratic subfield

For \(n=2h\), \(1\le s<2h\) odd and \(a=\min(s,|h-s|,2h-s)\), consider \(P(x)=x^3\bar x^{1+2^s}\) with \(\bar x=x^{2^h}\). The [trace calculation](trace.tex) identifies exactly when the derivative at step one has a pair of inputs \(x,\bar x\) with \(\bar x\notin\{x,x+1\}\), in either of these ranges.

- \(1\le h\le135\).
- \(h\ge 4a+8\).

Together these cover every \(a\le32\). The desired collision exists except for \(s=h,2h-1\) at odd \(h\), \(s=h+1\) at even \(h\), and \((h,s)=(4,3)\). The general case with \(h>135\) and \(h<4a+8\) is open for this collision symmetry. [Quadratic lifts](../weight-four-reduction/) already excludes APN with four distinct positions for \(h\ge14\).

The [negative offsets](negative.tex) use an additive equation with a full group of translations and an Artin–Schreier calculation over its function field. The [finite supplement](finite.tex) uses 7,821 collision certificates over 134 subfields. In `witnesses.csv` the first two entries are decimal \(h,s\) and the remaining three are hexadecimal encodings of binary polynomials. The first of these is the tail of the modulus, whose leading term is \(X^h\). With the last two entries \(t,u\), put \(Z^2+Z=u\). The verifier checks irreducibility, the complete index list and direct equality of the derivatives at step \(t\) on \(Z,Z+1\) in the quadratic extension. It also checks the exceptional integer table, all coefficients in 1,275 Betti estimates, the threshold arithmetic and small trace hyperplanes exhaustively.

## Reproduction

Run from this directory with Python 3.10 or newer and assertions enabled. Only the standard library is needed.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The optional deterministic generator solves a binary linear system for each trial step. It needs GCC with C++20 and 128-bit integer support, plus the Boost.Multiprecision headers for the eight largest subfields.

```sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra trace.cpp -o build/trace
build/trace >build/regenerated.csv
cmp witnesses.csv build/regenerated.csv
```

To compile the paper, run three passes. The PDF metadata can change.

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build unequal.tex || exit 1
done
```
