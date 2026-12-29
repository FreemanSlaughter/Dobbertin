# Three coinciding positions

[Theorem 1](triples.pdf) excludes APN for the support
`{0,m,b m,1+c m}` in dimension `n = p m` whenever `m > 8p`
and the parameters appear in this table.

| p | b | c |
| --- | --- | --- |
| 5 | 2 | 0, 1, 3 |
| 7 | 2 | 1, 3, 4 |
| 7 | 3 | 0, 2, 6 |
| 9 | 3 | 6 |
| 11 | 2 | 5, 6 |
| 11 | 3 | 5, 7, 8 |
| 13 | 3 | 9 |
| 13 | 4 | 6 |

For `f(j) = r j + s` modulo `p` with `gcd(r,p) = 1`, the result
also holds for `{m f(0),m f(1),m f(b),1+m f(c)}`. A permutation
transports a geometric component invariant under cyclic shift
and squaring. The point estimate comes from
[Lemma 3 on Kasami lifts](../quartic-kasami-lifts/).
For `p = 3`, `b = 2` and every `c`, a norm argument gives the
exclusion for all `m ≥ 2`.

## Verification

Use Python 3.10 or later with the standard library and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

For 15 of the 17 cases, [lines.csv](lines.csv) supplies two lines
in the coordinates of the chart at infinity. Each restriction of
the determinant of degree `3p−1` has an irreducible factor of
degree greater than half this bound. The two degrees are coprime.
The verifier checks irreducibility and the product identities using
810 determinant evaluations by expansion over sets of columns.
It also checks the chart coefficients against the original equations.

The two remaining cases use explicit configurations in the zero
fiber. The verifier checks 2,480 five-site tangents and the nine
smooth vertices of a seven-site path. It checks the relabelling
identity for all 1,228 choices of a row of the theorem and an
affine permutation.

## Certificate format and regeneration

The CSV columns `p,b,c,degree` are decimal. The columns
`base,direction` specify the vectors of the line, and
`factor,cofactor` give the univariate polynomials with constant
coefficient first. Each entry occupies two hexadecimal digits.
Bit `i` is the coefficient of `ξ^i` in the field
`F₂[ξ]/(ξ⁶+ξ+1)`.

The generator uses seeded line sampling, Gaussian elimination,
Newton interpolation and successive removal of low-degree factors.
The verifier reads only the certificates.

~~~sh
mkdir -p build
(cd build && python3 ../generate.py)
cmp build/lines.csv lines.csv
~~~

## Document build

Use TeX Live with pdfLaTeX. Byte-for-byte comparison assumes
matching fonts and TeX versions.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build triples.tex
done
cmp build/triples.pdf triples.pdf
~~~
