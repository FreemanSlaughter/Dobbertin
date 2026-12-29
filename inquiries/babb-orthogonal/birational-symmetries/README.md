# Relative norms and affine symmetries

[Paper](norm_splitting.pdf) · [Source](norm_splitting.tex) · [Verifier](verify.py)

## Norm twists

Let $q=2^m$, $m\ge2$, $r\ge3$, and $R=(q^r-1)/(q-1)$. Theorem 1 gives
a classification for both signs of $R\pm2^s$ on $\mathbb F_{q^r}$.
The only APN case has the minus sign, $r=5$, and $s\equiv1\bmod m$.
Every exponent is interpreted with value zero at zero.

* Lemmas 2 and 3 parametrize a reciprocal cubic and reduce the norm
  ratios to three linear conditions on a polynomial.
  The [2,512 polynomials](polynomials.csv) include all prime base degrees
  from 5 through 139 and the base degrees 9, 27 and 81 for the interior
  cubic twists, all 153 quintic twists with $2\le s<m<20$, and 225
  examples in relative degrees 7, 11 and 19. Each record has $r,m,s$,
  a binary irreducible modulus, $S,T$ and the lower $r$ coefficients
  of a monic polynomial over the base field in increasing degree.
* The [quintic proof](quintic.tex) forces an irreducible member of a
  pencil using its geometric group, the different and an interpolation
  bound for twists. In [the cubic matrix proof](trace_cubic.tex),
  Proposition 6 treats $s=2$ and $s=(m+1)/2$ in unbounded odd degree.
  [The computation](transfer.py) verifies matrix factorizations and
  15 and 327 consecutive traces. Cayley–Hamilton extends the checks
  to every degree in the proposition.
* [Lemma 7](tied.tex) gives the subfield test for $3-2^s$ in powers of
  three. Its induction handles six tied positions. The
  [26 direct witnesses](collisions.csv) are pairs $x,y$ with identical
  unit derivatives and $x+y\notin\{0,1\}$. Each record gives $r,m,s$,
  a binary field modulus and $x,y$. Here $r=0$ denotes the subfield
  test in degree $m$ and positive $r$ denotes the negative norm twist
  in degree $rm$. All binary masks use low bits for low coefficients.

Theorem 1 uses earlier results. The [second report](../../../report-II/)
already treats $R-2$ and negative twists with $r\ge6$. We also use the
[one-run](../../../report-V/), [weight-three](../../../cubic-classification/)
and [subtraction](../../../subtraction/) results at revision 32ce757.
The proof of the two cubic matrix identities is independent of point
estimates. The full classification uses the earlier inputs and the
cohomological estimate in Lemma 7. The finite verifier does not certify
those literature inputs.

## Affine groups

[Section 6](affine.tex) distinguishes the group acting on the graph
from the pointwise kernel in the ambient affine group. Theorems 9,
10 and 12 and Proposition 11 treat translations, quadratics, inverse
and tensor cones. Theorem 13 specializes [Dempwolff's classification](https://doi.org/10.1515/jgth-2023-0071)
to an exponent test in characteristic two. Corollary 14 gives all six
standard families, including overlaps. Proposition 15 gives a separate
argument for prime degrees.

The [table](affine.csv) treats every $1\le d\le2^n-1$ in dimensions
2 through 10. It has 297 APN and 1,738 non-APN rows. The ambient group
strictly exceeds the order $n(2^n-1)$ in 187 APN and 326 non-APN rows.
Theorem 16 and [the table verifier](affine.py) give an independent
finite argument. Each row includes the field modulus, equivalence to
a representative by input/output interchange and output squaring,
the maximum derivative multiplicity, rank, swap index where applicable,
group type and orders, index over the semilinear group, proof method
and any anchor used to bound the stabilizer.

## Reproduction

Use Python 3.10 or newer with assertions enabled. The verifier uses the
standard library and local Python modules. The C++ search program,
NTL and the network are unnecessary for checking the certificates.

~~~sh
sha256sum -c SHA256SUMS
python3 -B verify.py
~~~

The following optional generator commands recreate the tables. The
C++20 program uses NTL with binary extension fields and was tested with
NTL 11.5.1. Its large cases use elimination through quadratic equations.
The field degree 243 examples can take several minutes.

~~~sh
mkdir -p build
python3 -B norms.py > build/polynomials.csv
cmp polynomials.csv build/polynomials.csv
g++ -O3 -Wall -Wextra -std=c++20 collisions.cpp -lntl -lgmp -o build/collisions
build/collisions > build/collisions.csv
cmp collisions.csv build/collisions.csv
python3 -B affine.py --write
sha256sum -c SHA256SUMS
~~~

To rebuild the paper with TeX Live, run the following in this directory.
PDF metadata may change on rebuilding.

~~~sh
mkdir -p build
for pass in 1 2 3; do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build norm_splitting.tex || exit 1
done
cp build/norm_splitting.pdf .
~~~
