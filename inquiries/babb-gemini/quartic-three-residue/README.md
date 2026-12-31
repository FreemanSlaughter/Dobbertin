# Three residues in weight four

[Theorem 1](three.pdf) considers normalized positions
\(\{0,a/e,b/e,c/e\}\) in dimension \(n\), with \(e\ge2\),
\(0<a<b<c\) and \(\gcd(e,a,b,c)=1\).
For \(\gcd(n,e)=1\) and \(n>14e+6c\), APN requires **four distinct
numerator residues modulo \(e\)**. Composite dimensions are included.

The [infinity argument](../quartic-infinity/infinity.tex) covers
denominators through seven and all two-residue templates.
[Three residues and shortest paths](../quartic-geodesics/geodesics.tex)
covers the three-residue case from denominator 25 onward.
This paper treats the intervening denominators. It bounds the two
gaps, uses a prime divisor of a determinant to exclude supports,
and connects binary lists along curves. A sparse polynomial bound
certifies regular points even for Laurent polynomials of degree
above 300 billion.

The theorem leaves the four-residue problem open in general.
It makes no claim when the dimension hypotheses fail.

## Independent verification

Run in this directory with Python 3.10 or later, standard library only.
Assertions must be enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier reconstructs every count in [sieve.csv](sieve.csv).
It computes the determinants by Newton identities and the inverse
numerators by polynomial division. It verifies the 75 certificates in
[paths.csv](paths.csv) against the remaining set of supports and checks
18,902 exact Betti coefficient and threshold comparisons. The run
takes about 20 seconds on the development machine.

The 6,837,321 candidates satisfy the divisibility and gap bounds in
the [paper](three.tex). The first two exclusions remove 5,960,331
and 875,822 respectively. Four further tests remove 1,093.
The 75 remaining cases consist of 53 paths through proper binary
lists and 22 pairs of curves meeting at a smooth point.

In the path certificates, bit \(i\) of the integer y gives entry \(i\)
of the binary list. For a flip record the steps column lists the
successive changes. For a meeting record it gives the site changed
in the shifted word to reach the same junction. The multipliers are
in order of increasing distinct forbidden odd group orders in Lemma 5.

## Optional regeneration

The generator uses a separate determinant calculation and
fraction-free elimination.

~~~sh
mkdir -p build
(cd build && python3 ../generate.py)
cmp sieve.csv build/sieve.csv
cmp paths.csv build/paths.csv
~~~

## PDF

Build from [three.tex](three.tex) with TeX Live and pdfLaTeX.
Byte comparison assumes matching TeX binaries and fonts.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build three.tex
done
cmp three.pdf build/three.pdf
~~~
