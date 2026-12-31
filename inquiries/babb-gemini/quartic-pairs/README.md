# Two pairs of powers in binary dimension

The [paper](pairs.pdf) proves a uniform bound on the shifts giving an APN power of the form \(x^m(x^{2^t})^v\) for fixed odd \(m,v\ge3\). It covers composite dimensions, including zero residues and common divisors in a short relation.

- For unequal \(m=1+2^r,\ v=1+2^s\), put \(C=10+5\max(r,s)\). In prime degree \(n>30C\), an APN shift must be zero or congruent to \(\pm a\) or \(\pm a/2\) for an integer \(1\le a<3C\). The paper also gives the finite candidate list for composite degree.
- For \(m=v=1+2^r\), \(r\ge2\), and \(n>25(10+5r)\), the power is APN exactly when \(t=0\bmod n\) and \(\gcd(r,n)=1\). The [separate classification for \(r=1\)](../weight-four-structured/product.pdf) covers every nontrivial four-bit support in that case.

The proof uses two radical equations to change one letter in translated lists. Three sites need a separate argument. Equal exponents use a Fermat curve and an Artin–Schreier cover. All point counts allow singular components. The remaining small dimensions for \(r\ge2\) and the general short relations for unequal gaps are open here.

## Reproduction

Run the following from this directory with Python 3.10 or later and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The proof uses one row of [overlap.csv](overlap.csv) for the fifth-power incidence with three sites and no twist. Each decimal integer encodes a binary polynomial with bit \(i\) giving the coefficient of \(T^i\). The modulus is \(T^n+\mathrm{tail}(T)\). The verifier checks irreducibility and the three pairings by direct finite-field arithmetic. It also checks both polynomial identities for the unequal exceptional pair, 3,204 additional norm triangles, 2,040 Betti degree lists by independent coefficient formulas, the order inequalities and subfield reduction. The additional finite tests illustrate identities proved for all parameters in the paper.

The optional deterministic C++20 search is independent of verification.

~~~sh
mkdir -p build
g++ -std=c++20 -O3 -Wall -Wextra -pedantic overlap.cpp -o build/overlap
build/overlap >build/overlap.csv
cmp overlap.csv build/overlap.csv
~~~

Rebuild [pairs.tex](pairs.tex), including [triangle.tex](triangle.tex), [equal.tex](equal.tex) and [products.tex](products.tex), with three passes.

~~~sh
mkdir -p build
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build pairs.tex >"build/pass$pass.log" || exit 1
done
cp build/pairs.pdf pairs.pdf
~~~

PDF timestamps can vary between builds. The checksum file covers the distributed PDF.
