# Two slopes in weight four

[The paper](two.pdf) treats a singleton and a triple, or two pairs, with positive rational gaps of common denominator D. Write H for the maximum of 4, D and the two gap numerators. If four distinct positions in either family give an APN power at a prime degree n > 2048H, the shift t satisfies a congruence p + qDt = 0 modulo n with |p| ≤ 2048H and 1 ≤ q ≤ 2048H.

Combining [short relations](../quartic-prime/), [four slopes](../quartic-lines/), [three slopes](../quartic-three-slopes/) and the [fractional Frobenius decision theorem](../../../templates/) gives the following finite reduction.

* For primes `n > 2^235` every weight-four APN support, up to translation, has the form `{0,u/e,v/e,w/e}` with `1 ≤ e ≤ 2^264` and `0 < u < v < w ≤ 2^266`. Here n does not divide e.
* For primes `n > 2^(2^271)` the list of APN supports in this description is independent of n, including the identifications up to translation. One test degree above this bound would suffice to determine the eventual list.

This algorithm is finite and far beyond direct enumeration. The reduction leaves open whether the eventual list contains any orbit besides the Kasami support, and which powers survive in smaller prime dimensions.

## Reproduction

Run these commands in this directory with Python 3.10 or later and assertions enabled. The script uses only the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier checks the numerical inequalities in both theorems, 1,200 integral exponent matrices, 108 Betti series and 300 intersection points over the field of order 8,192. It reconstructs all the incidence equations and computes the full Jacobian after the indicated Frobenius transformations. The examples include integral gaps, repeated variables and equal gaps. They check the proof on finite instances. The general argument is in [two.tex](two.tex).

To rebuild the PDF run the following with TeX Live.

~~~sh
mkdir -p build
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build two.tex >"build/pass$pass.txt" || exit 1
done
cp build/two.pdf two.pdf
~~~

The PDF checksum refers to the distributed build. Timestamps may change on recompilation.
