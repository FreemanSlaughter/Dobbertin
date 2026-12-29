# Weight four over a subfield of prime index

The [paper](torsion.pdf) treats the two moving patterns left by two carries on restriction to a subfield. Write `n = pm` odd, p prime, and take indices in the cyclic group of order n. In each of the following sets take A nonzero modulo p.

* `{0,t,t+Am,t+1+Bm}` with any B modulo p
* `{0,Am,t,t+Bm}` with B nonzero modulo p

If the support has four distinct positions and is APN, then `a + bt = 0 mod n` for integers with `|a|,b ≤ p(4096p^4)^11` and `b > 0`. The theorem includes prime powers and imposes no coprimality on p and m.

The proof uses [approximation by units](../quartic-rough/), a twisted count on lists of p conjugates and a family of intersections where just one conjugate varies in each selected block. The terminal calculation for three conjugates is separate. The proof yields a finite set of possible formulas for the shift for each fixed prime index. It leaves their classification to a further step.

## Reproduction

Run from this directory with Python 3.10 or later and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The standard-library verifier checks 75 Betti series and bounds with exact arithmetic, and 386 twisted shift actions. Over the field of order `2^17` with modulus `X^17 + X^3 + 1` it constructs 460 intersection points involving 364,192 equations at indices 3, 5, 7, 11, 13 and 17. It evaluates each equation and computes the ranks of both the complete transformed Jacobian and the matrix retaining only occurrences with equality in the height inequality. The points are reconstructed from deterministic seeds. The analytic argument for all parameters is in [torsion.tex](torsion.tex).

To rebuild with TeX Live, run the following.

~~~sh
mkdir -p build
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build torsion.tex >"build/pass$pass.txt" || exit 1
done
cp build/torsion.pdf torsion.pdf
~~~

The checksum covers the distributed PDF. Recompilation can change its timestamp.
