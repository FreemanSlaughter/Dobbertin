# Signed secants in higher fractional orders

[Paper](cosets.pdf) · [Main source](cosets.tex) · [Cubic proof](cubic.tex) · [Standard templates](standard.tex) · [Welch and Niho](nine.tex) · [Frobenius samples](samples.csv)

* Theorem 1 classifies support for a thin signed lift by three finite tests on a given primitive permutation action and its normalizer. The alternating obstruction includes zero and diagonal flip kernels and all smaller exceptions. A named list of permutation groups alone would not describe the lifts.
* Theorem 3 proves shift stability for the order-three difference $a-bT^u$ for $a\ge5$ congruent to one modulo four, odd $b\ge3$, $\gcd(a-1,b)=1$, $u\ge2$ and $3\nmid u$. The argument separates a single critical component and controls the boundary and the lift to ordered sheets.
* Sections 3 and 4 determine ordered degrees, projected group orders, flip ranks and shift fixed counts for the standard entries in orders three and four. The formulas for Gold and Kasami cover every $\ell\ge3$ and positive index. The degree-nine projections for the two-row Welch and four-row Niho maps have flip ranks eight and nine. Four-row Welch is a product.
* [Theorem 5](tangent.tex) eliminates a doubly transitive thin action on $N\ge4$ letters for every order $\ell\ge3$ when the coefficient of $\theta$ in $P-Q$ is odd. The proof uses a tangent map at the diagonal and a determinant test over the character lattice. The [supplementary checks](tangent.py) include a degree-seven regular collision and determinant examples.
* The finite checks enumerate 66 labelled small lifts, verify the Niho polynomial identities and replay 112 distinct inputs for ordinary and twisted cycle profiles. No sample is used to infer a generic group. The question of which abstract actions can be realized by other higher-order secant maps remains open.

## Trace words and a cubic example

The [companion paper](transfer.pdf) gives a finite procedure for fixed templates using only binary linear algebra. For a representation of order at most $D$, the eventual divisibility rule holds from degree $D^4$. The [matrix proof](words.tex) treats even periods in characteristic two. The [cubic calculation](certificate.tex) proves that $1+\theta-\theta^2$ for $\theta^3=2$ is APN exactly in degree five among $n\ge2$ prime to three. [Sixteen small degrees](cubic.csv) and two matrix recurrences of orders 37 and 2,377 are checked by [carries.py](carries.py). The supplied program implements the specialized certificate. The general algorithm is given in the paper.

From this directory with Python 3.10 or later and TeX Live, run

~~~sh
sha256sum -c SHA256SUMS
python3 -B verify.py
mkdir -p build
for pass in 1 2 3; do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build cosets.tex
done
cp build/cosets.pdf cosets.pdf
for pass in 1 2 3; do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build transfer.tex
done
cp build/transfer.pdf transfer.pdf
~~~

The verifier uses the standard library and local modules only. To regenerate both CSVs, run
~~~sh
python3 -B cycles.py --write
python3 -B carries.py --write
~~~
In samples.csv the columns give family, order, index (zero if unused), coset, field degree, data and the cycle counts as length followed by multiplicity. For the first 40 rows the data are two consecutive raw lists over the binary field of degree twice the field degree. For the remaining rows they are the normalized targets plus one in the indicated field. Low bits denote low coefficients, with primitive polynomials in the table in [cycles.py](cycles.py). The generator verifies a full cycle. The ordinary and twisted powers and the deterministic sampling rules are detailed in [the computation section](samples.tex) and the script.
