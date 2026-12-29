# Classification of fixed order-five ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](fifth.pdf) · [Source](fifth.tex) · [Finite checks](check.py) · [Counts](counts.txt)

For an irrational ratio in order five presented by integral polynomials of degree below five with odd constant terms, let $s$ be the shortest nonconstant step length and put $S=2^{s/5}$. The only exceptions to shift stability, up to inversion, are Gold and Kasami. Theorem 2 reduces the classification to

$$
1+S, \qquad 1-S+S^2, \qquad \frac{1-S^2+S^3}{1-S+S^3}.
$$

The first two are Gold and Kasami. For the third the two [cross coefficients](../cross/) fail to certify stability on every identity intersection. The [last step](final.tex) uses a slice of the ordered secant map and proves stability in this case as well. The paper also uses the [scaled Kasami theorem](../scaled/). The finite-field implications of stability use a bound depending on the presentation as in the cross-coefficient paper.

The proof first compares the four shortest distances. A ratio missed by the test must have integral coefficients at two in the $S$ basis. In that basis inversion reduces the analysis to four residue patterns. The remaining residue patterns are analyzed by comparing products of binomials on a torus.

Run `python3 check.py` with assertions enabled to reproduce the finite checks. The script checks all 255 nonempty step sets formed by taking each nonconstant residue either absent or at one of its three smallest lengths. It separately uses exact Laurent polynomials over the binary field to test cancellations at separation three on a grid of 16,106 inputs satisfying the listed preliminary filters. It tests the final two chain calculations on 676 pairs of odd rational parameters each. These are spot checks of algebra used in the proof. They do not replace the arguments for unrestricted coefficients.

Build the paper with two runs of `pdflatex fifth.tex`.

## Searching the last family

For each prime n from 7 through 43 the [search](hunt.py) evaluates the last ratio with S = 2^j for every 1 ≤ j < n. The [counts](search.txt) show one undefined denominator and one nonunit exponent at n = 11. Every other case has a [collision witness](hunt.csv.xz). All 258 records are checked by direct field arithmetic, including irreducibility and the slope condition. The verification uses the same record format and field polynomials as the [cycle search](../cycle/).

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py | cmp - counts.txt
python3 -B hunt.py | cmp - search.txt
~~~

To regenerate the data on a processor with carryless multiplication, run the following in this directory.

~~~sh
g++ -O3 -march=native -std=c++20 ../intervals/hunt.cpp -o /tmp/fifth-hunt
python3 -B hunt.py /tmp/fifth-hunt
~~~

The proof of the last case also treats M = 2 symbolically and uses none of these finite searches.
