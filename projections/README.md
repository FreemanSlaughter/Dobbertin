# Classifying quadratic lifts of Gold and Kasami powers

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](projections.pdf) · [Source](projections.tex) · [Matrix criterion](membership.tex) · [Class counts](counts.txt) · [All intermediate counts](census.log)

For each base dimension below, **every APN lift of a Gold or Kasami restriction is Gold or Kasami**. The projective calculation treats every exponent on those rows. It uses an exact derivative image test for Kasami powers, of independent interest in either parity. For the degree-by-degree conclusions the one additional input is the classification in the corresponding base field.

| Base dimension | Extension dimension | Source for the base classification |
|---|---|---|
| 32, 34, 36, 38, 42 | 64, 68, 72, 76, 84 | [Independent smaller-field calculations](../projection-bases/) |
| 46, 48, 54 | 92, 96, 108 | [Report II](../report-II/) |
| 62 | 124 | [Degree 62](../dim62/) |
| 66 | 132 | [Degree 66](../dim66/) |
| 78 | 156 | [Degree 78](../dim78/), dependent on 39 |

The calculation has 193 base rows. Its 590 surviving lifts include 193 with an explicit collision from Report II. The other 397 rotation classes contain 40,848 powers across the eleven dimensions. For instance, the largest prime-power factor of 2^78 + 1 is only 21,841. Combining projections avoids a full loop of length 2^78.

## Verification

Use Linux x86-64 with PCLMUL, GCC supporting C++20, Bash, and Python 3.10 or later with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
bash run.sh
~~~

Allow several minutes on one core and about 250 MiB RAM. This checks the matrix criterion in small fields, reproduces the field parameters, checks the orders and orbits, and reruns the full C++ calculation. To rebuild the paper run `pdflatex -halt-on-error projections.tex` twice.

For a short audit run `python3 -B audit.py` and `python3 -B test_membership.py`. These check field inputs, group orders, all survivor lists, the exponents admitting the explicit collision, and the matrix test by enumerating all derivative images in degrees 2 through 10. They omit the large exclusion loops.

The two blocks for each base in [census.log](census.log) give Gold followed by Kasami restrictions. Each triple gives the factor, its surviving residues up to sign, and the remaining count on the product of factors processed so far. Values after the separator are the final residues modulo 2^m + 1 up to sign, before the explicit collision.
