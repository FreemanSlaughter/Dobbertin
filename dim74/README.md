# Quadratic lifts to dimension 74

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim74.pdf) · [Source](dim74.tex) · [Projected rows](odd.log) · [Inverse Gold row](inverse.log) · [Last three exclusions](audit.log)

Using the [independent classification in dimension 37](../dim37/), there are **35 rotation classes with 2,590 exponents**, all Gold or Kasami. The proof uses the [matrix criterion and subgroup projections](../projections/). Three extra lifts pass the chosen subgroup probes. Each fails a two-bit power sum, computed using only two binary splits in [moments.py](moments.py). For exponents of gcd three, taking all the moments gives an exact test that the derivative as a polynomial in $x^2+x$ permutes the subfield. [A direct check](test_moments.py) compares the formulas on every exponent in dimensions 4, 6, 8, 10 and 12.

## Verification

Run from this directory on Linux x86-64 with GCC supporting C++20 and PCLMUL, and Python 3.10 or later with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
(cd ../projections && sha256sum -c SHA256SUMS)
bash run.sh
~~~

This reruns the subgroup tests and compares their lists with the recorded files, checks 3,552 explicit collision witnesses, verifies the last three exclusions and checks the final family lists. Allow several minutes on one core and 300 MiB RAM. The scripts refer to the shared [field implementation](../projections/split.cpp). Run `pdflatex -halt-on-error dim74.tex` twice to rebuild the paper.

For a short audit run `python3 -B check_exceptions.py` and `python3 -B audit.py`. These skip the large projections on the Gold and Kasami rows. The [witness generation notes](verify-notes.md) give a separate optional replay of the Welch and Niho searches.
