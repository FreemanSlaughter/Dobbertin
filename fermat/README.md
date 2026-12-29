# Fractional coefficients on the moving term

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Research draft](fermat.pdf) · [LaTeX source](fermat.tex)

Corollary 1 proves shift stability for $1+(b/q)\sqrt{2}$ for every nonzero integer $b$ and every odd $q>1$ coprime to $b$. Combining the four cases with the [negative-ratio theorem](../negative/) covers either sign. The field threshold depends on the fixed formula.

* [Positive coefficient, odd part above one](fermat.tex) uses a translated critical curve on a Fermat curve. A possible common factor of degree three is excluded using translation by one.
* [Positive power of two](pair.tex) uses a four-point curve and doubly transitive monodromy.
* [Negative coefficient, odd part above one](minus.tex) separates ramification at the boundary by its break.
* [Negative power of two](reciprocal.tex) compares two line covers by the leading coefficients of their local Artin–Schreier classes.

For the [integral case](../positions/) with positive coefficient the exceptions are Gold and Welch. For a negative integral coefficient the ratio is negative. Thus the zero critical exponents of the [quadratic test](../quadratic/) are covered up to inversion and those standard exceptions.

Run `python3 -B check.py` from this directory to verify the six small collisions in dimensions 11 and 13. Run `pdflatex -halt-on-error fermat.tex` three times to rebuild. Check the distributed files with `sha256sum -c SHA256SUMS` before rebuilding. The geometric arguments await independent review.
