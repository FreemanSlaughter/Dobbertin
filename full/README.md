# Cubic ratios at a full return

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](full.pdf) · [Source](full.tex)

Theorem 1 treats the failed sum comparison with a nonzero indirect link. It covers all 321 residual cases of this type in the original box. The calculation verifies dimensions 6, 7 and 7 in the degree-nine truncations for the three possible values of m modulo eight.

An optional [appendix](rank.tex) checks 30 exceptional cases separately by a larger rank test. The main proof only needs the three degree-nine checks. Use Python 3.10 or newer with assertions enabled in this directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -B jet.py
python3 -B rank.py | cmp - ranks.txt
pdflatex -halt-on-error full.tex
pdflatex -halt-on-error full.tex
~~~
