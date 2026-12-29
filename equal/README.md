# Four equal odd parts in cubic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](equal.pdf) · [Source](equal.tex)

The draft treats a critical intersection that contracts to one point. Two deformations and a calculation at the torus boundary give stability for all four equal nonzero signed odd parts except the Kasami expressions up to inversion. The 27 residual classes in the original box include the last seven double failures.

Run the [paths checks](../paths/) with the two outputs of extra.py named /tmp/resid.csv and /tmp/resid2.csv in that order. Use Python 3.10 or newer with assertions enabled in this directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py /tmp/resid.csv /tmp/resid2.csv | cmp - counts.txt
pdflatex -halt-on-error equal.tex
pdflatex -halt-on-error equal.tex
~~~
