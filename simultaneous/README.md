# Simultaneous comparison failures for cubic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](simultaneous.pdf) · [Source](simultaneous.tex)

The draft treats (A + S²)/(A + S) with S a positive power of the cube root of two, S³ = m, and A a rational 2-adic unit other than −1. The divided difference resolves 40 residual cases. The [equal odd parts paper](../equal/) treats the four contracted cases.

Run the [paths checks](../paths/) with the two outputs of extra.py named /tmp/resid.csv and /tmp/resid2.csv in that order. Use Python 3.10 or newer with assertions enabled in this directory.

~~~sh
sha256sum -c SHA256SUMS
python3 -B check.py /tmp/resid.csv /tmp/resid2.csv | cmp - counts.txt
pdflatex -halt-on-error simultaneous.tex
pdflatex -halt-on-error simultaneous.tex
~~~
