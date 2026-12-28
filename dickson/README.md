# Cubic progressions and Dickson sums

[Research note](progressions.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

This note proves the permutation statement in Observation 15 of the short manuscript and Observation 63 of the long manuscript. It converts the conjectural identity for the progression moment to a sum involving the Dickson polynomial of degree three. The general Kloosterman equality is still open in this analysis.

With Python 3.10 or later, run the following in this directory.

```sh
python3 verify.py > /tmp/dickson.log
cmp /tmp/dickson.log verification.log
```

The checks use every coprime step in each odd degree from 3 through 17. They include the conjectural equality in that range and a direct derivative calculation through degree 9. Keep assertions enabled.

Run `pdflatex progressions.tex` twice to rebuild the PDF.
