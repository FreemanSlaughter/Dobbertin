# Cubic progressions and Dickson sums

[Research note](progressions.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

The proof uses [trinomial spectral invariance](../spectral/) to prove Conjecture 61 of the long manuscript and the two exponential-sum identities in Open Problem 6 of Helleseth and Li for odd degree and coprime step. It also proves the permutation property in Observation 15 of the shorter manuscript. The [Jacobi matrix note](../jacobi/) treats the Gold and inverse sum in general degree.

With Python 3.10 or later, run the following in this directory.

```sh
python3 verify.py > /tmp/dickson.log
cmp /tmp/dickson.log verification.log
```

The checks use every coprime step in each odd degree from 3 through 17. They include a direct derivative calculation through degree 9. Keep assertions enabled.

Run `pdflatex progressions.tex` twice to rebuild the PDF.
