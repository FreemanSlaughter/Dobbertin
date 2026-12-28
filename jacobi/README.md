# Gold and inverse trace distributions

[Research draft](jacobi.pdf) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

The proof uses a periodic Jacobi matrix in characteristic two to give a joint trace distribution independent of the Galois generator. In particular this implies the G sum identity in Liu, Harrison and Luo, Conjecture 2, for both even and odd degrees.

Run the following with Python 3.10 or later and assertions enabled.

```sh
python3 verify.py > /tmp/jacobi.log
cmp /tmp/jacobi.log results.log
```

The check covers binary degrees 3 through 15 for relative degree at least 3. The proof does not depend on this computation.

Run `pdflatex jacobi.tex` three times to rebuild the PDF.
