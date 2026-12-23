# Comparing the six candidate lengths

This [short research note](six.pdf) relates the six lengths from Report V to different choices of a Frobenius generator. A projective incidence count is independent of this choice. The two moments determining the actual rank include trace conditions. Proving equality after those restrictions remains open.

Use Python 3.10 or later with assertions enabled. The script checks both moment counts for every generator in prime dimensions 7, 11, 13, 17 and 19. It also checks the incidence formula and the reduction with trace conditions directly in dimensions 7 and 11.

    python3 -B verify.py

Compare the output with results.log. To rebuild the paper run the following twice with TeX Live.

    pdflatex -halt-on-error six.tex
