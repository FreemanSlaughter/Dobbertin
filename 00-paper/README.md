# Dobbertin’s Conjecture on APN Power Functions Holds Through Dimension 42 and all Even Dimensions up to 80

Samuel Graf Noether<sup>1</sup> and Freeman Slaughter<sup>2</sup>

<sup>1</sup> samuel.graf.noether@proton.me<br>
<sup>2</sup> University of South Florida, fslaughter@usf.edu

[Paper (PDF)](main.pdf) · [LaTeX source](main.tex) · [Bibliography](references.bib) · [Dimension table](../coverage/dimensions.csv) · [Proofs and verification records](../RESULTS.md)

## Build the paper

Use pdfLaTeX and BibTeX with a recent TeX Live installation. This directory includes the LNCS document class and bibliography style. The source uses the orcidlink package for the author identifier.

Run these commands in this directory.

~~~sh
pdflatex -halt-on-error main.tex
bibtex main
pdflatex -halt-on-error main.tex
pdflatex -halt-on-error main.tex
~~~

For Overleaf, upload the TeX and BibTeX files together with the class and style files and select main.tex as the main document.

## Template attribution

Springer’s [LNCS package](https://ctan.org/pkg/llncs), version 2.26, supplies llncs.cls and splncs04.bst. Both files are unmodified. Copyright © 1996–2025 Springer. The two template files are distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).
