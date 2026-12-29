# Critical surfaces for cubic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](tropical.pdf) · [Source](tropical.tex) · [Determinant check](check.py)

This research draft gives a second approach to density one for fixed cubic formulas. It isolates the image of one critical surface by specializing to a binomial divisor. The argument uses valuations to separate other critical surfaces and to exclude branches coming from the boundary. A calculation of ramification then leads to the two-letter block case of the [quadratic proof](../quadratic/).

The [local intersections paper](../paths/) gives a stronger count by another argument. It works in every fixed order at least three and does not need the global separation of critical images. This cubic treatment is included for the different information it gives about those images. Both leave the general classification open.

## Reproduce

```sh
sha256sum -c SHA256SUMS
python3 -B check.py
pdflatex -halt-on-error tropical.tex
pdflatex -halt-on-error tropical.tex
pdflatex -halt-on-error tropical.tex
```

The Python program recomputes the six determinant values in the four-row argument. The other steps require mathematical review.
