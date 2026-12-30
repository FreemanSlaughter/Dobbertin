# Low Walsh bits and derivative rank

[Research note](phase.pdf) and [LaTeX source](phase.tex) by Freeman Slaughter, University of South Florida, fslaughter@usf.edu.

The note gives a conditional exclusion for APN powers using the additive degree and polar rank of reindexed Walsh residues. A principal minor bound iterates through all the bits. A separate argument with Frobenius eigenvectors treats a cubic on the trace-zero space in prime dimension. For the single minimizing orbit case at valuation $(n-1)/2$, this extends the weight-two criterion in the [earlier Walsh note](../walsh/) to weight three when the multiplicative order of two modulo $n$ exceeds 512.

The layer condition is restrictive. In the small census below it holds for zero of 111 classes at the top tested valuation in dimension 13 and zero of 133 in dimension 15. The rank thresholds give no new small-field exclusions there. It remains open how widely the hypothesis occurs near the top valuation. Section 6 constructs formal phases of degree four showing why the degree restriction matters.

## Reproduction

Run the following in this directory with Python 3.10 or later and a standard TeX installation.

```sh
python3 verify.py > reproduced.txt
diff -u checks.txt reproduced.txt
pdflatex -halt-on-error phase.tex
pdflatex -halt-on-error phase.tex
```

[Checks](checks.txt) include rational calculations for the moment obstruction, deterministic samples of symmetric matrix pencils and invariant cubics, and a census in odd dimensions 7 through 15. The script classifies unit exponents up to rotation and inversion and reports each valuation separately for $\lambda\le(n-1)/2$. For admissible classes it checks all admissible multipliers up to rotation by comparing the parity polynomial with a direct fast Walsh transform and testing the additive degree by subset inversion. The linear and quadratic columns can overlap since two admissible multipliers can give different parity ranks. The final APN column uses the exact fourth moment among admissible classes.
