# Order-four comparison failures

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](orderfour.pdf) · [Main source](orderfour.tex) · [Translated intersections](labels4.tex)

This note classifies exactly when the [additive cross coefficients](../cross/) fail at the adjacent identity intersection in connected order four. It then proves that tests on translated intersections force dyadic parameters in the remaining families.

* When the two-step reverse paths are shortest at weight below one, the test always succeeds, even with a tied direct path. At these weights only two types of binomial ratios can escape.
* When the minimum reverse weight is one, the exceptional set up to inversion is contained in two planes, three lines and a point in the coordinates of $(1-S)/(R-1)$. The [scaled Kasami classification](../scaled/) resolves one entire line, leaving the standard Kasami and Niho exceptions there.

Failure of a test does not prove instability. The paper gives necessary conditions for instability and leaves further cases open. The bounds for specialization of a stable formula depend on its presentation.

## Checks

The [exact checker](compare.py) needs Python 3 with SymPy. It expands the three comparison numerators, runs 360 rational linear systems, compares their maximal solutions with the displayed tables and checks the translated two-term groups. The [independent sample](sample_orderfour.py) uses only the Python standard library. It evaluates the path products as formal character sums and compares their vanishing with the theorem. The sample covers all seven sets of shortest path types, with 2,866 tests and 224 failures of the identity test. These counts include repeated parameters. The columns are the set of shortest types, number of tests and number of failures.

Run in this directory with assertions enabled.

~~~sh
python3 compare.py | diff -u compare.txt -
python3 sample_orderfour.py | diff -u sample_orderfour.txt -
pdflatex -halt-on-error orderfour.tex
pdflatex -halt-on-error orderfour.tex
~~~
