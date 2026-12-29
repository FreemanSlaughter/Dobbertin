# Weight four at infinity

The [paper](infinity.pdf) studies a normalized support
\(\{0,a/e,b/e,c/e\}\) with \(e\ge2\), \(0<a<b<c\) and
\(\gcd(e,a,b,c)=1\). Positions use division modulo the dimension \(n\).
All results below assume \(\gcd(n,e)=1\) and \(n>14e+6c\), including
composite dimensions.

* **Theorem 1** gives three tests for failure of APN using
  gaps and an integer matrix. Proposition 10 gives two further tests.
* **Theorem 2** shows that APN requires
  \(c\le e+6e(7+3\log_2 e)\), leaving a finite search per denominator.
* **Theorem 3** excludes every normalized support with \(2\le e\le7\).
  The search covers 86,750,827 triples. Of the 47 left by the first
  tests, four follow from the [positive](../binomial-families/positive.tex)
  and [unequal-valuation](../binomial-valuations/valuations.tex)
  binomial theorems. The paper treats the remaining 43 by additional
  geometric arguments.
* **Corollary 4** excludes all denominators when the four numerators
  use exactly two residues modulo \(e\). It combines Theorem 3 with
  the [repeated-residue bound](../quartic-repeated/repeated.tex).

The proof uses the [incidence estimate](../quartic-three-slopes/three.tex)
on a component preserved by a shifted Frobenius. It constructs such
components at infinity and on the zero fiber. The results leave open
the remaining three- and four-residue templates for larger denominators
and do not decide the dimensions below the stated cutoff.

## Verification

Run in this directory with Python 3.10 or later and assertions enabled.
All scripts use the standard library.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier takes about half a minute on the development machine.
It does not import either generator.

* [grid.csv](grid.csv) records the search range, counts by first
  successful test and all residual triples. The verifier enumerates
  gaps, checks integer polynomial inverse identities and reconstructs
  the full range using the pruning argument in the last section.
  The generator enumerates ordered triples and solves by fraction-free
  matrix elimination.
* [binary.csv](binary.csv) records 13 paths between proper binary
  lists and 15 junctions where a single row becomes monochrome.
  Bits are numbered from zero on the left. The verifier checks each
  change and the positive degree after removing all excluded roots
  at each junction.
* [curves.csv](curves.csv) contains 21 specializations for six supports.
  The binary digits of each integer polynomial code are its coefficients,
  constant term first from the right. The verifier reconstructs the
  squarefree polynomials and counts roots over extensions by gcds to
  check the factor degrees. It then checks the subset sums and the
  geometric component orbit lengths.
* The verifier checks the extra paths written out in the paper, the
  four binomial cutoffs and 2,254 exact coefficient comparisons for
  the complete intersection bound.

## Optional regeneration

The scripts also support testing an individual normalized support.
The letter X means that the initial tests leave the case unresolved.

~~~sh
python3 bounds.py 3 1 2 3
mkdir -p build
python3 bounds.py --grid 7 >build/grid.csv
cmp grid.csv build/grid.csv
(cd build && python3 ../certificates.py)
cmp binary.csv build/binary.csv
cmp curves.csv build/curves.csv
~~~

## PDF

The [LaTeX source](infinity.tex) includes the individual sections.
Rebuild with TeX Live and pdfLaTeX. Byte comparison assumes matching
TeX binaries and fonts.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build infinity.tex
done
cmp infinity.pdf build/infinity.pdf
~~~
