# Quadratic lifts from six even dimensions

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](wide.pdf) · [LaTeX](wide.tex) · [Surviving classes](counts.txt) · [Audit](audit.py)

These checks account for **every power exponent** in dimensions 80, 88, 104, 116, 120 and 148. In total the 276 standard rotation classes comprise 31,608 exponents. APN passes to the subfield, so the complete base classifications in the table specify all restrictions that must be considered.

| Base | Extension | Source for the base | Rotation classes in extension | Exponents in extension | Projection transcript |
|---:|---:|---|---:|---:|---|
| 40 | 80 | [Smaller fields](../projection-bases/) | 32 | 2,560 | [Kasami](40.log) and [Dobbertin](../dobbertin-lifts/40.txt) |
| 44 | 88 | [Report II](../report-II/all/) | 39 | 3,432 | [Kasami](44.log) |
| 52 | 104 | [Report II](../report-II/all/) | 47 | 4,888 | [Kasami](52.log) |
| 58 | 116 | [Report II](../report-II/degree58/) | 55 | 6,380 | [Kasami](58.log) |
| 60 | 120 | [Report II](../report-II/all/) | 32 | 3,840 | [Kasami and Dobbertin](60.log) |
| 74 | 148 | [Dimension 74](../dim74/) | 71 | 10,508 | [Kasami](74.log) |

All six calculations use the [Gold restriction corollary](../report-II/source/goldexception.tex). The 64 remaining Kasami restrictions use the [matrix criterion](../projections/membership.tex) and independent tests on prime factors of the norm-one group. The two additional rows for 80 and 120 use the [Dobbertin trace criterion](../dobbertin-lifts/image.tex). The separate [Dobbertin calculation](../dobbertin-lifts/) supplies the row for 80.

Each triple in the transcript gives the factor, the surviving count on that factor up to sign and the new count after combining this factor with the preceding ones. The numbers after the separator are the final residues modulo the full group order up to sign.

## Verification

Keep the sibling directories in place. From this directory, run the following using Linux x86-64 with GCC supporting C++20, AVX-512F/BW/VBMI/VBMI2/VPOPCNTDQ, PCLMUL, VPCLMULQDQ and GFNI, Bash, GNU coreutils and Python 3.10 or later with assertions enabled.

~~~sh
bash run.sh
~~~

Allow several hours on a single core. The script checks the file hashes, small-field image tests and all final orbits. It compiles and reruns each exclusion loop in this directory and compares all six transcripts. For the additional row from degree 40, run the replay in [dobbertin-lifts](../dobbertin-lifts/) as well.

For a short audit use the following commands. They check field polynomials, generator orders, arithmetic of the CRT lifts, coverage of the restriction lists and agreement of the surviving powers with all standard families. They omit the large exclusion loops.

~~~sh
set -eo pipefail
sha256sum -c SHA256SUMS
python3 -B audit.py | cmp - counts.txt
~~~

To build the paper run `pdflatex -halt-on-error wide.tex` twice.
