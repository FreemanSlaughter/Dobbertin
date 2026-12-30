# Independent checks of smaller dimensions

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](bases.pdf) · [Source](bases.tex) · [Full calculation](bases.log) · [Direct witnesses](witnesses.txt) · [Counts](audit.log)

These computations verify the APN power classification in 18 previously reported dimensions. They assume the classical APN theorems for the positive cases and no previous finite classifications.

* [audit.py](audit.py) exhausts all exponents in degrees 3 through 8 directly.
* [bases.cpp](bases.cpp) exhausts degrees 16 through 21 up to rotation, then checks the quadratic lifts. Every subfield derivative image used in the lift test is complete.
* [audit.py](audit.py) compares the resulting sets with the family formulas, checks field orders and verifies the 27 remaining nonstandard exclusions by evaluating the original four powers in the quadratic extension.

| Dimension | Lifts tested | Direct exclusions after lifting | APN rotation classes | APN exponents |
| ---: | ---: | ---: | ---: | ---: |
| 32 | 229,376 | 7 | 15 | 480 |
| 34 | 764,575 | 3 | 15 | 510 |
| 36 | 466,560 | 5 | 11 | 396 |
| 38 | 3,407,859 | 3 | 17 | 646 |
| 40 | 3,947,520 | 7 | 16 | 640 |
| 42 | 6,144,012 | 2 | 11 | 462 |

## Replay

On 64-bit Linux with GCC supporting C++20 and Python 3.10 or later with assertions enabled, run from this directory.

~~~sh
sha256sum -c SHA256SUMS
bash run.sh
~~~

Allow about a minute on one core. The script compiles in a temporary directory and compares both outputs. To regenerate the 27 witnesses as well, run `bash run.sh --find`. This adds the optional [collision search](find.cpp). To check only the smaller direct tests, counts and explicit residual exclusions, run `python3 -B audit.py`. To rebuild the paper run `pdflatex -halt-on-error bases.tex` twice.

In the lift log each header gives the degree of the subfield, the binary polynomial tail and the trace of a generator of the order 2^m + 1 subgroup. Each following row gives a subfield rotation representative and all surviving exponents in degree 2m, reduced to their least rotations. Each witness row gives `m d x y` in decimal. For inputs the low m bits represent the constant coordinate and the high m bits give the coefficient of the generator.
