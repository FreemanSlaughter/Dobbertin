# Index of finite classifications

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Download the dimension table](dimensions.csv) · [Proof dependencies](../RESULTS.md#which-dimensions-are-covered-for-every-exponent)

Each row is a dimension in which the accompanying work covers **all power exponents**. The source column gives the directory with the proof or replay instructions. The stage distinguishes the previously reported range, the additions in Report II, and subsequent checks. The base input marks an earlier row used by a later quadratic lift calculation. The cited directories specify any additional smaller fields or theorems used.

The three numeric counts give distinct residues modulo 2^n − 1, classes under Frobenius rotation, and classes after also identifying multiplicative inverses whenever they exist. The last two agree in even dimension. All counts remove overlaps between the named families.

To reproduce the index with Python 3.10 or later, run the following in this directory.

~~~sh
python3 -B index.py | cmp - dimensions.csv
~~~

The script generates the standard sets, checks class counts, verifies that the powers in each listed quadratic extension restrict to the expected base set, and compares the complete surviving lists in dimensions 35, 37, 39, 41 and 45 after closing them under the equivalences. It checks the inventory. The separate proofs and exhaustive replays establish that no other powers occur in the listed dimensions. A missing row means the repository has no unrestricted result there.
