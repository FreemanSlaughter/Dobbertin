# APN powers in prime dimension 41

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](dim41.pdf) · [Source](dim41.tex) · [Coverage proof](coverage.tex) · [Verification details](verification.md) · [Class list](coverage.log) · [Counts](counts.txt)

The search covers **26,815,350,378 distinct classes** under Frobenius rotation and inversion, accounting for all 2,198,858,730,832 unit exponents modulo 2^41 − 1. Every nonunit is excluded by its derivative zeros. The surviving 42 classes give 83 rotation classes and 3,403 distinct exponents. They belong to the Gold, Kasami, Welch, Niho or inverse families. Dimension 41 has no proper subfield other than the binary field.

There are 2,006,237 rows with 13,366 entries each. The first and last rows account for 13,364 repetitions under inversion. Input pairs from a multiplicative subgroup allow one equality to determine which entry in a row has a collision. A 41-bit rotation rule uses the smaller prime factor of 2^41 − 1. The independent checker verifies each proposed collision by the original congruence. Overwritten table entries and missed matches can only add to the list for direct checking.

Across the 123 intervals the verifier checked 26,815,313,934 subgroup collisions. Of the 49,808 remaining entries, 49,766 have [direct witnesses](collisions.csv) and 42 are standard. The [count audit](audit.py) checks the interval boundaries, entry order and endpoint coverage.

On the last row the subgroup pairs provably give no collisions for all but one choice of the remaining residue. The direct search changes the inputs and transfers collisions to inverse exponents. The one survivor on that row is the inverse power.

## Full replay

Use Linux x86-64, Bash, GNU coreutils, GCC supporting C++20 and OpenMP, and Python 3.10 or later with assertions enabled. The main search uses AVX-512 including IFMA and PCLMUL. Regenerating the separate direct witnesses also uses GFNI, AVX-512BW, VBMI2 and VPCLMULQDQ.

~~~sh
sha256sum -c SHA256SUMS
bash replay.sh
~~~

Allow several hours with four CPU cores and about 3 GiB of temporary disk space. The replay regenerates the coordinates, tests the verifiers and processes 123 intervals. It reuses a single temporary file for the 214,522,909,936 bytes of subgroup records. It compares the [interval digests](intervals.txt) and the list of entries requiring direct tests, verifies every [direct collision](collisions.csv), and checks the survivors against the family formulas. The digests identify the record streams. The mathematical exclusions rely on the collision checks.

To check a range of intervals, give the first and last interval numbers, inclusive and starting at zero. For example, `bash replay.sh 0 0` checks the subgroup records for rows 0 through 16,383. This omits the other intervals and the direct tests.

## Short audit

The following commands verify the direct records on the saved [pending list](unresolved.txt) and compare every remaining exponent with the independently generated standard set. They omit the large subgroup run that establishes the pending list.

~~~sh
set -eo pipefail
g++ -O3 -std=c++20 final41.cpp -o final41
python3 -B test_final.py ./final41
./final41 unresolved.txt collisions.csv > checked.txt
cmp checked.txt survivors.txt
python3 -B coverage.py checked.txt | cmp - coverage.log
python3 -B audit.py | cmp - counts.txt
~~~

See the [verifier notes](verification.md) for optional regeneration of the direct witnesses. To build the paper run `pdflatex -halt-on-error dim41.tex` twice.
