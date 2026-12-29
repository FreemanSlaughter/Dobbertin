# Walsh residues and the APN test

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](walsh.pdf) · [Source](walsh.tex) · [Census](census.txt)

The binary cyclic code with prescribed zeros α and α^d has distance five exactly for APN powers in dimensions at least four. The corresponding Sidon condition is uniqueness of unordered pair sums in the graph. The argument uses no assumption that the graph is inclusion-maximal.

For odd n = 2k + 1 write s = 2^k. If the Walsh row is divisible by s, let H count odd normalized entries and L count entries congruent to two modulo four. The finite certificate 3H + 8L ≥ 4·2^n is necessary for APN. The paper also gives a version valid without divisibility by s and a calculation by Jacobi sums. In the paper W denotes a Walsh coefficient, distinct from the binary rank in the derivative notes.

For a single minimum orbit with a unit representative, [the second-layer theorem](second.tex) also rules out a class of profiles in every prime dimension n ≥ 7. In particular it excludes the case where all next-layer indices divided by the minimum representative have binary weight at most two.

At n = 17, d = 41, the leading Walsh bit and ordinary code tests admit a formal profile. The next bit excludes the actual power. The paper constructs formal profiles for every prime n ≥ 17. These are abstract distributions. No realization by a binary code or APN power is claimed.

## Checks

With a C++17 compiler and Python 3, keep assertions enabled and run from this directory.

```sh
g++ -Wall -Wextra -std=c++17 -O3 layers.cpp -o /tmp/dob-layers
/tmp/dob-layers > /tmp/dob-census.txt
cmp /tmp/dob-census.txt census.txt
/tmp/dob-layers 17 full > /tmp/dob-full.txt
/tmp/dob-layers 19 full >> /tmp/dob-full.txt
cmp /tmp/dob-full.txt full.txt
python3 impostors.py
python3 impostors.py --full
```

The census takes unit exponents up to rotation and inversion in dimensions 7, 11, 13, 17 and 19 for the two indicated valuation levels. It excludes 4,895 of the 4,896 classes. The inverse survives at dimension seven. The test uses only layers of binary weight sum at most k + 1. The field generator is certified by a full cycle. The default run cross-checks the calculated Walsh residues with independent fast Walsh–Hadamard transforms for all classes through dimension 13 and selected classes thereafter. The additional [full comparison](full.txt) was run in both remaining dimensions. Together the checks cover the low Walsh residues of all 4,896 classes. The census is a method check in dimensions already covered by earlier finite classifications.

The Python check constructs formal profiles in every prime dimension from 17 to 251. It checks the exact first 64 transformed weights through dimension 31. The full option also checks all transformed weights through 65,535 at n = 17, which suffice by complement symmetry. The parametric proof in the paper covers every weight and every prime dimension from 17 onward.

Run `pdflatex walsh.tex` twice to rebuild the manuscript.
