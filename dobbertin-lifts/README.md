# The Dobbertin derivative and quadratic lifts

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](lifts.pdf) · [LaTeX](lifts.tex) · [Audit](audit.py)

For $s=2^a$, $q=s^5$ and $E=1+s+s^2+s^3+s^4-2$, [the trace criterion](image.tex) decides membership in the derivative image of the Dobbertin power over $\mathbb F_q$. It uses the five elementary symmetric functions and a single absolute trace from $\mathbb F_s$. [The inverse formula](extension.tex) constructs witnesses. [The asymptotic argument](fractions.tex) rules out small polynomial fractions for lifts with this restriction or its inverse. A positive proportion result applies after fixing two subfield restrictions and the gcd, as $a$ tends to infinity along odd primes or powers of two.

## Finite calculations

| Base | Dimension | Base families covered here | Base classes | After necessary tests | Final classes | Powers |
| ---: | ---: | --- | ---: | ---: | ---: | ---: |
| 40 | 80 | Gold, Dobbertin | 9 | 33 | 18 | 1,440 |
| 50 | 100 | Gold, Kasami, Dobbertin | 20 | 59 | 40 | 4,000 |
| 70 | 140 | Gold, Kasami, Dobbertin | 24 | 71 | 48 | 6,720 |

The classifications in dimensions 100 and 140 use [Report II](../report-II/all/) for dimension 50 and [dimension 70](../dim70/) for dimension 70. The dimension 80 calculation here covers the Gold and Dobbertin restrictions from [dimension 40](../projection-bases/). The [separate Kasami calculation](../wide-lifts/) covers the seven other restrictions and completes dimension 80. All classes count rotations of exponents by powers of two.

## Verification

Run `bash run.sh audit` for the short audit. Standard Python 3 with assertions enabled and GNU coreutils suffice. This checks the file hashes, symbolic identities, all field elements for $a=1,2,3$, the defining polynomials, subgroup orders, row coverage, CRT, final collision rotations and identification of every surviving orbit. It reads the saved subgroup counts. It does not rerun those eliminations.

Run `bash run.sh` for the complete calculation in this directory. It repeats the audit, compiles the C++20 programs, reruns the eliminations on one thread and compares the transcripts byte for byte. Use GCC with x86-64 carryless multiplication for `lifts.cpp`. For the degree 40 streaming calculation `wide40.cpp` also uses AVX-512 including VBMI, VBMI2, VPOPCNTDQ, GFNI and VPCLMULQDQ. Allow about 1 GiB of RAM for the largest scalar row. The script uses `-march=native`. To rebuild the paper, run `pdflatex lifts.tex` until references stabilize.

- `40.txt` contains the streamed Dobbertin row. `gold40.txt` contains the separate Gold threshold calculation.
- `50.txt` and `70.txt` contain Kasami, Gold and Dobbertin rows in that order. Each triple gives the prime power, its local survivor count and the joined count. Final residues appear up to sign.
- `fields.py` and the audit adapt the [subgroup projection calculation](../projections/). The paper includes that calculation's Kasami image theorem for reference.
- `gold40.cpp` adapts the [Report II threshold calculation](../report-II/gold/), with a fixed list of necessary coefficient tests.
- `audit_image.py` and `test_image.py` check the symbolic and finite identities for the Dobbertin image and permutation inverse. The reference outputs are `symbolic.txt` and `small.txt`.
