# APN powers of a quintic norm divided by a square

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Proof](norm5.pdf) · [LaTeX](norm5.tex) · [Certificate checker](finite.py)

For every power of two $s=2^a$ and $M=(s^5-1)/(s-1)$, the exponent $AM-2$ is APN in dimension $5a$ exactly when

- $A=1$ modulo $s-1$, or
- $a$ is odd and either $A=0$ or $3A=2$ modulo $s-1$.

The positive cases are Dobbertin, inverse and inverse Dobbertin up to Frobenius. This covers an infinite family in dimensions divisible by five. It leaves arbitrary exponents in those dimensions open. Squaring the output gives the same classification for $BM-1$ by taking $A=2B$.

The proof for $a\ge16$ uses a linear system of binary quintics. An irreducible member gives a four-point collision, so APN forces a common root and two functional equations. The small-image estimate used in the proof and the finite check is [Report II's norm theorem](../report-II/source/norm.tex).

For $1\le a\le15$ the checker accounts for all 65,519 residue choices. Of these, 29 are standard and 64,180 have a subfield collision. The norm bound excludes 83 more and the remaining 1,227 have explicit four-point collisions. Run the following here with standard Python 3, assertions enabled.

```sh
sha256sum -c SHA256SUMS
python3 -B audit_net.py
python3 -B finite.py > reproduced.txt
cmp counts.txt reproduced.txt
```

The first script checks the determinant and cubic identities and the two denominator clearings by formal binary polynomial arithmetic. The second verifies [witnesses.txt](witnesses.txt) by direct extension-field arithmetic, with no random choices. To repeat the separate seeded search, run `python3 finite.py make 2>generated.txt` and compare with the witness file. The search uses Python's random sampling, which may vary by Python release. To compile the paper, run `pdflatex norm5.tex` twice.
