# Splitting a Kasami bit

[Paper](split.pdf) · [LaTeX](split.tex) · [Base-degree cutoffs](cutoffs.csv)

Theorems 1 and 3 concern two ways to split one term of the Kasami
support {0,2,3} into two preceding bits on an extension of index p.
For odd prime p and n = pm, each listed support fails APN whenever
2^(m+1) > 3 · 12^(4p). The simpler bound m ≥ 15p suffices.
This includes p dividing m.

- Theorem 1 treats {0,1+Am,1+Bm,3+Cm} with A ≠ B modulo p.
  It also covers composite p ≥ 4 whenever gcd(p,A−B) = 1.
- Theorem 3 treats {0,2+Am,2+Bm,2+Cm} with A,B,C pairwise distinct
  modulo p. At p = 3 a direct norm count suffices for all m > 3.

The common count is [Lemma 3 of Lifts of the Kasami support 57](../quartic-kasami-lifts/lifts.pdf).
The numerical cutoffs are sufficient bounds. The table has one
row per index from 3 through 256. Composite-index rows apply only
to Theorem 1.

## Reproduce

Run these commands here using Python 3.9 or later, GNU coreutils
and pdfLaTeX.

```sh
mkdir -p build
sha256sum -c SHA256SUMS
python3 generate.py >build/cutoffs.csv
cmp build/cutoffs.csv cutoffs.csv
python3 verify.py
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build split.tex >"build/pass$pass.log" || exit 1
done
```

The verifier requires assertions. It independently checks all 254
cutoffs, expands the collision equations, compares 430 cubic tangent
cones and verifies the two index-three factorizations. For the final
split it tests 2,354 normalized binary trinomials through prime index
151. These include 28 singular matrices with 2,604 choices of cyclic
step. At indices five and seven the verifier also compares all 45
determinants directly with the complementary minor expansion.
These finite checks accompany the uniform proofs.
