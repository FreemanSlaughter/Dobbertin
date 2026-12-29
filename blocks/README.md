# Two moving blocks

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](blocks.pdf) · [LaTeX](blocks.tex) · [Integer check](verify.py)

For odd coefficients `a,b >= 3`, `ell >= 3` and positive `k` coprime to `ell`, the collision space for `P = a + b T^k`, `Q = 1` is nonempty and geometrically integral. The argument allows common factors and equal coefficients. Theorem 1 also gives an explicit bound on exceptional dimensions and sufficient conditions when `ell = 2`.

The proof uses a generic curve of positive genus, bounds on its boundary ramification and a monodromy argument related to [the single moving bit case](../moving/). The last estimate uses [the fixed-formula paper](../templates/). A two-point critical fiber claim fails for `5 + 3 sqrt(2)`. This particular formula has a stable component by [the small-field certificates](../secants/).

## Verification

Run `python3 verify.py` without third-party packages. It checks all 16,129 ordered odd coefficient pairs from 3 through 255 in the finite part of the different inequality. The minimum integer margin is 14 at (3, 3). This checks the finite inequality only. The geometric and monodromy arguments require independent mathematical review.

Run `pdflatex blocks.tex` twice to rebuild the paper.
