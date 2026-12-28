# Cubic-denominator APN powers

For every odd degree `n ≥ 3`, [the research draft](ratios.pdf) classifies the powers `(2^b+1)/3` modulo `2^n−1`. Its criterion is `b = 0, ±3` or `3b = ±1` modulo `n`. These are Gold, Kasami or their equivalents. The unrestricted Dobbertin conjecture remains open.

The text builds on [Report III, Theorem 3](https://github.com/FreemanSlaughter/Dobbertin/tree/main/report-III) for short indices, the trace method of [Cheng and Hu](https://arxiv.org/abs/2612.01066v1), and the affine Betti bounds of [Wan and Zhang](https://arxiv.org/abs/2501.12623v1).

## Verification

Use Python 3.10 or later in this directory. Only the standard library is required.

```sh
python3 verify.py
```

The verifier calls `indices.py` to enumerate the residual cases of the proof. It checks exact coverage of 559 parameter pairs by `witnesses.csv`, including irreducibility of the field polynomials and the three four-point identities for every row. The largest field degree is 925. The verifier does not check the geometric arguments.

The optional search reconstructs the certificates by binary linear algebra.

```sh
python3 generate.py
cmp regenerated.csv witnesses.csv
```

## Document build

Run the following commands with a standard TeX Live installation.

```sh
pdflatex -halt-on-error ratios.tex
pdflatex -halt-on-error ratios.tex
```

The main file includes `geometry.tex`, `two.tex`, `count.tex` and `finish.tex`. Keep all five files in the same directory.

## Extension to other denominators

The [companion note](large.pdf) covers all ratios (2^b + 1)/(2^a + 1) in prime degrees n > 52a + 125. It has no finite verification step. Its standalone source is large.tex.
