# Every position of one moving bit

[Paper](positions.pdf) · [Classification](positions.tex) · [Reverse-shift proof](reverse.tex)

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

For m odd and at least 3, n coprime to 210, and n > 100 log₂(2m+4), Theorem 1 classifies m + 2^b for **all** 0 ≤ b < n. This includes every sufficiently large prime for a fixed m and allows m to grow. Overlapping bits and carries are allowed.

* If 9b ≤ n, take the odd part of m + 2^b. It must be Gold or Kasami with index coprime to n.
* If 9(n−b) ≤ n, take 1 + m·2^(n−b) instead. The same test applies.
* In the remaining interval the only APN possibility is m = 3 and b = (n−1)/2, the Welch exponent.

Each listed case is sufficient. Theorem 2 gives a stable component for 1 + mT^u with ℓ ≥ 2 and positive u coprime to ℓ, apart from the Welch exception (m,ℓ,u) = (3,2,1).

## Verification

Run `sha256sum -c SHA256SUMS` before rebuilding and `pdflatex -halt-on-error positions.tex` twice to rebuild. There is no finite search. An exact check of the only rounded logarithm in the proof is `20**200 < 9**200 * 2**231` in Python.

The classification uses [the signed fraction theorem](../report-III/source/geometry.tex) at the ends of the interval, [the positive-shift theorem](../moving/) and the reverse-shift theorem elsewhere. Both geometric results use [the fixed point estimate](../templates/). The proof of Theorem 2 includes the separation of the local Artin–Schreier extensions when many ramified points have the same image.
