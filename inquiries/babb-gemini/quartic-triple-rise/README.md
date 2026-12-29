# Three coincident positions over a subfield

[Paper](triple.pdf) · [Source](triple.tex) · [Certificates](sites.csv.gz) · [Verifier](verify.py)

For `n = NM` consider the positions `0, aM, bM, 1 + cM` with
`0,a,b` distinct modulo `N`. The subfield exponent is 5.
Theorem 1 excludes APN when `M > 8N` in the following ranges,
with the precise label conventions and 17 omissions listed in the paper.

* Prime indices from 5 through 151, with 16 omissions at indices 5, 7, 11 and 13.
* Prime squares through 151² and the cubes 27 and 125, with the second and third shifts divisible by `N/p` after affine relabeling. One orbit at 9 is omitted.
* The two distinct odd primes `p < q` with `p ≤ 151` and `q ≤ max(151,5p)`, for the orbit of `(a,b,c) = (p,q,0)`.

The argument constructs two smooth points of the collision system in a common irreducible family. Cyclic shift and squaring preserve the resulting component. The point count uses [the conjugate-coordinate lemma](../quartic-kasami-lifts/count.tex). The index and subfield degree may have common factors.

## Verification

Run in this directory with Python 3.10 or later and assertions enabled. Only the standard library is needed.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier regenerates the index and orbit list independently. It checks 159,240 certificates, each with two Jacobian tests. The largest index is 113,401. In 437 cases it does direct field elimination. In all others it verifies a binary polynomial inverse and reduces the matrix to the rows changed by the sparse data. All field arithmetic is exact.

To regenerate the compressed CSV, run

```sh
python3 generate.py
cmp build/sites.csv.gz sites.csv.gz
```

The search uses seeded choices. The witness checks do not depend on the search order. If compression differs between zlib versions, use `cmp <(gzip -dc build/sites.csv.gz) <(gzip -dc sites.csv.gz)` in Bash.

To reproduce the PDF on the same TeX distribution, run

```sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build triple.tex
done
cmp build/triple.pdf triple.pdf
```
