# Paired positions over a subfield

The [paper](liftpairs.pdf) gives a sufficient test for a four-position
support `S = {0,A m,t,w}` to fail APN in degree `n = p m`.
Here `p ≥ 3` is odd, `gcd(A,p) = 1`, and the four positions
are distinct modulo `n`.

Let `d | m`, `M = m/d` and `gcd(ℓ,M) = 1`. Use positive offsets
`ℓt ≡ u` and `ℓw ≡ v` modulo `M`, and write `s = max(u,v)`.
Theorem 1 applies when `u,v > ℓ` or when `u = v` and `t ≡ w`
modulo `m`. In these cases the support fails APN for
`m > p d²(19ℓ + 5s)`. For `p = 3` one can instead use
`m > d²(41ℓ + 14s)`.

Corollary 2 gives a signed test for two pairs. Corollary 6
treats three splittings of a three-bit power on the subfield.
At index three the sufficient bounds on `m` are 97, 138 and
152, respectively, with strict inequality.

The geometric argument constructs a local solution with nonzero
increments in all conjugate classes. Summing the equations on
each class cancels the central linear increments. The solution persists
under the two shifts used in the point count. The count allows
`ℓ` to share prime factors with `n`.

## Verification

Run the following in this directory with Python 3.10 or later,
the standard library, and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

The verifier checks the split table and both Betti estimates,
including 165 raw and shifted coefficient comparisons. It tests
80,036 array positions with 33,058 cases where `gcd(ℓ,n) > 1`,
expands 1,800 initial forms and checks 388 tangent systems in
the additional Welch case. These checks test the identities
in the general proofs.

## Document build

Use TeX Live with pdfLaTeX. Byte-for-byte comparison assumes
matching fonts and TeX versions.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build liftpairs.tex
done
cmp build/liftpairs.pdf liftpairs.pdf
~~~
