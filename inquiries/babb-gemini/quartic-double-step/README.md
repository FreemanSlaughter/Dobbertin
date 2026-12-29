# A unit first step in weight four

The [paper](double.pdf) treats the weight-four support
`0, a/e, b/e, c/e` modulo `n`. Its hypotheses are
`0 < a < b < c`, `gcd(e,a,b,c) = 1`, four distinct residues
of the numerators modulo `e`, `e > 72`,
`gcd(n,e) = 1` and `n > 14e + 6c`.

* Theorem 1 shows that APN requires `a > 1` and `a | e`.
  In particular a unit first step is impossible.
  The proof permits repeated differences and arbitrary multiples
  of the first step, including `b = 2a`.
* Corollary 4 combines this with Corollary 6 of
  [Four distinct residues in weight four](../quartic-four-residue/)
  to exclude every support under these hypotheses.

The argument uses the [local character theorem](../quartic-nonsidon/)
and a path determinant on the incidence of derivative collisions.
One fixed ordering of the cyclic group handles both the active
equations and the determinant. The proof keeps every wrapped slot
whose derivative vanishes. One of those slots supplies a free
coefficient at a return to the initial site.

## Verification

Run the following in this directory with Python 3.10 or later,
the standard library, and assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
~~~

Lemma 2 uses a finite direction test. The verifier computes the
allowed sets independently with ordinary sets and with bit vectors
for all 302,475 required triples. The two calculations agree on all
17,919,169 directions, and every set contains consecutive integers.

Further checks compare 900 Betti coefficient lists. In 987 examples
over the field of order `2^17` the verifier evaluates the original
four products, tests the scaled Jacobian, and compares the
determinant by elimination with the path recurrence. The samples
include 392 cases of a return by the last step in the two-move
argument and 14 cases with overlapping index ranges in the
three-move argument. These samples test the formulas in the
general proof.

## Document build

Use TeX Live with pdfLaTeX. Byte-for-byte comparison assumes
matching fonts and TeX versions.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build double.tex
done
cmp build/double.pdf double.pdf
~~~
