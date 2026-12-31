# Splitting the middle Welch bit

[Paper](welch.pdf) · [LaTeX](welch.tex) · [Endpoint certificates](bridges.csv.gz)

Theorem 1 excludes APN for the support

    {0, am, bm, (m−1)/2 + cm}

in degree n = pm, where p is an odd prime at most 151, m is odd,
0, a, b are distinct modulo p and c is arbitrary modulo p.
The sufficient bound is m ≥ 33p, including p dividing m.
At p = 3 a norm count covers every odd m ≥ 5. For larger p the
theorem gives an exclusion above the bound only.

The two input arrays have two layers each. The proof connects
components of the derivative collision incidence through loci where
one or two coordinate differences are nonzero. Lemma 4 proves local
irreducibility at an extra critical site, including when the ordinary
Jacobian test fails. Proposition 2 uses the trace and Betti estimates
in [Paired positions over a subfield](../quartic-lift-pairs/liftpairs.pdf).

## Certificate

The compressed CSV has 41,290 records covering 39,066 classes under
scaling of the three-element offset set. Its last two columns encode
finite-field coordinates. The paper specifies the decoding formula,
the five record types and all tests. The independent checker verifies
79,132 endpoints and 4,878 exact coefficients for the Betti bound.
The longest checked path has 73 edges.

## Reproduce

Run these commands from this directory with Python 3.9 or later,
GNU coreutils, gzip and pdfLaTeX. The search and verifier both use
the Python standard library. Verification reads the supplied witnesses
directly. Run without optimization so assertions are active.

```sh
mkdir -p build
sha256sum -c SHA256SUMS
python3 verify.py
JOBS=2 python3 generate.py >build/bridges.csv.gz
gzip -cd bridges.csv.gz >build/expected.csv
gzip -cd build/bridges.csv.gz >build/actual.csv
cmp build/expected.csv build/actual.csv
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build welch.tex >"build/pass$pass.log" || exit 1
done
```
