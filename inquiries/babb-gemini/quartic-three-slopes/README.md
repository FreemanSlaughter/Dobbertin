# Three slopes and a fixed rational gap

The [draft](three.pdf) treats a weight-four support whose four
positions are `(c_i + b_i t)/D` modulo a prime degree `n`, where exactly
three of the integer slopes `b_i` are different. The two positions
with equal slope can have any fixed nonzero rational difference.

Let `H = max(4, D, max(b_i) − min(b_i), max(c_i) − min(c_i))`
and `M = 2^24 H^7`. For every prime `n > M`, if the four positions
are distinct and give an APN power, the original parameter satisfies
`p + q t = 0 mod n` for integers `|p| ≤ M` and `1 ≤ q ≤ M`.
This reduces the possibilities to a fixed finite list of rational
parameters. The APN classification on that list remains open here.

The proof builds on the [four-slope construction](../quartic-lines/lines.tex)
and the [twisted count](../quartic-prime/prime.tex). At the repeated
slope the two occurrences may be different sites or the same site with a
Frobenius power. A specialization ordered by the integer site indices
handles both. The [two-slope draft](../quartic-two-slopes/two.tex)
combines the cases for prime dimensions.

## Verification

Run from this directory using Python 3.10 or later with assertions
enabled. Only the standard library is required.

```sh
sha256sum -c SHA256SUMS
python3 verify.py
```

The verifier compares the two Betti formulas on 288 degree lists
and checks 1,860 lifting boxes with rational arithmetic. It also
reconstructs 72 examples on the intersections in the proof, with
integral and nonintegral gaps, tied and untied slopes, and both
directions of the connection. The examples check 177,120 character
vectors by rational Gaussian elimination. Over the field of order
`2^17` defined by `X^17 + X^3 + 1`, the script checks every incidence
equation and computes the ranks of the full transformed Jacobian and
the matrix restricted to tight occurrences. The test points use a
deterministic seed sequence. These are finite checks of the geometric
argument. The proof for arbitrary parameters is in the paper.

For an individual coefficient set, the Python function `bound` returns
the theorem bound, the bound from the particular approximation box,
the normalized positive slopes, the repeated slope, the gap and
the prime label count. For example, the following call uses positions
`0, t, t + 1/2, 2t`.

```sh
python3 -B -c 'from verify import bound; print(bound(2, [0,2,2,4], [0,0,1,0]))'
```

## Document build

Use a standard TeX Live installation.

```sh
mkdir -p build
for pass in 1 2 3
do
    pdflatex -interaction=nonstopmode -halt-on-error -output-directory=build three.tex
done
```
