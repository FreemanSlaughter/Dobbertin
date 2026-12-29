# Derivative moments at half Frobenius

The [paper](moments.pdf) treats `d = 1 + m·2^((n+1)/2)` for odd `m ≥ 5` and odd `n ≥ 3`. It uses the ramification and transitivity theorems in [Half-Frobenius powers](../half-frobenius/) and the [cyclic trace bound](../quartic-cycle-bound/). The [source](moments.tex) includes [the branch sign](sign.tex), [the action on representatives](orientations.tex) and [counting](counts.tex).

On `N = m²` translation pairs, the geometric group is alternating if `m+1` is a power of two and symmetric otherwise. In both cases the kernel acts by all even sets of flips. The shift on the last two ordering spaces determines the sharp eventual largest fiber, measured in pairs.

| Coefficient | Sharp bound for the number of pairs | Limiting rank divided by q |
| --- | ---: | --- |
| `m ≡ 1 mod 4` | `N−1` | Below `(1−exp(−1))/2` |
| `m ≡ 3 mod 4` and `m+1` is not a power of two | `N` | Above `(1−exp(−1))/2` |
| `m+1` is a power of two | `N−2` | Above `(1−exp(−1))/2` |

All binomial moments have explicit square-root error bounds. If `m` tends to infinity with `log m = o(n)` the distribution of the number of pairs converges to Poisson of mean `1/2`.

## Thresholds

The [table](thresholds.csv) lists the first odd dimensions passing each sufficient strict inequality for every odd `m` from 5 through 31. The letters A and S refer to the projected group. The columns `B2,B3` come from the complete intersections of ordered choices and `C2,C3` from unrestricted tuples.

| Column | Conclusion at this and every larger odd degree | At `m = 5` |
| --- | --- | ---: |
| `n_exclude` | The power fails to be APN | 25 |
| `n_rank` | `W < 0.39q` | 41 |
| `n_two` | More than `q/24` derivative values have exactly two pairs | 43 |
| `n_cap` | Some derivative value attains the bound in `cap` | 323 |

These cutoffs are sufficient. For the exact APN classification through `m = 31` see the [earlier certificates](../half-frobenius/).

## Independent checks

The standard-library verifier uses multiplication matrices in finite polynomial algebras for 595 traces and compares the results with the branch partial fractions. It tests all 126 odd coefficients from 5 through 255 for the permutation and flip signs and expands 252 cyclic coefficients. It computes 5,432 Betti series, verifies the 14 threshold rows by rational arithmetic, and tests every moment and both short bounds on the 98 complete derivative distributions for odd `m = 5,…,31` and odd `n = 3,…,15`. The finite calculations check the formulas. The paper proves the general assertions.

Run Python 3.10 or later with assertions enabled.

~~~sh
sha256sum -c SHA256SUMS
python3 verify.py
mkdir -p build
python3 generate.py > build/thresholds.csv
cmp thresholds.csv build/thresholds.csv
~~~

To reproduce the PDF with the same TeX distribution and fonts, use three passes.

~~~sh
mkdir -p build
export SOURCE_DATE_EPOCH=1704067200 FORCE_SOURCE_DATE=1
for pass in 1 2 3
do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build moments.tex
done
cmp moments.pdf build/moments.pdf
~~~
