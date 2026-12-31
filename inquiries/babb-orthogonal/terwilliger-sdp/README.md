# Trace correlations and formal Walsh spectra

[Paper](terwilliger.pdf) · [Source](terwilliger.tex) · [Independent verifier](verify.py) · [C++20 census](profile.cpp)

The input is the signed histogram in [Slaughter's Theorem 3](../../../walsh/walsh.tex), with its prescribed first bit
$W(a)/2^k\bmod 2=\operatorname{Tr}(a^e)$ for a unit $e$ modulo $2^n-1$, and $W(0)=0$. The test keeps track of the labels of the Walsh coefficients.

**Every such assignment is impossible for a power in degrees 17, 19, 23, 29, 31 and 37.** The only candidate surviving the minimum-orbit test is $d=41$ in degree 17, up to rotation and inversion. Its signed trace correlation is 1,664. The formal counts require 2,752. Parity on just two orbits of Gauss products already separates these values modulo 128.

## Results and limits

* Theorem 1 characterizes a power row by two additive correlations of orders two and three, subject to the zero entry and Frobenius invariance. In prime degree above three the triple test needs $(2^n-2)/(6n)$ normalized parameters. The paper also gives a multiplicative triple identity with a projective representation count.
* Theorem 3 and Corollary 4 give a necessary interval for the binary weights of both members of the minimizing pair. Its complement excludes a proportion tending to one of all unit trace labels through prime degrees.
* Theorem 5 applies separately to **each** prescribed label in every prime degree from 17 on. The fraction of Frobenius-constant assignments passing the stated weight and input-one tests is $O(\sqrt n\,2^{-n/4})$. An explicit swap of two orbits suffices to force failure if an assignment passes.
* Theorem 6 gives the six complete finite exclusions. Section 6 gives a rational linear dual for every prime degree from 17 on with $e=2^i$, plus a linear dual and a rank-one Gram dual for the degree-17 candidate. Proposition 7 gives separate three-point Hamming constraints. The degree-17 Gram certificate uses the power phases. Whether the Hamming constraints alone suffice is open here.
* A counterexample to using divisibility alone for almost bentness is $n=17$, $d=11$. The minimum is 9, yet the normalized row has 1,377 entries at each of $-4$ and $4$.

* [Theorem 8](cover.tex) gives a necessary covering by sums of low layers for the exceptional entry. [Theorem 9](sparse.tex) bounds the number of exponents with $\lambda\ge k$ by $2^{O(\sqrt n(\log n)^2)}$ in prime degrees.
* [Theorem 10](bounded.tex) gives a relation with bounded signed binary weights for every unit with discrepancy at most $n/2+\delta\sqrt n$, for an absolute constant $\delta>0$. [Theorem 11](limit.tex) proves that for **all sufficiently large prime degrees**, no APN power permutation has $\lambda$ in $[n/2-\delta\sqrt n,n/2)$. This excludes even the unlabeled formal histogram in that range. [Theorem 12](cycles.tex) gives a separate explicit bound for each fixed fractional Frobenius expression.

The large-prime proof has no numerical cutoff. The gap between the explicit tests through degree 37 and the asymptotic result remains open. The Python verifier covers the finite certificates. The asymptotic arguments are mathematical proofs in the research draft and have no machine formalization.

## Certificates

| File | Contents |
| --- | --- |
| [classes.csv](classes.csv) | Six exhaustive counts. The first four counts of exponents use rotations only. The last two singleton counts also identify the inverse. The mask count is per orientation. The final two entries are zero when no unit singleton survives. |
| [dual.csv](dual.csv) | Right sides and rational dual multipliers, with the trace equation last. The column coefficients cancel exactly and the combined right side is $-1$. |
| [trace.csv](trace.csv) | The formal signed trace $A$, its order $v$ at two and the weight interval of Theorem 3 in 48 prime degrees through 251. The last column counts **all** binary words in the interval, including nonunits. |

In the census, `pass4` is the first sieve through multiplier weight four. It defers removing nonunits. The next sieve retains units only if the least rotated inverse also passed. The column `high` counts those with minimum strictly above $k$. The two remaining tests use all multipliers of weight at most $\lfloor k/2\rfloor$ in both orientations, which include one endpoint of every pair of cost at most $k$.

## Reproduction

Run here with Python 3.10 or later and assertions enabled. The verifier needs only the standard library. It uses no search binary, upstream file or network service. The default run checks the signed profiles, all exact duals, the degree-17 transforms and the census through 31. It also checks 63 autocorrelations, 1,922 triple identities and 32 rational Hamming blocks for the Gold power in degree five. The full run adds 3,714,566,310 rotation classes at degree 37 and can take tens of minutes. Use `--jobs 1` to limit it to one worker.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
python3 -B verify.py --extended
```

To regenerate all six census rows independently with GCC or Clang and unsigned 128-bit integer support, use the following commands.

```sh
mkdir -p build
g++ -O3 -march=native -std=c++20 -Wall -Wextra profile.cpp -o build/profile
build/profile --extended > build/classes.csv
cmp classes.csv build/classes.csv
```

An optional check compares all 48 signed histograms to the upstream construction.

```sh
PYTHONPATH=../../../walsh python3 -B - <<'PY'
import impostors, verify
for n in range(17, 252):
    if all(n % p for p in range(2, verify.isqrt(n)+1)):
        assert verify.formal(n)[0] == impostors.histogram(n)
PY
```

To rebuild the paper, use the following commands. The local PDF metadata may differ on regeneration.

```sh
mkdir -p build
for pass in 1 2 3; do
    pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build terwilliger.tex
done
cp build/terwilliger.pdf terwilliger.pdf
```
