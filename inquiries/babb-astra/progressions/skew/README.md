# Parallel skew-quotient search

The [solver](solver.cpp) adapts Babb and Gemini's
[quotient construction](https://git.cypherstack.com/math-research/dobbertin/src/commit/efef9c3f3cff0a6fa5eee7a6ed52d1598f79d992/inquiries/babb-gemini/quartic-prog-algebra/progressions.tex).
It searches for derivative collisions for four-term progressions using
a relation $\ell t\equiv\pm s\bmod n$. The original solver is credited
in the source. A failed, interrupted or resource-limited trial gives
no mathematical conclusion.

The process runner accepts multiple relations, a staircase limit,
trial differences, a worker count, memory limits and timeouts.
It verifies every emitted witness by the independent field arithmetic
in [verify.py](../verify.py). Different trial masks are selected outside
the same orbit under squaring, inversion and translation by one.

From `progressions/` run, for example,

~~~sh
python3 -B skew/run.py 113 15 --plan
python3 -B skew/run.py 113 15 --relation 15 1 --trials 32 \
    --workers 16 --cap 10000 --mib 6000
~~~

Compilation needs C++20 and an x86 processor with PCLMUL.
AVX2 and VPCLMUL are used for packed matrix products when available.
Assertions must remain enabled. Generated executables, pivot schedules
and logs stay in the ignored `skew/build/` directory.
Each worker has its own address-space limit. Size the worker count
and memory limit to the available RAM. Large relations can require
several gigabytes per worker.

The monomial lists allow sixteen variables for $s\le2$ and twelve
for $s\le6$. The staircase limit is configurable through 150,000.
The separate weighted monomial budget may still be exhausted.
Semilinear translates provide additional relations. The multiplication
matrix uses packed dense prefixes and copies for monomial entries.
A sampled matrix recurrence gives candidate roots, tested in the
original quotient and lifted by binary elimination. Both trace
conditions are checked independently before a final derivative test.

With a single relation, `--learn` records successful reduction pairs
from the first trial and replays them on the following trials.
`--replay PATH` accepts an existing schedule. Divergence triggers a
fresh elimination. A partial schedule cannot certify a result.

## Verification and current limits

~~~sh
python3 -B skew/check.py
~~~

A test of 32 increments at $(n,t)=(83,37)$ using $(\ell,s)=(9,1)$,
16 workers and a 3,500-monomial staircase limit found six collisions.
The [samples](samples.csv) are independently verified and serve as
regression examples. This pair was already excluded by earlier bounds
and adds nothing to the coverage count.

The arithmetic tests compare field multiplication and squaring with
shift-and-add multiplication, packed monomial operations with scalar
exponents, and packed dot products with independent field products.
They also compare the skew identity with the original second difference.
These tests passed in degree 83 with both monomial encodings and in
degree 127 with the wider encoding. Separate learning and replay tests
passed at four increments in degree 83.

Trials on the remaining higher-degree pairs were interrupted at the
user's request before completion. They have yielded no verified
additional witness. The logs and the pause record are retained in
the local ignored build directory.
