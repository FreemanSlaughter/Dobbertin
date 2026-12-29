# Optional parallel search for derivative witnesses

[parallel.cpp](parallel.cpp) implements the segment strategy developed
by Babb/Gemini in `inquiries/babb-gemini/quartic-progressions-extra/search.cpp`.
It adapts that program's polynomial arithmetic, endpoint test and
segment replay, and the rotating-coordinate calculation in the
[sibling search](search.cpp). This version uses a different walk,
a fixed endpoint cache and deterministic OpenMP batches.

A row `n,t,tail,x,y` certifies that the derivative
$$
 D(x)=\prod_{j=0}^{3}x^{2^{jt}}+
       \prod_{j=0}^{3}(x+1)^{2^{jt}}
$$
has $D(x)=D(y)$ with $x+y\notin\{0,1\}$. As in
[the original search](README.md), `tail` is decimal and $x,y$
are hexadecimal bit masks in the basis modulo $Z^n+\mathrm{tail}(Z)$.
The binary digits of the integer tail give the polynomial coefficients.

## How the walk works

Choose a linear functional giving an invertible change to coordinates
$U_i=L(D(x)^{2^i})$. With cyclic subscripts form $V_i=U_iU_{i-3}$.
The program multiplies $U(Z)$ by the reversal of the $n$ bits of
$V(Z)$ modulo $Z^n+1$. A rotation of both words multiplies the
two factors by opposite powers of $Z$, so the result is invariant
under Frobenius on the derivative value. Integer mixing with the
specified seed produces the next field element. The lag of three,
the choice of linear functional and the integer mixing distinguish
this walk from Gemini's. Different orbits can also share a next
element.

A segment ends when the next element has $b$ low zero bits.
If $16\cdot2^b$ steps elapse without such an endpoint, the segment
is discarded. On seeing an endpoint twice, reconstruct each segment
from its starting identifier and align the two paths by their
distance to the end. If the aligned states already coincide, skip
the pair. Otherwise the first equal successors give a candidate
pair of predecessors. Check all conjugates of the second predecessor
against the first one. For every output row the program also
checks the derivative again by binary shift-and-add multiplication
and repeated squaring. All listed dimensions are prime. The startup
check $Z^{2^n}=Z$ in the quotient and the absence of both linear
factors certify each modulus.

| $n$ | Tail | $b$ |
|---:|---:|---:|
|31|9|7|
|43|89|7|
|61|39|13|
|67|39|16|
|71|43|16|
|73|29|16|
|79|29|18|
|83|149|18|
|89|105|18|

There are 32 independent streams with eight lanes each. Every lane
uses its own residue class of starting identifiers modulo 256.
A batch advances all lanes equally, with at most $2^{22}$ steps
in total, or $2^{12}$ for $n<50$. Each stream writes only its
own endpoint queue. After the parallel region the main thread
merges these queues in stream order. Thus the seed and step budget
determine the order of comparisons even if thread scheduling varies.

The shared cache uses 32 MiB for $n\ge61$ and 512 KiB otherwise.
The endpoint queues are additional and hold at most one batch.
The cache resets at three-quarters occupancy. A duplicate
endpoint replaces the earlier record after replay. Cache resets,
uncompleted or discarded segments, and trivial or accidental
matches can all lose witnesses. An unsuccessful search has no
implication for APN.

## Reproduce the small checks

Run in this directory on x86-64 with GCC supporting C++20, OpenMP,
SSSE3 and PCLMULQDQ. Leave assertions enabled. The optional seed
is an unsigned decimal integer and defaults to zero. The preceding
three arguments are $n$, $t$ up to sign, and the base-two logarithm
of the total number of forward steps, from 8 to 40. Replay and
startup checks are separate. The OpenMP team can now use all 32 streams. The derivative
uses the [three-product identity](../campaign/README.md). Status 0 means a verified row, 1 means the budget
ended, and 2 indicates invalid parameters.

~~~sh
set -e
mkdir -p build
g++ -O3 -std=c++20 -march=native -fopenmp -Wall -Wextra parallel.cpp -o build/parallel
for n in 31 43
do
    for threads in 1 3
    do
        OMP_NUM_THREADS=$threads OMP_WAIT_POLICY=PASSIVE nice -n 16 \
            build/parallel "$n" 9 23 5 > "build/small-$threads-$n.csv"
    done
    cmp "build/small-1-$n.csv" "build/small-3-$n.csv"
done
cat build/small-1-31.csv build/small-1-43.csv
~~~

Expected standard output from the final command follows. Run times
and search statistics go to standard error.

~~~text
31,9,9,5c14073,39860fa6
43,9,89,5791a65175,7cfd1f54e74
~~~

Check both rows independently with the polynomial arithmetic from
[the progression verifier](../verify.py).

~~~sh
PYTHONPATH=.. python3 -B - <<'PY'
from pathlib import Path
from verify import field
for n0 in (31, 43):
    path = Path(f"build/small-1-{n0}.csv")
    a, b, c, u, v = path.read_text().strip().split(",")
    n, t, tail = int(a), int(b), int(c)
    assert n == n0 and t == 9
    power = field(n, tail)
    x, y = int(u, 16), int(v, 16)
    d = sum(1 << (j*t % n) for j in range(4))
    assert 0 <= x < 1 << n and 0 <= y < 1 << n and (x ^ y) > 1
    assert power(x, d) ^ power(x ^ 1, d) == power(y, d) ^ power(y ^ 1, d)
    print(n, t, hex(power(x, d) ^ power(x ^ 1, d)))
PY
~~~

This gives `0x71871ee` and `0x20df4b04d1f`, respectively.

## Bounded experiment in dimension 79

The following Linux command uses three threads at idle scheduling
priority. It completed $2^{26}=67{,}108{,}864$ forward steps for
$(79,9)$ with seed 5. It stored 257 endpoints, found no repeated
endpoint and returned 1. This experiment supplies no new exclusion.

~~~sh
OMP_NUM_THREADS=3 OMP_WAIT_POLICY=PASSIVE nice -n 16 chrt --idle 0 \
    build/parallel 79 9 26 5 >build/pilot.csv || test "$?" -eq 1
~~~
