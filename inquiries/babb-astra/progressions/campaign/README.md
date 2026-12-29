# Direct search on the last 39 pairs

We start with the [39 pairs](input.csv) left at
[451f003](https://git.cypherstack.com/math-research/dobbertin/commit/451f0030caea4dfc3e09dfa3b095758f04dfac38).
The [direct witnesses](witnesses.csv) have the same five columns as the
earlier tables. Each is a certificate in the indicated polynomial basis.
There is no geometric assumption in their verification. We retain the original inputs for comparison.

## Short relations

Allow either sign for $t$ and take coprime positive $\ell,s$ with
$\ell t\equiv\pm s\bmod n$. We minimize the upper bound on skew degree
$\max(3s,\ell+2s)-2$ from [Babb and Gemini's quotient](https://git.cypherstack.com/math-research/dobbertin/src/commit/efef9c3f3cff0a6fa5eee7a6ed52d1598f79d992/inquiries/babb-gemini/quartic-prog-algebra/progressions.tex).
[The minimizing relations](relations.csv) suffice for planning trials.
Every minimum lies between 13 and 17. A bound on degree does not bound
the cost of constructing a useful quotient basis by a particular
sequence of reductions.

The [parallel solver](../skew/) adds configurable staircases, trial
processes, pivot replay and independent trace checks. Its completed
regression campaign produced six directly verified samples, and a
degree-89 learn/replay run at $(\ell,s)=(10,3)$ (staircase $8{,}760$,
increment $z=10$) produced a directly verified collision for $(89,27)$.

## Two skew quotients in degree 83

For $(83,30)$ take $(\ell,s)=(11,2)$, and for $(83,32)$ take
$(13,1)$. In each case we used the
[original solver](https://git.cypherstack.com/math-research/dobbertin/src/commit/efef9c3f3cff0a6fa5eee7a6ed52d1598f79d992/inquiries/babb-gemini/quartic-prog-algebra/search.cpp)
of Babb and Gemini. The six increments for the first pair were
$18,20,24,26,30,44$ and for the second $10,18,24,38,56,68$, as
decimal polynomial masks. In both lists two increments gave witnesses,
including $24$ in each. We record one witness per pair.

## An orbit search with three field products

Let $a_j=x^{2^{jt}}$, $r_j=x+a_j$ for $j=1,2,3$. Expanding gives
$$
 D_t(x)=(1+r_1)(1+r_2)(1+r_3)+(x^2+x)(r_1+r_2+r_3).
$$
Indeed the constant term in the $r_j$ is $x^4+(x+1)^4=1$.
The linear coefficient is $x^3+(x+1)^3=x^2+x+1$, and the quadratic
and cubic coefficients are both one. Each $r_j$ and $x^2+x$ is
binary linear in $x$. Precomputed byte tables for these four linear
maps leave just three general products per evaluation.

The [GPU search](../orbits/gpu.cpp) forms rotating coordinates of
$D_t(x)$ with an invertible binary matrix, using a single linear
functional and all its Frobenius translates. Order the bits from low
to high. Keep the set of positions attaining the lexicographically
largest rotation prefix. At each step intersect with a rotated copy
of the bits if this leaves a nonempty set. Any surviving position
after $n$ steps gives the same canonical word. One can stop at a
singleton. Thus equal Frobenius orbits give the same next element
after a fixed mixing permutation.

The walk stores endpoints selected by low zero bits. Equal endpoints
allow a replay to the first equal successors, after aligning the
two paths from the end. Check each conjugate of the second
predecessor against the first, excluding the two trivial translates.
The host checks the result with separate field arithmetic before
writing a row. Failure to find a collision with a finite budget
gives no APN conclusion.

## Six exclusions by geometric estimates

Two later papers by Babb and Gemini modify the lift before taking vertical cuts.

* [Square coefficients](https://git.cypherstack.com/math-research/dobbertin/src/commit/aa0163de49457cf4965643a90162b28b323824f5/inquiries/babb-gemini/quartic-progression-slices/slices.tex)
  treats $(97,22)$ with $(\ell,s)=(9,4)$. The three late slots
  of row two have lengths $2,2,4$ and admit a common square.
  Starting from the unshortened coefficient, subtracting the two
  single differences and adding their double difference in the
  [moment table](slices.csv) gives $387\,692\,311\,118\,271$.
* [Joint powers](https://git.cypherstack.com/math-research/dobbertin/src/commit/9487efc298f6a1bb3f8af7b8c287e584e572be5c/inquiries/babb-gemini/quartic-progression-powers/powers.tex)
  treats $(97,18),(97,37),(103,16),(103,19),(107,23)$.
  At each selected row the first late length divides all three
  late lengths. Retaining these powers in the characteristic-zero
  lift changes the Euler calculation. The [five bounds](powers.csv)
  are the values in that paper.

For each entry the square of the coefficient is strictly below $2^n$.
We reran both source verifiers, including 30,880 augmented minors for
the square calculation and 2,085,595 nonzero minors for $(103,19)$.
The [local check](lifts.py) verifies the arithmetic. Both results use the cited geometry.

We also extended the joint-power evaluator beyond the original
$m=\ell+|R|\le14$ cap through $m=16$ (with exact signed 128-bit
transfer sums) across the remaining open pairs. Selecting all eligible
wrap rows reduces the ratios $B/2^{n/2}$ substantially without crossing
one: $(103,12)$ at $(9,5)$ reaches $1.2364$ ($m=14$, $1{,}288{,}360$
minors), $(101,18)$ at $(6,7)$ reaches $1.3879$ ($m=12$), $(109,40)$ at
$(11,4)$ reaches $1.4241$ ($m=15$, $4{,}225{,}334$ minors), $(89,12)$
at $(7,5)$ reaches $1.4441$ ($m=12$), $(109,25)$ at $(13,2)$ reaches
$1.8098$ ($m=15$, $8{,}028{,}379$ minors), and $(113,15)$ at $(8,7)$
reaches $1.8438$ ($m=14$, six of seven wrap rows). Further geometric
exclusions therefore require a sharper lift (such as combining joint
powers with cancelled-corner clipping).

## Reproduction

The independent verification uses Python 3.10 or later. Run from
the progression directory.

~~~sh
python3 -B verify.py
python3 -B campaign/relations.py
python3 -B campaign/lifts.py
~~~

For an optional GPU search compile the [host](../orbits/gpu.cpp)
with a C++20 compiler on x86-64 with PCLMULQDQ and CUDA headers,
driver library and NVRTC. Run from the progression directory with a
CUDA device. The [kernel](../orbits/device.cu) is compiled in memory.
Set the CUDA include and library paths for the local installation.

~~~sh
mkdir -p build/gpu
g++ -O3 -march=native -std=c++20 -Wall -Wextra orbits/gpu.cpp -lcuda -lnvrtc -o build/gpu/walk
CUDA_CACHE_PATH="$PWD/build/gpu" build/gpu/walk 79 12 39 84641276
~~~

The [run parameters](jobs.csv) list the method, degree, step and
three arguments. For GPU rows the arguments are the base-two
logarithm of the step budget, the seed and an unused zero. The
first two after the step go to the executable. Device scheduling
can vary the first witness returned. For the CPU-only implementation
see [the OpenMP search](../orbits/parallel.md).

For the two degree-83 skew rows the three columns are $\ell,s,z$.
The original program takes $\ell,z,s$ in that order. From this directory
one can run the successful increments as follows.

~~~sh
mkdir -p build/skew
git -C ../../.. show efef9c3:inquiries/babb-gemini/quartic-prog-algebra/search.cpp >build/skew/original.cpp
g++ -std=c++20 -O3 -march=native -DDEG=83 -DTAIL=149 build/skew/original.cpp -o build/skew/initial83
build/skew/initial83 11 24 2
build/skew/initial83 13 24 1
~~~

To reproduce the longer geometric checks, run the following in the
progression directory. The extraction uses only its ignored build area.

~~~sh
set -eo pipefail
for name in slices powers; do
    revision=aa0163d
    if test "$name" = powers; then revision=9487efc; fi
    package=quartic-progression-$name
    mkdir -p "build/$package"
    git -C ../../.. archive "$revision:inquiries/babb-gemini/$package" | tar -x -C "build/$package"
    (cd "build/$package" && sha256sum -c SHA256SUMS && python3 -B verify.py)
done
cmp campaign/slices.csv build/quartic-progression-slices/moments.csv
cmp campaign/powers.csv build/quartic-progression-powers/cases.csv
~~~
