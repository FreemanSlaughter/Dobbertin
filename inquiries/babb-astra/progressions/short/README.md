# Fixed differences for four-term progressions

The [witnesses](witnesses.csv) exclude cases from the 229-pair table in
Babb and Gemini's *Four-term progressions in binary APN powers*.
For each row, let $K=\mathbb F_{2^n}$, $\sigma(x)=x^{2^t}$ and
$$
 f(x)=\prod_{i=0}^3\sigma^i(x),\qquad D(x)=f(x+1)+f(x).
$$
The two reported inputs $x,y$ satisfy $D(x)=D(y)$ and $x+y\notin\{0,1\}$.

| $n$ | $t$ | $b=x+y$ in decimal | Common derivative in hexadecimal |
|---:|---:|---:|---|
| 67 | 6 | 2 | `17b1bc4d801170f51` |
| 71 | 6 | 26 | `2ffea2775e2847f843` |
| 71 | 7 | 1000003 | `48131d47b42d03c0` |
| 71 | 8 | 104729 | `45f9b409654f86430` |
| 73 | 7 | 104729 | `118e9c6533bed99603a` |
| 73 | 8 | 2 | `1ac73e2c5d701d439bb` |
| 79 | 7 | 14 | `c151ffb40c8c927922b` |
| 79 | 8 | 10007 | `4ce5a65bc2a30b96c990` |
| 83 | 7 | 14 | `67d53509da539cf55ea0e` |
| 83 | 8 | 122 | `6d2a9685552000967d410` |
| 89 | 8 | 2 | `11cc00a4f672e2ab206b3be` |

The rows with $t\le8$ and the [orbit search](../orbits/) witness for $(67,7)$
exhaust the table for smaller shifts through eight. Thus, using the
earlier classification outside that table, for $n\ge4$ and
$\min(t\bmod n,(-t)\bmod n)\le8$ the progression is APN exactly when
$n\in\{5,7\}$ and $\gcd(n,t)=1$.

The field modulus is $Z^n+\mathrm{tail}(Z)$ with low polynomial
coefficients encoded as the bits of a decimal integer. The inputs are
hexadecimal with the same bit convention. Run the independent check with
Python 3.10 or later.

~~~sh
python3 -B verify.py
~~~

## Quotient by four translations

Fix $b\in K\setminus\mathbb F_2$ and seek a zero of $Q_b(x)=D(x)+D(x+b)$.
Set $d=b^2+b$ and
$$
 S_b(x)=(x^2+x)(x^2+x+d)=x^4+(1+d)x^2+dx.
$$
Both polynomials are invariant under $x\mapsto x+c$ for
$c\in\{0,1,b,b+1\}$. Thus $Q_b=P_b\circ S_b$ for a polynomial $P_b$.
Indeed dividing repeatedly by the monic $S_b$ gives unique coefficients
of degree below four in the expansion in powers of $S_b$. Each is
invariant and therefore constant, since subtracting its value at zero
gives four roots.

Write $q=2^t$ and $X_i=x^{q^i}$. In $Q_b$ a term
$\prod_{i\in I}X_i$ has coefficient
$\sum_{c\in\{0,1,b,b+1\}}\prod_{j\notin I}c^{q^j}$.
This is zero for $|I|\ge3$. The term $X_2X_3$ has coefficient $b+b^q$
which is nonzero for $\gcd(n,t)=1$. Thus the degree of $P_b$ is exactly
$(q^3+q^2)/4$. The degrees for $t=6,7,8$ are 66,560, 528,384 and 4,210,688.

To form $P_b$, reduce $x^{2^j}$ to $A_j(S)+\beta_j x^2+\gamma_j x$
using $S_b(x)=S$. Start at $(A_0,\beta_0,\gamma_0)=(0,0,1)$ and iterate
$$
 (A,\beta,\gamma)\longmapsto
 (A^2+\beta^2 S,\ \gamma^2+(1+d)\beta^2,\ d\beta^2).
$$
Keep only the constant coefficient in $x$ after reducing each product.
For $X_iX_j$ this is $A_{it}A_{jt}+\beta_{it}\beta_{jt}S$.
Hence $P_b$ has $O(t^2)$ terms, useful when squaring modulo $P_b$.
The generator finds its roots in $K$ by taking a gcd with $S^{2^n}+S$
and splitting by linear trace functionals.

For odd $n$ define $H(u)=\sum_{j=0}^{(n-1)/2}u^{4^j}$, so that
$H(u)^2+H(u)=u+\operatorname{Tr}(u)$. For each root $w$ take
$$
 z=dH(w/d^2),\qquad x=H(z).
$$
Keep the candidate only when $S_b(x)=w$. This tests every possible lift.
Indeed $z^2+dz=w$ has solutions precisely for $\operatorname{Tr}(w/d^2)=0$,
and the two solutions $z,z+d$ have the same trace since $d=b^2+b$.
When either lifts through $x^2+x=z$, the displayed $x$ works.

Equivalently, the two lift tests can be written symmetrically as
$$
 \operatorname{Tr}(w/b^2)=\operatorname{Tr}(w/(b+1)^2)=0.
$$
Their sum is $\operatorname{Tr}(w/d^2)$. If that sum vanishes, write
$y=z/d$, so $y^2+y=w/d^2$. Then
$\operatorname{Tr}(b^2w/d^2)=\operatorname{Tr}((b^2+b)y)
=\operatorname{Tr}(z)$ by invariance under squaring.

For a parity calculation, each root $w$ passing both trace tests
contributes exactly one to
$$
 \frac{1}{b+b^q}\sum_{x\in K}x^{1+q}\big(1+Q_b(x)^{2^n-1}\big).
$$
Indeed a successful fiber consists of the four translates of $x$ and
the sum of $x^{1+q}$ over those translates equals $b+b^q$.
Zero parity leaves the existence of a collision undecided.

## The quadratic part

The polarization $Q_b(x+z)+Q_b(x)+Q_b(z)+Q_b(0)$ equals the determinant
with rows $(1,\sigma^i b,\sigma^i x,\sigma^i z)$ for $0\le i<4$.
Expanding the fourth difference of $f$ leaves precisely the bijections
between the four increments and the four factors, with all signs equal.
Put $v=b+\sigma b$, $u_x=(x+\sigma x)/v$, and $T(x)=u_x+\sigma u_x$.
Subtract consecutive rows from bottom to top and divide the last three
rows by $v,\sigma v,\sigma^2 v$, respectively. The polarization becomes
$$
 v\,\sigma(v)\,\sigma^2(v)
 \big(T(x)\sigma T(z)+T(z)\sigma T(x)\big).
$$
Consequently $Q_b$ equals $v\,\sigma(v)\,\sigma^2(v)T(x)\sigma T(x)$
plus an $\mathbb F_2$-affine function. For $\gcd(n,t)=1$,
$T$ has kernel $\{0,1,b,b+1\}$, since $u_x$ is fixed by $\sigma$
precisely when it belongs to $\mathbb F_2$. This description explains
the Gold quadratic part. The search retains the full polynomial.

For an explicit correction, let $v_i=\sigma^i v$ and let $a_i$ be the
coefficient of the singleton $X_i$ from the subset formula above.
Then
$$
\begin{aligned}
 Q_b(x)={}&v_0v_1v_2\,T(x)\sigma T(x)
    +v_2(1+v_0/v_1) X_1^2+v_0(1+v_2/v_1) X_2^2\\
   &+\sum_{i=0}^3 a_i X_i+Q_b(0).
\end{aligned}
$$
Indeed with $u_i=X_i+X_{i+1}$ the first term expands to
$v_2u_0u_1+v_1u_0u_2+v_0u_1u_2+(v_0v_2/v_1)u_1^2$.
Its square terms cancel those displayed on the right and the mixed
terms have the required complementary coefficients.

## Step-eight trials

For $t=8$ and $b=2,14,26,104729,1000003$ in that order, the degrees
of $\gcd(P_b(S),S^{2^n}+S)$ were $(2,1,0,1,0)$ at $n=79$ and
$(3,2,0,0,1)$ at $n=83$. These count distinct field roots. None
passed both lift tests. The decimal masks use the same field moduli
as the step-seven rows.

Four more masks $10007,123457,65537,196613$ gave degrees $(3,0,2,1)$
at 79 and $(0,0,3,1)$ at 83. Two choices at 79 succeeded. In addition
to the table entry, the last mask gives the independent inputs
`25c31b4aea338888f95b` and `25c31b4aea33888bf95e` in hexadecimal.

At 83 the eleven further masks
$34,58,82,122,146,194,346,842,1601,4999,99991$ gave degrees
$(0,1,1,4,4,1,0,0,2,2,0)$. Masks 122 and 146 each produced a
collision. The second has hexadecimal inputs `4660348954239b13ed5c0`
and `4660348954239b13ed552`. The verifier checks both successful
masks in both dimensions. A failed lift has no implication for APN.

The extended generator supports $t\le9$ and adds degree 103 with
tail 189. For $t=9$ the quotient degree is 33,619,968. We use
four 64-bit limbs per coefficient at $n=103$, since the unreduced
product has degree up to 204. The first fold at bit 128 includes
both upper limbs. In sparse reduction an entire block of high
coefficients can be processed at once if its length is at most
the gap between the two highest terms of the modulus. The terms
produced by that block all lie strictly below it.

## Optional regeneration

The [generator](search.cpp) takes one decimal triple $n,t,b$ per line
from [jobs](jobs). The file records successful choices only. A failed
choice of $b$ gives no conclusion about APN. Reproduce an unsuccessful
trial by supplying just its triple to the generator. It prints the gcd
degree on standard error and returns status one. The generator uses C++20,
64-bit Linux and PCLMULQDQ. Build from this directory on a supporting CPU.

~~~sh
mkdir -p build
g++ -std=c++20 -O3 -march=native search.cpp -o build/search
build/search < jobs > build/rows
tail -n +2 witnesses.csv | cmp - build/rows
~~~

The default build uses Euclidean polynomial division and is slow at
$t=7,8$. For the full table we used a half-gcd based on the
[moving-bit search](../../moving-bit/search.cpp) with GF2X for binary
polynomial products and a 192-bit spacing between
coefficients. For the original six dimensions through 89 a
product of field representatives has degree at most 176 and the
coefficients remain disjoint. If GF2X is installed, the build command is

~~~sh
g++ -std=c++20 -O3 -march=native -DWITH_GF2X search.cpp -lgf2x -o build/search
~~~

Compare products and block reductions against polynomial shift-and-add
arithmetic on five fields, including the new degree 103, with

~~~sh
g++ -std=c++20 -O3 -march=native -DTEST_ARITHMETIC -DWITH_GF2X search.cpp -lgf2x -o build/test
build/test
~~~
