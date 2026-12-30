# All APN powers in dimension 90

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

There are **2,160 exponents in 24 rotation classes**. Their restrictions to degree 45 consist of twelve Gold classes, eleven Kasami classes and one Dobbertin class. The calculation uses the full classifications in [dimension 45](../dim45/), [dimension 30](../report-II/all/) and [dimension 18](../projection-bases/).

[Residue rows](rows.txt) · [Result by row](lift90.txt) · [Replay](replay.sh)

## Reduction to 24 rows

Write $q=2^{45}$, $M=q-1$, $N=q+1$. Each exponent has coordinates $e=d\bmod M$ and $t=d\bmod N$ with coprime moduli. Rotate $e$ by applying Frobenius to the output. Multiplication of $d$ by $q$ still fixes $e$ and sends $t$ to $-t$.

For $a=15,9$, the restriction to degree $2a$ must occur in the classified list there. Its residue modulo $2^a-1$ equals $e$ reduced modulo that number, and its residue modulo $2^a+1$ equals the reduction of $t$. [rows.py](rows.py) takes all such restrictions, retaining compatible pairs by the Chinese remainder theorem. Of the 53 rotation classes for $e$, only 24 admit a pair. Each admits exactly one pair of opposite residues for $t$ modulo

$$
L=\operatorname{lcm}(2^{15}+1,2^9+1)=1867833,\qquad N=LP,\quad P=18837001.
$$

Choose the smaller residue $r$. This leaves $t=r+iL$ for $0\le i<P$. An even-degree APN power must have gcd exactly 3 with the group order. Restriction to degree two forces divisibility by 3, and every nonidentity $d$th root of unity $u$ gives a distinct derivative zero $1/(1+u)$. Since $\gcd(r,L)=3$ and $P$ is prime and coprime to $L$, exactly one lift per row fails the gcd condition.

## Collision test

Use a generator $\gamma$ of the order-$N$ subgroup in the quadratic extension and $C_j=\gamma^j+\gamma^{-j}$. For odd $1\le j\le255$, the input $x=\gamma^j/C_j$ has $x^q=x+1$. It lies outside the base field, and its derivative is $C_{jt}/C_j^e$. If this value belongs to the image of $D_e(y)=y^e+(y+1)^e$ on the base field, a distinct base pair gives the same derivative.

The field modulus is $X^{45}+X^4+X^3+X+1$. The program checks the order of $X$, then certifies $C_1=3$ by $C_N=0$ and $C_{N/p}\ne0$ for every prime $p\mid N$. The roots of $Z^2+C_1Z+1$ are reciprocal, and $C_j=0$ means their $j$th powers coincide. Their orders are odd, so this is equivalent to the $j$th powers being one. The recurrence $C_{i+j}=C_i C_j+C_{i-j}$ advances both the progressions of $t$ and the odd probes.

The image tests are the trace-one condition for Gold, the [odd-degree matrix criterion](../dim78/kasami.tex) for Kasami and the [five-conjugate trace criterion](../dobbertin-lifts/image.tex) for Dobbertin. For Gold the derivative is $1+y+y^{2^k}$ with $\gcd(k,45)=1$, which gives the stated image. For Kasami the program compares the grouped product against direct multiplication on 128 inputs per row. For Dobbertin it computes the trace on the degree-nine subfield using absolute trace in degree 45, valid since the extension degree is odd.

| Stage | Entries up to sign after normalizing the base |
| --- | ---: |
| Compatible subfield restrictions | 452,088,024 |
| Removed by the gcd test | 24 |
| Removed by conjugate-pair probes | 452,087,976 |
| Remaining standard classes | 24 |

There is a single survivor per row. The largest successful probe index was 61. [rows.py](rows.py) identifies each expected residue, expands both signs and all rotations and checks the resulting set against all standard powers. The exhaustive loop tests the expected residues as well and checks their uniqueness at the end. The classical APN theorems give the converse.

## Reproduction

Run `bash replay.sh` in this directory with Bash, GNU coreutils, Python 3.10 or later with assertions, and GCC C++20 with OpenMP and x86-64 PCLMUL. This regenerates and checks the rows, performs an independent audit and repeats the full search. The row columns are family (1 Gold, 2 Kasami, 3 Dobbertin), Frobenius index or subfield degree, $e$, $r$ and the expected $t$. Row order in the result file is numerical by $e$.

For a quick check run `python3 -B rows.py | cmp - rows.txt` and `python3 -B audit.py`. This tests the reduction using the family formulas, the row counts, small-degree matrix tests, sample image evaluations and conjugate-pair probes by ordinary powering in the quadratic extension. The quick check uses the recorded counts and omits the large scan. For the three smaller classifications see the separate replays linked above.
