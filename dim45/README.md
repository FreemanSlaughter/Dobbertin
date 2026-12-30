# All APN powers in dimension 45

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The classification gives **2,385 exponents in 53 rotation classes**, or **27 classes** allowing inversion. Every survivor belongs to the Gold, Kasami, Welch, Niho, inverse or Dobbertin families up to these equivalences. The positive direction uses their classical APN theorems. The exclusion argument checks every other power without a Walsh-divisibility assumption.

[Representatives](survivors.txt) · [Witness counts](check.log) · [Last two collisions](direct.csv) · [Full replay](replay.sh)

## A cubic trace test

Let $q=2^{15}$, $m=q-1$, $N=q^2+q+1$ and $M=mN$. Extend the power by $0^d=0$. APN means the derivative at any nonzero difference has no repeated value on distinct unordered input pairs. By scaling, testing difference one suffices.

For $y\in\mathbb F_{q^3}\setminus\mathbb F_q$ let $A=y+y^q+y^{q^2}$. The three conjugates and $A$ are distinct and sum to zero. They give a collision whenever

$$
\operatorname{Tr}_{q^3/q}(y^d)=A^d.
$$

Indeed, partitioning these four elements into two pairs gives the same nonzero input difference on each pair, and their output sums agree. This test may miss a non-APN exponent. Only positive collision witnesses are used.

## The finite domain

An odd-degree APN exponent is a unit modulo $M$. Otherwise the subgroup of $d$th roots of unity has odd order $h>1$. Its $h-1$ nonidentity elements $u$ give distinct derivative zeros $x=1/(1+u)$. APN forces $h=3$, impossible here. Rotation by two applies Frobenius to the outputs. Inversion exchanges the graph coordinates and preserves the four-point collision test.

Restriction to a binary subfield preserves APN. Direct derivative tests in degrees 15 and 9 leave 315 and 117 residues. Use $e=d\bmod m$ and $t=d\bmod511$. Compatibility is exactly $e\equiv t\pmod 7$, giving 39 choices per $e$. Put $c=t\bmod73$. The factorization

$$
M=(7\cdot31\cdot151)\cdot73\cdot631\cdot23311
$$

leaves two independent coordinates. Modulo 631, the orders of 2 and 362 are 45 and 14. Each unit is uniquely $2^j362^a$, so rotate to $j=0$. Modulo 23311, write the unit as $3^b$. Write $K=23310$, $W=14K$ and encode a row as $aK+b$. Inversion negates both indices modulo their orders and inverts the subfield residues. Retain the smaller row, including equality. There are four fixed rows and $(W+4)/2=163172$ retained rows. On fixed rows both inverse choices of the smaller-field data are tested. The resulting $163172\cdot315\cdot39=2004568020$ tuples can include equivalent powers.

## Checking the exclusions

Use the binary polynomial $X^{45}+X^4+X^3+X+1$ and $g=X$. The full order check for $g$ also certifies that the quotient is a field, as all its nonzero elements occur among the powers. Put $z=g^m$. For $s$ corresponding by CRT to $(u,362^i,3^j)$ modulo $(73,631,23311)$, take $y=z^s$. This is outside the base field since $\gcd(m,N)=1$ and $s$ is nonzero modulo 631. Write $T(u,i,j)$ for the logarithm of the trace of $y$ to base $g^N$, with a separate zero symbol. The condition becomes

$$
T(cu,i+a,j+b)=eT(u,i,j)\pmod m
$$

with both sides allowed to be the zero symbol together. The three indices wrap modulo $73,14,K$. At $u=0$ the condition is independent of $c$. For nonzero traces with invertible input logarithm, one division finds the only possible $e$. The verifier recomputes the multiplication directly and needs no division.

| Stage | Tuples |
| --- | ---: |
| Tested after subfield restrictions and symmetry | 2,004,568,020 |
| Excluded by 51,384,641 shared witnesses at $u=0$ | 2,004,000,999 |
| Excluded by individual cubic witnesses | 566,991 |
| Excluded by ordinary derivative collisions | 2 |
| Standard tuples retained | 28 |

Of the 30 [tuples without a recorded trace witness](pending.txt), two fall outside the standard set. In the polynomial basis above, the following pairs give $D_d(x)=D_d(y)$ for $D_d(x)=x^d+(x+1)^d$, with $x\ne y,y+1$. Every number is decimal with the constant term in the low bit.

| $d$ | $x$ | $y$ | Common derivative |
| ---: | ---: | ---: | ---: |
| 541081600 | 1876598 | 28926292409351 | 20785582383082 |
| 19351377803673 | 585802 | 26488076410128 | 17396889064827 |

The remaining 28 tuples yield 27 classes because of the fixed rows. The [audit](audit.py) expands the families independently and checks equality of the sets, including every canonical representative.

## Exactly two exceptions to the cubic test

Among unit exponents passing the two subfield tests, imposing the absence of trace collisions for **every** input leaves precisely the standard classes and the two extra classes represented by 33025 and 1610579967. The direct witnesses above show that even the complete cubic test is insufficient.

The trace collision condition is unchanged by rotation and inversion. For inversion replace $y$ by $y^d$ and use that a permutation power maps the complement of the subfield to itself. The two representatives are a rotation of the first exceptional power and a rotation of the inverse of the second.

[boundary.cpp](boundary.cpp) checks the converse. Multiplying $y$ by a nonzero subfield element preserves the trace equation. As $\gcd(m,N)=1$, each projective point has a unique norm-one representative $z^s$. Omit $s=0$, the subfield point. If $s$ is nonzero modulo 631, simultaneous squaring of the inputs normalizes that coordinate to $362^i$ exactly as above. If it is zero, keep all the choices of the other two coordinates. In both cases use every residue modulo 73 and 23311, including zero. This gives $15\cdot73\cdot23311-1=25525544$ tests per power, accounting for all $N-1=1073774592$ projective points outside the subfield. The [output](boundary.txt) records zero hits for both powers. The exclusion proof needs only the explicit direct collisions and is independent of this converse.

## Reproduction

Use Bash, GNU coreutils, Python 3.10 or later with assertions, and a little-endian x86-64 machine with PCLMUL, GCC C++20 and OpenMP. The full run builds in a temporary directory and uses about 300 MiB of disk. Allow several minutes.

~~~sh
bash replay.sh
~~~

For a short check of the final tuples, collisions and equivalences run `python3 -B audit.py | cmp - survivors.txt`. This omits the large exclusion step.

[trace.cpp](trace.cpp) writes the 16-bit trace table in $(u,i,j)$ order, with 65535 for zero. It writes a 32-bit index $1+iK+j$ or zero in increasing retained row and then increasing $e$ order. For each zero it writes one text line per compatible $t$ in increasing order, containing row, $e,c$ and $1+uW+iK+j$ or zero. [verify.cpp](verify.cpp) uses scalar shift-and-XOR multiplication, independent small-field derivative tests and a binary linear map for each of the $73\cdot14$ trace slices. It checks the entire table, reads every witness in order, tests its congruence and emits exactly the unexcluded tuples. [collide45.cpp](collide45.cpp) searches the last two cases by matching derivatives up to squaring. The Python audit verifies the witnesses by direct powering. The [stream hashes](streams.sha256) identify the regenerated files. Mathematical correctness depends on the checks of their contents.
