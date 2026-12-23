# Single runs in odd composite dimensions through 1023

The certificate proves that the APN lengths for powers $x^{2^t-1}$ over
$\mathbb F_{2^n}$, for odd composite $n\le 1023$ and $1\le t\le n$,
are exactly $2,(n+1)/2,n-1$.

## Check the result

Run the following command from this directory with Python 3.9 or later.
It uses only the standard library and the included CSV file.

```sh
python3 verify.py
```

Expected output

```text
Verified 340 odd composite dimensions through 1023.
Reflected cases: 46015 gcd, 43384 subfield, 729 direct.
Also checked 4928 prime subfield certificates.
```

The verifier checks every row independently, then proves coverage by
induction on the dimension. It rejects duplicate, extraneous or missing
rows. Its checks are also active when Python runs with optimization enabled.

## Why a witness works

For $x\ne 0,1$ the derivative at difference one is

$$
D_t(x)=(x^{2^t}+x)/(x^2+x).
$$

Each row supplies $x,y$ such that $1,x,y$ are independent over the binary
field and $D_t(x)=D_t(y)$. This gives four distinct inputs with the same
derivative, ruling out APN. The verifier cross-multiplies the two fractions.

The headerless CSV columns are `n,tail,t,x,y`. Only `y` is hexadecimal.
Binary digits represent polynomial coefficients, least significant first.
The field modulus is $X^n$ plus the polynomial encoded by `tail`. It divides
$X^{2^n}-X$ and is coprime to $X^{2^m}-X$ for each proper positive divisor
$m$ of $n$. These two tests force irreducibility because $X^{2^n}-X$ is
square-free and has precisely the monic irreducible factors whose degrees
divide $n$.

## Why the index set suffices

The three positive cases are the Gold cube, inverse Gold with parameter
$(n+1)/2$, and a rotation of inversion. The length-one map is linear and
the full run is constant on nonzero inputs.

If $a=\gcd(t,n)>1$ or $a=\gcd(t-1,n)>1$, the derivative is constant on
$\mathbb F_{2^a}\setminus\{0,1\}$. Here $a\ge 3$. Otherwise a collision
is equivalent to a kernel of dimension at least three for

$$
X^{2^t}+vX^2+(1+v)X,\qquad v\notin\{0,1\}.
$$

The trace adjoint followed by squaring preserves this dimension and
changes the three exponents to $2^{n+1-t},1,2$. All coefficients remain
nonzero. Substituting a nonzero kernel element times $X$ and dividing
by the leading coefficient restores the normalized form. This reflection
reduces the search to $3\le t\le(n-1)/2$.

For $m\mid n$, a collision at $t\bmod m$ in the subfield of dimension $m$
also works in dimension $n$. The verifier checks smaller dimensions first.
Every proper divisor of an odd composite $n\le1023$ is at most 341, so
the CSV includes prime-dimension certificates through this cutoff.

## Regenerate the witnesses

The optional generator uses C++20 and x86-64 carryless multiplication
instructions. The independent verifier works without them. To compare a
new search with the supplied certificate, run

```sh
g++ -O3 -std=c++20 -march=native search.cpp -o search
python3 select.py | ./search > regenerated.csv
cmp regenerated.csv witnesses.csv
```

The generator adapts the prime-dimension linear solver. It tries field
moduli in increasing order of their low coefficients. For each length it
takes small even binary words $x$, computes $v=D_t(x)$, and uses binary
elimination to find another kernel element $y$ outside the span of $1,x$.
The index generator uses the three allowed subfield residues directly.
The verifier instead consults only earlier verified negative cases.
