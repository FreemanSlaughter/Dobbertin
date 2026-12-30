# A power sum filter for the last factor

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

Let $q=2^{90}$, $M=q-1$, $N=q+1$, and $H=29247661$. Set $P=N/H$.
[The second implementation](fast180.cpp) projects first to the factors
of $P$. This leaves two residues modulo $P$ up to sign per Kasami
restriction and one for the Dobbertin restriction. For each such residue
$t_0$ we must test all

$$
t=t_0+Pj,\qquad 0\le j<H.
$$

We can fix the sign of $t_0$ because we include every $j$. The following
identities screen these lifts by integer arithmetic. The final pass
rejects multiples of $H$ and uses the same field image tests as the
[direct calculation](README.md) on the full subgroup of order $N$.

## Weighted sums

Write $e=d\bmod M$, $t=d\bmod N$, and $C(u)=u+u^{-1}$ for
$u\in\mu_N$. The map $u\mapsto x(u)=u/C(u)$ takes the $q$ elements
$u\ne1$ bijectively onto the relative trace-one coset. Indeed,
$x(u)^q=x(u)+1$ and $u^2=x(u)/(x(u)+1)$. Replacing $u$ by $u^{-1}$
interchanges the two inputs of a derivative pair.

If the power is APN, the $q/2$ derivative pairs from this coset and the
$q/2$ pairs from the subfield have distinct values in $\mathbb F_q$.
They exhaust the field. Thus the derivative values from the trace-one
coset are determined as a set by $e$. With one contribution per pair,
their $j$-th power sum is

$$
S_j(t)=\sum_{u\in\mu_N\setminus\{1\}}\frac{u}{C(u)}
\left(\frac{C(u^t)}{C(u)^e}\right)^j.
$$

The weights from reciprocal inputs sum to one. The sum therefore agrees
with that of *any* APN lift of the same restriction. The code uses the
classical Kasami or Dobbertin lift to supply this reference value.

## Coefficients

Let $E=(ej+1)\bmod M$, $L=M-E$. The denominator contributes
$C(u)^L$, with $L>0$, so we may include $u=1$ with zero contribution.
Choose a multiset of powers of two $w$ whose sum is $j$. Expand the
numerator using $C(u^t)^j=\prod_w C(u^{tw})$ and use

$$
C(u)^L=\sum_{i\subseteq L}u^{2i-L},
$$

where $i\subseteq L$ means every set bit of $i$ is a set bit of $L$.
Summing a monomial over $\mu_N$ gives one for exponents divisible by $N$
and zero otherwise. Define $g(z)$ to be one if the representative in
$[0,N-1]$ of $z\bmod N$ is a bit subset of $L$, and zero otherwise.
The formula becomes a sum in $\mathbb F_2$,

$$
S_j(t)=\sum_{\epsilon_w=\pm1}
g\left((L-1+t\sum_w\epsilon_w w)/2\right).
$$

Here division by two means multiplication by its inverse modulo $N$.
The sign choices are independent, including at repeated powers of two.
For the chosen sums $L$ is odd. Put $b=(L-1)/2$. Since
$g(L-z)=g(z)$, each pair of opposite signs contributes
$g(b+x)+g(b+x+1)$, with $x=t\sum_w\epsilon_w w/2$.

## The 24 tests

Let $s=2^k$ and $W=2^R(1+s)$. Use $j=W$ and
$j=W(1+2^a)$ for $1\le a\le23$. Write $G=eW\bmod M$.

* For Kasami set $p=3k\bmod90$. Use $R=0$ when $p\le45$ and
  $R=90-p$ otherwise. The identity
  $(s^2-s+1)(s+1)=s^3+1$ gives $G=1+2^{\min(p,90-p)}$.
* For Dobbertin take $k=18$ and $R=53$. Then
  $e(s+1)\equiv 2(s^2+s^3+s^4)\pmod M$, so $G=1+2^{18}+2^{36}$.

The masks $E$ are $G+1$ and $G(1+2^a)+1$. They are even and fit in
64 bits, since $\min(p,90-p)\le39$ for these Kasami rows. Define
$X=2^R(1+s)t/2$ and $Y=2^R(1-s)t/2$ modulo $N$. For $j=W$ the two
sign representatives are $X,Y$. For the other tests they are
$U\pm2^a V$ with $U,V\in\{X,Y\}$. A disagreement with a reference
sum excludes a candidate.

## Integer implementation

For $X$ or $Y$, the value at $t_0+Pj$ has the form
$r+P((v+jz)\bmod H)$, where $r+Pv$ is the value at $t_0$, $0\le r<P$,
and $Pz$ is the value at $P$. The program processes eight consecutive
indices at a time and stores both the low 64 bits and the high 60 bits
of the corresponding representatives in $[0,N-1]$.

For the signed sum $B=b+U\pm2^a V$, replace the shifted term by
$Z=(2^a V\bmod q)-\lfloor2^a V/q\rfloor$. This preserves the
residue modulo $N$. The code obtains the low 64 bits of $Z$ exactly
and approximates $Z/2^{30}$ by
$\lfloor(2^a V\bmod q)/2^{30}\rfloor$. Its error is less than one
since $\lfloor2^a V/q\rfloor\le2^{23}$. Thus the estimated high
part $h$ of the resulting signed sum $B'=b+U\pm Z$ satisfies
$|h-B'/2^{30}|<4$. The unshifted case $B'=b+U$ obeys the same bound.

If $h$ lies within eight of a multiple of $2^{60}$ the program keeps
the candidate for this test. Otherwise $B'$ lies more than
$4\cdot2^{30}$ from a multiple of $q$, and $-N<B'<3N$. Hence
$c=\lfloor h/2^{60}\rfloor=\lfloor B'/N\rfloor$, and both
$B'-cN$ and $B'+1-cN$ lie in $[0,q-1]$. Since $N\equiv1\pmod{2^{64}}$,
subtracting $c$ from the low word gives the required low word of the
residue. The subset test is now an AND with the mask $E=M-L$ followed
by a zero test. Keeping candidates near the boundary can only increase
the work in later tests.

[The transcript](fast.txt) records the row, the number of residues
modulo $P$ up to sign, the number of lifts visited, the count passed
to the final field test and the surviving residues modulo $N$ up to sign.
The standard-only conclusion is checked independently by the direct
enumeration in [90.txt](90.txt).
