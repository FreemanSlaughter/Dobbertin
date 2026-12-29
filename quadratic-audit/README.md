# Checks on the signed criterion and the repeated first rows

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

The review covered the arguments in `noblocks.tex`, `deck.tex`, `small.tex`, `local.tex`, `affine.tex`, `distinct.tex`, `repeated.tex` and `unitrepeat.tex`, together with their preliminary separation, ramification and group arguments. I found no counterexample to these statements. This check does not certify the remaining branches of the classification or all the cited companion papers.

See [the intersection audit](intersections.md) for the grid argument and its neighboring cases. This internal review of the [quadratic draft](../quadratic/) is independent of the field searches. The proof and the companion results still need external review.

## A shorter group argument when the invariant distinguishes a reversal pair

The supported permutation argument in `local.tex` works for **every** row size $m$ if only $A$ and $\tau A$ have the chosen invariant $I$. Write $H$ for inertia and $G$ for geometric monodromy. For each $h\in H$, keep its action on $A\cup\tau A$ and use the identity elsewhere. This permutation preserves every $G$-orbit on ordered pairs. Pairs with both entries inside are handled by $h$. Both entries outside are fixed. For a mixed pair, the stabilizer in $H$ of the outside sheet is transitive on the inside row by the distinct-invariant assertion of the row lemma, or by transitivity on the row if the outside sheet is unramified.

The resulting subgroup belongs to the group preserving all ordered pair orbits, which still commutes with reversal and is normalized by the shift. It is doubly transitive on the $m$ letters in its support and preserves the orientation given by $A$. The overlapping support argument in Section 4 now applies verbatim to this larger group. If $m>2$ it gives stability immediately. For $m=2$ it gives the same deck matchings as in the paper. This avoids any appeal to transitivity between rows on different critical components in the last paragraph of `unitrepeat.tex`. The row-count lemma remains useful when further rows have the same invariant.

## Two infinite examples with the same number of ordered sheets

Put $q=2^g$, $g\ge2$. Both families below have $q(q-1)$ ordered points over the generic point of their critical image, hence $q(q-1)/2$ inverse pairs. These counts have short direct proofs. They illustrate the two different sources of excess degree in `small.tex`.

### An affine example with the largest possible scalar factor

Take $P=q+1+\theta$, $Q=q^3+1+\theta$. The pair is primitive since $P-Q=-q(q-1)(q+1)$ and the odd norm $(q+1)^2-2$ is coprime to each factor. The triple is $(-(q+1),-(q^3+1),-2)$. Reverse $w$ to make all signs positive, and write $y=w/(1+w)$,
$$
 F=1+y+y^q,\qquad G=1+y+y^{q^3}=F+F^q+F^{q^2}.
$$
The critical map has coordinates $F^{q^3+1}/G^{q+1}$ and $(F/G)^2$. Two generic points with the same image have equal $G/F$ and equal $F^{q^3-q}$. Their $F$-values therefore differ by a scalar $\lambda\in\mathbb F_{q^2}^*$. Comparing $G/F=1+F^{q-1}+F^{q^2-1}$ forces $\lambda^{q-1}=1$. Conversely each $\lambda\in\mathbb F_q^*$ gives exactly $q$ solutions
$$
 y'=\lambda y+c,\qquad c^q+c=1+\lambda.
$$
This realizes $s=q-1$ in the affine formula for every $g\ge2$.

The invariant separates the chosen pair even though there are $q(q-1)$ rows. Here $m=q$, $Y=y^2$ and
$$
 I=\frac{(Y+Y^q)^{q+1}}{(Y(Y+1))^q}.
$$
At zero its order is two. After any other substitution except $y$ and $y+1$, one has $c\notin\{0,1\}$, giving order zero or $2(q+1)$. This is an example where counting all rows alone would give too weak a bound.

### A scaled example with a unit odd part and unbounded ramification

Set $r=q+1$, $b=(q^3+1)/r=q^2-q+1$, $a=(q^5+1)/r=q^4-q^3+q^2-q+1$. Take $P=a+\theta$, $Q=a+b\theta$. The difference is $-q(q-1)\theta$ and the odd norm $a^2-2$ is coprime to $q-1$ since $a\equiv1\pmod{q-1}$. Thus the pair is primitive. Its triple is $(1,b,a)$.

The second coordinate of the critical map is $((1+w)^b/(1+w^b))^2$. After cancelling $1+w$ the unsquared fraction has degree $b-1=q(q-1)$, giving the upper bound. For the lower bound put $w=v^r$. For each $e\in\mathbb F_q\setminus\{0,1\}$ and $\omega^r=1$, the substitution
$$
 w' = \left(\frac{\omega v+e}{1+e\omega v}\right)^r
$$
preserves the image. Indeed for $j\in\{1,3,5\}$,
$$
 (1+e\omega v)^{q^j+1}+(\omega v+e)^{q^j+1}
   =(1+e^2)(1+v^{q^j+1}).
$$
The denominators cancel by the linear relation among the exponent vectors. The constant factor disappears because the sum of the vectors is $(b-1,2(b-1))$, divisible by $q-1$. Distinct $e$ give different constant terms $e^r=e^2$ and for fixed $e$ the first derivatives distinguish all $\omega$. Including $w$ and $1/w$ gives $2+r(q-2)=q(q-1)$ distinct points.

The invariant also separates here. One has $m=2q$, $Y=w^a/(1+w^a)$. As a function of $v$, the order of $I$ at zero is $q^5+1$. At each $e$ above it is zero or $2q+1$, since the map to $Y$ is unramified there. For $q=4$ these two families give the distinct six-pair checks below.

## Independent bounds on the generic degree

Run `python3 -B signed_fibres.py` with assertions enabled. It uses only the Python standard library. Write the two reduced coordinate functions on the parameter line as $f=N_f/D_f$ and $g=N_g/D_g$, and let $d$ be the degree of the map to the normalization of its image, including the inseparable degree. Specialize at a finite field element $t$ of degree $k$ where both coordinates are finite and each value has degree $k>1$. Let $p_f,p_g$ be their minimal polynomials. Then
$$
 kd\le\deg\gcd\left(D_f^k p_f(f),\ D_g^k p_g(g)\right).
$$
Indeed the $k$ Frobenius conjugates give distinct image points. Choose the branch through each specified parameter. Above each such branch the common zero divisor contains a fiber of degree $d$, including its ramification multiplicities. None of these fibers contains infinity, since the coordinate values there are rational over the binary field or infinite. This proves the inequality without assuming the specialized image is smooth.

The script constructs the two coordinate fractions directly from the binomials. It checks the upper bound equals $2e$ times the predicted number of inverse pairs, with $e$ the common power of two in the exponent vectors. In cases with one predicted pair the lower bound follows from inversion and the common power. For the multiple-pair examples the explicit substitutions give the lower bounds. The search checks 2,416 distinct triples up to simultaneous sign for positive odd $a,c\le7$, $|b|,|d|\le7$, retaining primitive pairs with nonzero entries in the triple and distinct signed odd parts. Of these, 1,924 have mixed signs and 492 have a common sign. It also checks eight specified examples, including both six-pair families at $q=4$. These finite tests are independent of the finite-field collision tables and do not on their own prove the general classification.

## A short replacement for the deferred census citation

For $(P,Q)=(3+4\theta,3+\theta)$, the complementary-minor upper bound for the unordered degree in the periods paper is $|AC|+2\Delta^2+E^2=324$. Here $(A,C,E,\Delta)=(-23,7,1,-9)$. For each row below use the binary polynomial $X^n+t$ with $t$ interpreted as a low-bit-first coefficient vector. The entries $x,y$ specify pairs $x,x+1$ and $y,y+1$ in the field.

| $n$ | $t$ | exponent | $x$ | $y$ | common derivative value |
|---:|---:|---:|---:|---:|---:|
| 11 | 5 | 1837 | 22 | 60 | 1238 |
| 13 | 27 | 2505 | 48 | 374 | 655 |
| 17 | 9 | 113005 | 336 | 1186 | 112628 |

Run `python3 -B deferred.py` alongside `signed_fibres.py`. It checks each field polynomial, denominator, exponent, equality of derivatives and distinctness of the four slopes. The product $11\cdot13\cdot17=2431$ exceeds 324, so the prime product criterion gives stability. This avoids the entire height census for this ratio. The sharper positive-ratio bound of 81 in the projective paper would already make the first two witnesses sufficient.
