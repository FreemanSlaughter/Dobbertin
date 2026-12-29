# From a circle cover to the weight-four lift problem

**Conditional theorem for review.** Assume the geometric and lift
results identified below. For every
$$
 n\ge 56\,000\,000\,000
$$
the APN powers with four distinct binary positions are precisely the
translations of $\{0,3,4,5\}$ if $3\nmid n$, and there are none if
$3\mid n$. The bound is deliberately conservative.

This is a synthesis of several research drafts. The new steps here are
the multiplier cover with $h\le99$, the signed approximation with a
common divisor, and the reduction of all small-order cases to specific
lift statements. The prime and rough-composite ranges of the
[circle argument](README.md) do not use the additional lift hypotheses.
In particular the Welch and triple-position inputs below need separate
review before drawing an unconditional conclusion.

## Reduction to one prime extension

Suppose a four-position APN support is outside the Kasami orbit.
Use the last row $(N,p,H)=(200000,97,99)$ of the covering lemma.
The arc cover itself has no restriction on $n$. It gives a positive
$h\le99$, $h\ne97$ and a span $s$ satisfying (1) in that note.
The prime factors of $h$ are at most 89. Put
$$
 g=\gcd(n,h),\quad r=n/g,\quad e=h/g.
$$
Choose an extreme point of the arc as origin. Each lifted difference
after multiplication by $h$ is divisible by $g$ since $g\mid n,h$.
Divide these differences, the multiplier, and the inequality by $g$.
This gives the size estimate for $e$ and $s/g$ in degree $r$,
with $\gcd(e,r)=1$. Reflection used to find an arc can be reversed
before taking these differences.

On every subfield the power is APN, since any four-point violation
there would also occur upstairs. If the four positions are distinct
modulo $r$, [the compressed-support theorem](https://git.cypherstack.com/math-research/dobbertin/src/commit/1c2f1cc79b35b00804c1f91cd7f7806de9c9faf6/inquiries/babb-gemini/quartic-classification/classification.tex)
forces a Kasami translate after normalization. In case of ties,
carry a repeated bit to its successor cyclically until no ties
remain. This preserves the power, including its value at zero.
At most three distinct bits then remain. Weight one is linear.

Ascend from $r$ to $n$ by the prime factors of $g$ with multiplicity.
Take the first level at which the **original four labels** are
distinct and outside the Kasami orbit. Such a level exists by the
choice of the example and is strictly above $r$. Write it as $pm$
with predecessor $m$. Thus $m\ge n/99>560\,000\,000$. The
[quadratic lift theorem](https://git.cypherstack.com/math-research/dobbertin/src/commit/1c2f1cc79b35b00804c1f91cd7f7806de9c9faf6/inquiries/babb-gemini/weight-four-reduction/reduction.tex)
rules out $p=2$, whether there are ties or a Kasami restriction.
Hence $3\le p\le89$ is prime. If $p=89$, then $g=89$ since
$g\le99$, so $m=n/89>625\,000\,000$. Otherwise $p\le83$.
This is the descent of Corollary 5
of the compressed-support paper with a different multiplier bound.

## Four or three bits on the predecessor

If the four labels remain distinct, translate the support to
$\{0,3+Am,4+Bm,5+Cm\}$. The lift is nontrivial. Theorem 1 of
[Lifts of the Kasami support 57](https://git.cypherstack.com/math-research/dobbertin/src/commit/2cf8c7a2cd11bba8f6f9dbff496fe724db99bb15/inquiries/babb-gemini/quartic-kasami-lifts/lifts.tex)
excludes it since $m\ge24p$.

If three bits remain, exactly one carry occurred. Use
[Slaughter's weight-three classification](../../../cubic-classification/classification.tex).
We have $m$ odd and, up to translation, either $\{0,2,3\}$ or
$\{0,1,b\}$ with $b=(m-1)/2$. Split one bit into two copies of its
predecessor, lifted to different positions modulo $pm$. The six
possibilities have the following sources. Here and below the package
names refer to Babb and Gemini's inquiry.

| Base | Bit split | Exclusion |
|---|---:|---|
| $\{0,2,3\}$ | 0 | Paired positions, Corollary 6, row 1 |
| $\{0,2,3\}$ | 2 | Splitting a Kasami bit, Theorem 1 |
| $\{0,2,3\}$ | 3 | Splitting a Kasami bit, Theorem 3 |
| $\{0,1,b\}$ | 0 | Paired positions, Corollary 6, row 2 |
| $\{0,1,b\}$ | 1 | Welch split, Theorem 1 |
| $\{0,1,b\}$ | $b$ | Paired positions, Corollary 6, row 3 |

The bounds used here are at most $63p$, strictly below $m$. In the
fifth case the exact required input excludes
$\{0,Am,Bm,(m-1)/2+Cm\}$ for $0,A,B$ distinct modulo $p$.
Without that input this family must be retained.

## Two bits on the predecessor

The two-bit support is Gold. In fact the derivative kernel for
$\{0,t\}$ has size $2^{\gcd(t,m)}$. Undoing two carries gives just
two patterns. Either both final bits were split once, or one was
split and then one of its children was split again. Up to translation
the original labels at the $pm$ level are therefore

* two pairs $\{0,Am,t,t+Bm\}$ with $A,B\ne0\bmod p$ and
  $\gcd(t,m)=1$,
* an adjacent carry $\{0,Am,1+Bm,t\}$ with $A\ne0\bmod p$ and
  $\gcd(t-2,m)=1$.

In each case write $q=m/\gcd(t,m)$. For $q>5p$ use the
[sharpened signed relation](sharp.md). Its conclusion
$$
 lt\equiv\pm r'\bmod m,\quad l,r'>0,\qquad
 m>p\gcd(l,m)(24/5)(4l+\max(l,r'))
$$
suffices in the proofs of Corollary 2 of *Paired positions* for the first pattern and
Corollary 2 of *An adjacent carry* for the second, for either sign.
Use the unrounded Betti estimates as explained in the signed relation note.
Primality of $p$ supplies the needed units for both pairs. This rules
out the first pattern completely, since there $q=m$.

## The adjacent carry of small order

Write $m=qM$, $t=\beta M$, $\gcd(\beta,q)=1$, where $q\le5p$.
The labels in degree $pqM$ are
$$
 0,\quad AqM,\quad\beta M,\quad 1+BqM .
$$
Call the first three labels low and the fourth distinguished.
All applications below have $M>560\,000\,000/445>8\cdot89\cdot445$.
We use the following two inputs for the support
$\{0,aM,b'M,1+cM\}$ in degree $NM$.

* Theorem 1 of *Three coincident positions over a subfield*,
  including its prime-power and two-prime cases.
* Theorem 1 of *Three coinciding positions*, for all 17 omitted
  configurations and the index-three norm case.

Together these cover the prime case $N\le151$ for all three
distinct low indices. The simultaneous affine changes of the indices
below are changes **allowed by those geometric criteria**. We make
no assertion that multiplication by a unit preserves APN in general.

If $q=1$, apply the prime case immediately. If $p\mid q$, let
$q'$ be the full power of $p$ in $q$ and restrict to degree $p q'M$.
The low labels modulo $N=pq'$ are $0,Aq,\beta$, with $\beta$ a unit
and $Aq$ a nonzero multiple of $q'$. The distinguished index is
$Bq$. Multiply by $\beta^{-1}$ and reorder. This is exactly case 2
of the first input, including the possible omitted orbit in the
second input. Indeed $q'=p$, or $q'=p^2$ with $p=3,5$.

Otherwise $q>1$ and $p\nmid q$. Choose any prime $q'\mid q$.
Restrict to degree $pq'M$. The low indices $0,Aq,\beta$ are distinct
modulo $pq'$ since $Aq$ is nonzero modulo $p$ and $\beta$ is nonzero
modulo $q'$. Now restrict further to degree $pM$. If the low indices
are still distinct the prime case applies. Otherwise $\beta$ repeats
one of $0,Aq$ modulo $p$. Write $R$ for the repeated index, $S$ for
the other and $C=Bq\bmod p$.

If $C\ne R$, one carry leaves three distinct positions
$$
                1+RM,\qquad SM,\qquad 1+CM.
$$
A weight-three APN support would have an adjacent pair. The only
possibility is $C=S$. The other position $1+RM$ is then too far
from the adjacent pair for the Kasami pattern, since $M>5$. For
Welch, the adjacent pair must start at $SM$, giving
$2((R-S)M+1)\equiv-1\bmod pM$. This would require $M\mid3$.
Thus $C=R$.

When $q'=2$, the four positions in degree $2pM$ have a tie modulo
$pM$, contradicting the quadratic lift theorem. For odd $q'$, take
the member of $0,Aq$ that reduces to $R$ and translate it to zero.
The distinguished index is now zero modulo both $p$ and $q'$.
The other member of $0,Aq$ is zero modulo $q'$ and nonzero modulo
$p$, and the translated $\beta$ has the opposite pattern.
By the Chinese remainder theorem a unit scales them simultaneously
to $q'$ and $p$. This is case 3 of the first input after sorting
the two primes, since $\min(p,q')\le89$ and $q'\le5p$.

These cases exhaust the carries. The reverse implication uses the
Kasami theorem at parameter three, with the restriction to degree
three excluding $57$ when $3\mid n$.

## Status of the inputs

The arithmetic tests in [descent.py](descent.py) check the numerical
constants and the reduction of index patterns. They do not prove the
lift theorems. See [the input inventory](inputs.md) for the precise
versions and review status.
