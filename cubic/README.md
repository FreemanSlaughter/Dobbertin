# Classification of fixed cubic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Paper](cubic.pdf) · [Case split](cubic.tex) · [Calculator](classify.py) · [Verification counts](counts.txt)

## Claim and scope

The research draft classifies **fixed irrational cubic ratios** $R=P(\theta)/Q(\theta)$, where $\theta^3=2$ and $P,Q$ have degree at most two with integral coefficients and odd constant terms. The only exceptions to a shift-stable regular collision component, up to inversion, are
$$
1+\theta^l,\qquad 1-\theta^l+\theta^{2l}\qquad(l>0,\ 3\nmid l).
$$

For a nonstandard formula write $H=\max(\lVert P\rVert_1,\lVert Q\rVert_1)$ and $B=4+3^{21}(2H)^6(4H+14)^6$. When $3\nmid n$, $n\ge3$, $2^n>B^2$ and $Q(2^{3^{-1}\bmod n})$ is a unit modulo $2^n-1$, the specialized power is not APN. Section 1 also explains how to remove powers of $\theta$ first. A ratio that becomes rational after normalization is outside this result.

This proof is a draft awaiting external review. The height dependence leaves Dobbertin's conjecture for arbitrary exponents open. Small specializations can be APN.

## Reading the proof

Start with Sections 1 and 8 of the [combined paper](cubic.pdf). The geometry uses the [image torus and orbit interpretation](../periods/), the [local comparison and path formulas](../paths/), and their fixed point bound. Write
$$
 (R-1)^{-1}=r+y\theta+x\theta^2,\qquad w=r+1.
$$
The following counts use the first applicable proof, so every row is counted once. The original residual set consists of the 2,819 classes left after the earlier local tests. All had independent finite certificates.

| Case | Proof | Original residual set |
|---|---|---:|
| At least one of $r,x,y,w$ is zero | [Zero sums](../zeros/) | 1,586 |
| All four have equal signed odd parts | [Contracted intersection](../equal/) | 27 |
| Short return among other cases | [Repeated invariants](../short/) | 478 |
| Sum comparison fails with a nonzero link | [Full return](../full/) | 321 |
| Simultaneous link and sum failures | [Divided difference](../simultaneous/) | 40 |
| Vanishing link, distinct rows | [First surface](first.tex), [odd case](first-odd.tex), [second surface](second.tex), [odd case](second-odd.tex), Section 6 | 336 |
| Coincident rows | [Section 7](coincide.tex) and [Appendix A](special.tex) | 31 |
| **Total** | | **2,819** |

For the last case the first variation of a divided difference distinguishes roots left indistinguishable by the restricted sum. Appendix A gives a second proof for the scaled Kasami difference. The 35 original residual cases with the same coincident-row relation include four handled earlier by equal signed odd parts.

## Calculator

In this directory run Python 3.10 or newer with assertions enabled. The arguments are the coefficients of the numerator and denominator in increasing order, with the last two denominator terms optional.

~~~sh
python3 -B classify.py 1 -1 1 1
python3 -B classify.py 13 20 1 43
python3 -B classify.py 1 -1 0 1 1 1
~~~

The output identifies the case after normalization. The threshold is a sufficient bound from the paper.

## Reproduction

Use the [paths instructions](../paths/) to generate /tmp/residual.csv and /tmp/search-residual.csv. The earlier search and additional search are regenerated from their defining families. Only the optional C++ enumeration needs a compiler.

~~~sh
sha256sum -c SHA256SUMS
pdflatex -halt-on-error cubic.tex
pdflatex -halt-on-error cubic.tex
pdflatex -halt-on-error cubic.tex
python3 -B ../full/jet.py
python3 -B coefficients.py | cmp - coefficients.txt
g++ -std=c++20 -O3 box.cpp -o /tmp/cubic-box
/tmp/cubic-box > /tmp/cubic-box.csv
python3 -B check.py /tmp/cubic-box.csv /tmp/residual.csv /tmp/search-residual.csv | cmp - counts.txt
~~~

[The degree-nine calculation](../full/jet.py) is used in the proof. The [1,776 local coefficient checks](coefficients.py) are supplementary. The [case checker](check.py) tests both orientations in the original box of 993,908 nonstandard classes and both additional searches of 2,879 and 16,686 classes. It also checks the residual subsets separately, 800 standard controls and 4,912 normalizations. These checks test the formulas and case split. They do not certify the algebraic geometry.

## Searching the coincident-row family

[Search and verifier](hunt.py) · [Binary field witnesses](hunt.csv.xz) · [Counts by prime](hunt.txt)

The search uses the scaled difference $d=1+(a/b)(2^{2j}-2^j)$ modulo $2^n-1$. Take coprime odd integers $-31\le a\le31$, $1\le b\le31$, excluding $a=b$.

* For each prime $5\le n\le31$, take every $1\le j<n$.
* For $n=37,41,43$, take $l=1,2,4,5$ with $2^{v_2(a-b)}=2^l$ and $j=l/3\bmod n$. This is the equality $e=m$ in Section 7, where the leading orders in the comparison can coincide.

The scan found no counterexample. Among 63,157 presentations, 420 had a nonunit denominator, 566 had a nonunit exponent, 3,660 gave standard powers and 120 gave the identity. The remaining 58,391 presentations reduce to 54,283 distinct dimension and exponent pairs with verified collisions. The table counts presentations before deduplication. A nonunit denominator gives no exponent under the test. A nonunit exponent cannot be APN here. Its kernel on nonzero elements has size at least five since $3\nmid 2^n-1$. Every nonidentity kernel element $u$ gives a different zero of the derivative at $1$ by taking $x=1/(1+u)$. Standard powers are recognized up to rotation and inversion, and $d=1$ is linear.

For each remaining distinct $(n,d)$ the compressed CSV gives $n,d,x,y$ in the polynomial basis of the field in [the field table](../residuals/verify.py). The verifier checks irreducibility and
$$
 x^d+(x+1)^d=y^d+(y+1)^d,\qquad y\notin\{x,x+1\}.
$$
Verification needs only Python. Regeneration uses the [existing collision finder](../intervals/hunt.cpp) on a processor with carryless multiplication.

~~~sh
python3 -B hunt.py | cmp - hunt.txt
g++ -std=c++20 -march=native -O3 ../intervals/hunt.cpp -o /tmp/cubic-hunt
python3 -B hunt.py /tmp/cubic-hunt | cmp - hunt.txt
~~~
