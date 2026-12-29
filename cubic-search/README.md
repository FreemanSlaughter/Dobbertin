# Prime certificates for missed cubic ratios

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Inversion proof](../paths/inversion.tex) · [Checker](check.py) · [Witnesses](witnesses.csv) · [Counts](counts.txt)

The local test misses all 2,879 ratios in this sample in both orientations. Every one has a shift-stable component by the prime product criterion of the periods paper. This finite result leaves the general cubic classification open. Independently, the inversion proof explains why switching orientations never improves the stated local test.

## Sample

Let $\theta^3=2$, $Q=u+v\theta+s\theta^2$, $P=Q+\theta^j$, $R=P/Q$, where $1\le j\le13$, $1\le u\le13$ is odd, and $|v|,|s|\le13$. The norm is
$$
 N(u,v,s)=u^3+2v^3+4s^3-6uvs.
$$
Keep only $\max(|N(P)|,|N(Q)|)>5417$. This puts every retained class outside the earlier cubic box even after inversion or a change of presentation. Indeed 5,417 is the maximum absolute norm in that box, by direct enumeration. The ideal $(P,Q)$ contains $\theta^j$ and the odd integer $N(Q)$, hence contains one. Any integral presentation of $P/Q$ is therefore a common integral multiple of this pair. To see this, write $UP+VQ=1$ and recover the common multiplier as $UP'+VQ'$ from the new pair $P',Q'$. Multiplication cannot decrease a nonzero absolute norm.

In the resulting 29,101 presentations, eight ratios are rational. Remove these and the one standard formula $1+16\theta$. For the standard check in either orientation use the reduced power basis with a positive common denominator. A Gold or Kasami entry must have denominator one. In the integral case $R=a+b\theta+c\theta^2$, its only possible index is
$$
 i=\min(3v_2(a-1),1+3v_2(b),2+3v_2(c)),
$$
since the three valuations are distinct modulo three. Test exact equality to $1+\theta^i$ and $1-\theta^i+\theta^{2i}$. These and their inverses exhaust the fixed irrational cubic entries in the higher paper's list. The checker verifies distinctness up to inversion using the smaller reduced key.

Of the 29,092 remaining formulas, 26,213 pass the local test. Only the 2,879 failures are used in this search. Their weights come from $(R-1)^{-1}=Q/\theta^j=r+y\theta+x\theta^2$, $w=r+1$. Each failure has a zero weight or a pair of equal signed odd parts after common scaling, with all four signed odd parts equal in eight cases.

| Failure code in paths/census.cpp | Count |
|---:|---:|
| 1 | 1,654 |
| 2 | 84 |
| 3 | 105 |
| 4 | 695 |
| 5 | 341 |

## Certificates

Use the complementary minors and prime product results of the periods paper, as in the higher-order verifier. Let $M_T$ denote the three-row multiplication matrix of $T$ in the power basis. Stack $M_P,M_Q$ to form the six-row matrix $U$. The row lattice has index one since $(P,Q)$ contains one. An upper bound for the unordered degree is therefore
$$
 W=\tfrac12\sum_{|S|=3}|\det U_S\det U_{S^c}|.
$$
The checker forms all twenty determinants directly. Distinct odd prime dimensions giving regular collisions suffice once their product reaches $W$.

Use $n=5,7,11,13,17,19,23,29,31,37,41$ in order until the product reaches the bound. Put $M=2^n-1$, $\rho=2^{[3^{-1}]_n}$ and $e=P(\rho)/Q(\rho)\bmod M$ with representative in $[1,M]$. If the denominator is a nonunit, reverse the lists when allowed. This happened in 308 samples. In one further sample both entries are nonunits. It has $(j,u,v,s)=(13,9,5,0)$ at $n=11$, with residues $P=345$, $Q=89$ and gcds 23 and 89 with 2,047, respectively. Skip that sample.

Also skip actual field exponents on the Gold, Kasami, Welch, Niho or inverse lists up to rotations and inversion. At the sole prime multiple of five, $n=5$, the Dobbertin entry 29 is a rotation of the inverse. The skip is a convenience. The product bound uses only checked witnesses. For every remaining requested exponent the finder produced a witness.

The four columns of each record are $n,e,x,y$ with binary coefficient vectors, low bit first. In the field with modulus $X^n+f(X)$ from the checker, verify that $x,x+1,y,y+1$ are nonzero and distinct and that
$$
 x^e+(x+1)^e=y^e+(y+1)^e .
$$
Every used $e-1$ is a unit because $P-Q=\theta^j$ and the denominator is a unit. Thus the four slopes are distinct. One record can be used for multiple formulas in that prime dimension.

All thresholds are reached with 17,040 records used 20,537 times. The final three classes require the prime 41 with this sample order.

| $(j,u,v,s)$ | Product through 37 | $W$ | $e$ at 41 |
|---|---:|---:|---:|
| $(11,1,0,8)$ | 27,270,295 | 134,291,460 | 2,196,877,867,010 |
| $(10,1,8,0)$ | 5,513,629 | 33,591,300 | 242,412,144,528 |
| $(12,13,-13,-13)$ | 247,110,827 | 3,352,068,356 | 1,876,029,695,499 |

## Reproduce

Run with Python 3.10 or later and assertions enabled. The verifier uses only the standard library.

```sh
python3 -B check.py | cmp - counts.txt
```

To regenerate the records on x86 with carryless multiplication, run from this directory, adjusting the relative path to the existing finder as needed. The second command rewrites the CSV after verification.

```sh
g++ -std=c++20 -O3 -march=native ../intervals/hunt.cpp -o /tmp/cubic-hunt
python3 -B check.py /tmp/cubic-hunt
```
