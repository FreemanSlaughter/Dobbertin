# Independent radii at the index-nineteen obstruction

**Work in progress, pending independent referee review.** The exact
arithmetic certificate passes. The proposed theorem below retains the
geometric and descent dependencies of the cited short projection paper.
The present stopping point is the complete rational certificate and the
proof transferring that bound into the index-nineteen step.

Conditional on the same geometric inputs as Babb and Gemini's
[short projection theorem](https://git.cypherstack.com/math-research/dobbertin/src/commit/aa1120c46a21d3f1a42003c4a5f4a4e3b16578c5/inquiries/babb-gemini/quartic-short-projection/short.tex),
the all-degree threshold can be lowered from 6,400,000 to **6,282,776**.
The only change in the index thresholds is
\[
 H_{19}=\frac{4821}{100}\,19^3
\]
in place of $49\cdot19^3$. The other $H_p$ are unchanged. This
improvement uses independent radii in four layers of the fourth-moment
estimate. It also demonstrates that the barrier for the one-parameter
cost $\Phi_\tau$ does not obstruct every fourth-moment estimate.

Run `python3 -B check_radii.py` from this directory with assertions
enabled. The standard-library program verifies every new inequality by integer or rational arithmetic. It does not import any
collaborator code. The floating-point exploratory scripts are unnecessary
for reproducing the certificate.

## The coefficient and arbitrary radii

Use the notation of Proposition 1 in the
[fourth-moment paper](https://git.cypherstack.com/math-research/dobbertin/src/commit/115bc3af62d97c01ed85bb54343a91bc32fcd05e/inquiries/babb-gemini/quartic-dyadic/dyadic.tex).
For a nonnegative integer degree matrix $W$, its coefficient is
\[
 C(W)=[z_1^2\cdots z_N^2]\prod_{j=1}^N
 \sum_{m\ge1}\left(\sum_k W_{jk}z_k\right)^m.
\]
Truncate each individual column exponent at two in each row.
For four distinct columns of one row the resulting polynomial is
\[
 H(y)=\sum_{\nu\in\{0,1,2\}^4,\ |\nu|>0}
      \frac{|\nu|!}{\prod_j\nu_j!}\,y^\nu.
\]
Write $v_k=[y^k]H(y)^2$. For positive column radii $r_c$, coefficient
extraction followed by the same Finner inequality as in Lemma 2 of
that paper gives
\[
 C(W)\le\left(\prod_c r_c^{-2}\right)
 \prod_j\left(\sum_kv_k^2
                 \prod_{u=0}^3(W_{j,c_u}r_{c_u})^{2k_u}\right)^{1/4}.
 \tag{1}
\]
Every column occurs in at most four factors, so this step allows all
positive radii independently. The sum is the exact fourth moment by
Parseval applied to $H^2$. No arithmetic-geometric mean or interval
integral is used in (1).

## The exceptional short slope

Take case II with $p=19$ and $B\not\equiv0,A\pmod{19}$ as in the
short projection theorem. Its primitive relation $(x,y)=(4p,7p)$
satisfies $\gcd(x,m)=p$. Indeed $p\mid m$, whereas the gcd also divides
$\gcd(x,y)=p$. The conjugate array therefore has four layers, each
of size $p^2$, with slot offsets
\[
                     (0,0,4,7).
\]
The first three columns of a row are distinct because the second labels
are $0,Ap,Bp$ modulo $p^2$, with $B\ne0,A$ and $p\nmid A$. The
fourth column belongs to a different layer because $7\not\equiv0\pmod4$.
Thus the four-column polynomial above applies to every row.

Assign radius $r_i$ to every column in layer $i$. The four arguments
of the fourth moment in a row of layer $i$ are
\[
 a_{iu}=2^{\lfloor(i+u)/4\rfloor}r_{(i+u)\bmod4},
 \qquad u\in(0,0,4,7).
\]
Put
\[
 S_i=\sum_kv_k^2\prod_{u=0}^3a_{iu}^{2k_u},\qquad
 P=\frac{\prod_{i=0}^3 S_i}{\prod_{i=0}^3 r_i^8}.
\]
There are $p^2$ rows and columns of each layer. Squaring (1) gives
\[
                       C(W)^2\le P^{p^2/2}.                 \tag{2}
\]
Take the rational radii
\[
             (r_0,r_1,r_2,r_3)=\frac1{1000}(107,109,109,132).
\]
The certificate verifies
\[
                         P^{50}<2^{4821}.                  \tag{3}
\]
Consequently $\tfrac12\log_2P<4821/100$. The point-count inequality
used in the short projection proof is $2^{m/p}>C(W)^2$ for this
array. Equations (2) and (3) imply it for
$m\ge(4821/100)p^3$, strictly also at equality.

For the exact implementation let $R_i=1000r_i$. Multiplying $S_i$
by $1000^{32}$ clears all denominators, since $|k|\le16$. It gives
an integer $T_i$. Thus
\[
 P=\frac{\prod_i T_i}{1000^{96}\prod_iR_i^8}.
\]
The last check compares the fiftieth powers of these two integers after
multiplying the denominator by $2^{4821}$. There is no numerical
logarithm in the certificate.

## The remaining finite comparisons

With $C=4821/100$, rerun the short projection proof for the 96 signed
slopes $1\le a\le4$, $1\le|k|\le12$. Its direct $\Phi$ and original
seven companion intervals now leave exactly
\[
 (1,-10),(2,-9),(2,-8),(3,-6),(3,-5),(3,10),
 (4,5),(4,6),(4,7),(4,8),(4,9).
\]
The sole new entry compared with the published $C=49$ list is $(4,5)$.
Use the following replacements.

* The four degree-one comparisons at $(1,-10),(2,-8),(3,-6),(4,8)$
  remain strictly below $C$.
* For $(3,-5),(3,10),(4,5),(4,6)$ use the existing cost
  $\Phi_\tau$ with $100\tau=6,8,12,12$ respectively. All four are
  strictly below $C$, by the rational radical and integer power tests.
* Use (2) for $(4,7)$.
* The companion tests at $(2,-9)$ and $(4,9)$ have no dependence on
  $C$ except through $m\ge700p^2$. That inequality remains true,
  since $19C>700$. Their exact comparisons are rerun in the checker.

The short-order argument requires $C>40$ at $19$, which holds.
For the prescribed-residue grid take $d_0=18$, $\alpha=C19^2$ and
$\Delta=9/(2\alpha)$. All requested grid points are in the first
range $d<2\alpha/5$. The same arc bounds give
\[
 \frac{151\Delta}{16}+4\max(W_1,W_2)
 =\frac{40894013}{41769144}<1.
\]
The long-side proof still uses $m\ge700p^2$, without any other change.
These checks complete the modified index-19 lifting theorem.

## Ascent

Retain the same cover with 98 multipliers and span strictly below
$249/1000$. The short-arc criterion at the new threshold still holds,
by
\[
 \frac{151\cdot98}{16\cdot6282776}+\frac{996}{1000}<1.
\]
For every odd ascent factor $r\le98$, take its least prime divisor
$p$ and the same thresholds $H_p$ from the short projection theorem.
Only $H_{19}$ changes. The largest ascent threshold is
\[
 19H_{19}=\frac{628277541}{100}=6,282,775.41<6,282,776.
\]
The previous maximum outside index nineteen is $4,677,176$ at index
seventeen. Thus every degree at least 6,282,776 has the same conditional
classification. All other geometric and descent inputs remain those
of the cited theorem.
