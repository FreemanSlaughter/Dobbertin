# Complete high-divisibility lists in degrees 41, 43 and 45

Freeman Slaughter, University of South Florida, fslaughter@usf.edu

[Counts](summary.txt) · [Independent audit](audit.py) · [Weight certificates](exclusions.csv) · [Degree-43 collisions](collisions.csv)

This calculation continues the [earlier census through 39](../divisibility/) and uses the [blocked search by sneurlax](https://github.com/sneurlax/Dobbertin/blob/a74cf04b91f4265846cd7670ce8f6411553bb377/inquiries/babb-orthogonal/work-in-progress/sieve/block.cpp) from PR 5. The degree-41 and degree-43 outputs reproduce its recorded hashes exactly. The degree-45 enumeration, derivation of the completeness argument below, direct certificates at 43 and regenerated short weight witnesses are included here. The external program is identified by revision and file hash.

For $n=2k+1$, write $M=2^n-1$ and take $d$ to be a unit modulo $M$. With binary weights on $0,\ldots,M-1$ define

$$
\lambda(d)=\min_{0<j<M}\{w(j)+w(-dj\bmod M)\}.
$$

The high-divisibility condition is $\lambda(d)\ge k+1$. For each odd $19\le n\le45$ the complete list up to rotation and inversion is the Gold ratios $(1+2^i)/(1+2^j)$ for $0\le i,j\le k$, and the five additional classes

$$
2^k+3,\quad 1+r-r^2,\quad 13/3,\quad 1+3\cdot2^{k-1},\quad 1+r^2-r^3,
\qquad r=2^{4^{-1}\bmod n}.
$$

This gives $k(k+1)/2+5$ classes including the linear power. The Gold ratios are highly divisible by the quadratic Walsh sum bound after substituting a Gold permutation for the variable. Both resulting powers are quadratic or linear, so their Boolean sum has even polar rank at most $n-1$. The Walsh weight formula and the five exact bounds are in the [earlier divisibility report](../divisibility/).

| Degree | Prefixes | One side | Both sides | Weight exclusions | High rotations | High classes | APN classes among them |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| [41](orig41.txt) | 38,458,183 | 132,111 | 431 | 2 | 429 | 215 | 41 |
| [43](orig43.txt) | 143,522,116 | 173,114 | 471 | 0 | 471 | 236 | 43 |
| [45](orig45.txt) | 538,038,782 | 247,584 | 518 | 4 | 514 | 258 | 25 |

The two sieve columns and the weight exclusions count rotation representatives. The last two columns also identify inverses. The APN members are exactly Gold, Kasami, Welch and Niho up to equivalence. In degrees [41](../dim41/) and [45](../dim45/) this follows by intersecting with the unrestricted lists. For the inverse power $-1$, taking $j=1$ gives weight sum two. The remaining standard family to consider at 45 is Dobbertin, which does not occur in the computed high list. In degree 43, [targets.py](targets.py) subtracts the standard classes and the audit checks a direct derivative collision for every one of the 193 other classes. The polynomial modulus is $X^{43}+X^6+X^4+X^3+1$. As 43 is prime, divisibility into $X^{2^{43}}-X$ and absence of a linear factor certify irreducibility.

**Scope.** The degree-43 result requires the high-divisibility hypothesis. The calculation gives no unrestricted classification there.

## Why every high unit reaches the final list

1. For a unit $d$ the product $dj$ is nonzero modulo $M$ for $0<j<M$. Complementation turns the weight condition into $w(dj\bmod M)\le k+w(j)$. It is invariant under rotation and under inversion by substituting $j'=-dj$. Every filter uses a necessary inequality. Omitting a multiplier can only enlarge the candidate list.
2. Take the least rotation of the binary word for $d$. It starts in zero and ends in one, since otherwise moving a trailing zero to the front gives a smaller word. The prefix generator has a current length $t$ and a period $p\le t$. The next bit must be at least the bit $p$ positions earlier. Indeed, comparison with the shift by $p$ gives $t-p$ equal bits before this comparison. Equality preserves the period, and a larger bit permits the trivial new period $t+1$. These are precisely the two branches allowed by the generator, starting at the single zero. Every least rotation is therefore reached. All 2,048 odd suffixes of length 12 are considered for each prefix.
3. For a filter $j<128$, put $S=12$, $w_0=\lceil\log_2 j\rceil$ and write $d=2^S x+v$. Decompose $xj=2^{n-S}a+2^{w_0}H+b$ with $0\le H<2^{n-S-w_0}$ and $0\le b<2^{w_0}$. Reduce the high term by $2^n\equiv1$. The low sum $b2^S+a+jv$ has at most one carry $c$ out of its $S+w_0$ bits. The upper bits are $H+c$. For top $H$ the filter is skipped, as it is for large $a$. Otherwise this is an exact split with no further wrap. An all-ones product cannot occur for a unit. The precomputed masks track the two possible carries separately. Their index is one plus the allowed low weight, clamped to the empty or full mask outside the possible range.
4. After suffix filtering the ordinary integer tests check the short products, the other weight-two masks and a list of weight-three and weight-four masks. A periodic mask skipped in the generating program never causes a rejection. The auditor evaluates all masks of weights one through four up to rotation on the predicted list. The final inverse test compares exact least rotations. Every extra rotation class has an explicit larger-mask certificate of cost at most $k$ in [exclusions.csv](exclusions.csv). This proves the upper bound. The lower bound uses the general formulas above.

## Replay

Use Python 3.10 or later with assertions for the short audit.

~~~sh
sha256sum -c SHA256SUMS
python3 -B audit.py | cmp - summary.txt
~~~

This checks the recorded lists, arithmetic certificates and 193 collisions. A full replay also requires the unchanged [block.cpp](https://raw.githubusercontent.com/sneurlax/Dobbertin/a74cf04b91f4265846cd7670ce8f6411553bb377/inquiries/babb-orthogonal/work-in-progress/sieve/block.cpp), GCC C++20, OpenMP, Bash, GNU coreutils and x86-64 PCLMUL.

~~~sh
bash replay.sh /path/to/sieve/block.cpp
~~~

The script verifies the external source hash, regenerates the short weight exclusions and collisions and repeats all three prefix searches. The full run can take tens of minutes. A successful short audit alone cannot prove exhaustion.
