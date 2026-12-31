# A sharper bound using separate polynomials in the two lists

This note refines the [cyclic trace estimate](../geometry/flags.md). It gives **six further exclusions** in [bounds.csv](bounds.csv). The inputs in each row are the same short relation $(\ell,s)$ and the same special fiber as in the derivative chart there. Here the degree bound remembers that each equation is a sum of a polynomial in the $x$ list and a polynomial in the $y$ list. There is no term involving both.

The argument for review has two parts. First, an affine point count reduces the problem to Euler characteristics of generic complex complete intersections. Then a volume calculation gives those Euler characteristics using only determinants and factorials.

## 1. The affine chart and the comparison to characteristic zero

Index the $\ell$ coordinate pairs by the order of the progression, just as in the [cyclic estimate](../geometry/flags.md). In this note the **columns** of $A$ index the equations, and the rows index coordinate pairs. Put $w_j=\lfloor js/\ell\rfloor$ and
$$
 A_{ij}=\sum_{\substack{0\le k<4\\j+k\equiv i\bmod\ell}} 2^{w_{j+k}-w_j}.
$$
Let $B_j=\prod_i[0,A_{ij}]$. The support of equation $j$ is contained in the union of the two boxes
$$
 B_j\times\{0\},\quad\{0\}\times B_j
$$
in exponent space, since the direction-one derivatives on the two lists are equated. Allow independent coefficients on all pure monomials in these boxes, with a single constant term. Let $Y_{\mathbb C}$ be a generic system of this kind over $\mathbb C$, and remove independently generic affine lines, one in each coordinate plane. Write $V$ for the product of the complements and put
$$
 E=(-1)^\ell\chi_c(Y_{\mathbb C}\cap V).
$$

**Claim.** The bound $E^2<2^n$ suffices for failure of APN under the hypotheses of the affine variant of the cyclic estimate.

The only extra step required by that variant is comparison of middle ranks to the generic system in characteristic zero. We give details because generic systems of sparse polynomials in characteristic two may have inseparable faces. The Euler formula for complex tori will be used only in characteristic zero.

Write $Y$ for the original affine chart. Use a prime $\lambda\ne2$ for cohomology. For each independently generic affine line $J_i$ and the ambient affine product, take the cone of the Gysin map
$$
 \Lambda_{J_i}(-1)[-2]\longrightarrow\Lambda .
$$
Here the subscript denotes the sheaf supported on the inverse image of that line under the projection to the corresponding plane. The tensor product $K$ of the cones restricts on each fiber to the ambient derived direct image from $V$, by purity for a smooth divisor and the product formula. Pull the product back to the complete intersection. The concentration argument in the affine variant gives compactly supported cohomology only in degree $\ell$, on both the original chart and the complex generic system. In particular the complex middle dimension is $E$, by inclusion-exclusion. The same concentration holds with field coefficients $\mathbb F_\lambda$ by affine vanishing, or one may take a sufficiently large $\lambda$ on the complex side using finite constructibility and comparison.

We compare the **original** middle rank directly with $E$. The argument follows the affine proof of [Wan and Zhang, Variant 3.5](https://arxiv.org/pdf/2501.12623v1#page=15), with a filtered coefficient complex. See the [referee note](../../review/geometry.md) for the details and references. Start with the algebraic closure of the field generated over $\mathbb F_2$ by the generic line parameters. Its Witt vectors give a strictly henselian trait $S$. Lift the normalized line parameters and all allowed equation coefficients to algebraically independent elements over $\mathbb Q$ with the prescribed residues. The residue field is countable and each residue class is uncountable. The algebraic closure of the fraction field embeds into $\mathbb C$. The localization boundary of the Kummer class of each affine linear form gives the map defining its cone over $S$. The classes restrict to the Gysin generators on both smooth ambient fibers. This avoids any base change assertion for direct image at infinity.

Take $\Lambda=\mathbb F_\lambda$. Let $f:\mathcal Y\to S$ be the affine lifted complete intersection. In the trait perversity of [Illusie, §§2.0–2.1](https://doi.org/10.1007/s00229-003-0407-z), the ambient shifted sheaf $\Lambda[2\ell+1]$ is perverse. For any principal closed immersion $a$ with complementary affine open $b$, localization gives
$$
 a_*a^*P[-1]\longrightarrow b_!b^*P\longrightarrow P\longrightarrow a_*a^*P .
$$
Thus $a^*[-1]$ preserves the lower perverse bound zero by affine vanishing and duality. Cutting by the $\ell$ equations and $|I|$ line equations gives this lower bound for the constant sheaf of each intersection shifted by $\ell+1-|I|$. These are the graded pieces of $K|_{\mathcal Y}[\ell+1]$, up to twists and closed pushforward. Hence $F=Rf_!(K|_{\mathcal Y}[\ell+1])$ has perverse degrees at least zero, using affineness of $f$. No flatness of auxiliary intersections is needed.

Write $s,\eta$ for the closed and generic points and $G_\eta$ for the absolute Galois group of the generic field. Localization, the costalk bound at $s$ and the ordinary lower bound $-1$ on the geometric generic stalk give
$$
 H^{-1}(F_s)\hookrightarrow H^{-1}(F_{\bar\eta})^{G_\eta}
 \hookrightarrow H^{-1}(F_{\bar\eta}).
$$
Indeed in degree $-1$ only ordinary invariants of the lowest term contribute to derived invariants. Compact-support base change identifies the outer terms with middle cohomology. The integral Kummer cones and coefficient sequence bound the special rational rank by the finite-coefficient dimension. On the complex side concentration and comparison give dimension $E$. This proves the claim using the affine trace argument with the original middle rank throughout.

## 2. From Euler characteristics to volumes

For an intersection with a subset of the lines substitute $y_i=a_i x_i+b_i$ at those sites, with $a_i\ne0$. Call these sites merged. Stratify the remaining affine coordinates, including the merged variables, into zero and nonzero coordinates. The Newton polytopes on a torus stratum are obtained by identifying exponent coordinates at each merged site (adding the two exponents) and deleting zero coordinates. Indeed the affine substitution in each box is triangular, spanning the full range of powers, and restricting a variable to zero keeps the entire projection because the boxes are downward closed. The specialized equations have independent generic coefficients on the union of the resulting boxes. The Euler formula depends only on their convex hulls. For clarity, although a convex hull may contain other lattice points, generic sections on our smaller support are still nondegenerate on each torus face. The monomial systems on each face are base-point free on the torus. Bertini in characteristic zero applied to every face and subset of rows gives the required transversality, including empty intersections.

For a torus of dimension $d$ with the resulting polytopes $\Delta_j$, Khovanskii's formula for nondegenerate systems [as in Esterov and Takeuchi, Theorem 2.4](https://doi.org/10.1017/nmj.2017.8) gives
$$
 (-1)^{d-\ell}\chi_c =
 \sum_{\substack{m_j\ge1\\\sum_j m_j=d}}
 \operatorname{MV}(\Delta_0[m_0],\ldots,\Delta_{\ell-1}[m_{\ell-1}]).
$$
Use lattice-normalized mixed volumes. Equivalently take the **ordinary Euclidean** volume polynomial of $\sum_j \lambda_j\Delta_j$, discard monomials missing any $\lambda_j$, and replace each $\lambda_j^a$ by $a!$. This follows from the multinomial formula for volume. The operation is integration against $\prod_j e^{-\lambda_j}d\lambda_j$ on the positive orthant after applying in each coordinate the identity minus evaluation at zero.

After inclusion-exclusion for the lines, multiplication by $(-1)^\ell$ and stratification, the sign on this mixed-volume sum is $(-1)^z$ where $z$ is the number of variables set to zero **after** the merges. Indeed $d=2\ell-\#\text{merges}-z$.

## 3. Volume by allocating a budget between the two boxes

Fix $\lambda_j>0$. The unmerged coordinates $(p_i,q_i)$ of a point in the Minkowski sum lie in intervals
$$
 0\le p_i\le X_i=(Au)_i,\qquad
 0\le q_i\le Y_i=(Av)_i,\qquad
 u_j+v_j=\lambda_j,\qquad u_j,v_j\ge0 .
$$
The point belongs to the sum exactly when some such allocation exists. In fact each summand $\lambda_j\Delta_j$ is the union over $0\le u_j\le\lambda_j$ of the product of boxes of scales $u_j,v_j$. Summing the intervals at fixed allocations is coordinatewise. At a deleted coordinate omit the corresponding constraint. At a merged site use one interval of width $X_i+Y_i=(A\lambda)_i$, independent of the allocation.

The boxes for different allocations overlap. To count volume only once, assign each point the feasible $u$ maximizing $\delta\cdot u$ with a fixed generic objective. The program uses powers of $2^{80}$ in increasing order, or in decreasing order for a second calculation. The nonzero tests below certify all genericity actually needed.

Except on sets of measure zero the maximizing vertex has the following description.

* A set $J$ of coordinates of $u$ is free of the box endpoints. The others are zero or $\lambda_j$.
* There is a set $I$ of $|J|$ distinct unmerged sites with one tight coordinate constraint each. Both tight at the same site would imply $p_i+q_i=(A\lambda)_i$, a null set. Extra active constraints impose further equalities on independent point coordinates, also null sets. The matrix $A_{I,J}$ is nonsingular.
* Solve $A_{I,J}^{\mathsf T}\gamma=\delta_J$. For $\gamma_i>0$ the tight constraint is $q_i=Y_i$, and for $\gamma_i<0$ it is $p_i=X_i$. At $j\notin J$ put $u_j=\lambda_j$ for positive $\delta_j-\sum_{i\in I}\gamma_i A_{ij}$ and zero otherwise.

These signs express the objective as a strictly positive combination of the active outward normals. This also proves the converse. Any point constructed with these tight constraints and satisfying the remaining intervals has the indicated maximizing allocation. The algorithm checks every multiplier and reduced cost for nonvanishing. The empty minor is included. All coordinates retained in our applications have positive width for an interior allocation before optimization.

The absolute Jacobian from $u_J$ to the tight point coordinates is $|\det A_{I,J}|$. Integrate each remaining interval by multiplying by its width. One can now sum all strata before doing the integrations. At an inactive site, keeping or omitting the two coordinates gives $(X_i-1)(Y_i-1)$. The merged alternative adds $X_i+Y_i-1$. Their sum is simply $X_iY_i$. At an active site the tight coordinate must remain, so merging is impossible. The opposite coordinate can stay or be omitted. Consequently for a given minor the integrand in the volume polynomial after summing strata is
$$
 |\det A_{I,J}|\,
 \prod_{i\notin I}X_iY_i
 \prod_{i\in I,\ \gamma_i>0}(X_i-1)
 \prod_{i\in I,\ \gamma_i<0}(Y_i-1).
$$
Integrate over $0\le u_j\le\lambda_j$ for $j\in J$, with the other values fixed as above. This gives a polynomial valid on positive scales, hence by continuity also at zero scales.

## 4. Evaluating the integral exactly

Apply the factorial operation from Section 2. For a free $j$, integration over $u_j$ already kills evaluation at $\lambda_j=0$. Under the further integration in $\lambda_j$, change variables to independent $u_j,v_j\ge0$ with weight $e^{-u_j-v_j}$. Thus powers $u_j^a v_j^b$ contribute $a!b!$, even if one or both exponents vanish. At a fixed endpoint the surviving variable equals $\lambda_j$, and it must occur at least once because the evaluation at zero is subtracted. All other appearances of that column on the opposite side vanish.

This separates the integrals into one polynomial in the $u$ variables and one in the $v$ variables. In [check.py](check.py), `moments` expands the selected linear forms, recording the exact set of variables used and multiplying the coefficient by $k$ on the $k$th occurrence of each column. The routine `integral` accounts for the constant terms $-1$ at active sites. Finally multiply the two integrals by the absolute determinant and sum over all nonsingular square minors. All calculations use integers, including the sign decisions by Cramer's rule.

| $n$ | $t$ | $\ell$ | $s$ | $E$ |
|---:|---:|---:|---:|---:|
| 83 | 9 | 9 | 2 | 2,830,094,761,160 |
| 83 | 10 | 8 | 3 | 2,627,955,001,982 |
| 101 | 28 | 7 | 6 | 1,397,102,850,628,296 |
| 107 | 10 | 11 | 3 | 6,858,093,744,598,394 |
| 107 | 47 | 9 | 5 | 8,626,215,225,676,574 |
| 113 | 51 | 11 | 4 | 90,777,145,346,865,738 |

The final checks are $E^2<2^n$ and $\ell t\equiv\pm s\bmod n$. To reproduce the table run

~~~sh
python3 -B check.py
python3 -B check.py --reverse
~~~

The second command changes the optimizing objective, so the individual cell contributions can change while the sum stays fixed. As a separate check, a diagonal matrix with entries $a_i$ corresponds to independent plane curves with one line removed. The program checks the product $\prod_i a_i(a_i-1)$ in these examples. These arithmetic checks do not prove the sheaf-theoretic specialization or the geometric component assertions.

## 5. Independent checks and limits of the generic lines

The [two-site check](volume.py) computes the same Euler numbers without optimizing any allocation. It forms the Minkowski sums directly from vertices, triangulates the convex hull incrementally and computes normalized volumes by coning each boundary simplex to the origin. At each insertion a strictly visible boundary simplex is removed. The ridges appearing exactly once among the removed simplices form the boundary of the visible portion and are joined to the new point. All orientation tests use integer determinants.

On a stratum of dimension $d$, interpolation at $z=0,\ldots,d$ gives the normalized volume polynomial of $z\Delta_0+\Delta_1$. By homogeneity the coefficient of $z^i$ is the mixed volume with multiplicities $i,d-i$ times $\binom di$. Divide by that binomial coefficient and sum over $0<i<d$, then combine strata with their signs. Six instances check the formula against both objective orders, including matrices with zero entries.

The following three cases exceed the generic-line threshold. The [vertical cuts](../followup/) resolve all three. For each displayed relation the bound would have to drop to the last column or below. In particular, replacing the cyclic estimate by the separate-box calculation for $(127,11)$ reduces the coefficient from 40,511,358,360,391,537,978 but still leaves a gap of about 25 percent of the new value.

| $n$ | $t$ | $\ell$ | $s$ | $E$ | $\lfloor\sqrt{2^n}\rfloor$ |
|---:|---:|---:|---:|---:|---:|
| 83 | 25 | 10 | 1 | 3,426,158,170,138 | 3,109,888,511,975 |
| 83 | 35 | 7 | 4 | 3,442,667,359,814 | 3,109,888,511,975 |
| 127 | 11 | 12 | 5 | 17,312,546,290,465,277,692 | 13,043,817,825,332,782,212 |

The second command is optional and takes several minutes.

~~~sh
python3 -B volume.py
python3 -B check.py --open
~~~
