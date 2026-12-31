# Removing the cancelled corner at length two

The generic Euler numbers drop slightly for all three tested pairs. Even the smaller vertical value exceeds the threshold in each pair. This calculation gives **no additional exclusion**.

## The projected support

Use the notation of [the Newton calculation](../newton/README.md). For column $j=0,1$ put $w_r=\lfloor rs/2\rfloor$. Slot $k=0,1,2,3$ contributes $c_k=2^{w_{j+k}-w_j}$ to exponent coordinate $(j+k)\bmod 2$. Write $a,b$ for the sums in coordinates 0 and 1 and $u,v$ for the respective minimum slot weights.

The direction-one derivative cancels the all-four product. The other masks $0,\ldots,14$ give the projected exponents by summing just the selected weights. We include mask zero in each list to allow a free constant in the lift, even though the two constants cancel in the special equation. Their convex hull is exactly
$$
 P_j = \left\{(X,Y)\in[0,a]\times[0,b]\ \middle|\
 \frac{a-X}{u}+\frac{b-Y}{v}\ge 1\right\}.
$$
Here $X,Y$ index sites in a single list. Every mask omits a slot, proving containment. Conversely the five vertices
$(0,0),(a,0),(a,b-v),(a-u,b),(0,b)$ all occur. The polynomial in four variables has allowed polytope
$\Delta_j=\operatorname{conv}((P_j,0)\cup(0,P_j))$.

The inequality that the four slot indicators sum to at most three holds before projection. Merging repeated sites does not recover those indicators by dividing by the combined widths. For $j=0,s=7$ the weights are $1,8,128,1024$. Mask 14 yields $(128,1032)$ and hence
$2X/129+2Y/1032>3$, contradicting the naive replacement of the two indicators at a site by identical normalized exponents. The correct cut is $X+Y/8\le257$. Deleting only the lattice corner of the full rectangle would still keep $(129,1031)$, outside this polytope.

## What the number counts

Work with independent generic complex coefficients on all lattice points of the two **pure** copies of $P_j$ with one shared constant in each equation. Let $E$ be the compact support Euler characteristic of the resulting surface after removing one line in each coordinate plane. Here $(-1)^\ell=1$. For the generic cuts use independent lines $y_i=\alpha_i x_i+\beta_i$, and for vertical cuts use independent $x_i=t_i$.

The proof of [Section 2](../newton/README.md) works for these polygons. Their lattice sets are closed under decreasing either coordinate. Thus affine substitution at a generic cut is triangular on the powers from the second list, and setting variables to zero or constants retains every projected monomial. These maps onto the resulting coefficient spaces are surjective, including when the images of the two lists overlap. For each of the finitely many strata the resulting coefficients are therefore generic. The toric Euler formula only uses the convex hull, so the code can project the vertices directly.

For an uncut site the choices both, $x$ only, $y$ only, neither have weights $+1,-1,-1,+1$, combining the torus signs with inclusion-exclusion. A generic cut adds the merged coordinate with weight $+1$ and its deletion with weight $-1$. A vertical cut adds $y$ only with weight $+1$ and neither with weight $-1$, leaving just both with weight $+1$ and $x$ only with weight $-1$. In dimension $d$ the magnitude contributed before these signs is
$$
 \sum_{i=1}^{d-1}
 \binom di^{-1}[z^i]\, d!\operatorname{vol}_d(z\Delta'_0+\Delta'_1)
$$
with the stratum projections $\Delta'_j$. This is zero for $d<2$.

These are exact generic Euler calculations. Applying them as point-count bounds uses the separate geometric arguments for the corresponding cuts. The smaller lift still contains the special equations and the free constants. It also retains the linear $y_i$ in equation $i$ used in the generic vertical projection argument of the Gemini vertical-cut note (slot zero has weight one). No assertion about concentration on the special fiber follows from the volume calculation alone.

## Results and reproduction

| $s$ | Generic full | Generic clipped | Vertical full | Vertical clipped |
|---:|---:|---:|---:|---:|
| 1 | 2277 | 2002 | 2160 | 1908 |
| 3 | 1551150 | 1534840 | 1545480 | 1529304 |
| 7 | 7229692168344 | 7229521919872 | 7229636387712 | 7229466145920 |
| 9 | 23403298326987312 | 23403277848673792 | 23403291577228800 | 23403271098966528 |

| $n$ | $t$ | $s=n-2t$ | $\lfloor\sqrt{2^n}\rfloor$ |
|---:|---:|---:|---:|
| 79 | 36 | 7 | 777472127993 |
| 83 | 38 | 7 | 3109888511975 |
| 107 | 49 | 9 | 12738103345051545 |

Run from this directory.

~~~sh
python3 -B clip.py
python3 -B clip.py --raw
~~~

[The checker](clip.py) tests the polygon inequalities and vertices against the masks, then uses [integer triangulation and rational interpolation](../newton/volume.py). For both cuts the full rectangles independently agree with [the factorial calculation](../newton/check.py) in both objective orders. The first command repeats the clipped calculation with all masks at $s=1$. The optional second command repeats it at every listed offset.
