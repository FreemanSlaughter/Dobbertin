# Referee note on the affine trace and the Witt lift

I reviewed [the two-line argument](../progressions/geometry/flags.md)
and the geometric steps in [the Newton estimate](../progressions/newton/README.md).
I find the specialization bound valid, conditional on the cited geometric
component and dimension inputs. This review does not establish those inputs
or certify the computation of all the allocation integrals.

There are three changes I recommend for publication.

1. State the mixed-characteristic comparison for the affine coefficient
   complex explicitly. [Wan and Zhang, Variant 3.5, p. 15](https://arxiv.org/pdf/2501.12623v1#page=15)
   is a guide to the proof. Its statement treats constant coefficients
   and does not explicitly assume affineness, which its Artin-vanishing
   argument uses. The map here is affine.
2. In the specialization injection show the inertia invariants.
   The closed stalk of the generic direct image is computed by derived
   invariants. Only its lowest possible degree is needed.
3. For the torus formula use the nondegenerate-system version of
   Khovanskii's theorem. The sparse equations after cutting and setting
   coordinates to zero need not range over *all* lattice monomials of
   their convex hulls. A surjectivity argument below supplies the
   precise genericity needed.

## The cohomology group being bounded

Let $m=\ell$ be the cycle length, $\lambda$ an odd coefficient prime,
$X=(\mathbb P^2)^m$, $U=(\mathbb A^2)^m$, and
$u:U\hookrightarrow X$. Choose one independently generic line $J_i$
in each factor. Let $v:V\hookrightarrow X$ be the product of the
line complements. On $U$ write $L=(Rv_*\Lambda)|_U$.
For the closed immersion $i:Y\hookrightarrow U$ of the derivative
chart, the relevant group is
$$
 H_c^m(Y,i^*L).
$$
Here $L$ is formed in the ambient space before pullback to $Y$.
A direct image taken intrinsically on a singular fiber can give a
different object. The numerical Euler characteristic of the open
complement arises from inclusion-exclusion.

### Concentration over a field

Use $\Lambda=\mathbb Q_\lambda$ or $\mathbb F_\lambda$.
Take $S$ to be a point or a smooth parameter curve over an
algebraically closed field of characteristic different from $\lambda$.
Write $p:X\times S\to S$. The two opens are pulled back from $X$.
For perverse $P$ on $X\times S$ independent of the $J_i$,
$$
 Rp_*\big(P\otimes u_!\Lambda\otimes Rv_*\Lambda\big)
 \quad\text{is perverse.} \tag{1}
$$
The lines at infinity defining $u$ can be fixed throughout.
For either $M=P$ or $M=u_!u^*P$ the morphism
$$
 M\otimes Rv_*\Lambda\longrightarrow Rv_*v^*M
$$
is an isomorphism at the geometric generic line parameters.
In fact, introduce the product of the dual planes as parameter space.
Over a coordinate chart on $X$, a change of frame in each factor
takes the point there to a fixed point. In the resulting parameter
coordinates the universal open inclusion is an identity times
a fixed open immersion in the parameter factors. The claimed
isomorphism on this chart follows from Künneth for exterior
products, also obtained by dualizing the compact-support formula.
The sheaf $M$ is pulled back from the unchanged base of the chart.
Pass to geometric generic parameters using
[Deligne, SGA 4½, *Théorèmes de finitude*, Theorem 1.9(ii)](https://publications.ias.edu/book/export/html/378).
For adic coefficients one can do this at every finite level for the
integral complexes here. The geometric generic point is in every
dense open used at those levels.

Consequently the tensor in (1) is both
$u_!u^*Rv_*v^*P$ and $Rv_*v^*u_!u^*P$. The immersions are
quasi-finite affine, so these extension functors are perverse exact.
Since $p$ is proper and $pu,pv$ are affine, applying $R(pu)_!$
in the first expression gives perverse degrees $\ge0$, while
$R(pv)_*$ in the second gives degrees $\le0$.
See [BBD, *Faisceaux pervers*, 4.1.1–4.1.3](https://www.numdam.org/item/AST_1982__100__1_0.pdf#page=104).
For finite field coefficients the same proof uses the torsion
affine theorem of SGA 4, XIV, 3.1, and Verdier duality over a
coefficient field. For equidimensional complete intersections the
shifted constant sheaf is perverse, including for finite coefficients
([Illusie, Corollary 1.4](https://doi.org/10.1007/s00229-003-0407-z)).
With $S$ a point and $P=u_!i_*\Lambda_Y[m]$, (1) is exactly the
required concentration. For the projective case use the closed
pushforward of the shifted constant sheaf of $W$ instead.

For the equal-characteristic pencil in the two-line argument,
apply (1) to the shifted total space over the parameter curve.
The degree $-1$ stalk at the special parameter injects into the
generic stalk by the costalk calculation below on the strict
henselization. Proper base change applies to $p$ after extending
by zero. There is no invocation of proper base change for the
nonproper pencil itself.

## A direct comparison over the trait

Take the algebraic closure $k$ of the field generated over
$\mathbb F_2$ by the independent special line coefficients.
It is countable, algebraically closed and perfect.
The Witt ring $W(k)$ is a complete strictly henselian discrete
valuation ring with uniformizer $2$. Each residue class has the
cardinality of the continuum. Choose lifts of the normalized line
parameters and all independent equation coefficients, including
those with prescribed zero residue, successively outside the
algebraic closure of the countable field generated by earlier
choices over $\mathbb Q$. The leading coefficient fixed to one
in each normalized line is excluded from these choices. The lifted
parameters are jointly algebraically independent over $\mathbb Q$.
The algebraic closure of the fraction field embeds into $\mathbb C$
by the transcendence basis criterion. Thus the complex tuple satisfies
the required geometric genericity over $\overline{\mathbb Q}$.

Write $S=\operatorname{Spec}W(k)$, $\mathcal U=\mathbb A_S^{2m}$,
$\mathcal Y\subset\mathcal U$ for the lifted zero locus, and
$f:\mathcal Y\to S$ for its affine structure map.
Let $\Lambda=\mathbb F_\lambda$. For a lifted affine linear form $g_i$
cutting out $\mathcal J_i$, take the localization boundary of
its Kummer class
$$
 [g_i]\in H^1(\mathcal U-\mathcal J_i,\mu_\lambda)
 \longmapsto H^2_{\mathcal J_i}(\mathcal U,\mu_\lambda).
$$
By adjunction the latter class gives
$\Lambda_{\mathcal J_i}(-1)[-2]\to\Lambda_{\mathcal U}$,
where closed pushforward is implicit. The formation of this
particular class is compatible with restriction to each geometric
fiber by naturality of the Kummer and localization sequences.
On a smooth geometric fiber of the **ambient** affine product
it generates the local purity group, since a defining linear
coordinate has valuation one at its divisor. The cone therefore
identifies fiberwise with the derived direct image from the
single-line complement. See
[Milne, *Lectures on Étale Cohomology*, Theorem 16.1 and Corollary 16.2](https://jmilne.org/math/CourseNotes/LEC210.pdf#page=105).
The tensor product of these cones has fiberwise restriction $L$
by Künneth. Pull back this tensor product to $\mathcal Y$ and
call it $\mathcal K$. Its construction requires no assertion that
a direct image from an open commutes with reduction modulo two.

### The perverse lower bound suffices

Use the trait perversity of
[Illusie, *Perversité et variation*, §§2.0–2.1, Theorem 2.4 and Corollary 2.7](https://doi.org/10.1007/s00229-003-0407-z).
The dimension function is the usual one on the special fiber and is
increased by one on the generic fiber. The coefficient prime is
invertible on the henselian trait. The objects and maps here are
constructible with finite coefficients on schemes of finite type
over that trait. Gabber's affine theorem on the trait gives the
upper perverse bound for $Rh_*$ for affine $h$, hence by duality
the lower bound for $Rh_!$.

The localization triangle at a principal equation with closed
inclusion $a$ and complementary affine open $b$ gives
$$
 a_*a^*P[-1]\longrightarrow b_!b^*P\longrightarrow P
 \longrightarrow a_*a^*P .
$$
If $P$ has perverse degrees $\ge0$, so does $a^*P[-1]$.
Indeed both middle terms have that lower bound and $a_*$ is
perverse exact and reflects the bound. Start with
$\Lambda_{\mathcal U}[2m+1]$, which is perverse by smoothness
and Corollary 2.7. Apply this observation to the $m$ equations
and then the specified $|I|$ line cuts. We obtain
$$
 \Lambda_{\mathcal Y_I}[m+1-|I|]\in{}^pD^{\ge0},\qquad
 \mathcal Y_I=\mathcal Y\cap\bigcap_{i\in I}\mathcal J_i .
$$
The graded terms of $\mathcal K[m+1]$ are precisely the closed
pushforwards of these complexes, twisted by $(-|I|)$.
Each cone contributes a shift of $-1$ on its supported piece,
because the source in degree two is shifted by $[1]$ in the cone.
The lower bound is closed under extensions. In particular
$$
 F=Rf_!\big(\mathcal K[m+1]\big)\in{}^pD^{\ge0}(S).
$$
This proof avoids any flatness requirement on the auxiliary
intersections.

The flatness argument in the draft also works for the line cuts
actually used. For any fixed point of the special fiber each
independent line imposes one condition in its own parameter
plane. The incidence dimension bounds the geometric generic
intersection by $m-|I|$ if nonempty. Each of its components has
the reverse lower bound by the number of equations. In the
geometric generic fiber one may fix the lines and use the free
constant coefficients of the rows in the same argument. At a
special point, the uniformizer followed by the equations and line
cuts is a regular sequence in the ambient regular local ring by
the height criterion. Permuting this sequence puts the uniformizer
last and proves flatness there. At generic points the ordinary
complete intersection criterion applies. This verifies the stronger
perversity route of the draft. These dimension assertions apply
to the line cuts alone. They are unnecessary for the later
coordinate-zero strata.

### The injection and the coefficient change

Let $s$ be the closed point and $\eta$ the generic point, with
inclusions $a,b$. The lower bound on $F$ implies
$H^{-1}(a^!F)=0$ and $F_{\bar\eta}$ has ordinary degrees $\ge-1$.
The localization triangle and strict henselianity give
$$
 H^{-1}(a^*F)
 \hookrightarrow H^{-1}(a^*Rb_* b^*F)
 =H^{-1}(F_{\bar\eta})^{G_\eta}
 \hookrightarrow H^{-1}(F_{\bar\eta}).
$$
The equality follows from the spectral sequence for derived
Galois invariants. In total degree $-1$ only the invariants
in degree $-1$ survive. Compact-support base change converts
the outer groups into the two degree-$m$ groups with the pulled
back coefficient complexes. This proves the desired comparison
for finite coefficients.

On the special fiber the same cones exist integrally by compatible
Kummer classes at levels $\lambda^r$. Their reduction gives the
finite-coefficient cones and their rationalization the adic cones.
Compactly supported integral cohomology is finitely generated, also
seen from the finite filtration by constant-coefficient pieces.
The coefficient sequence injects the reduction of degree-$m$
integral cohomology into degree-$m$ finite cohomology. Its dimension
therefore bounds the rational rank from above. On the complex
side (1) with finite coefficients gives concentration, and compact
support comparison with complex topology gives the ordinary
integer Euler characteristic for the alternating dimension.
One may use any fixed odd $\lambda$ with that torsion form of (1).
Alternatively, using (1) only rationally, choose $\lambda$ avoiding
the torsion of the integral topological cone complex on the fixed
complex fiber. A finite triangulation adapted to the subvarieties
and the Kummer description of the Gysin generators give the same
rank comparison in that formulation.

## Merges, omitted variables and the Euler formula

On the complex fiber let $I$ index the actual line cuts in
inclusion-exclusion. The graded terms show that
$$
 \chi_c(Y_{\mathbb C},L|_{Y_{\mathbb C}})
 =\sum_I(-1)^{|I|}\chi_c\left(Y_{\mathbb C}\cap\bigcap_{i\in I}J_i\right)
 =\chi_c(Y_{\mathbb C}\cap V).
$$
No equality of the individual cohomology groups with the groups of
the open complement has been used.

For $i\in I$ solve $y_i=a_i x_i+b_i$ with $a_i,b_i\ne0$.
The retained coordinate is $x_i$. There are precisely two
strata at this merged site, given by $x_i=0$ and $x_i\ne0$.
The first forces $y_i=b_i$. The second **includes** the point
$x_i=-b_i/a_i$ where $y_i=0$. There is no additional puncture.
For $i\notin I$, $x_i$ and $y_i$ are independent, giving four
zero/nonzero possibilities. If $z$ retained variables are set
to zero the torus dimension is $d=2m-|I|-z$.

For each row consider the linear span of the full two boxes of
pure monomials, with one common constant basis vector. On a fixed
stratum the specialization map from this space onto the span of
the two projected boxes is surjective.

* In the $x$ box set discarded exponents to zero to obtain any
  surviving monomial.
* In the $y$ box take exponent zero at each discarded variable,
  including each merged site with $x_i=0$. On a surviving merged
  variable the polynomials $(a_i x_i+b_i)^j$ for $0\le j\le A_{ij'}$
  form a triangular basis with diagonal $a_i^j$ for row $j'$.
  The tensor product of these basis changes is invertible.
* The image of the sum of the two spans is the sum of the images.
  Repeated monomials after projection occur once in the target
  basis. In particular, only one constant coefficient is required.

Thus genericity holds on the resulting support separately on each
stratum. Independence **between** strata is unnecessary. There are
finitely many strata, rows and face choices. The simultaneous
conditions are an intersection of dense opens. The sum of the two
exponents at a merged site describes the highest power for a
monomial under the substitution. Lower powers produced by the
translation are already in the projected box. For a deleted
coordinate the projection rule is valid because the full boxes
are downward closed.

For each common face direction, the corresponding face
polynomials have independent generic coefficients on their actual
supports. On the torus each monomial is nowhere zero, so their
universal zero incidence is smooth over the torus, cut out by
independent linear conditions in the coefficient factors.
Generic smoothness in characteristic zero then gives transversality
or emptiness for that face system. This includes the full faces.
If $d<m$ the generic intersection is empty by dimension. A row
specializing to a nonzero constant also makes the intersection
empty, with zero mixed volume because its polytope is a point.

For the remaining strata apply
[Esterov and Takeuchi, Definition 2.2, Definition 2.3 and Theorem 2.4](https://doi.org/10.1017/nmj.2017.8).
This formulation of Khovanskii's Euler theorem uses nondegeneracy
for the actual Laurent polynomials and allows lower-dimensional
individual polytopes. It avoids a possible ambiguity in applying
[Wan and Zhang, Theorem 5.4.1](https://arxiv.org/pdf/2501.12623v1#page=32)
to subspaces of their full lattice-point systems. No weak Lefschetz
claim for arbitrarily small polytopes is needed.

One can also see the polynomial expression by taking a smooth
complete toric refinement of the normal fans, further refining
with a full-dimensional polytope if necessary. The vertex monomials
provide a nonvanishing section on each torus orbit of every associated
line bundle. General equations therefore meet the orbit strata
transversely. For divisor classes $D_j$ of the rows, adjunction
and inclusion-exclusion over the toric boundary give
$\int\prod_j D_j/(1+D_j)$, since the tangent Chern factors
$\prod_{\rho}(1+D_\rho)$ cancel the boundary factors.
The top intersection numbers are the lattice-normalized mixed
volumes. This gives the same formula even though the coefficient
span may omit interior lattice points.

Finally $\chi_c=\chi$ for a smooth complex complete intersection by
Poincaré duality in even real dimension. Its Euler sign is
$(-1)^{d-m}$, so the combined sign after multiplying by $(-1)^m$
and applying line inclusion-exclusion is $(-1)^z$. At an inactive
site this gives
$$
 (X_i-1)(Y_i-1)+(X_i+Y_i-1)=X_iY_i.
$$
An active site has one surviving, unmerged tight coordinate, and
only the opposite coordinate can be deleted. The resulting factor
is its width minus one. The constant $-1$ is a signed contribution
from another stratum, even when a width vanishes on an endpoint
cell. The integration therefore agrees with the sign convention
in the draft.

## Scope of the conclusion

Let $R$ be the special-fiber rational middle rank before any
smoothing. The proof gives $R\le E$ directly. There is no need to
assert $A_{\rm aff}\le E$ for a separately chosen characteristic-two
generic deformation. The last part of the cyclic trace proof
already bounds the lower trace by $R\sqrt q$. In particular the
all-line term is purely of size $q$ on eigenvalues. Each Kummer
generator pulls back by the exponent of its coordinate Frobenius,
their product is $q$, and the finite point and exterior signs
supply roots of unity. Hence the stated strict test $E^2<q$ follows
with the three stable affine components.

The remaining dependencies are the cited dimension and component
proofs, the cyclic eigenvalue comparison and the numerical mixed
volume computation. The trait argument alone places no restriction
on the three cases for which the computed bound is too large.
