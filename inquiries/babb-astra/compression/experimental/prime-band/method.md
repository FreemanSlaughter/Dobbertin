# The inequalities checked in this package

The underlying incidence and trace criterion is that of Babb and
Gemini's [fourth-moment paper at 115bc3a](https://git.cypherstack.com/math-research/dobbertin/src/commit/115bc3af62d97c01ed85bb54343a91bc32fcd05e/inquiries/babb-gemini/quartic-dyadic/dyadic.tex).
In its notation, a compression has multiplier $e$ and ordered numerator
support $U$. The sufficient arithmetic condition is $C(W)^2<2^p$, where
$C(W)$ is the coefficient of the squared product of the variables in
$$
 \prod_i\sum_{m\ge1}\left(\sum_j W_{ij}z_j\right)^m.
$$
This coefficient bounds a selected cohomological trace under the
hypotheses in that paper. The arithmetic verifiers here establish the
strict inequalities. The geometric application retains those hypotheses
and its exceptional Kasami support.

## Individual radii and group extraction

Truncate each row to degree at most two in each variable. With four
column slots the row polynomial is
$$
 H(y)=\sum_{\nu\in\{0,1,2\}^4,\ |\nu|>0}
            \frac{|\nu|!}{\prod_j\nu_j!}y^\nu.
$$
Substitute $z_j=\rho_j\zeta_j$, with positive radii and independent
unit-circle phases. Each phase occurs in at most four rows. Finner's
inequality bounds the coefficient by the product of fourth norms,
divided by $\prod_j\rho_j^2$.

For selected columns combine their four incident rows and extract the
coefficient of that phase to degree two exactly. The row sets must be
disjoint. In every grouped record the twelve ordered nonzero differences
in $U$ are distinct modulo $e$. Thus the other twelve columns in each
group are distinct, with none selected. The verifier checks these
conditions before multiplying the four row tensors.

Write a row as $\sum_{a=0}^2\zeta^aP_a$. Its 81 tensor entries are
$\mathbb E(P_aP_b\overline{P_cP_d})$ over the other three phases,
including their assigned weights. The group norm is the coefficient of
$x_1^2x_2^2x_3^2x_4^2$ in the product of its four tensors. The verifier
forms these coefficients by integer convolution. For radii with common
denominator $D$, the unweighted strict comparison is
$$
 \prod_G \text{integer moment}_G
       <2^{2p}D^{24e}\prod_j R_j^8,\qquad \rho_j=R_j/D.
$$
The row normalization has denominator $D^{32}$ in the fourth moment.
The additional $D^{8e}$ from the radii explains the exponent $24e$.

## Phase weights with exact Taylor majorants

Assign a rational number $\gamma$ to every remaining column occurrence,
with sum zero at each column. Insert $\exp(\gamma\operatorname{Re}\zeta)$
in that occurrence's fourth moment. Their product is one. The selected
columns carry zero weights. Replace each nonzero weight by its degree-40
Taylor polynomial plus $2^{-64}$. For $|\gamma|\le3$ the absolute
remainder is at most
$$
             32\cdot3^{41}/41!<2^{-64}.
$$
This follows from $\exp(3)<32$. The replacement is a positive
pointwise majorant, so Finner's bound remains valid. Only Fourier
coefficients through index four affect the integrals. The program
computes them over a common integer denominator and checks the final
strict inequality after clearing it.

Three records instead assign two rational numbers per occurrence and
use $\exp(\gamma_1\cos\theta+\gamma_2\cos2\theta)$. Each harmonic has
sum zero at each column. The checker requires
$|\gamma_1|+|\gamma_2|\le4$ and uses
$$
             128\cdot4^{41}/41!<2^{-64}.
$$
The finite Laurent polynomial is integrated exactly. Negative Fourier
coefficients are retained in the integer contractions.

When coincident column residues are merged, their lengths are added.
If a phase occurs in three rows, Finner uses the third norm and Cauchy's
inequality gives
$\mathbb E|H|^3\le\sqrt{\mathbb E|H|^2\mathbb E|H|^4}$.
This yields a comparison for $C(W)^6$ with denominator
$\prod_j\rho_j^{12}$. The merged-column checker computes the second
and fourth moments as integer polynomials. It uses the actual number
of distinct column residues.

## Scalar products and the finite cover

For the scalar records put $\theta=2^{1/e}$ and use
$\rho_i=q\theta^i$, with rational $q>0$. Then
$$
             \prod_i\rho_i^8=q^{8e}2^{4(e-1)}.
$$
The denominator is exact. Group the offsets of a row by their column
residues. A fourth moment is a sum of at most 15 powers of
$q\theta^i$. The checker finds an upper enclosure for $\theta$ on a
48-bit rational grid by integer powers and ceiling division. It bounds
all coefficients from above, evaluates each row, clears denominators,
and verifies the product inequality. Powers of two are cancelled
before the large integer products are formed. The radii chosen in the
search are stored as exact rational numbers in the CSV.

The cover checker adapts Babb and Gemini's independent bit-set verifier
at `115bc3a`. The original source has SHA-256
`6ecebc2dc9abcaaf3bbc5289ccbc0041d62899643d5b90802779e7c61dc5bb78`.
It uses 1447 as its lower target and stops the finite interval at 1471.
It retains the exact rounding table and six-distance interval tests.
Normalization after a largest circular gap, with both signs tested,
covers every support of four distinct positions. The constants in this
cover use the uniform moment estimate proved in the cited paper.

The resulting finite-band statement leaves one possible orbit of
supports in degree 1459. Babb and Gemini's later
[prime-sharpening theorem at 58f789e](https://git.cypherstack.com/math-research/dobbertin/src/commit/58f789e0dadae38ac347c80126b31afd5d0dbaa0/inquiries/babb-gemini/quartic-prime-sharpening/README.md)
handles every prime above 1439, including this orbit. The present
calculation records an alternative bound and its precise stopping point.
