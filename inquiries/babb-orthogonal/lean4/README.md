# Discrete tests for APN powers in Lean

[Proof companion](formalization.pdf) · [LaTeX](formalization.tex) · [Library](Orthogonal.lean) · [Axiom reports](axioms.txt) · [Finite checks](checks.csv)

The 21 modules in `Orthogonal/` contain **195 theorems and 53 definitions**.
All are in the namespace `Orthogonal`. The toolchain is Lean 4.34.1.
The manifest pins Mathlib v4.34.1 at `d13f23b723b8a846827a245b89c10fc7d3f11612`
and pins the transitive dependencies. No local package paths are required.

## What the proofs cover

| Files | Main declarations and scope |
|---|---|
| [Pairs](Orthogonal/Pairs.lean), [Cosets](Orthogonal/Cosets.lean), [CosetLaw](Orthogonal/CosetLaw.lean) | `twistedBurnside` counts orbits in an invariant subset. `coset_identity` gives the cross-multiplied natural-number version of the ordered-sheet moment. `stable_iff_four` and `coset_halves` prove the exact four-sheet criterion and the two equal bin sizes. |
| [Flips](Orthogonal/Flips.lean), [Sharp](Orthogonal/Sharp.lean), [Alternating](Orthogonal/Alternating.lean) | `same_isBlock`, `project_pair` and `flip_obstruction` identify the coordinate projections. `liftLaw_iff_same` is sharp when all coordinates are active. `diagonal_iff` and `primitive_iff` give the two cases. `alternating_obstruction` rules out the law for a transitive base containing the alternating group in degree at least five with a nonzero invariant kernel, including the nonzero diagonal kernel. |
| [Signed](Orthogonal/Signed.lean), [Triples](Orthogonal/Triples.lean), [Covers](Orthogonal/Covers.lean) | `pair_cancellation` gives an exact test using the two-point stabilizer. `triple_obstruction` forces four fixed sheets for any shift of a sheet-transitive lift of a triply transitive action on at least four letters. `alternating_all_kernels` covers every kernel in degree at least five. `cover_stable` and `alternating_cover_stable` give preserved orbits for normalizing shifts. |
| [Parity](Orthogonal/Parity.lean), [Faithful](Orthogonal/Faithful.lean), [FlipKernel](Orthogonal/FlipKernel.lean), [Small](Orthogonal/Small.lean) | `signed_alternating_test` classifies thin normalizing shifts of transitive signed groups whose projection contains the alternating group, in every degree. `kernel_dichotomy` separates the trivial kernel from the active case. `parity_three_example` realizes the exceptional faithful projection. `signed_zero_iff` and `signed_halves` connect these tests to preserved orbits and the two equal bins. |
| [Digits](Orthogonal/Digits.lean), [Extrema](Orthogonal/Extrema.lean) | `wt_complement_add` uses the sum of ordinary binary digits. `layer_bound_iff` proves the signed inequality, `minLayer_add_maxGain` takes both extrema, and `witness_bound` checks the implication from a supplied mask. The complement gives the least residue of the negative product only when the product residue is nonzero. |
| [Local](Orthogonal/Local.lean) | `apn_iff_card` proves the usual fiber-size definition. `zero_pairs` counts actual two-element sets. `apn_gcd_odd` and `apn_gcd_even` give the necessary gcd, including the extra argument with a nontrivial cube root in even degree. `apn_restrict` works along any field embedding. |
| [Correlations](Orthogonal/Correlations.lean), [Trace](Orthogonal/Trace.lean) | `row_autocorrelation`, `projective_sum` and `row_three` determine two- and three-point correlations of a permutation power from its labeled Walsh row. `traceSign_formula` identifies the character with the trace sign. `trace_repeated` gives the nonnegative integer multiple of the square of the field size when one factor is repeated. `trace_cubic` gives the odd-degree APN cubic moment. |
| [Norm](Orthogonal/Norm.lean), [Trace](Orthogonal/Trace.lean) | `norm_minus_value` and `norm_plus_value` use the actual field norm. `apn_norm_restrict` handles either sign by an integer offset and positive exponent representatives. `dobbertin_restrict` gives the reduction to `r − 2`. `norm_periodic` shifts the twist by the base degree. `even_over_odd_twists` excludes both signs in even relative degree over an odd-degree base. |
| [Positive](Orthogonal/Positive.lean), [AffineNorm](Orthogonal/AffineNorm.lean) | `large_normSlice` and `common_norm` find one large equal-norm class. `positive_mod_large_fiber` and `positive_mod_not_apn` handle all positive representatives of all powers of a norm times a Frobenius power. `norm_plus_not_apn` specializes to the positive twist. `affineByNorm_all_directions` gives a large fiber in every direction for arbitrary additive maps and translations indexed by norm. |

## Two consequences

Call a shift thin when each element of its signed coset fixes at most two
sheets. For a transitive signed group whose projection contains the
alternating group and whose kernel is zero, a normalizing shift is thin
exactly in degree three and in the coset of global reversal.
For a nonzero kernel the four-letter case requires projection onto the
alternating group, an odd projected shift, the constant flip kernel and
opposite signs at each pair of distinct fixed letters. These conditions
suffice. The full table appears on page 4 of the proof companion.

Write `q = 2^m`, `E_j = (q^j − 1)/(q − 1)` and take relative degree
`r ≥ 3`, base degree `m ≥ 1`. For all nonnegative integers `c,s`, the
power with exponent `c E_r + 2^s` has a derivative fiber of size at least
`E_(r−1) + E_(r−2) + 2 ≥ q + 4`. A single norm class works for all
`c,s`. The bound also holds in every nonzero direction for any map that
agrees on each norm class with a separately chosen affine map over the
binary field. The proof in `affineByNorm_collision` chooses two distinct
input pairs before the affine pieces are specified.

The orbit action is an input. The library does not identify geometric monodromy,
prove Stickelberger's valuation formula, settle the labelings of a particular
histogram, or classify the remaining negative norm twists. The binary minimum is
a combinatorial quantity in the Lean statements.

## Reproduction

Use Python 3.10 or later with assertions enabled. Run from this directory.

```sh
sha256sum -c SHA256SUMS
python3 -B verify.py
export PATH="$HOME/.elan/bin:$PATH"
lake build
python3 -B verify.py --live
```

For a fresh checkout, Lake fetches dependencies from the pinned Git revisions.
To use Mathlib's precompiled artifacts before the first build, run the following
after setting `PATH`. The download cache in this command stays under `build/`.

```sh
mkdir -p build/cache
MATHLIB_CACHE_DIR="$PWD/build/cache" lake exe cache get \
  Mathlib.Algebra.BigOperators.Group.Finset.Basic Mathlib.Algebra.BigOperators.Ring.Finset \
  Mathlib.Algebra.CharP.Two Mathlib.Algebra.Group.AddChar Mathlib.Algebra.Ring.GeomSum \
  Mathlib.Data.Finset.Card Mathlib.Data.Finset.Lattice.Fold Mathlib.Data.Int.ModEq \
  Mathlib.Data.Nat.Digits.Defs Mathlib.FieldTheory.Finite.Basic Mathlib.FieldTheory.Finite.Trace \
  Mathlib.GroupTheory.GroupAction.MultipleTransitivity \
  Mathlib.GroupTheory.GroupAction.Primitive Mathlib.GroupTheory.GroupAction.Quotient \
  Mathlib.GroupTheory.SpecificGroups.Alternating Mathlib.GroupTheory.SpecificGroups.Cyclic \
  Mathlib.Order.Interval.Finset.Nat Mathlib.Tactic.Ring
lake build
```

The default Python check uses only the standard library. It replays the finite
tests, compares `checks.csv`, and checks the source inventory against
[Audit.lean](Audit.lean) and the saved dependency report. The `--live` option
also calls `lake build` and `lake env lean Audit.lean`, then checks the dependencies
of all 248 declarations. The only allowed axioms are `propext`, `Classical.choice`
and `Quot.sound`. The live query checks the proof objects themselves.
No compiled modules, external solvers or downloaded package files are tracked.

## Finite checks and record format

Each row of [checks.csv](checks.csv) starts with a tag. The following columns
are exact nonnegative integers in the order given here.

| Tag | Columns after the tag | Range |
|---|---|---|
| `lean` | Theorems, definitions | All 21 project modules |
| `digits` | Complement identities, unit exponent and mask pairs, unit exponents | Binary degrees 2 through 10 |
| `cosets` | Pair count, subgroups, normalizer cosets, transitive cosets, zero stable-orbit cosets, such transitive cosets | All subgroups and normalizer cosets in the signed group on one to three pairs |
| `signed` | Letters, groups, faithful projections, triply transitive projections in degree at least four, cosets, normalizing cosets, thin cosets, normalizing thin cosets | All sheet-transitive subgroups through three letters and seven specified lifts in degrees four to six |
| `flips` | Coordinates, subspaces, active subspaces, tests, nonconstant subspaces with primitive full coordinate stabilizer | All binary subspaces in one to five coordinates. Each active case tests every sign vector and every prescribed fixed subset |
| `field` | Degree, binary modulus, positive exponents, APN powers, APN restrictions to proper subfields | Degrees 1 through 8 and exponents 1 through the field size minus one |
| `correlations` | Degree, unit exponents, three-point tests, cubic checks for APN permutations | Degrees 1 through 5, all permutation powers, both multipliers arbitrary including zero |
| `norm` | Signed twists, even-over-odd exclusions, direct field checks | Relative degrees 3 through 20, base degrees 1 through 12, both signs and shifts 0 through twice the base degree minus one. Direct checks use total degree at most 10 |
| `positive` | Base degree, relative degree, binary modulus, twists, norm value, lower bound, size of the common norm class, inputs x and y, nonzero directions | All pairs with `m ≥ 1`, `r ≥ 3`, `rm ≤ 12`. For each pair, `0 ≤ c < q` and `0 ≤ s < rm` |

The field modulus is encoded in binary, constant coefficient first in the low
bit. The verifier finds the first monic odd polynomial for which the residue
of the variable visits every nonzero residue under powering. This proves
that every nonzero residue is invertible. It checks each derivative direction
for the `field` rows and forms the trace and Walsh sums directly for the
`correlations` rows.

The `cosets` rows cover 110 subgroups and 406 distinct cosets. The `flips`
rows check 168,868 choices of active subspace, sign and fixed set. The
`field` rows cover 502 powers, and the `correlations` rows compare 33,188
three-point sums with independently counted projective directions. These
finite checks provide a separate implementation test.

The `signed` rows enumerate 594 cosets of 28 groups, including all
nonnormalizing shifts modulo left multiplication by the group. The
verifier compares the actual fixed sheets with the two-point sign images
and the alternating tests. In degrees four and five the examples include
the parity lift of the symmetric group and the alternating group with a
constant flip kernel. Degree four adds the full signed group and the
action of SL₂(3) on nonzero vectors paired by negation. The latter has a
thin determinant −1 coset. The split alternating lift has none. Degree
six uses PGL₂(5) on the projective line with the determinant square class
as a constant sign. Its projected action is triply transitive and has
order 120. Every one of its 384 signed cosets fails thinness.

The `positive` rows give 17 simultaneous witnesses for 654 twists.
Field elements are integers in the same low-bit-first polynomial basis
as the modulus. For each row the verifier selects the least norm value
with the largest set of inputs whose translate by one has that same
norm. It checks the full derivative on this set, including the two
distinct pairs represented by x and y. It also checks those pairs
scaled by every nonzero direction for one family of affine pieces,
22,311 directions in total. The piece at norm z is
`t ↦ z t + (z² + α)t² + z³`, where α is the residue of the polynomial
variable. The universal statements use Lean proofs.

## Rebuilding the records and paper

```sh
mkdir -p build
python3 -B verify.py --counts >build/checks.csv
cmp build/checks.csv checks.csv
lake env lean Audit.lean >build/axioms.txt
cmp build/axioms.txt axioms.txt
for pass in 1 2 3; do
  pdflatex -halt-on-error -interaction=nonstopmode -output-directory=build formalization.tex
done
cp build/formalization.pdf formalization.pdf
```

The source suppresses PDF creation dates and trailer IDs. Two consecutive
three-pass builds produced identical bytes with the same TeX installation.
