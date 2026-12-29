import Orthogonal.Sharp
import Mathlib.GroupTheory.SpecificGroups.Alternating

/-! Alternating projections with a nonzero invariant kernel. -/
namespace Orthogonal
open Equiv Equiv.Perm MulAction Finset
open scoped Classical

variable {X : Type*} [Fintype X]

omit [Fintype X] in
theorem active_of_nonzero (G : Type*) [Group G] [MulAction G X] [IsPretransitive G X]
    {W : Set (X → Bool)} (hi : FlipInvariant G W)
    (h : ∃ w ∈ W, ∃ x, w x = true) : Active W := by
  obtain ⟨w, hw, x, hx⟩ := h
  intro y
  obtain ⟨g, hg⟩ := exists_smul_eq G y x
  exact ⟨_, hi g w hw, by simp [hg,hx]⟩

variable [DecidableEq X]

theorem perm_fixed_complement (p : Perm X) :
    fixCount p = Fintype.card X - p.support.card := by
  have he : fixedSet p = p.supportᶜ := by
    ext x
    rw [mem_fixedSet, mem_compl, notMem_support]
  rw [fixCount, he, card_compl]

/-- Every coset containing an alternating coset has a representative
moving at most two letters. -/
theorem alternating_coset {G : Subgroup (Perm X)} (hG : alternatingGroup X ≤ G)
    (σ : Perm X) : ∃ g ∈ G, Fintype.card X - 2 ≤ fixCount (g * σ : Perm X) := by
  rcases Int.units_eq_one_or (sign σ) with he | ho
  · refine ⟨σ⁻¹, hG (mem_alternatingGroup.mpr (by rw [sign_inv, he])), ?_⟩
    rw [inv_mul_cancel, perm_fixed_complement, support_one, card_empty]
    omega
  · have hn : Nontrivial X := by
      by_contra! hs
      have hσ : σ = 1 := Subsingleton.elim _ _
      rw [hσ, map_one] at ho
      exact (by decide : (1 : ℤˣ) ≠ -1) ho
    obtain ⟨x, y, hxy⟩ := exists_pair_ne X
    refine ⟨swap x y * σ⁻¹, hG (mem_alternatingGroup.mpr ?_), ?_⟩
    · rw [sign_mul, sign_inv, ho, sign_swap hxy, Int.units_mul_self]
    · rw [mul_assoc, inv_mul_cancel, mul_one, perm_fixed_complement, card_support_swap hxy]

/-- In degree at least five, no choice of one sign vector over each
permutation in the base coset works, even for the nonzero diagonal kernel. -/
theorem alternating_obstruction {G : Subgroup (Perm X)} [IsPretransitive G X]
    (hG : alternatingGroup X ≤ G) (hn : 5 ≤ Fintype.card X)
    {W : Set (X → Bool)} (hc : FlipClosed W) (hi : FlipInvariant G W)
    (hnz : ∃ w ∈ W, ∃ x, w x = true) (σ : Perm X) (s : G → X → Bool) :
    ∃ g : G, ∃ w ∈ W, 4 ≤ fixCount (signed (g.val * σ : Perm X)
      (fun i => s g i ^^ w i)) := by
  obtain ⟨g, hg, hfix⟩ := alternating_coset hG σ
  let a : G := ⟨g,hg⟩
  refine ⟨a, ?_⟩
  by_contra! h
  have hl : LiftLaw W (a.val * σ : Perm X) (s a) := by
    rw [liftLaw_iff_two_counts]
    intro w hw
    have hh := h w hw
    rw [signed_fixed] at hh ⊢
    omega
  have hfix' : Fintype.card X - 2 ≤ fixCount (a.val * σ : Perm X) := hfix
  have := active_at_most_two hc (active_of_nonzero G hi hnz) hl
  omega

end Orthogonal
