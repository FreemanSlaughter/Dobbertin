import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Card

/-! A common two-to-one lemma for reversal of sheets and translation by a direction. -/
namespace Orthogonal
open Finset
open scoped Classical
noncomputable section

variable {X : Type*}

def pairOf (ρ : X → X) (x : X) : Finset X := {x, ρ x}

theorem pairOf_eq {ρ : X → X} (hi : Function.Involutive ρ) {x y : X} :
    pairOf ρ y = pairOf ρ x ↔ y = x ∨ y = ρ x := by
  constructor
  · intro h
    have : y ∈ pairOf ρ x := by rw [← h]; simp [pairOf]
    simpa [pairOf] using this
  · rintro (rfl | rfl)
    · rfl
    · rw [pairOf, pairOf, hi, pair_comm]

theorem card_by_involution (S : Finset X) (ρ : X → X) (hi : Function.Involutive ρ)
    (hn : ∀ x, ρ x ≠ x) (hs : ∀ x ∈ S, ρ x ∈ S) :
    S.card = (S.image (pairOf ρ)).card * 2 := by
  rw [card_eq_sum_card_image (pairOf ρ)]
  trans ∑ _z ∈ S.image (pairOf ρ), (2 : ℕ)
  · refine sum_congr rfl fun z hz => ?_
    obtain ⟨x, hx, rfl⟩ := mem_image.mp hz
    apply card_eq_two.mpr
    refine ⟨x, ρ x, (hn x).symm, ?_⟩
    ext y
    simp only [mem_filter, pairOf_eq hi, mem_insert, mem_singleton]
    refine and_iff_right_of_imp ?_
    rintro (rfl | rfl)
    · exact hx
    · exact hs _ hx
  · simp only [sum_const, nsmul_eq_mul, Nat.cast_id]

end
end Orthogonal
