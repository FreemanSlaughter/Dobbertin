import Orthogonal.Covers

/-! The parity lift, with a faithful base action and sharp threshold at degree four. -/
namespace Orthogonal
open Equiv Equiv.Perm MulAction Finset
open scoped Classical

variable {G X : Type*} [Group G] [MulAction G X]

theorem sheet_transitive_iff [IsPretransitive G X] {w : G → X → Bool}
    (hw : SignedCocycle w) : SheetTransitive w ↔
    ∀ i : X, ∃ g : G, g • i = i ∧ w g i = true := by
  refine ⟨sheet_flip, ?_⟩
  rintro hf ⟨i, a⟩ ⟨j, b⟩
  obtain ⟨g, hg⟩ := exists_smul_eq G i j
  by_cases he : (a ^^ w g i) = b
  · exact ⟨g, by simp [signed, hg, he]⟩
  obtain ⟨u, hu, hs⟩ := hf j
  have hb : (a ^^ (w g i ^^ true)) = b :=
    (show ∀ a c b : Bool, (a ^^ c) ≠ b → (a ^^ (c ^^ true)) = b by decide) a _ b he
  exact ⟨u * g, Prod.ext (by change (u * g) • i = j; rw [mul_smul, hg, hu])
    (by change (a ^^ w (u * g) i) = b; rw [hw, hg, hs, hb])⟩

variable [Fintype X] [DecidableEq X]

def paritySign (p : Perm X) (_i : X) : Bool := decide (sign p = -1)

theorem parity_cocycle : SignedCocycle (paritySign (X := X)) := by
  intro g h i
  rw [paritySign, paritySign, paritySign, sign_mul]
  rcases Int.units_eq_one_or (sign g) with hg | hg <;>
    rcases Int.units_eq_one_or (sign h) with hh | hh <;> rw [hg, hh] <;> decide

omit [Fintype X] [DecidableEq X] in
theorem permutation_kernel : Function.Injective (toPermHom (Perm X) X) := by
  intro p q hpq
  exact hpq

theorem parity_transitive (hn : 3 ≤ Fintype.card X) :
    SheetTransitive (paritySign (X := X)) := by
  rw [sheet_transitive_iff parity_cocycle]
  intro i
  obtain ⟨j, hj⟩ := Fintype.exists_ne_of_one_lt_card (by omega) i
  have hs : ({i, j} : Finset X).card < (univ : Finset X).card := by
    rw [card_pair hj.symm, card_univ]
    exact hn
  obtain ⟨k, _, hk⟩ := exists_mem_notMem_of_card_lt_card hs
  simp only [mem_insert, mem_singleton, not_or] at hk
  refine ⟨swap j k, swap_apply_of_ne_of_ne hj.symm (Ne.symm hk.1), ?_⟩
  simp [paritySign, sign_swap (Ne.symm hk.2)]

/-- A global reversal after the parity lift fixes sheets only above fixed
letters of odd permutations. -/
theorem parity_reversal (p : Perm X) :
    fixCount (shifted paritySign 1 (fun _ => true) p) =
      if sign p = -1 then fixCount p * 2 else 0 := by
  rw [shifted, signed_fixed]
  by_cases hp : sign p = -1 <;>
    simp [shiftSign, paritySign, hp, fixCount, fixedSet]
  exact congrArg Finset.card (by ext i; simp)

theorem parity_reversal_bound (p : Perm X) :
    fixCount (shifted paritySign 1 (fun _ => true) p) ≤ (Fintype.card X - 2) * 2 := by
  rw [parity_reversal]
  split_ifs with hp
  · have hn : p ≠ 1 := by
      intro h
      rw [h, map_one] at hp
      exact (by decide : (1 : ℤˣ) ≠ -1) hp
    have hs := two_le_card_support_of_ne_one hn
    rw [perm_fixed_complement]
    omega
  · exact Nat.zero_le _

theorem parity_reversal_max (hn : 2 ≤ Fintype.card X) :
    ∃ p : Perm X, fixCount (shifted paritySign 1 (fun _ => true) p) =
      (Fintype.card X - 2) * 2 := by
  have : Nontrivial X := Fintype.one_lt_card_iff_nontrivial.mp hn
  obtain ⟨x, y, hxy⟩ := exists_pair_ne X
  refine ⟨swap x y, ?_⟩
  rw [parity_reversal, ite_eq_left (sign_swap hxy), perm_fixed_complement, card_support_swap hxy]

/-- In degree three the zero-kernel parity action satisfies the law after reversal. -/
theorem parity_thin_iff (hn : 3 ≤ Fintype.card X) :
    ThinShift (paritySign (X := X)) 1 (fun _ => true) ↔ Fintype.card X = 3 := by
  constructor
  · intro h
    obtain ⟨p, hp⟩ := parity_reversal_max (show 2 ≤ Fintype.card X by omega)
    have hb := h p
    omega
  · intro h p
    have hb := parity_reversal_bound p
    omega

/-- From degree four even an arbitrary signed shift fails. -/
theorem parity_obstruction (hn : 4 ≤ Fintype.card X) (σ : Perm X) (s : X → Bool) :
    ∃ p : Perm X, 4 ≤ fixCount (shifted paritySign σ s p) := by
  have := Equiv.Perm.isMultiplyPretransitive X 3
  exact triple_obstruction hn parity_cocycle (parity_transitive (by omega)) σ s

end Orthogonal
