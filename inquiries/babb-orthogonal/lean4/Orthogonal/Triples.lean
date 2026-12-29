import Orthogonal.Signed
import Mathlib.GroupTheory.GroupAction.MultipleTransitivity

/-! An obstruction for every sheet-transitive lift of a triply transitive action. -/
namespace Orthogonal
open Equiv MulAction Finset
open scoped Classical

variable {G X : Type*} [Group G] [MulAction G X]

def tripleEmb {x y z : X} (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z) : Fin 3 ↪ X where
  toFun i := if i = 0 then x else if i = 1 then y else z
  inj' := by
    intro a b h
    fin_cases a <;> fin_cases b <;> simp [hxy, hxz, hyz, hxy.symm, hxz.symm, hyz.symm] at h ⊢

theorem triple_transport (G : Type*) [Group G] [MulAction G X]
    [IsMultiplyPretransitive G X 3] {i j k x y z : X}
    (hij : i ≠ j) (hik : i ≠ k) (hjk : j ≠ k)
    (hxy : x ≠ y) (hxz : x ≠ z) (hyz : y ≠ z) :
    ∃ g : G, g • i = x ∧ g • j = y ∧ g • k = z := by
  obtain ⟨g, hg⟩ := exists_smul_eq G (tripleEmb hij hik hjk) (tripleEmb hxy hxz hyz)
  have ha (a : Fin 3) := congrArg (fun e : Fin 3 ↪ X => e a) hg
  exact ⟨g, ha 0, ha 1, ha 2⟩

variable {w : G → X → Bool}

/-- Comparing two transports of the same ordered pair turns opposite signs
at its first endpoint into a flip fixing both endpoints. -/
theorem opposite_transport (hw : SignedCocycle w) {i j : X} {u v : G}
    (hui : u • i = i) (hvi : v • i = i) (he : u • j = v • j) (hne : w u i ≠ w v i) :
    ∃ a : G, a • i = i ∧ a • j = j ∧ w a i = true := by
  have hi : (u⁻¹ * v) • i = i := by rw [mul_smul, hvi, ← hui, inv_smul_smul, hui]
  refine ⟨u⁻¹ * v, hi, by rw [mul_smul, ← he, inv_smul_smul], ?_⟩
  have hh := hw u (u⁻¹ * v) i
  rw [mul_inv_cancel_left, hi] at hh
  apply Bool.eq_true_of_not_eq_false
  intro hs
  rw [hs, Bool.false_xor] at hh
  exact hne hh.symm

variable [Fintype X]

theorem outside_triple (hn : 4 ≤ Fintype.card X) (i j k : X) :
    ∃ l : X, i ≠ l ∧ j ≠ l ∧ k ≠ l := by
  have hs : ({i, j, k} : Finset X).card < (univ : Finset X).card := by
    have h₁ := card_insert_le i ({j, k} : Finset X)
    have h₂ := card_insert_le j ({k} : Finset X)
    rw [card_singleton] at h₂
    rw [card_univ]
    omega
  obtain ⟨l, _, hl⟩ := exists_mem_notMem_of_card_lt_card hs
  simp only [mem_insert, mem_singleton, not_or] at hl
  exact ⟨l, Ne.symm hl.1, Ne.symm hl.2.1, Ne.symm hl.2.2⟩

/-- Start with any flip above i. If it moves j to k, use a fourth letter
and two transports in the point stabilizer of i. -/
theorem triple_endpoint [IsMultiplyPretransitive G X 3] (hn : 4 ≤ Fintype.card X)
    (hw : SignedCocycle w) (ht : SheetTransitive w) {i j : X} (hij : i ≠ j) :
    ∃ a : G, a • i = i ∧ a • j = j ∧ w a i = true := by
  obtain ⟨h, hi, hs⟩ := sheet_flip ht i
  by_cases hj : h • j = j
  · exact ⟨h, hi, hj, hs⟩
  have hik : i ≠ h • j := fun he => hij (smul_left_cancel h (hi.trans he))
  obtain ⟨l, hil, hjl, hkl⟩ := outside_triple hn i j (h • j)
  obtain ⟨u, ui, uj, uk⟩ := triple_transport G hij hik (Ne.symm hj) hij hil hjl
  obtain ⟨v, vi, vj, vk⟩ := triple_transport G hij hik (Ne.symm hj) hik hil hkl
  cases us : w u i with
  | true => exact ⟨u, ui, uj, us⟩
  | false =>
    cases vs : w v i with
    | false => exact opposite_transport hw hi vi vj.symm (by simp [hs, vs])
    | true =>
      exact opposite_transport hw (u := u * h) (v := v * h)
        (by rw [mul_smul, hi, ui]) (by rw [mul_smul, hi, vi])
        (by rw [mul_smul, mul_smul, uk, vk])
        (by rw [hw, hw v h, hi, hs, us, vs]; decide)

/-- Surjectivity on both endpoints implies the simultaneous flip.
No independence of the two characters is needed. -/
theorem triple_simultaneous [IsMultiplyPretransitive G X 3] (hn : 4 ≤ Fintype.card X)
    (hw : SignedCocycle w) (ht : SheetTransitive w) {i j : X} (hij : i ≠ j) :
    ∃ a : G, a • i = i ∧ a • j = j ∧ w a i = true ∧ w a j = true := by
  obtain ⟨u, ui, uj, us⟩ := triple_endpoint hn hw ht hij
  obtain ⟨v, vj, vi, vs⟩ := triple_endpoint hn hw ht hij.symm
  cases hu : w u j with
  | true => exact ⟨u, ui, uj, us, hu⟩
  | false =>
    cases hv : w v i with
    | true => exact ⟨v, vi, vj, hv, vs⟩
    | false =>
      exact ⟨u * v, by rw [mul_smul, vi, ui], by rw [mul_smul, vj, uj],
        by rw [hw, vi, hv, us]; rfl, by rw [hw, vj, vs, hu]; rfl⟩

theorem triple_fixed (G : Type*) [Group G] [MulAction G X]
    [IsMultiplyPretransitive G X 3] (hn : 4 ≤ Fintype.card X) (σ : Perm X) :
    ∃ g : G, 3 ≤ fixCount (fun i => g • σ i) := by
  have : Nontrivial X := Fintype.one_lt_card_iff_nontrivial.mp (by omega)
  obtain ⟨i, j, hij⟩ := exists_pair_ne X
  obtain ⟨k, hik, hjk, _⟩ := outside_triple hn i j j
  obtain ⟨g, hi, hj, hk⟩ := triple_transport G (σ.injective.ne hij) (σ.injective.ne hik)
    (σ.injective.ne hjk) hij hik hjk
  have hs : ({i, j, k} : Finset X) ⊆ fixedSet (fun i => g • σ i) := by
    simp [insert_subset_iff, hi, hj, hk]
  have hc := card_le_card hs
  rw [card_insert_of_notMem (by simp [hij, hik]), card_pair hjk] at hc
  exact ⟨g, hc⟩

/-- No kernel assumption and no normalization condition on the shift. -/
theorem triple_obstruction [IsMultiplyPretransitive G X 3] (hn : 4 ≤ Fintype.card X)
    (hw : SignedCocycle w) (ht : SheetTransitive w) (σ : Perm X) (s : X → Bool) :
    ∃ g : G, 4 ≤ fixCount (shifted w σ s g) := by
  by_contra! h
  have hl : ThinShift w σ s := by
    intro g
    have hg := h g
    rw [shifted, signed_fixed] at hg ⊢
    omega
  obtain ⟨g, hg⟩ := triple_fixed G hn σ
  have hh := simultaneous_at_most_two hw (fun _ _ hij => triple_simultaneous hn hw ht hij) hl g
  omega

variable [DecidableEq X]

theorem alternating_triples (hn : 5 ≤ Fintype.card X)
    (hG : alternatingGroup X ≤ (toPermHom G X).range) :
    IsMultiplyPretransitive G X 3 := by
  have := alternatingGroup.isMultiplyPretransitive X
  have : IsMultiplyPretransitive (alternatingGroup X) X 3 :=
    isMultiplyPretransitive_of_le (n := Nat.card X - 2)
      (by rw [Nat.card_eq_fintype_card]; omega) (Nat.sub_le _ _)
  rw [isMultiplyPretransitive_iff]
  intro x y
  obtain ⟨p, hp⟩ := exists_smul_eq (alternatingGroup X) x y
  obtain ⟨g, hg⟩ := MonoidHom.mem_range.mp (hG p.property)
  refine ⟨g, ?_⟩
  rw [← hp]
  ext i
  exact congrArg (fun e : Perm X => e (x i)) hg

theorem alternating_all_kernels (hn : 5 ≤ Fintype.card X)
    (hG : alternatingGroup X ≤ (toPermHom G X).range)
    (hw : SignedCocycle w) (ht : SheetTransitive w) (σ : Perm X) (s : X → Bool) :
    ∃ g : G, 4 ≤ fixCount (shifted w σ s g) := by
  have := alternating_triples hn hG
  exact triple_obstruction (by omega) hw ht σ s

end Orthogonal
