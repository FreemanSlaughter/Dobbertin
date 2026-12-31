import Orthogonal.Alternating

/-! Signed actions and an exact test using two-point stabilizers. -/
namespace Orthogonal
open Equiv MulAction Finset
open scoped Classical

variable {G X : Type*} [Group G] [MulAction G X]

/-- The sign of a composition is read at the successive starting points. -/
def SignedCocycle (w : G → X → Bool) : Prop :=
  ∀ (g h : G) (i : X), w (g * h) i = (w h i ^^ w g (h • i))

def SheetTransitive (w : G → X → Bool) : Prop :=
  ∀ a b : X × Bool, ∃ g : G, signed (fun i => g • i) (w g) a = b

def shiftSign (w : G → X → Bool) (σ : Perm X) (s : X → Bool) (g : G) (i : X) :=
  s i ^^ w g (σ i)

def shifted (w : G → X → Bool) (σ : Perm X) (s : X → Bool) (g : G) :=
  signed (fun i => g • σ i) (shiftSign w σ s g)

variable {w : G → X → Bool}

theorem shifted_eq (w : G → X → Bool) (σ : Perm X) (s : X → Bool) (g : G) (z : X × Bool) :
    shifted w σ s g z = signed (fun i => g • i) (w g) (signed σ s z) := by
  simp [shifted, signed, shiftSign]

theorem shiftSign_mul (hw : SignedCocycle w) (σ : Perm X) (s : X → Bool)
    (u g : G) {i : X} (hi : g • σ i = i) :
    shiftSign w σ s (u * g) i = (shiftSign w σ s g i ^^ w u i) := by
  simp [shiftSign, hw u g, hi]

theorem sheet_flip (ht : SheetTransitive w) (i : X) :
    ∃ g : G, g • i = i ∧ w g i = true := by
  obtain ⟨g, hg⟩ := ht (i, false) (i, true)
  exact ⟨g, by simpa [signed] using hg⟩

/-- A choice of a lift fixing both base points reduces simultaneous sheet
fixing to one exact membership test in the two-point stabilizer. -/
theorem pair_cancellation (hw : SignedCocycle w) (σ : Perm X) (s : X → Bool)
    {i j : X} {g : G} (hi : g • σ i = i) (hj : g • σ j = j) :
    (∃ v : G, v • σ i = i ∧ v • σ j = j ∧
      shiftSign w σ s v i = false ∧ shiftSign w σ s v j = false) ↔
    ∃ u : G, u • i = i ∧ u • j = j ∧
      w u i = shiftSign w σ s g i ∧ w u j = shiftSign w σ s g j := by
  have hb : ∀ a b : Bool, (a ^^ b) = false ↔ b = a := by decide
  constructor
  · rintro ⟨v, hvi, hvj, svi, svj⟩
    refine ⟨v * g⁻¹, ?_, ?_, ?_, ?_⟩
    · rw [mul_smul, ← hi, inv_smul_smul, hvi]
      exact hi.symm
    · rw [mul_smul, ← hj, inv_smul_smul, hvj]
      exact hj.symm
    · rw [← hb, ← shiftSign_mul hw σ s _ g hi, inv_mul_cancel_right, svi]
    · rw [← hb, ← shiftSign_mul hw σ s _ g hj, inv_mul_cancel_right, svj]
  · rintro ⟨u, hui, huj, sui, suj⟩
    refine ⟨u * g, by rw [mul_smul, hi, hui], by rw [mul_smul, hj, huj], ?_, ?_⟩
    · rw [shiftSign_mul hw σ s _ _ hi, sui, Bool.xor_self]
    · rw [shiftSign_mul hw σ s _ _ hj, suj, Bool.xor_self]

variable [Fintype X]

def ThinShift (w : G → X → Bool) (σ : Perm X) (s : X → Bool) : Prop :=
  ∀ g : G, fixCount (shifted w σ s g) ≤ 2

theorem thin_shift_iff (w : G → X → Bool) (σ : Perm X) (s : X → Bool) :
    ThinShift w σ s ↔ ∀ i j : X, i ≠ j → ¬∃ v : G,
      v • σ i = i ∧ v • σ j = j ∧
      shiftSign w σ s v i = false ∧ shiftSign w σ s v j = false := by
  constructor
  · rintro h i j hij ⟨v, hi, hj, si, sj⟩
    have hc := h v
    rw [shifted, signed_fixed] at hc
    have hone : (univ.filter (fun k => v • σ k = k ∧ shiftSign w σ s v k = false)).card ≤ 1 :=
      by omega
    exact hij (card_le_one.mp hone _ (by simp [hi, si]) _ (by simp [hj, sj]))
  · intro h v
    rw [shifted, signed_fixed]
    suffices (univ.filter (fun k => v • σ k = k ∧ shiftSign w σ s v k = false)).card ≤ 1 by
      omega
    apply card_le_one.mpr
    intro i hi j hj
    by_contra hij
    exact h i j hij ⟨v, (mem_filter.mp hi).2.1, (mem_filter.mp hj).2.1,
      (mem_filter.mp hi).2.2, (mem_filter.mp hj).2.2⟩

theorem thin_shift_iff_stabilizer (hw : SignedCocycle w) (σ : Perm X) (s : X → Bool) :
    ThinShift w σ s ↔ ∀ i j : X, i ≠ j → ∀ g : G, g • σ i = i → g • σ j = j →
      ¬∃ u : G, u • i = i ∧ u • j = j ∧
        w u i = shiftSign w σ s g i ∧ w u j = shiftSign w σ s g j := by
  rw [thin_shift_iff]
  constructor
  · intro h i j hij g hi hj
    exact mt (pair_cancellation hw σ s hi hj).mpr (h i j hij)
  · rintro h i j hij ⟨v, hi, hj, si, sj⟩
    exact h i j hij v hi hj ((pair_cancellation hw σ s hi hj).mp ⟨v, hi, hj, si, sj⟩)

/-- A simultaneous flip in each pointwise two-letter stabilizer suffices.
The flip need not belong to the kernel of the base action. -/
theorem simultaneous_at_most_two (hw : SignedCocycle w)
    (hflip : ∀ i j : X, i ≠ j → ∃ u : G, u • i = i ∧ u • j = j ∧
      w u i = true ∧ w u j = true)
    {σ : Perm X} {s : X → Bool} (hl : ThinShift w σ s) (g : G) :
    fixCount (fun i => g • σ i) ≤ 2 := by
  have hinj : Set.InjOn (shiftSign w σ s g) (fixedSet (fun i => g • σ i)) := by
    intro i hi j hj he
    have hgi : g • σ i = i := mem_fixedSet.mp hi
    have hgj : g • σ j = j := mem_fixedSet.mp hj
    by_contra hij
    cases hs : shiftSign w σ s g i with
    | false =>
      exact (thin_shift_iff w σ s).mp hl i j hij ⟨g, hgi, hgj, hs, he.symm.trans hs⟩
    | true =>
      obtain ⟨u, hui, huj, sui, suj⟩ := hflip i j hij
      exact (thin_shift_iff_stabilizer hw σ s).mp hl i j hij g hgi hgj
        ⟨u, hui, huj, sui.trans hs.symm, suj.trans (hs.symm.trans he)⟩
  have hle := card_le_card_of_injOn _ (t := (univ : Finset Bool)) (fun _ _ => mem_univ _) hinj
  rw [card_univ, Fintype.card_bool] at hle
  exact hle

end Orthogonal
