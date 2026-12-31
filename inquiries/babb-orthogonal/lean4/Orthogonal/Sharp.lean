import Orthogonal.Flips

/-! Exact obstruction for a fiber of the projection to base permutations. -/
namespace Orthogonal
open MulAction Finset
open scoped Classical
noncomputable section

variable {X : Type*} [Fintype X]

def Active (W : Set (X → Bool)) : Prop := ∀ x : X, ∃ w ∈ W, w x = true

def LiftLaw (W : Set (X → Bool)) (p : X → X) (s : X → Bool) : Prop :=
  ∀ w ∈ W, fixCount (signed p (fun i => s i ^^ w i)) ≤ 2

theorem liftLaw_iff_two_counts (W : Set (X → Bool)) (p : X → X) (s : X → Bool) :
    LiftLaw W p s ↔ ∀ w ∈ W, fixCount (signed p (fun i => s i ^^ w i)) = 0 ∨
      fixCount (signed p (fun i => s i ^^ w i)) = 2 := by
  unfold LiftLaw
  refine forall_congr' fun w => forall_congr' fun _ => ?_
  rw [signed_fixed]
  omega

theorem liftLaw_iff_forbidden (W : Set (X → Bool)) (p : X → X) (s : X → Bool) :
    LiftLaw W p s ↔
    ∀ x y : X, x ≠ y → p x = x → p y = y → ∀ w ∈ W, ¬(w x = s x ∧ w y = s y) := by
  constructor
  · intro hl x y hxy hx hy w hw he
    have hbound := hl w hw
    rw [signed_fixed] at hbound
    have hle : (univ.filter fun i => p i = i ∧ (s i ^^ w i) = false).card ≤ 1 := by omega
    exact hxy (card_le_one.mp hle _ (by simp [hx,he.1]) _ (by simp [hy,he.2]))
  · intro h w hw
    rw [signed_fixed]
    suffices (univ.filter fun i => p i = i ∧ (s i ^^ w i) = false).card ≤ 1 by omega
    apply card_le_one.mpr
    intro x hx y hy
    by_contra hxy
    have hm : ∀ a b : Bool, (a ^^ b) = false ↔ a = b := by decide
    simp only [mem_filter, mem_univ, true_and, hm] at hx hy
    exact h x y hxy hx.1 hy.1 w hw ⟨hx.2.symm, hy.2.symm⟩

/-- An additive family with active coordinates permits only opposite signs
within a single class of indistinguishable fixed coordinates. -/
theorem liftLaw_iff_same {W : Set (X → Bool)} (hc : FlipClosed W) (ha : Active W)
    (p : X → X) (s : X → Bool) :
    LiftLaw W p s ↔
    ∀ x y : X, x ≠ y → p x = x → p y = y → same W x y ∧ s x ≠ s y := by
  rw [liftLaw_iff_forbidden]
  constructor
  · intro h x y hxy hx hy
    have he : same W x y := by
      by_contra hn
      unfold same at hn
      push Not at hn
      obtain ⟨w, hw, he⟩ := project_pair hc (ha x) (ha y) hn (s x) (s y)
      exact h x y hxy hx hy w hw he
    refine ⟨he, ?_⟩
    intro hs
    obtain ⟨w, hw, hwx⟩ := ha x
    cases hx' : s x
    · exact h x y hxy hx hy _ (hc w hw w hw) ⟨by simp [hx'], by simp [← hs, hx']⟩
    · exact h x y hxy hx hy w hw
        ⟨hwx.trans hx'.symm, (he w hw).symm.trans (hwx.trans (hx'.symm.trans hs))⟩
  · intro h x y hxy hx hy w hw he
    obtain ⟨heq, hne⟩ := h x y hxy hx hy
    exact hne (he.1.symm.trans ((heq w hw).trans he.2))

def diagonal (X : Type*) : Set (X → Bool) := {w | ∀ x y, w x = w y}

theorem diagonal_iff (p : X → X) (s : X → Bool) :
    LiftLaw (diagonal X) p s ↔
    ∀ x y : X, x ≠ y → p x = x → p y = y → s x ≠ s y := by
  have hc : FlipClosed (diagonal X) := by
    intro u hu v hv x y
    exact congrArg₂ (· ^^ ·) (hu x y) (hv x y)
  have ha : Active (diagonal X) := fun _ => ⟨fun _ => true, fun _ _ => rfl, rfl⟩
  rw [liftLaw_iff_same hc ha]
  exact ⟨fun h x y hxy hx hy => (h x y hxy hx hy).2,
    fun h x y hxy hx hy => ⟨fun w hw => hw x y, h x y hxy hx hy⟩⟩

theorem active_at_most_two {W : Set (X → Bool)} (hc : FlipClosed W) (ha : Active W)
    {p : X → X} {s : X → Bool} (hl : LiftLaw W p s) : fixCount p ≤ 2 := by
  have h := (liftLaw_iff_same hc ha p s).mp hl
  have hinj : Set.InjOn s (fixedSet p) := by
    intro x hx y hy hxy
    by_contra hn
    exact (h x y hn (mem_fixedSet.mp hx) (mem_fixedSet.mp hy)).2 hxy
  have hle := card_le_card_of_injOn s (t := (univ : Finset Bool)) (fun _ _ => mem_univ _) hinj
  rw [card_univ, Fintype.card_bool] at hle
  exact hle

theorem primitive_iff (G : Type*) [Group G] [MulAction G X] [IsPreprimitive G X]
    {W : Set (X → Bool)} (hc : FlipClosed W) (hi : FlipInvariant G W)
    (hd : Nondiagonal W) (p : X → X) (s : X → Bool) :
    LiftLaw W p s ↔ fixCount p ≤ 1 := by
  rw [fixCount, card_le_one, liftLaw_iff_forbidden]
  constructor
  · intro h x hx y hy
    by_contra hxy
    obtain ⟨w, hw, he⟩ := project_pair hc (active_coordinate G hi hd x) (active_coordinate G hi hd y)
      (primitive_separates G hi hd hxy) (s x) (s y)
    exact h x y hxy (mem_fixedSet.mp hx) (mem_fixedSet.mp hy) w hw he
  · intro h x y hxy hx hy
    exact (hxy (h x (mem_fixedSet.mpr hx) y (mem_fixedSet.mpr hy))).elim

end
end Orthogonal
