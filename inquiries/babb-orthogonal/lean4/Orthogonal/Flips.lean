import Orthogonal.Cosets

/-! Binary flip kernels, invariant blocks, and independent choices on two pairs. -/
namespace Orthogonal
open MulAction Finset
open scoped Classical Pointwise
noncomputable section

variable {X : Type*} (G : Type*) [Group G] [MulAction G X]

/-- Closure under binary addition is expressed pointwise. -/
def FlipClosed (W : Set (X → Bool)) : Prop :=
  ∀ u ∈ W, ∀ v ∈ W, (fun x => u x ^^ v x) ∈ W

def FlipInvariant (W : Set (X → Bool)) : Prop :=
  ∀ (g : G) (w : X → Bool), w ∈ W → (fun x => w (g • x)) ∈ W

def Nondiagonal (W : Set (X → Bool)) : Prop :=
  ∃ w ∈ W, ∃ x y : X, w x ≠ w y

def same (W : Set (X → Bool)) (x y : X) : Prop := ∀ w ∈ W, w x = w y

theorem same_equivalence (W : Set (X → Bool)) : Equivalence (same W) :=
  ⟨fun _ _ _ => rfl, fun h w hw => (h w hw).symm,
    fun h k w hw => (h w hw).trans (k w hw)⟩

theorem same_smul {W : Set (X → Bool)} (hi : FlipInvariant G W) (g : G) (x y : X) :
    same W (g • x) (g • y) ↔ same W x y := by
  have aux (a : G) (u v : X) (h : same W u v) : same W (a • u) (a • v) :=
    fun w hw => h _ (hi a w hw)
  refine ⟨fun h => ?_, aux g x y⟩
  simpa using aux g⁻¹ (g • x) (g • y) h

/-- The common-coordinate equivalence classes are blocks, with no primitivity
hypothesis and no lower bound on the size of the base. -/
theorem same_isBlock {W : Set (X → Bool)} (hi : FlipInvariant G W) (x : X) :
    IsBlock G {y : X | same W x y} := by
  apply isBlock_iff_smul_eq_of_mem.mpr
  intro g a ha hga
  have he := same_equivalence W
  have h : same W x (g • x) :=
    he.trans hga (he.symm ((same_smul G hi g x a).mpr ha))
  ext z
  rw [Set.mem_smul_set_iff_inv_smul_mem]
  change same W x (g⁻¹ • z) ↔ same W x z
  rw [← same_smul G hi g x (g⁻¹ • z), smul_inv_smul]
  exact ⟨he.trans h, he.trans (he.symm h)⟩

theorem primitive_separates [IsPreprimitive G X] {W : Set (X → Bool)}
    (hi : FlipInvariant G W) (hd : Nondiagonal W) {x y : X} (hxy : x ≠ y) :
    ∃ w ∈ W, w x ≠ w y := by
  have hb := IsPreprimitive.isTrivialBlock_of_isBlock (same_isBlock G hi x)
  have he := same_equivalence W
  by_contra! h
  rcases hb with hb | hb
  · exact hxy (hb (he.refl x) h)
  · obtain ⟨w, hw, i, j, hij⟩ := hd
    have heq (u : X) : same W x u := Set.eq_univ_iff_forall.mp hb u
    exact hij ((heq i w hw).symm.trans (heq j w hw))

theorem active_coordinate [IsPretransitive G X] {W : Set (X → Bool)}
    (hi : FlipInvariant G W) (hd : Nondiagonal W) (x : X) :
    ∃ w ∈ W, w x = true := by
  obtain ⟨w, hw, i, j, hij⟩ := hd
  obtain ⟨z, hz⟩ : ∃ z : X, w z = true := by
    cases hi' : w i with
    | true => exact ⟨i, hi'⟩
    | false =>
      refine ⟨j, ?_⟩
      cases hj' : w j
      · exact (hij (hi'.trans hj'.symm)).elim
      · rfl
  obtain ⟨g, hg⟩ := exists_smul_eq G x z
  exact ⟨_, hi g w hw, by simp [hg, hz]⟩

/-- One separating mask and two nonzero coordinate projections give the full
two-coordinate projection over the binary field. -/
theorem project_pair {W : Set (X → Bool)} (hc : FlipClosed W) {x y : X}
    (hx : ∃ w ∈ W, w x = true) (hy : ∃ w ∈ W, w y = true)
    (hxy : ∃ w ∈ W, w x ≠ w y) (a b : Bool) :
    ∃ w ∈ W, w x = a ∧ w y = b := by
  obtain ⟨u, hu, hux⟩ := hx
  obtain ⟨v, hv, hvy⟩ := hy
  obtain ⟨w, hw, hwxy⟩ := hxy
  have units : ∃ i ∈ W, ∃ j ∈ W, i x = true ∧ i y = false ∧ j x = false ∧ j y = true := by
    cases hwi : w x <;> cases hwj : w y
    · exact (hwxy (hwi.trans hwj.symm)).elim
    · cases hui : u y
      · exact ⟨u, hu, w, hw, hux, hui, hwi, hwj⟩
      · exact ⟨_, hc u hu w hw, w, hw, by simp [hux, hwi], by simp [hui, hwj], hwi, hwj⟩
    · cases hvi : v x
      · exact ⟨w, hw, v, hv, hwi, hwj, hvi, hvy⟩
      · exact ⟨w, hw, _, hc v hv w hw, hwi, hwj, by simp [hvi, hwi], by simp [hvy, hwj]⟩
    · exact (hwxy (hwi.trans hwj.symm)).elim
  obtain ⟨i, hi, j, hj, hix, hiy, hjx, hjy⟩ := units
  cases a <;> cases b
  · exact ⟨_, hc i hi i hi, by simp, by simp⟩
  · exact ⟨j, hj, hjx, hjy⟩
  · exact ⟨i, hi, hix, hiy⟩
  · exact ⟨_, hc i hi j hj, by simp [hix, hjx], by simp [hiy, hjy]⟩

def signed (p : X → X) (s : X → Bool) (z : X × Bool) : X × Bool :=
  (p z.1, z.2 ^^ s z.1)

theorem signed_fixed [Fintype X] (p : X → X) (s : X → Bool) :
    fixCount (signed p s) =
      (univ.filter fun x => p x = x ∧ s x = false).card * 2 := by
  have he : fixedSet (signed p s) =
      (univ.filter fun x => p x = x ∧ s x = false) ×ˢ (univ : Finset Bool) := by
    ext ⟨x, b⟩
    cases b <;> cases h : s x <;> simp [signed, h]
  rw [fixCount, he, card_product, card_univ, Fintype.card_bool]

theorem flip_obstruction [Fintype X] (p : X → X) (s : X → Bool)
    {W : Set (X → Bool)} {x y : X} (hxy : x ≠ y)
    (hx : p x = x) (hy : p y = y)
    (hp : ∀ a b : Bool, ∃ w ∈ W, w x = a ∧ w y = b) :
    ∃ w ∈ W, 4 ≤ fixCount (signed p (fun i => s i ^^ w i)) := by
  obtain ⟨w, hw, hwx, hwy⟩ := hp (s x) (s y)
  refine ⟨w, hw, ?_⟩
  rw [signed_fixed]
  have hsubset : ({x,y} : Finset X) ⊆
      (univ.filter fun i => p i = i ∧ (s i ^^ w i) = false) := by
    simp [Finset.insert_subset_iff, hx, hy, hwx, hwy]
  have h := card_le_card hsubset
  rw [card_pair hxy] at h
  omega

theorem primitive_obstruction [Fintype X] [IsPreprimitive G X]
    {W : Set (X → Bool)} (hc : FlipClosed W) (hi : FlipInvariant G W)
    (hd : Nondiagonal W) (p : X → X) (s : X → Bool)
    {x y : X} (hxy : x ≠ y) (hx : p x = x) (hy : p y = y) :
    ∃ w ∈ W, 4 ≤ fixCount (signed p (fun i => s i ^^ w i)) :=
  flip_obstruction p s hxy hx hy
    (project_pair hc (active_coordinate G hi hd x) (active_coordinate G hi hd y)
      (primitive_separates G hi hd hxy))

end
end Orthogonal
