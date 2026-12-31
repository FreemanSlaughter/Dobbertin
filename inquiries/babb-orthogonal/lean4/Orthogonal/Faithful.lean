import Orthogonal.Parity

/-! Small degrees and the complete thin-shift test for a faithful alternating projection. -/
namespace Orthogonal
open Equiv Equiv.Perm MulAction Finset
open scoped Classical

variable {G X : Type*} [Group G] [MulAction G X] {w : G → X → Bool}

theorem sign_one (hw : SignedCocycle w) (i : X) : w 1 i = false := by
  have hh := hw 1 1 i
  rwa [one_mul, one_smul, Bool.xor_self] at hh

@[instance_reducible] def signedAction (hw : SignedCocycle w) : MulAction G (X × Bool) where
  smul g := signed (fun i => g • i) (w g)
  one_smul z := by
    change signed (fun i : X => (1 : G) • i) (w 1) z = z
    simp [signed, sign_one hw]
  mul_smul g h z := by
    change signed (fun i : X => (g * h) • i) (w (g * h)) z =
      signed (fun i => g • i) (w g) (signed (fun i => h • i) (w h) z)
    simp [signed, mul_smul, hw g h]

def ShiftNormalizes (hw : SignedCocycle w) (σ : Perm X) (s : X → Bool) : Prop :=
  letI := signedAction hw
  NormalizesAction G (signed σ s)

theorem shiftNormalizes_iff (hw : SignedCocycle w) (σ : Perm X) (s : X → Bool) :
    ShiftNormalizes hw σ s ↔ ∀ g : G, ∃ h : G, ∀ i : X,
      σ (g • i) = h • σ i ∧ (w g i ^^ s (g • i)) = (s i ^^ w h (σ i)) := by
  constructor
  · intro hn g
    obtain ⟨h, hh⟩ := hn g
    refine ⟨h, fun i => ?_⟩
    have he : signed σ s (signed (fun j => g • j) (w g) (i, false)) =
        signed (fun j => h • j) (w h) (signed σ s (i, false)) := hh (i, false)
    simpa [signed] using he
  · intro hn g
    obtain ⟨h, hh⟩ := hn g
    refine ⟨h, ?_⟩
    rintro ⟨i, b⟩
    change signed σ s (signed (fun j => g • j) (w g) (i, b)) =
      signed (fun j => h • j) (w h) (signed σ s (i, b))
    refine Prod.ext (hh i).1 ?_
    change (b ^^ w g i ^^ s (g • i)) = (b ^^ s i ^^ w h (σ i))
    rw [Bool.xor_assoc, (hh i).2, ← Bool.xor_assoc]

theorem sign_transport (hw : SignedCocycle w) {k g h : G} (he : k * g = h * k) (i : X) :
    (w g i ^^ w k (g • i)) = (w k i ^^ w h (k • i)) := by
  rw [← hw, he, hw]

/-- A normalizing lift above a permutation already in a faithful base
action differs from its unique group lift by a constant flip. -/
theorem faithful_normalizer [Nonempty X] (hw : SignedCocycle w) (ht : SheetTransitive w)
    (hk : Function.Injective (toPermHom G X)) (k : G) (s : X → Bool) :
    ShiftNormalizes hw (toPermHom G X k) s ↔
      ∃ b : Bool, ∀ i : X, s i = (w k i ^^ b) := by
  rw [shiftNormalizes_iff]
  constructor
  · intro hn
    let o := Classical.arbitrary X
    refine ⟨s o ^^ w k o, ?_⟩
    intro i
    obtain ⟨g, hg⟩ := ht (o, false) (i, false)
    have hgo : g • o = i := congrArg Prod.fst hg
    obtain ⟨h, hh⟩ := hn g
    have he : k * g = h * k := by
      apply hk
      ext j
      rw [map_mul, map_mul]
      exact (hh j).1
    have h₁ : (w g o ^^ s (g • o)) = (s o ^^ w h (k • o)) := (hh o).2
    have h₂ := sign_transport hw he o
    rw [hgo] at h₁ h₂
    exact (show ∀ a b c d e f : Bool, (a ^^ b) = (c ^^ d) → (a ^^ e) = (f ^^ d) →
      b = (e ^^ (c ^^ f)) by decide) _ _ _ _ _ _ h₁ h₂
  · rintro ⟨b, hs⟩ g
    let h := k * g * k⁻¹
    have he : k * g = h * k := (inv_mul_cancel_right (k * g) k).symm
    refine ⟨h, ?_⟩
    intro i
    change k • g • i = h • k • i ∧ (w g i ^^ s (g • i)) = (s i ^^ w h (k • i))
    rw [hs, hs]
    refine ⟨by rw [← mul_smul, ← mul_smul, he], ?_⟩
    exact (show ∀ a b c d f : Bool, (a ^^ b) = (c ^^ d) →
      (a ^^ (b ^^ f)) = (c ^^ f ^^ d) by decide) _ _ _ _ _ (sign_transport hw he i)

variable [Fintype X]

theorem sheet_divides_card [Nonempty X] (hw : SignedCocycle w) (ht : SheetTransitive w) :
    Fintype.card X * 2 ∣ Nat.card G := by
  let _ := signedAction hw
  have : IsPretransitive G (X × Bool) := ⟨ht⟩
  have he := Nat.card_congr (orbitProdStabilizerEquivGroup G (Classical.arbitrary (X × Bool)))
  rw [Nat.card_prod, orbit_eq_univ, Nat.card_univ, Nat.card_prod,
    Nat.card_eq_fintype_card (α := X), Nat.card_eq_fintype_card (α := Bool),
    Fintype.card_bool] at he
  exact Dvd.intro _ he

/-- The bound comes from the support of a nonidentity base permutation. -/
theorem faithful_reversal_bound (hw : SignedCocycle w)
    (hk : Function.Injective (toPermHom G X)) (g : G) :
    fixCount (shifted w 1 (fun _ => true) g) ≤ (Fintype.card X - 2) * 2 := by
  rw [shifted, signed_fixed]
  by_cases hg : g = 1
  · simp [hg, shiftSign, sign_one hw]
  have hp : toPermHom G X g ≠ 1 := fun he => hg (hk (he.trans (map_one _).symm))
  have hs := two_le_card_support_of_ne_one hp
  have hsub : (univ.filter (fun i : X => g • (1 : Perm X) i = i ∧
      shiftSign w 1 (fun _ => true) g i = false)) ⊆ fixedSet (toPermHom G X g) :=
    fun _ hi => mem_fixedSet.mpr (mem_filter.mp hi).2.1
  have hc : _ ≤ fixCount (toPermHom G X g) := card_le_card hsub
  rw [perm_fixed_complement] at hc
  omega

omit [Fintype X] in
theorem shift_after_lift (hw : SignedCocycle w) (k g : G) (b : Bool) :
    shifted w (toPermHom G X k) (fun i => w k i ^^ b) g =
      shifted w 1 (fun _ => b) (g * k) := by
  funext z
  have hb : ∀ a b c : Bool, (a ^^ b ^^ c) = (b ^^ (a ^^ c)) := by decide
  simp only [shifted, signed, shiftSign, toPermHom_apply, toPerm_apply, one_apply, hw g k,
    mul_smul]
  exact Prod.ext rfl (congrArg (fun x => z.2 ^^ x) (hb _ _ _))

variable [DecidableEq X] [Nonempty X]

/-- In degrees at most four, the orbit size and the alternating subgroup
force the projection of a transitive zero-kernel lift to be all of S_N. -/
theorem faithful_small_full (hw : SignedCocycle w) (ht : SheetTransitive w)
    (hk : Function.Injective (toPermHom G X))
    (hG : alternatingGroup X ≤ (toPermHom G X).range) (hn : Fintype.card X ≤ 4) :
    3 ≤ Fintype.card X ∧ (toPermHom G X).range = ⊤ := by
  let H := (toPermHom G X).range
  have hdiv := sheet_divides_card hw ht
  rw [Nat.card_congr (MonoidHom.ofInjective hk).toEquiv] at hdiv
  change Fintype.card X * 2 ∣ Nat.card H at hdiv
  have hpos : 0 < Nat.card H := Nat.card_pos
  have hle := Nat.le_of_dvd (show 0 < Nat.card (Perm X) from Nat.card_pos)
    H.card_subgroup_dvd_card
  rw [Nat.card_perm, Nat.card_eq_fintype_card (α := X)] at hle
  have hl := Nat.le_of_dvd hpos hdiv
  have hn0 : 0 < Fintype.card X := Fintype.card_pos
  have hn3 : 3 ≤ Fintype.card X := by
    by_contra! h
    rcases (show Fintype.card X = 1 ∨ Fintype.card X = 2 by omega) with e | e <;>
      rw [e] at hle hl <;> norm_num at hle hl <;> omega
  refine ⟨hn3, H.eq_top_of_card_eq ?_⟩
  rw [Nat.card_perm, Nat.card_eq_fintype_card (α := X)]
  have : Nontrivial X := Fintype.one_lt_card_iff_nontrivial.mp (by omega)
  have ha : Nat.card (alternatingGroup X) ∣ Nat.card H := Subgroup.card_dvd_of_le hG
  rw [nat_card_alternatingGroup, Nat.card_eq_fintype_card (α := X)] at ha
  rcases (show Fintype.card X = 3 ∨ Fintype.card X = 4 by omega) with e | e
  · rw [e] at hle hl ⊢
    change Nat.card H ≤ 6 at hle
    change Nat.card H = 6
    omega
  · rw [e] at hle hdiv ha ⊢
    change Nat.card H ≤ 24 at hle
    change 8 ∣ Nat.card H at hdiv
    change 12 ∣ Nat.card H at ha
    change Nat.card H = 24
    omega

theorem faithful_thin_degree (hw : SignedCocycle w) (ht : SheetTransitive w)
    (hk : Function.Injective (toPermHom G X))
    (hG : alternatingGroup X ≤ (toPermHom G X).range)
    {σ : Perm X} {s : X → Bool} (hl : ThinShift w σ s) :
    Fintype.card X = 3 ∧ (toPermHom G X).range = ⊤ := by
  have hn : Fintype.card X ≤ 4 := by
    by_contra! hh
    obtain ⟨g, hg⟩ := alternating_all_kernels hh hG hw ht σ s
    have := hl g
    omega
  obtain ⟨hn3, hfull⟩ := faithful_small_full hw ht hk hG hn
  refine ⟨?_, hfull⟩
  by_contra hne
  have : IsMultiplyPretransitive G X 3 := by
    apply isMultiplyPretransitive_iff.mpr
    intro a b
    obtain ⟨p, hp⟩ := exists_smul_eq_embedding a b
    obtain ⟨g, hg⟩ := MonoidHom.mem_range.mp
      (show p ∈ (toPermHom G X).range by rw [hfull]; trivial)
    refine ⟨g, ?_⟩
    rw [← hp]
    ext i
    exact congrArg (fun e : Perm X => e (a i)) hg
  obtain ⟨g, hg⟩ := triple_obstruction (by omega) hw ht σ s
  have := hl g
  omega

/-- Among faithful lifts with alternating projection, normalizing thin
shifts exist precisely in degree three and form the global reversal coset. -/
theorem faithful_alternating_classification (hw : SignedCocycle w) (ht : SheetTransitive w)
    (hk : Function.Injective (toPermHom G X))
    (hG : alternatingGroup X ≤ (toPermHom G X).range) (σ : Perm X) (s : X → Bool) :
    (ShiftNormalizes hw σ s ∧ ThinShift w σ s) ↔ Fintype.card X = 3 ∧
      ∃ k : G, toPermHom G X k = σ ∧ ∀ i, s i = (w k i ^^ true) := by
  constructor
  · rintro ⟨hs, hl⟩
    obtain ⟨hn, hfull⟩ := faithful_thin_degree hw ht hk hG hl
    obtain ⟨k, rfl⟩ := MonoidHom.mem_range.mp
      (show σ ∈ (toPermHom G X).range by rw [hfull]; trivial)
    refine ⟨hn, k, rfl, ?_⟩
    obtain ⟨b, hb⟩ := (faithful_normalizer hw ht hk k s).mp hs
    cases b with
    | true => exact hb
    | false =>
      have hc := hl k⁻¹
      rw [funext hb, shift_after_lift hw, inv_mul_cancel, shifted, signed_fixed] at hc
      simp [shiftSign, sign_one hw, hn] at hc
  · rintro ⟨hn, k, rfl, he⟩
    refine ⟨(faithful_normalizer hw ht hk k s).mpr ⟨true, he⟩, ?_⟩
    intro g
    rw [funext he, shift_after_lift hw]
    have hb := faithful_reversal_bound hw hk (g * k)
    omega

end Orthogonal
