import Orthogonal.FlipKernel

/-! All small-degree alternatives for transitive lifts with nonzero kernel. -/
namespace Orthogonal
open Equiv Equiv.Perm MulAction Finset
open scoped Classical

variable {G X : Type*} [Group G] [MulAction G X] [Fintype X] {w : G → X → Bool}

theorem projected_count (w : G → X → Bool) (σ : Perm X) (s : X → Bool) (g : G) :
    fixCount (shifted w σ s g) ≤ fixCount (toPermHom G X g * σ : Perm X) * 2 := by
  rw [shifted, signed_fixed]
  exact Nat.mul_le_mul_right 2 (card_le_card (fun _ hx => mem_fixedSet.mpr (mem_filter.mp hx).2.1))

theorem projected_at_most_two (hw : SignedCocycle w) (ht : SheetTransitive w)
    (hnz : KernelActive w) {σ : Perm X} {s : X → Bool} (hl : ThinShift w σ s) (g : G) :
    fixCount (toPermHom G X g * σ : Perm X) ≤ 2 :=
  active_at_most_two (kernel_closed hw) (kernel_active hw ht hnz) ((kernel_law_iff hw σ s).mp hl g)

theorem projected_one (hn : Fintype.card X = 1)
    (w : G → X → Bool) (σ : Perm X) (s : X → Bool) : ThinShift w σ s := by
  intro g
  have hh := projected_count w σ s g
  have hle := card_le_univ (fixedSet (toPermHom G X g * σ : Perm X))
  unfold fixCount at hh ⊢
  omega

theorem two_fix_both (hn : Fintype.card X = 2) (ht : SheetTransitive w)
    (σ : Perm X) (i j : X) : ∃ g : G, g • σ i = i ∧ g • σ j = j := by
  obtain ⟨g, hg⟩ := ht (σ i, false) (i, false)
  have hgi : g • σ i = i := congrArg Prod.fst hg
  let p := toPermHom G X g * σ
  have hp : p = 1 := by
    by_contra hne
    have hs := two_le_card_support_of_ne_one hne
    have hpos : 0 < fixCount p := card_pos.mpr ⟨i, mem_fixedSet.mpr hgi⟩
    rw [perm_fixed_complement, hn] at hpos
    omega
  exact ⟨g, hgi, congrArg (fun e : Perm X => e j) hp⟩

variable [DecidableEq X]

/-- For degree at least three, a nonzero kernel excludes the identity
from the projected coset. With alternating containment this forces odd parity. -/
theorem active_odd_coset (hn : 3 ≤ Fintype.card X)
    (hG : alternatingGroup X ≤ (toPermHom G X).range)
    (hw : SignedCocycle w) (ht : SheetTransitive w) (hnz : KernelActive w)
    {σ : Perm X} {s : X → Bool} (hl : ThinShift w σ s) :
    (toPermHom G X).range = alternatingGroup X ∧ sign σ = -1 := by
  have hmiss : σ ∉ (toPermHom G X).range := by
    intro hh
    obtain ⟨g, hg⟩ := MonoidHom.mem_range.mp hh
    have hb := projected_at_most_two hw ht hnz hl g⁻¹
    rw [map_inv, hg, inv_mul_cancel, perm_fixed_complement, support_one, card_empty] at hb
    omega
  have hsig := (Int.units_eq_one_or (sign σ)).resolve_left
    (fun he => hmiss (hG (mem_alternatingGroup.mpr he)))
  refine ⟨le_antisymm ?_ hG, hsig⟩
  intro p hp
  apply mem_alternatingGroup.mpr
  rcases Int.units_eq_one_or (sign p) with he | ho
  · exact he
  have hev : σ * p ∈ alternatingGroup X :=
    mem_alternatingGroup.mpr (by rw [sign_mul, hsig, ho, Int.units_mul_self])
  have hmul := (toPermHom G X).range.mul_mem (hG hev) ((toPermHom G X).range.inv_mem hp)
  rw [mul_inv_cancel_right] at hmul
  exact (hmiss hmul).elim

theorem three_odd_thin (hn : Fintype.card X = 3)
    (hG : (toPermHom G X).range = alternatingGroup X)
    (w : G → X → Bool) {σ : Perm X} (ho : sign σ = -1) (s : X → Bool) :
    ThinShift w σ s := by
  intro g
  have he : toPermHom G X g ∈ alternatingGroup X := by
    rw [← hG]
    exact MonoidHom.mem_range.mpr ⟨g, rfl⟩
  have hne : toPermHom G X g * σ ≠ 1 := by
    intro hh
    have hs := congrArg sign hh
    rw [sign_mul, mem_alternatingGroup.mp he, ho, one_mul, map_one] at hs
    exact (by decide : (-1 : ℤˣ) ≠ 1) hs
  have hs := two_le_card_support_of_ne_one hne
  have hb := projected_count w σ s g
  rw [perm_fixed_complement, hn] at hb
  omega

/-- Every two letters can be fixed by a transposition of two others. -/
theorem odd_fix_both (hn : 4 ≤ Fintype.card X)
    (hG : alternatingGroup X ≤ (toPermHom G X).range) {σ : Perm X} (ho : sign σ = -1)
    (i j : X) : ∃ g : G, g • σ i = i ∧ g • σ j = j := by
  obtain ⟨a, hia, hja, _⟩ := outside_triple hn i j j
  obtain ⟨b, hib, hjb, hab⟩ := outside_triple hn i j a
  have he : swap a b * σ⁻¹ ∈ alternatingGroup X :=
    mem_alternatingGroup.mpr (by rw [sign_mul, sign_inv, ho, sign_swap hab, Int.units_mul_self])
  obtain ⟨g, hg⟩ := MonoidHom.mem_range.mp (hG he)
  have hp : toPermHom G X g * σ = swap a b := by rw [hg, inv_mul_cancel_right]
  refine ⟨g, ?_, ?_⟩
  · exact (congrArg (fun p : Perm X => p i) hp).trans (swap_apply_of_ne_of_ne hia hib)
  · exact (congrArg (fun p : Perm X => p j) hp).trans (swap_apply_of_ne_of_ne hja hjb)

/-- This criterion uses the actual group and shift, including the signs
above each transposition in degree four. -/
theorem active_alternating_classification (hw : SignedCocycle w) (ht : SheetTransitive w)
    (hnz : KernelActive w) (hG : alternatingGroup X ≤ (toPermHom G X).range)
    (σ : Perm X) (s : X → Bool) :
    ThinShift w σ s ↔
      Fintype.card X = 1 ∨
      (Fintype.card X = 2 ∧ flipKernel w = diagonal X ∧ OppositeSigns w σ s) ∨
      (Fintype.card X = 3 ∧ (toPermHom G X).range = alternatingGroup X ∧ sign σ = -1) ∨
      (Fintype.card X = 4 ∧ (toPermHom G X).range = alternatingGroup X ∧ sign σ = -1 ∧
        flipKernel w = diagonal X ∧ OppositeSigns w σ s) := by
  constructor
  · intro hl
    have hn : Fintype.card X ≤ 4 := by
      by_contra! hh
      obtain ⟨g, hg⟩ := alternating_all_kernels hh hG hw ht σ s
      have := hl g
      omega
    have hn0 : 0 < Fintype.card X := by
      obtain ⟨_, _, i, _⟩ := hnz
      exact Fintype.card_pos_iff.mpr ⟨i⟩
    have hopp : OppositeSigns w σ s :=
      fun g i j hij hi hj => ((active_shift_iff hw ht hnz σ s).mp hl g i j hij hi hj).2
    by_cases h₁ : Fintype.card X = 1
    · exact Or.inl h₁
    right
    by_cases h₂ : Fintype.card X = 2
    · exact Or.inl ⟨h₂, diagonal_of_pairs hw ht hnz hl (fun i j _ => two_fix_both h₂ ht σ i j),
        hopp⟩
    right
    obtain ⟨hfull, ho⟩ := active_odd_coset (by omega) hG hw ht hnz hl
    by_cases h₃ : Fintype.card X = 3
    · exact Or.inl ⟨h₃, hfull, ho⟩
    exact Or.inr ⟨by omega, hfull, ho, diagonal_of_pairs hw ht hnz hl
      (fun i j _ => odd_fix_both (by omega) hG ho i j), hopp⟩
  · rintro (h₁ | ⟨_, hd, hopp⟩ | ⟨h₃, hA, ho⟩ | ⟨_, _, _, hd, hopp⟩)
    · exact projected_one h₁ w σ s
    · exact (diagonal_shift_iff hw hd σ s).mpr hopp
    · exact three_odd_thin h₃ hA w ho s
    · exact (diagonal_shift_iff hw hd σ s).mpr hopp

theorem faithful_shift_exists [Nonempty X] (hw : SignedCocycle w) (ht : SheetTransitive w)
    (hk : Function.Injective (toPermHom G X))
    (hG : alternatingGroup X ≤ (toPermHom G X).range) :
    (∃ (σ : Perm X) (s : X → Bool), ShiftNormalizes hw σ s ∧ ThinShift w σ s) ↔
      Fintype.card X = 3 := by
  constructor
  · rintro ⟨σ, s, hs, hl⟩
    exact (faithful_thin_degree hw ht hk hG hl).1
  · intro hn
    refine ⟨1, fun _ => true, (faithful_alternating_classification hw ht hk hG _ _).mpr
      ⟨hn, 1, map_one _, fun i => ?_⟩⟩
    rw [sign_one hw, Bool.false_xor]

/-- A concrete thin normalizing coset with zero flip kernel. -/
theorem parity_three_example (hn : Fintype.card X = 3) :
    SheetTransitive (paritySign (X := X)) ∧ ¬ KernelActive (paritySign (X := X)) ∧
      ShiftNormalizes (parity_cocycle (X := X)) 1 (fun _ => true) ∧
      ThinShift (paritySign (X := X)) 1 (fun _ => true) := by
  have : Nonempty X := Fintype.card_pos_iff.mp (by omega)
  have ht := parity_transitive (show 3 ≤ Fintype.card X by omega)
  have hf : SheetFaithful (paritySign (X := X)) := by
    intro g hg
    ext i
    exact congrArg Prod.fst (hg (i, false))
  refine ⟨ht, (kernel_dichotomy parity_cocycle hf).mpr permutation_kernel, ?_,
    (parity_thin_iff (by omega)).mpr hn⟩
  have h := (faithful_normalizer parity_cocycle ht permutation_kernel 1 (fun _ => true)).mpr
    ⟨true, fun i => by rw [sign_one parity_cocycle, Bool.false_xor]⟩
  rwa [map_one] at h

omit [DecidableEq X] in
theorem signed_halves [Fintype G] [Nonempty X] (hw : SignedCocycle w) (ht : SheetTransitive w)
    {σ : Perm X} {s : X → Bool} (hs : ShiftNormalizes hw σ s) (hl : ThinShift w σ s) :
    (univ.filter fun g : G => fixCount (shifted w σ s g) = 0).card =
      (univ.filter fun g : G => fixCount (shifted w σ s g) = 2).card ∧
    (univ.filter fun g : G => fixCount (shifted w σ s g) = 2).card * 2 = Fintype.card G := by
  let _ := signedAction hw
  have : IsPretransitive G (X × Bool) := ⟨ht⟩
  have hs' : NormalizesAction G (signed σ s) := hs
  have hm := transitive_first_moment G (signed σ s) hs'
  have he (g : G) : (fun z => g • signed σ s z) = shifted w σ s g :=
    funext fun z => (shifted_eq w σ s g z).symm
  simp_rw [he] at hm
  apply two_bin_counts G _ hm
  intro g
  have hh := hl g
  rw [shifted, signed_fixed] at hh ⊢
  omega

omit [Fintype X] [DecidableEq X] in
theorem signed_reversal (p : X → X) (s : X → Bool) (z : X × Bool) :
    signed p s (reversal z) = reversal (signed p s z) := by
  simp [signed, reversal]

omit [DecidableEq X] in
/-- A direct bridge from the stable-orbit criterion to the signed tests. -/
theorem signed_zero_iff [Fintype G] (hw : SignedCocycle w) {σ : Perm X} {s : X → Bool}
    (hs : ShiftNormalizes hw σ s) :
    let _ := signedAction hw
    stableCount G (admissible reversal) (Prod.map (signed σ s) (signed σ s)) = 0 ↔
      ThinShift w σ s := by
  let _ := signedAction hw
  have hs' : NormalizesAction G (signed σ s) := hs
  have hg (g : G) (z : X × Bool) : g • reversal z = reversal (g • z) :=
    signed_reversal (fun i => g • i) (w g) z
  have h := coset_zero_iff G reversal (signed σ s) reversal_free (signed_reversal σ s) hg hs'
  have he (g : G) : (fun z => g • signed σ s z) = shifted w σ s g :=
    funext fun z => (shifted_eq w σ s g z).symm
  simp_rw [he] at h
  refine h.trans (forall_congr' fun g => ?_)
  rw [shifted, signed_fixed]
  omega

/-- One exhaustive test for a specified normalizing shift of an actual
transitive signed subgroup with alternating projection. -/
theorem signed_alternating_test [Nonempty X] (hw : SignedCocycle w) (ht : SheetTransitive w)
    (hf : SheetFaithful w) (hG : alternatingGroup X ≤ (toPermHom G X).range)
    {σ : Perm X} {s : X → Bool} (hs : ShiftNormalizes hw σ s) :
    ThinShift w σ s ↔
      if KernelActive w then
        Fintype.card X = 1 ∨
        (Fintype.card X = 2 ∧ flipKernel w = diagonal X ∧ OppositeSigns w σ s) ∨
        (Fintype.card X = 3 ∧ (toPermHom G X).range = alternatingGroup X ∧ sign σ = -1) ∨
        (Fintype.card X = 4 ∧ (toPermHom G X).range = alternatingGroup X ∧ sign σ = -1 ∧
          flipKernel w = diagonal X ∧ OppositeSigns w σ s)
      else Fintype.card X = 3 ∧ ∃ k : G, toPermHom G X k = σ ∧ ∀ i, s i = (w k i ^^ true) := by
  split_ifs with hk
  · exact active_alternating_classification hw ht hk hG σ s
  · exact (and_iff_right hs).symm.trans
      (faithful_alternating_classification hw ht ((kernel_dichotomy hw hf).mp hk) hG σ s)

end Orthogonal
