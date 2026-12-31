import Orthogonal.Pairs
import Orthogonal.Cosets

/-! The exact two-bin law, including equal multiplicities. -/
namespace Orthogonal
open MulAction Finset
open scoped Classical
noncomputable section

variable (G : Type*) [Group G] [Fintype G] {X : Type*} [Fintype X] [MulAction G X]

theorem fixed_zero_or_ge_two (ρ t : X → X) (hn : ∀ x, ρ x ≠ x)
    (hc : ∀ x, t (ρ x) = ρ (t x)) : fixCount t = 0 ∨ 2 ≤ fixCount t := by
  by_cases hh : fixCount t = 0
  · exact Or.inl hh
  right
  obtain ⟨x, hx⟩ := card_pos.mp (Nat.pos_of_ne_zero hh)
  have hr : ρ x ∈ fixedSet t := mem_fixedSet.mpr (by rw [hc, mem_fixedSet.mp hx])
  have hsub : ({ρ x, x} : Finset X) ⊆ fixedSet t :=
    insert_subset_iff.mpr ⟨hr, singleton_subset_iff.mpr hx⟩
  rw [← card_pair (hn x)]
  exact card_le_card hsub

/-- The two possible fixed-sheet counts follow without transitivity. -/
theorem coset_zero_iff (ρ s : X → X)
    (hn : ∀ x, ρ x ≠ x) (hc : ∀ x, s (ρ x) = ρ (s x))
    (hg : ∀ (g : G) x, g • ρ x = ρ (g • x)) (hs : NormalizesAction G s) :
    stableCount G (admissible ρ) (Prod.map s s) = 0 ↔
    ∀ g : G, fixCount (fun x => g • s x) = 0 ∨ fixCount (fun x => g • s x) = 2 := by
  have hzero := coset_identity G ρ s hn hc hg hs
  have he : stableCount G (admissible ρ) (Prod.map s s) = 0 ↔
      (∑ g : G, fixCount (fun x => g • s x) * (fixCount (fun x => g • s x) - 2)) = 0 := by
    rw [hzero, Nat.mul_eq_zero, or_iff_left Fintype.card_ne_zero]
  rw [he, sum_eq_zero_iff]
  constructor
  · intro hh g
    have hh' := Nat.mul_eq_zero.mp (hh g (mem_univ _))
    have := fixed_zero_or_ge_two ρ (fun x => g • s x) hn (fun x => by rw [hc,hg])
    omega
  · intro hh g _
    rw [Nat.mul_eq_zero]
    have := hh g
    omega

theorem transitive_first_moment [Nonempty X] [IsPretransitive G X] (s : X → X)
    (hs : NormalizesAction G s) :
    (∑ g : G, fixCount (fun x => g • s x)) = Fintype.card G := by
  have ht : Transports G s := by
    intro g x
    obtain ⟨h, hh⟩ := hs g
    exact ⟨h, hh x⟩
  have hp : ∀ (g : G) (x : X), (fun _ : X => True) (g • x) ↔ True := by simp
  have hc : stableCount G (fun _ : X => True) s = 1 := by
    apply Nat.card_eq_one_iff_unique.mpr
    constructor
    · refine ⟨fun a b => Subtype.ext ?_⟩
      rw [← Quotient.out_eq' a.val, ← Quotient.out_eq' b.val, Quotient.eq'', orbitRel_apply]
      exact exists_smul_eq G b.val.out a.val.out
    · let o : orbitRel.Quotient G X := Quotient.mk'' (Classical.arbitrary X)
      exact ⟨⟨o, trivial, exists_smul_eq G (s o.out) o.out⟩⟩
  have he := twistedBurnside G (P := fun _ => True) ht hp
  rw [hc, one_mul] at he
  rw [← he]
  refine sum_congr rfl fun g _ => ?_
  rw [Fintype.card_subtype]
  unfold fixCount
  exact congrArg Finset.card (by ext x; simp)

omit [Group G] in
theorem two_bin_counts (f : G → ℕ) (hm : ∑ g : G, f g = Fintype.card G)
    (h : ∀ g, f g = 0 ∨ f g = 2) :
    (univ.filter fun g => f g = 0).card = (univ.filter fun g => f g = 2).card ∧
    (univ.filter fun g => f g = 2).card * 2 = Fintype.card G := by
  have hs : (univ.filter fun g => f g = 2).card * 2 = Fintype.card G := by
    calc
      _ = ∑ _g ∈ univ.filter (fun g => f g = 2), (2 : ℕ) := by rw [sum_const, smul_eq_mul]
      _ = ∑ g : G, f g := by
        rw [sum_filter]
        refine sum_congr rfl fun g _ => ?_
        rcases h g with hz | hz <;> simp [hz]
      _ = _ := hm
  have hn : (univ.filter fun g => ¬ f g = 2) = (univ.filter fun g => f g = 0) := by
    ext g
    rcases h g with hz | hz <;> simp [hz]
  have hb := card_filter_add_card_filter_not (s := univ) (fun g => f g = 2)
  rw [hn, card_univ] at hb
  exact ⟨by omega, hs⟩

theorem fixCount_even (ρ t : X → X) (hi : Function.Involutive ρ)
    (hn : ∀ x, ρ x ≠ x) (hc : ∀ x, t (ρ x) = ρ (t x)) : Even (fixCount t) := by
  have h := card_by_involution (fixedSet t) ρ hi hn (fun x hx =>
    mem_fixedSet.mpr (by rw [hc, mem_fixedSet.mp hx]))
  rw [fixCount, h]
  exact Even.mul_left (by decide : Even 2) _

/-- Positive orbit count is equivalent to one twist fixing four or more sheets. -/
theorem stable_iff_four (ρ s : X → X) (hi : Function.Involutive ρ)
    (hn : ∀ x, ρ x ≠ x) (hc : ∀ x, s (ρ x) = ρ (s x))
    (hg : ∀ (g : G) x, g • ρ x = ρ (g • x)) (hs : NormalizesAction G s) :
    0 < stableCount G (admissible ρ) (Prod.map s s) ↔
    ∃ g : G, 4 ≤ fixCount (fun x => g • s x) := by
  rw [Nat.pos_iff_ne_zero, ne_eq, coset_zero_iff G ρ s hn hc hg hs, not_forall]
  refine exists_congr fun g => ?_
  obtain ⟨k, hk⟩ := fixCount_even ρ (fun x => g • s x) hi hn (fun x => by rw [hc,hg])
  omega

/-- Transitivity gives equality of the two bin sizes as well. -/
theorem coset_halves [Nonempty X] [IsPretransitive G X] (ρ s : X → X)
    (hn : ∀ x, ρ x ≠ x) (hc : ∀ x, s (ρ x) = ρ (s x))
    (hg : ∀ (g : G) x, g • ρ x = ρ (g • x)) (hs : NormalizesAction G s)
    (hz : stableCount G (admissible ρ) (Prod.map s s) = 0) :
    (univ.filter fun g : G => fixCount (fun x => g • s x) = 0).card =
      (univ.filter fun g : G => fixCount (fun x => g • s x) = 2).card ∧
    (univ.filter fun g : G => fixCount (fun x => g • s x) = 2).card * 2 =
      Fintype.card G :=
  two_bin_counts G _ (transitive_first_moment G s hs) ((coset_zero_iff G ρ s hn hc hg hs).mp hz)

end
end Orthogonal
