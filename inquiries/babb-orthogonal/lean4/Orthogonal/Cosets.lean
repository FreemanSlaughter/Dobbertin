import Mathlib.GroupTheory.GroupAction.Quotient
import Mathlib.GroupTheory.GroupAction.Primitive
import Mathlib.Algebra.BigOperators.Ring.Finset

/-!
Twisted orbit counting on invariant sets and its application to ordered
sheets.  The normalizer enters only through transport of orbits.
-/
namespace Orthogonal
open MulAction Finset
open scoped Classical
noncomputable section

variable (G : Type*) [Group G] {X : Type*} [MulAction G X]

def Transports (s : X → X) : Prop :=
  ∀ (g : G) (x : X), ∃ h : G, s (g • x) = h • s x

def Eligible (P : X → Prop) (s : X → X) (x : X) : Prop :=
  P x ∧ ∃ g : G, g • s x = x

/-- Count eligible orbits fixed by the induced shift, once each. -/
def stableCount (P : X → Prop) (s : X → X) : ℕ :=
  Nat.card {o : orbitRel.Quotient G X // Eligible G P s o.out}

theorem eligible_orbit {s : X → X} {P : X → Prop} (hs : Transports G s)
    (hP : ∀ (g : G) x, P (g • x) ↔ P x) {x y : X} (hy : y ∈ orbit G x) :
    Eligible G P s y ↔ Eligible G P s x := by
  obtain ⟨g, rfl⟩ := hy
  obtain ⟨h, hh⟩ := hs g x
  unfold Eligible
  rw [hP, hh]
  refine and_congr_right fun _ => ⟨?_, ?_⟩
  · rintro ⟨a, ha⟩
    exact ⟨g⁻¹ * (a * h), by rw [mul_smul, mul_smul, ha, inv_smul_smul]⟩
  · rintro ⟨a, ha⟩
    exact ⟨g * (a * h⁻¹), by rw [mul_smul, mul_smul, inv_smul_smul, ha]⟩

/-- The incidence set over an eligible point is a translate of a stabilizer. -/
theorem incident_card [Fintype G] {x : X} {s : X → X} {P : X → Prop}
    (hx : Eligible G P s x) :
    Fintype.card {g : G // P x ∧ g • s x = x} = Fintype.card (stabilizer G x) := by
  obtain ⟨hp, h, hh⟩ := hx
  symm
  apply Fintype.card_congr
  exact (Equiv.mulRight h).subtypeEquiv (p := fun g => g ∈ stabilizer G x)
    (q := fun g => P x ∧ g • s x = x) (fun g => by
      change g • x = x ↔ P x ∧ (g * h) • s x = x
      rw [mul_smul, hh, and_iff_right hp])

theorem orbit_contribution [Fintype G] [Fintype X] {s : X → X} {P : X → Prop}
    (hs : Transports G s) (hP : ∀ (g : G) x, P (g • x) ↔ P x) (x : X) :
    (∑ y : orbit G x, Fintype.card {g : G // P y.val ∧ g • s y.val = y.val}) =
      if Eligible G P s x then Fintype.card G else 0 := by
  by_cases hx : Eligible G P s x
  · rw [ite_eq_left hx]
    calc
      _ = ∑ _y : orbit G x, Fintype.card (stabilizer G x) := by
        refine sum_congr rfl fun y _ => ?_
        rw [incident_card G ((eligible_orbit G hs hP y.property).mpr hx)]
        exact Fintype.card_congr (stabilizerEquivStabilizerOfOrbitRel y.property).toEquiv
      _ = _ := by
        rw [sum_const, card_univ, smul_eq_mul,
          card_orbit_mul_card_stabilizer_eq_card_group]
  · rw [ite_eq_right hx]
    refine sum_eq_zero fun y _ => Fintype.card_eq_zero_iff.mpr ⟨?_⟩
    rintro ⟨g, hp, hg⟩
    exact hx ((eligible_orbit G hs hP y.property).mp ⟨hp, g, hg⟩)

/-- Twisted Burnside identity with an invariant eligibility predicate. -/
theorem twistedBurnside [Fintype G] [Fintype X] {s : X → X} {P : X → Prop}
    (hs : Transports G s) (hP : ∀ (g : G) x, P (g • x) ↔ P x) :
    (∑ g : G, Fintype.card {x : X // P x ∧ g • s x = x}) =
      stableCount G P s * Fintype.card G := by
  let : Fintype (orbitRel.Quotient G X) := Fintype.ofFinite _
  let E : (Σ g : G, {x : X // P x ∧ g • s x = x}) ≃
      (Σ o : orbitRel.Quotient G X, Σ y : orbit G o.out,
        {g : G // P y.val ∧ g • s y.val = y.val}) :=
    calc
      _ ≃ {z : G × X // P z.2 ∧ z.1 • s z.2 = z.2} :=
        (Equiv.subtypeProdEquivSigmaSubtype _).symm
      _ ≃ {z : X × G // P z.1 ∧ z.2 • s z.1 = z.1} :=
        (Equiv.prodComm G X).subtypeEquiv fun _ => Iff.rfl
      _ ≃ (Σ x : X, {g : G // P x ∧ g • s x = x}) :=
        Equiv.subtypeProdEquivSigmaSubtype fun x g => P x ∧ g • s x = x
      _ ≃ (Σ oy : Σ o : orbitRel.Quotient G X, orbit G o.out,
        {g : G // P oy.2.val ∧ g • s oy.2.val = oy.2.val}) :=
        (selfEquivSigmaOrbits G X).sigmaCongrLeft'
      _ ≃ _ := Equiv.sigmaAssoc fun (o : orbitRel.Quotient G X) (y : orbit G o.out) =>
        {g : G // P y.val ∧ g • s y.val = y.val}
  rw [← Fintype.card_sigma, Fintype.card_congr E, Fintype.card_sigma]
  simp_rw [Fintype.card_sigma, orbit_contribution G hs hP]
  unfold stableCount
  rw [Nat.card_eq_fintype_card, Fintype.card_subtype, ← sum_filter,
    sum_const, smul_eq_mul]

def fixedSet [Fintype X] (s : X → X) : Finset X := univ.filter fun x => s x = x

@[simp] theorem mem_fixedSet [Fintype X] {s : X → X} {x : X} :
    x ∈ fixedSet s ↔ s x = x := by
  rw [fixedSet, mem_filter, and_iff_right (mem_univ _)]

def fixCount [Fintype X] (s : X → X) : ℕ := (fixedSet s).card

def admissible (ρ : X → X) (z : X × X) : Prop := z.2 ≠ z.1 ∧ z.2 ≠ ρ z.1

theorem pair_count [Fintype X] (ρ s : X → X) (hn : ∀ x, ρ x ≠ x)
    (hc : ∀ x, s (ρ x) = ρ (s x)) :
    Fintype.card {z : X × X // admissible ρ z ∧ Prod.map s s z = z} =
      fixCount s * (fixCount s - 2) := by
  let F := fixedSet s
  let Z : Finset (X × X) := univ.filter fun z => admissible ρ z ∧ Prod.map s s z = z
  have hZ (z : X × X) : z ∈ Z ↔ z.1 ∈ F ∧ z.2 ∈ F ∧ admissible ρ z := by
    simp [Z, F, fixedSet, Prod.ext_iff, and_assoc, and_comm]
  rw [Fintype.card_subtype]
  change Z.card = F.card * (F.card - 2)
  rw [card_eq_sum_card_fiberwise (f := Prod.fst) (s := Z) (t := F)
    (fun z hz => ((hZ z).mp hz).1)]
  trans ∑ _x ∈ F, (F.card - 2)
  · refine sum_congr rfl fun x hx => ?_
    have hr : ρ x ∈ F := by
      have hfx : s x = x := (mem_filter.mp hx).2
      exact mem_filter.mpr ⟨mem_univ _, by rw [hc, hfx]⟩
    rw [← card_pair (hn x), ← card_sdiff_of_subset (show {ρ x, x} ⊆ F by
      exact insert_subset_iff.mpr ⟨hr, singleton_subset_iff.mpr hx⟩)]
    refine card_bij (fun z _ => z.2) ?_ ?_ ?_
    · rintro ⟨u, v⟩ hz
      obtain ⟨hz', hu⟩ := mem_filter.mp hz
      change u = x at hu
      subst u
      obtain ⟨_, hv, h₁, h₂⟩ := (hZ _).mp hz'
      exact mem_sdiff.mpr ⟨hv, by simp [h₁, h₂]⟩
    · intro a ha b hb he
      exact Prod.ext ((mem_filter.mp ha).2.trans (mem_filter.mp hb).2.symm) he
    · intro v hv
      obtain ⟨hv, hne⟩ := mem_sdiff.mp hv
      simp only [mem_insert, mem_singleton, not_or] at hne
      exact ⟨(x,v), mem_filter.mpr ⟨(hZ _).mpr ⟨hx,hv,hne.2,hne.1⟩,rfl⟩,rfl⟩
  · rw [sum_const, smul_eq_mul]

/-- A common conjugate is required for both coordinates. -/
def NormalizesAction (s : X → X) : Prop :=
  ∀ g : G, ∃ h : G, ∀ x : X, s (g • x) = h • s x

/-- The ordered-sheet second factorial moment with reversal omitted. -/
theorem coset_identity [Fintype G] [Fintype X] (ρ s : X → X)
    (hn : ∀ x, ρ x ≠ x) (hc : ∀ x, s (ρ x) = ρ (s x))
    (hg : ∀ (g : G) x, g • ρ x = ρ (g • x)) (hs : NormalizesAction G s) :
    (∑ g : G, fixCount (fun x => g • s x) * (fixCount (fun x => g • s x) - 2)) =
    stableCount G (admissible ρ) (Prod.map s s) * Fintype.card G := by
  have ht : Transports G (Prod.map s s) := by
    rintro g ⟨x,y⟩
    obtain ⟨h, hh⟩ := hs g
    exact ⟨h, Prod.ext (hh x) (hh y)⟩
  have hp : ∀ (g : G) z, admissible ρ (g • z) ↔ admissible ρ z := by
    rintro g ⟨x,y⟩
    change (g • y ≠ g • x ∧ g • y ≠ ρ (g • x)) ↔ (y ≠ x ∧ y ≠ ρ x)
    rw [← hg, ne_eq, ne_eq, (MulAction.injective g).eq_iff, (MulAction.injective g).eq_iff]
  rw [← twistedBurnside G ht hp]
  refine sum_congr rfl fun g _ => ?_
  rw [← pair_count ρ (fun x => g • s x) hn (fun x => by rw [hc, hg])]
  congr 1
  exact Subsingleton.elim _ _

end
end Orthogonal
