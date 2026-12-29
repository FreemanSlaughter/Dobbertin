import Orthogonal.Triples
import Orthogonal.CosetLaw

/-! Passing from actual actions on a double cover to signed cocycles. -/
namespace Orthogonal
open Equiv MulAction

variable {G X : Type*}

def reversal (z : X × Bool) : X × Bool := (z.1, !z.2)

theorem reversal_free (z : X × Bool) : reversal z ≠ z := by
  rcases z with ⟨x, b⟩
  cases b <;> simp [reversal]

theorem reversal_involutive : Function.Involutive (reversal (X := X)) := by
  intro z
  simp [reversal]

/-- An injective map above a base map has exactly one sign on each fiber. -/
theorem signed_of_projection {t : X × Bool → X × Bool} {p : X → X}
    (hi : Function.Injective t) (hp : ∀ z : X × Bool, (t z).1 = p z.1) (z : X × Bool) :
    t z = signed p (fun i => (t (i, false)).2) z := by
  rcases z with ⟨i, b⟩
  refine Prod.ext (hp _) ?_
  cases b with
  | false => simp [signed]
  | true =>
    have hn : (t (i, true)).2 ≠ (t (i, false)).2 := by
      intro he
      have hh : (i, true) = (i, false) :=
        hi (Prod.ext ((hp (i, true)).trans (hp (i, false)).symm) he)
      simp at hh
    change (t (i, true)).2 = (true ^^ (t (i, false)).2)
    exact (show ∀ a b : Bool, a ≠ b → a = (true ^^ b) by decide) _ _ hn

theorem reversal_of_projection {t : X × Bool → X × Bool} {p : X → X}
    (hi : Function.Injective t) (hp : ∀ z : X × Bool, (t z).1 = p z.1) (z : X × Bool) :
    t (reversal z) = reversal (t z) := by
  have he : ∀ i : X, t (reversal (i, false)) = reversal (t (i, false)) := by
    intro i
    rw [signed_of_projection hi hp (reversal (i, false))]
    simp [reversal, signed, hp (i, false)]
  rcases z with ⟨i, b⟩
  cases b with
  | false => exact he i
  | true =>
    change t (reversal (reversal (i, false))) = reversal (t (reversal (i, false)))
    rw [he, reversal_involutive _, reversal_involutive _]

variable [Group G] [MulAction G X] [MulAction G (X × Bool)]

def coverSign (g : G) (i : X) := (g • (i, false)).2

theorem cover_cocycle (hp : ∀ (g : G) (z : X × Bool), (g • z).1 = g • z.1) :
    SignedCocycle (coverSign (G := G) (X := X)) := by
  intro g h i
  change ((g * h) • (i, false)).2 = _
  rw [mul_smul, signed_of_projection (MulAction.injective g) (p := fun x : X => g • x)
    (hp g) (h • (i, false))]
  simp [signed, hp h, coverSign]

theorem cover_transitive [IsPretransitive G (X × Bool)]
    (hp : ∀ (g : G) (z : X × Bool), (g • z).1 = g • z.1) :
    SheetTransitive (coverSign (G := G) (X := X)) := by
  intro a b
  obtain ⟨g, hg⟩ := exists_smul_eq G a b
  refine ⟨g, ?_⟩
  exact (signed_of_projection (MulAction.injective g) (p := fun x : X => g • x)
    (hp g) a).symm.trans hg

variable [Fintype X] [IsPretransitive G (X × Bool)]

/-- No normalization hypothesis is needed to force four fixed sheets. -/
theorem cover_obstruction (G : Type*) [Group G] [MulAction G X] [MulAction G (X × Bool)]
    [IsPretransitive G (X × Bool)] [IsMultiplyPretransitive G X 3]
    (hn : 4 ≤ Fintype.card X) (hp : ∀ (g : G) (z : X × Bool), (g • z).1 = g • z.1)
    (σ : Perm X) (t : Perm (X × Bool)) (ht : ∀ z : X × Bool, (t z).1 = σ z.1) :
    ∃ g : G, 4 ≤ fixCount (fun z => g • t z) := by
  obtain ⟨g, hg⟩ := triple_obstruction hn (cover_cocycle hp) (cover_transitive hp)
    σ (fun i => (t (i, false)).2)
  have he : (fun z => g • t z) = shifted coverSign σ (fun i => (t (i, false)).2) g := by
    funext z
    rw [shifted_eq]
    exact (signed_of_projection (MulAction.injective g) (p := fun x : X => g • x)
      (hp g) (t z)).trans (congrArg (signed (fun x : X => g • x) (coverSign g))
        (signed_of_projection t.injective ht z))
  exact ⟨g, he.symm ▸ hg⟩

/-- Normalization converts the four fixed sheets into a stable orbit. -/
theorem cover_stable [Fintype G] [IsMultiplyPretransitive G X 3]
    (hn : 4 ≤ Fintype.card X) (hp : ∀ (g : G) (z : X × Bool), (g • z).1 = g • z.1)
    (σ : Perm X) (t : Perm (X × Bool)) (ht : ∀ z : X × Bool, (t z).1 = σ z.1)
    (hs : NormalizesAction G t) :
    0 < stableCount G (admissible reversal) (Prod.map t t) := by
  have hc := reversal_of_projection t.injective ht
  have hg (g : G) := reversal_of_projection (MulAction.injective g)
    (p := fun x : X => g • x) (hp g)
  exact (stable_iff_four G reversal t reversal_involutive reversal_free hc hg hs).mpr
    (cover_obstruction G hn hp σ t ht)

theorem alternating_cover_stable [Fintype G] [DecidableEq X] (hn : 5 ≤ Fintype.card X)
    (hG : alternatingGroup X ≤ (toPermHom G X).range)
    (hp : ∀ (g : G) (z : X × Bool), (g • z).1 = g • z.1)
    (σ : Perm X) (t : Perm (X × Bool)) (ht : ∀ z : X × Bool, (t z).1 = σ z.1)
    (hs : NormalizesAction G t) :
    0 < stableCount G (admissible reversal) (Prod.map t t) := by
  have := alternating_triples hn hG
  exact cover_stable (by omega) hp σ t ht hs

end Orthogonal
