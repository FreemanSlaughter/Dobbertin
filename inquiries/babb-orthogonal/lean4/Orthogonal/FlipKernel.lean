import Orthogonal.Faithful

/-! The actual flip kernel of a signed action. -/
namespace Orthogonal
open Equiv Equiv.Perm MulAction Finset
open scoped Classical

variable {G X : Type*} [Group G] [MulAction G X] {w : G → X → Bool}

def flipKernel (w : G → X → Bool) : Set (X → Bool) :=
  {f | ∃ g : G, (∀ i : X, g • i = i) ∧ w g = f}

def KernelActive (w : G → X → Bool) : Prop :=
  ∃ f ∈ flipKernel w, ∃ i : X, f i = true

/-- Distinguish an actual group of signed permutations from a group
parametrizing them with repetitions. -/
def SheetFaithful (w : G → X → Bool) : Prop :=
  ∀ g : G, (∀ z : X × Bool, signed (fun i => g • i) (w g) z = z) → g = 1

theorem base_transitive (ht : SheetTransitive w) : IsPretransitive G X := by
  apply (isPretransitive_iff G X).mpr
  intro i j
  obtain ⟨g, hg⟩ := ht (i, false) (j, false)
  exact ⟨g, congrArg Prod.fst hg⟩

theorem kernel_zero (hw : SignedCocycle w) : (fun _ => false) ∈ flipKernel w :=
  ⟨1, one_smul G, funext (sign_one hw)⟩

theorem kernel_closed (hw : SignedCocycle w) : FlipClosed (flipKernel w) := by
  rintro _ ⟨u, hu, rfl⟩ _ ⟨v, hv, rfl⟩
  refine ⟨v * u, fun i => by rw [mul_smul, hu, hv], ?_⟩
  funext i
  rw [hw, hu]

theorem kernel_invariant (hw : SignedCocycle w) : FlipInvariant G (flipKernel w) := by
  rintro g _ ⟨u, hu, rfl⟩
  let k := g⁻¹ * u * g
  have hk (i : X) : k • i = i := by
    rw [show k = g⁻¹ * u * g from rfl, mul_smul, mul_smul, hu, inv_smul_smul]
  refine ⟨k, hk, ?_⟩
  funext i
  have he : g * k = u * g := by rw [show k = g⁻¹ * u * g from rfl, ← mul_assoc, mul_inv_cancel_left]
  have hh := sign_transport hw he i
  rw [hk] at hh
  exact (show ∀ a b c : Bool, (a ^^ b) = (b ^^ c) → a = c by decide) _ _ _ hh

theorem kernel_active (hw : SignedCocycle w) (ht : SheetTransitive w) (hnz : KernelActive w) :
    Active (flipKernel w) := by
  have := base_transitive ht
  exact active_of_nonzero G (kernel_invariant hw) hnz

theorem kernel_dichotomy (hw : SignedCocycle w) (hf : SheetFaithful w) :
    ¬KernelActive w ↔ Function.Injective (toPermHom G X) := by
  constructor
  · intro hz g h he
    have hu (i : X) : (h⁻¹ * g) • i = i := by
      have heq : g • i = h • i := congrArg (fun p : Perm X => p i) he
      rw [mul_smul, heq, inv_smul_smul]
    have hs (i : X) : w (h⁻¹ * g) i = false := by
      by_contra hi
      exact hz ⟨_, ⟨h⁻¹ * g, hu, rfl⟩, i, Bool.eq_true_of_not_eq_false hi⟩
    have hh := hf (h⁻¹ * g) (fun z => by simp [signed, hu, hs])
    exact (inv_mul_eq_one.mp hh).symm
  · rintro hk ⟨_, ⟨g, hg, rfl⟩, i, hi⟩
    have he : toPermHom G X g = 1 := by ext j; exact hg j
    have hg1 : g = 1 := hk (he.trans (map_one _).symm)
    rw [hg1, sign_one hw] at hi
    contradiction

/-- The actual shift law is equivalent to the family of individual fiber tests. -/
theorem kernel_law_iff [Fintype X] (hw : SignedCocycle w) (σ : Perm X) (s : X → Bool) :
    ThinShift w σ s ↔ ∀ g : G,
      LiftLaw (flipKernel w) (fun i => g • σ i) (shiftSign w σ s g) := by
  constructor
  · intro hl g
    rw [liftLaw_iff_forbidden]
    rintro i j hij hi hj _ ⟨u, hu, rfl⟩ he
    exact (thin_shift_iff_stabilizer hw σ s).mp hl i j hij g hi hj ⟨u, hu i, hu j, he⟩
  · intro hl g
    have hh := hl g _ (kernel_zero hw)
    simpa only [Bool.xor_false, shifted] using hh

/-- All active coordinates give an exact test, including sufficiency. -/
theorem active_shift_iff [Fintype X] (hw : SignedCocycle w)
    (ht : SheetTransitive w) (hnz : KernelActive w) (σ : Perm X) (s : X → Bool) :
    ThinShift w σ s ↔ ∀ (g : G) (i j : X), i ≠ j → g • σ i = i → g • σ j = j →
      same (flipKernel w) i j ∧ shiftSign w σ s g i ≠ shiftSign w σ s g j := by
  rw [kernel_law_iff hw]
  exact forall_congr' fun g => liftLaw_iff_same (kernel_closed hw)
    (kernel_active hw ht hnz) _ _

def OppositeSigns (w : G → X → Bool) (σ : Perm X) (s : X → Bool) : Prop :=
  ∀ (g : G) (i j : X), i ≠ j → g • σ i = i → g • σ j = j →
    shiftSign w σ s g i ≠ shiftSign w σ s g j

theorem diagonal_shift_iff [Fintype X] (hw : SignedCocycle w)
    (hd : flipKernel w = diagonal X) (σ : Perm X) (s : X → Bool) :
    ThinShift w σ s ↔ OppositeSigns w σ s := by
  rw [kernel_law_iff hw, hd]
  exact forall_congr' fun g => diagonal_iff _ _

/-- If each pair can be fixed, thinness forces the entire kernel to be
the two constant functions. -/
theorem diagonal_of_pairs [Fintype X] (hw : SignedCocycle w)
    (ht : SheetTransitive w) (hnz : KernelActive w) {σ : Perm X} {s : X → Bool}
    (hl : ThinShift w σ s) (hp : ∀ i j : X, i ≠ j → ∃ g : G, g • σ i = i ∧ g • σ j = j) :
    flipKernel w = diagonal X := by
  have hsub : flipKernel w ⊆ diagonal X := by
    intro f hf i j
    by_cases hij : i = j
    · rw [hij]
    obtain ⟨g, hi, hj⟩ := hp i j hij
    exact ((active_shift_iff hw ht hnz σ s).mp hl g i j hij hi hj).1 f hf
  refine Set.Subset.antisymm hsub ?_
  intro f hf
  obtain ⟨u, hu, i, hi⟩ := hnz
  cases he : f i with
  | false =>
    have heq : f = (fun _ => false) := funext fun j => (hf j i).trans he
    exact heq.symm ▸ kernel_zero hw
  | true =>
    have heq : f = u := funext fun j =>
      ((hf j i).trans he).trans ((hsub hu j i).trans hi).symm
    exact heq.symm ▸ hu

end Orthogonal
