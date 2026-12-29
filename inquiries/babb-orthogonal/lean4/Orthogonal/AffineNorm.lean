import Orthogonal.Positive
import Orthogonal.Trace

/-! A single large fiber works for all maps affine on each relative-norm class. -/
namespace Orthogonal
open Finset
open scoped Classical
noncomputable section

variable {K L : Type*} [Field K] [Field L] [Fintype K] [Fintype L] [Algebra K L] [CharP L 2]

/-- The additive map and translation may be chosen independently for every norm. -/
def affineByNorm (A : K → L →+ L) (v : K → L) (x : L) : L :=
  A (Algebra.norm K x) x + v (Algebra.norm K x)

/-- The exponent calculation supplies an actual common, nonzero field norm. -/
theorem common_norm {r m : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hr3 : 3 ≤ r) (hm : 0 < m) :
    ∃ b : K, b ≠ 0 ∧ normExponent r m - 1 ≤ M m *
      (univ.filter (fun x : L => Algebra.norm K x = b ∧ Algebra.norm K (x + 1) = b)).card ∧
      normExponent (r - 1) m + normExponent (r - 2) m + 2 ≤
      (univ.filter (fun x : L => Algebra.norm K x = b ∧ Algebra.norm K (x + 1) = b)).card := by
  obtain ⟨z, hz, hden, hc⟩ := large_normSlice (relative_size hK hr) hr3 hm
  obtain ⟨x, hx⟩ := card_pos.mp (lt_of_lt_of_le (by omega) hc)
  have he : algebraMap K L (Algebra.norm K x) = z :=
    (norm_value hK hr hm x).trans (mem_normSlice.mp hx).1
  have hn : Algebra.norm K x ≠ 0 := by
    intro hzero
    rw [hzero, map_zero] at he
    have hM : M m ≠ 0 := Nat.ne_of_gt (Nat.sub_pos_of_lt (Nat.one_lt_two_pow hm.ne'))
    have hone := mem_roots.mp hz
    rw [← he, zero_pow hM] at hone
    exact zero_ne_one hone
  have hle : (normSlice (normExponent r m) z).card ≤ (univ.filter
      (fun y : L => Algebra.norm K y = Algebra.norm K x ∧
        Algebra.norm K (y + 1) = Algebra.norm K x)).card := by
    apply card_le_card
    intro y hy
    obtain ⟨hy1, hy2⟩ := mem_normSlice.mp hy
    refine mem_filter.mpr ⟨mem_univ _, ?_, ?_⟩
    · exact (algebraMap K L).injective ((norm_value hK hr hm y).trans (hy1.trans he.symm))
    · exact (algebraMap K L).injective
        ((norm_value hK hr hm (y + 1)).trans (hy2.trans he.symm))
  exact ⟨Algebra.norm K x, hn, hden.trans (Nat.mul_le_mul_left _ hle), hc.trans hle⟩

omit [Fintype K] [Fintype L] in
theorem affineByNorm_deriv (A : K → L →+ L) (v : K → L) {x : L} {b : K}
    (hx : Algebra.norm K x = b) (hy : Algebra.norm K (x + 1) = b) :
    affineByNorm A v x + affineByNorm A v (x + 1) = A b 1 := by
  rw [affineByNorm, affineByNorm, hx, hy, map_add, add_add_add_comm,
    CharTwo.add_self_eq_zero, add_zero, CharTwo.add_cancel_left]

omit [Fintype K] [Fintype L] in
/-- A pair with common norm b transports to every direction by scaling. -/
theorem affineByNorm_scaled (A : K → L →+ L) (v : K → L) (a : L) {x : L} {b : K}
    (hx : Algebra.norm K x = b) (hy : Algebra.norm K (x + 1) = b) :
    affineByNorm A v (a * x) + affineByNorm A v (a * x + a) =
      A (Algebra.norm K a * b) a := by
  have ht : Algebra.norm K (a * x + a) = Algebra.norm K a * b := by
    rw [← mul_add_one, map_mul, hy]
  rw [affineByNorm, affineByNorm, ht, map_mul (Algebra.norm K), hx, map_add,
    add_add_add_comm, CharTwo.add_self_eq_zero, add_zero, CharTwo.add_cancel_left]

/-- All these maps share a single obstructing norm. -/
theorem affineByNorm_large_fiber {r m : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hr3 : 3 ≤ r) (hm : 0 < m) :
    ∃ b : K, b ≠ 0 ∧ ∀ (A : K → L →+ L) (v : K → L),
      normExponent (r - 1) m + normExponent (r - 2) m + 2 ≤
      (univ.filter (fun x => affineByNorm A v x + affineByNorm A v (x + 1) = A b 1)).card := by
  obtain ⟨b, hb, _, hc⟩ := common_norm hK hr hr3 hm
  refine ⟨b, hb, fun A v => hc.trans (card_le_card ?_)⟩
  intro x hx
  obtain ⟨_, hu, hv⟩ := mem_filter.mp hx
  exact mem_filter.mpr ⟨mem_univ _, affineByNorm_deriv A v hu hv⟩

theorem affineByNorm_all_directions {r m : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hr3 : 3 ≤ r) (hm : 0 < m) :
    ∃ b : K, b ≠ 0 ∧ ∀ (a : L), a ≠ 0 → ∀ (A : K → L →+ L) (v : K → L),
      normExponent (r - 1) m + normExponent (r - 2) m + 2 ≤
      (univ.filter (fun x => affineByNorm A v x + affineByNorm A v (x + a) =
        A (Algebra.norm K a * b) a)).card := by
  obtain ⟨b, hb, _, hc⟩ := common_norm hK hr hr3 hm
  refine ⟨b, hb, fun a ha A v => hc.trans (card_le_card_of_injOn (fun t => a * t) ?_ ?_)⟩
  · intro x hx
    obtain ⟨_, hu, hv⟩ := mem_filter.mp hx
    exact mem_filter.mpr ⟨mem_univ _, affineByNorm_scaled A v a hu hv⟩
  · exact fun _ _ _ _ he => mul_left_cancel₀ ha he

/-- Four distinct inputs can be selected before any of the affine pieces. -/
theorem affineByNorm_collision {r m : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hr3 : 3 ≤ r) (hm : 0 < m) :
    ∃ x y : L, y ≠ x ∧ y ≠ x + 1 ∧ ∀ (A : K → L →+ L) (v : K → L),
      affineByNorm A v x + affineByNorm A v (x + 1) =
      affineByNorm A v y + affineByNorm A v (y + 1) := by
  obtain ⟨b, _, _, hc⟩ := common_norm hK hr hr3 hm
  obtain ⟨x, hx⟩ := card_pos.mp (lt_of_lt_of_le (by omega) hc)
  have hbound := norm_ge_degree (r - 1) m hm
  have hpair := card_pair (show x ≠ x + 1 by simp)
  obtain ⟨y, hy, hn⟩ := exists_mem_notMem_of_card_lt_card
    (lt_of_lt_of_le (lt_of_eq_of_lt hpair (by omega)) hc)
  simp only [mem_insert, mem_singleton, not_or] at hn
  obtain ⟨_, hx₁, hx₂⟩ := mem_filter.mp hx
  obtain ⟨_, hy₁, hy₂⟩ := mem_filter.mp hy
  exact ⟨x, y, hn.1, hn.2, fun A v =>
    (affineByNorm_deriv A v hx₁ hx₂).trans (affineByNorm_deriv A v hy₁ hy₂).symm⟩

omit [CharP L 2] in
/-- The positive-sign power formula also holds at zero. -/
theorem norm_plus_power {r m : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hm : 0 < m) (c s : ℕ) (x : L) :
    algebraMap K L (Algebra.norm K x) ^ c * x ^ (2 ^ s) =
      x ^ (c * normExponent r m + 2 ^ s) := by
  rw [norm_value hK hr hm, pow_add, mul_comm c, pow_mul]

theorem norm_plus_not_apn {r m : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hr3 : 3 ≤ r) (hm : 0 < m) (s : ℕ) :
    ¬ APN L (normExponent r m + 2 ^ s) := by
  simpa only [one_mul] using positive_not_apn 1 s (relative_size hK hr) hr3 hm

end
end Orthogonal
