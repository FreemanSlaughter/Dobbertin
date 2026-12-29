import Orthogonal.Norm

/-! A large nonzero differential fiber for positive relative-norm twists. -/
namespace Orthogonal
open Finset
open scoped Classical
noncomputable section

theorem normExponent_succ (t m : ℕ) (hm : 0 < m) :
    normExponent (t + 1) m = 2 ^ m * normExponent t m + 1 := by
  rw [normExponent_eq _ _ hm, normExponent_eq _ _ hm, sum_range_succ', mul_sum]
  simp_rw [pow_succ', pow_zero]

theorem norm_gap (t m : ℕ) (hm : 0 < m) :
    M m * (normExponent (t + 1) m + normExponent t m) < normExponent (t + 2) m - 1 := by
  rw [normExponent_succ (t + 1) m hm, Nat.add_sub_cancel, M, Nat.sub_mul, one_mul,
    Nat.mul_add]
  have h := normExponent_succ t m hm
  have hpos : 0 < 2 ^ m * normExponent (t + 1) m :=
    Nat.mul_pos (Nat.pow_pos (by decide)) (by omega)
  omega

theorem norm_sum_even {t m : ℕ} (ht : 0 < t) (hm : 0 < m) :
    Even (normExponent (t + 1) m + normExponent t m) := by
  have he : Even ((2 ^ m : ℕ) ^ t) := (even_two.pow_of_ne_zero hm.ne').pow_of_ne_zero ht.ne'
  rw [normExponent_eq _ _ hm, normExponent_eq _ _ hm, sum_range_succ]
  obtain ⟨u, hu⟩ := he
  exact ⟨(∑ i ∈ range t, (2 ^ m : ℕ) ^ i) + u, by omega⟩

variable {K : Type*} [Field K] [Fintype K]

/-- The input and its translate both have norm b when R is the norm exponent. -/
def normSlice (R : ℕ) (b : K) : Finset K :=
  (fiber R 1 0).filter (fun x => x ^ R = b)

variable [CharP K 2]

@[simp] theorem mem_normSlice {R : ℕ} {b x : K} :
    x ∈ normSlice R b ↔ x ^ R = b ∧ (x + 1) ^ R = b := by
  rw [normSlice, mem_filter, mem_fiber, deriv, CharTwo.add_eq_zero]
  exact ⟨fun h => ⟨h.2, h.1.symm.trans h.2⟩, fun h => ⟨h.1.trans h.2.symm, h.1⟩⟩

theorem normSlice_even (R : ℕ) (b : K) : Even (normSlice R b).card := by
  have hs (x : K) (hx : x ∈ normSlice R b) : x + 1 ∈ normSlice R b := by
    rw [mem_normSlice, CharTwo.add_cancel_right, and_comm]
    exact mem_normSlice.mp hx
  rw [card_by_involution (normSlice R b) (fun x => x + 1)
    (fun x => CharTwo.add_cancel_right x 1) (fun x => by simp) hs]
  exact Even.mul_left (by decide : Even 2) _

omit [CharP K 2] in
theorem common_root {m r : ℕ} (hK : Fintype.card K = 2 ^ (r * m))
    (hR : normExponent r m ≠ 0) {x : K} (hx : x ∈ fiber (normExponent r m) 1 0) :
    x ^ normExponent r m ∈ roots K (M m) := by
  have hx0 : x ≠ 0 := by
    rintro rfl
    simp [deriv, zero_pow hR] at hx
  rw [mem_roots, ← pow_mul, mul_comm, norm_product, M, ← hK,
    FiniteField.pow_card_sub_one_eq_one x hx0]

/-- Count before any rounding. All the equal-norm inputs contribute. -/
theorem slice_density {r m : ℕ} (hK : Fintype.card K = 2 ^ (r * m))
    (hr : 0 < r) (hm : 0 < m) :
    ∃ b ∈ roots K (M m), normExponent r m - 1 ≤
      M m * (normSlice (normExponent r m) b).card := by
  have hR := (hr.trans_le (norm_ge_degree r m hm)).ne'
  have hM : M m ≠ 0 := Nat.ne_of_gt (Nat.sub_pos_of_lt (Nat.one_lt_two_pow hm.ne'))
  have hprod : M m * normExponent r m = Fintype.card K - 1 := by
    rw [norm_product, M, hK]
  have hsum : (fiber (normExponent r m) (1 : K) 0).card =
      ∑ b ∈ roots K (M m), (normSlice (normExponent r m) b).card :=
    card_eq_sum_card_fiberwise (f := fun x : K => x ^ normExponent r m)
      (fun _ hx => common_root hK hR hx)
  obtain ⟨b, hb, hmax⟩ := (roots K (M m)).exists_max_image
    (fun y => (normSlice (normExponent r m) y).card) ⟨1, by simp⟩
  rw [zero_count _ hR, Nat.gcd_eq_left (Dvd.intro _ ((mul_comm _ _).trans hprod))] at hsum
  refine ⟨b, hb, ?_⟩
  calc
    _ = _ := hsum
    _ ≤ ∑ _y ∈ roots K (M m), (normSlice (normExponent r m) b).card := sum_le_sum hmax
    _ = _ := by
      rw [sum_const, smul_eq_mul, roots_card _ hM, Nat.gcd_eq_left (Dvd.intro _ hprod)]

/-- The strict gap and evenness give a simple explicit lower bound.
The same slice works for every twist at once. -/
theorem large_normSlice {r m : ℕ} (hK : Fintype.card K = 2 ^ (r * m))
    (hr : 3 ≤ r) (hm : 0 < m) :
    ∃ b ∈ roots K (M m), normExponent r m - 1 ≤ M m * (normSlice (normExponent r m) b).card ∧
      normExponent (r - 1) m + normExponent (r - 2) m + 2 ≤ (normSlice (normExponent r m) b).card := by
  obtain ⟨b, hb, hc⟩ := slice_density hK (by omega) hm
  refine ⟨b, hb, hc, ?_⟩
  have hgap := norm_gap (r - 2) m hm
  have he := norm_sum_even (t := r - 2) (by omega) hm
  rw [show r - 2 + 1 = r - 1 by omega, show r - 2 + 2 = r by omega] at hgap
  rw [show r - 2 + 1 = r - 1 by omega] at he
  have hlt := Nat.lt_of_mul_lt_mul_left (hgap.trans_le hc)
  obtain ⟨u, hu⟩ := he
  obtain ⟨v, hv⟩ := normSlice_even (normExponent r m) b
  omega

/-- On an equal-norm pair the derivative is a power of the common norm. -/
theorem positive_deriv (R c s : ℕ) {x b : K} (hx : x ∈ normSlice R b) :
    deriv (c * R + 2 ^ s) 1 x = b ^ c := by
  obtain ⟨hu, hv⟩ := mem_normSlice.mp hx
  rw [deriv, pow_add, pow_add, mul_comm c R, pow_mul, pow_mul, hu, hv,
    ← mul_add, add_pow_char_pow, one_pow, CharTwo.add_cancel_left, mul_one]

theorem positive_large_fiber {r m : ℕ} (hK : Fintype.card K = 2 ^ (r * m))
    (hr : 3 ≤ r) (hm : 0 < m) :
    ∃ b ∈ roots K (M m), ∀ c s : ℕ, normExponent (r - 1) m + normExponent (r - 2) m + 2 ≤
      (fiber (c * normExponent r m + 2 ^ s) 1 (b ^ c)).card := by
  obtain ⟨b, hb, _, hc⟩ := large_normSlice hK hr hm
  exact ⟨b, hb, fun c s => hc.trans (card_le_card (fun _ hx =>
    mem_fiber.mpr (positive_deriv _ c s hx)))⟩

/-- All positive representatives have the same large differential fiber. -/
theorem positive_mod_large_fiber {r m : ℕ} (hK : Fintype.card K = 2 ^ (r * m))
    (hr : 3 ≤ r) (hm : 0 < m) :
    ∃ b ∈ roots K (M m), ∀ c s d : ℕ, d ≠ 0 →
      d ≡ c * normExponent r m + 2 ^ s [MOD M (r * m)] →
      normExponent (r - 1) m + normExponent (r - 2) m + 2 ≤ (fiber d 1 (b ^ c)).card := by
  obtain ⟨b, hb, hcount⟩ := positive_large_fiber hK hr hm
  refine ⟨b, hb, ?_⟩
  intro c s d hd ht
  have he : c * normExponent r m + 2 ^ s ≠ 0 := Nat.ne_of_gt
    (Nat.add_pos_right _ (Nat.pow_pos (by decide)))
  have hp (x : K) : x ^ d = x ^ (c * normExponent r m + 2 ^ s) := by
    by_cases hx : x = 0
    · rw [hx, zero_pow hd, zero_pow he]
    apply pow_eq_pow_of_modEq ht
    rw [M, ← hK]
    exact FiniteField.pow_card_sub_one_eq_one x hx
  refine (hcount c s).trans (card_le_card ?_)
  intro x hx
  rw [mem_fiber, deriv, hp, hp]
  exact mem_fiber.mp hx

/-- Includes the positive norm twist (c = 1), even over the binary base. -/
theorem positive_not_apn {r m : ℕ} (c s : ℕ) (hK : Fintype.card K = 2 ^ (r * m))
    (hr : 3 ≤ r) (hm : 0 < m) :
    ¬ APN K (c * normExponent r m + 2 ^ s) := by
  intro h
  obtain ⟨b, _, hcount⟩ := positive_large_fiber hK hr hm
  have hc := hcount c s
  have hsmall := (apn_iff_card _).mp h 1 one_ne_zero (b ^ c)
  have hbound := norm_ge_degree (r - 1) m hm
  omega

theorem positive_mod_not_apn {r m d : ℕ} (c s : ℕ) (hK : Fintype.card K = 2 ^ (r * m))
    (hr : 3 ≤ r) (hm : 0 < m) (hd : d ≠ 0)
    (ht : d ≡ c * normExponent r m + 2 ^ s [MOD M (r * m)]) : ¬ APN K d := by
  have he : c * normExponent r m + 2 ^ s ≠ 0 := Nat.ne_of_gt
    (Nat.add_pos_right _ (Nat.pow_pos (by decide)))
  exact fun h => positive_not_apn c s hK hr hm ((apn_mod_iff hK hd he ht).mp h)

end
end Orthogonal
