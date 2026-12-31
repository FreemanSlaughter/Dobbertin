import Orthogonal.Local

/-! Translation of integer congruences into field statements for norm twists. -/
namespace Orthogonal

variable {K L : Type*} [Field K] [Field L]

theorem norm_product (r m : ℕ) : M m * normExponent r m = M (r * m) :=
  Nat.mul_div_cancel' (Nat.pow_sub_one_dvd_pow_sub_one 2 (dvd_mul_left m r))

theorem norm_ge_degree (r m : ℕ) (hm : 0 < m) : r ≤ normExponent r m := by
  rw [normExponent_eq r m hm]
  calc
    r = ∑ _i ∈ Finset.range r, (1 : ℕ) := by simp
    _ ≤ _ := Finset.sum_le_sum (fun _ _ => Nat.pow_pos (Nat.pow_pos (by decide)))

theorem apn_frobenius [CharP K 2] (d m : ℕ) : APN K (d * 2 ^ m) ↔ APN K d := by
  have he (a x : K) : deriv (d * 2 ^ m) a x = iterateFrobenius K 2 m (deriv d a x) := by
    rw [deriv, deriv, map_add, iterateFrobenius_def, iterateFrobenius_def, pow_mul, pow_mul]
  unfold APN
  simp_rw [he, (iterateFrobenius K 2 m).injective.eq_iff]

variable [Fintype K]

theorem apn_mod_iff {n d e : ℕ} (hK : Fintype.card K = 2 ^ n)
    (hd : d ≠ 0) (he : e ≠ 0) (hc : d ≡ e [MOD M n]) :
    APN K d ↔ APN K e := by
  have hp (x : K) : x ^ d = x ^ e := by
    by_cases hx : x = 0
    · simp [hx, zero_pow hd, zero_pow he]
    apply pow_eq_pow_of_modEq hc
    rw [M, ← hK]
    exact FiniteField.pow_card_sub_one_eq_one x hx
  unfold APN deriv
  simp_rw [hp]

/-- The offsets may have either sign. Distinct hypotheses on d and e ensure
the intended value zero at the origin for both power maps. -/
theorem apn_norm_restrict {r m d e : ℕ} {z : ℤ} (ι : K →+* L)
    (hK : Fintype.card K = 2 ^ m) (hm : 0 < m) (hd : d ≠ 0) (he : e ≠ 0)
    (hbig : (d : ℤ) ≡ (normExponent r m : ℤ) + z [ZMOD M (r * m)])
    (hsmall : (e : ℤ) ≡ (r : ℤ) + z [ZMOD M m]) (h : APN L d) : APN K e := by
  have hdiv : (M m : ℤ) ∣ M (r * m) :=
    Int.natCast_dvd_natCast.mpr (Dvd.intro _ (norm_product r m))
  have hc := ((hbig.of_dvd hdiv).trans (norm_twist_mod r m hm z)).trans hsmall.symm
  exact (apn_mod_iff hK hd he (Int.natCast_modEq_iff.mp hc)).mp (apn_restrict ι h)

theorem dobbertin_restrict {r m : ℕ} (ι : K →+* L) (hK : Fintype.card K = 2 ^ m)
    (hr : 3 ≤ r) (hm : 0 < m) (h : APN L (normExponent r m - 2)) : APN K (r - 2) := by
  have hN := norm_ge_degree r m hm
  apply apn_norm_restrict (r := r) (z := -2) ι hK hm (by omega) (by omega) _ _ h
  · rw [Int.ofNat_sub (by omega), sub_eq_add_neg, Nat.cast_ofNat]
  · rw [Int.ofNat_sub (by omega), sub_eq_add_neg, Nat.cast_ofNat]

/-- Raising a norm to the base-field size fixes it, at exponent level. -/
theorem norm_fixed (r m : ℕ) :
    ((normExponent r m : ℤ) * (2 : ℤ) ^ m) ≡ (normExponent r m : ℤ)
      [ZMOD M (r * m)] := by
  apply Int.ModEq.symm
  rw [Int.modEq_iff_dvd, ← mul_sub_one]
  have hp : (M m : ℤ) = (2 : ℤ) ^ m - 1 := by
    rw [M, Int.ofNat_sub (Nat.pow_pos (by decide)), Int.natCast_pow, Nat.cast_ofNat, Nat.cast_one]
  rw [← hp, ← Int.natCast_mul, Nat.mul_comm (normExponent r m), norm_product]

/-- Raising a signed twist by a whole base-field Frobenius preserves APN.
For z = ±2^s this shifts s to s + m. -/
theorem norm_periodic [CharP K 2] {r m d e : ℕ} {z : ℤ}
    (hK : Fintype.card K = 2 ^ (r * m)) (hd : d ≠ 0) (he : e ≠ 0)
    (h₁ : (d : ℤ) ≡ (normExponent r m : ℤ) + z [ZMOD M (r * m)])
    (h₂ : (e : ℤ) ≡ (normExponent r m : ℤ) + z * (2 : ℤ) ^ m [ZMOD M (r * m)]) :
    APN K d ↔ APN K e := by
  have hmul := h₁.mul_right ((2 : ℤ) ^ m)
  rw [add_mul] at hmul
  have hc := (hmul.trans ((norm_fixed r m).add_right _)).trans h₂.symm
  have heq : d * 2 ^ m ≡ e [MOD M (r * m)] := by
    rw [← Int.natCast_modEq_iff, Int.natCast_mul, Int.natCast_pow, Nat.cast_ofNat]
    exact hc
  exact (apn_frobenius d m).symm.trans (apn_mod_iff hK
    (mul_ne_zero hd (pow_ne_zero m (by decide))) he heq)

/-- Every offset prime to three is excluded in even relative degree over
an odd-degree base. The offset can be negative. -/
theorem even_over_odd [CharP K 2] {r m d : ℕ} {z : ℤ}
    (hK : Fintype.card K = 2 ^ (r * m)) (hr : Even r) (hm : Odd m)
    (hd : d ≠ 0) (hz : ¬ (3 : ℤ) ∣ z)
    (ht : (d : ℤ) ≡ (normExponent r m : ℤ) + z [ZMOD M (r * m)]) :
    ¬ APN K d := by
  intro h
  have h₁ := apn_gcd_even hK (hr.mul_right m) hd h
  have h₂ := Nat.gcd_dvd_left d (M (r * m))
  rw [h₁] at h₂
  have h₃ := three_dvd_M (hr.mul_right m)
  have hc := Nat.prime_three.coprime_iff_not_dvd.mpr (three_not_dvd_M hm)
  have hN : 3 ∣ normExponent r m := hc.dvd_of_dvd_mul_left (by rw [norm_product]; exact h₃)
  have hd' : (3 : ℤ) ∣ (d : ℤ) := Int.natCast_dvd_natCast.mpr h₂
  have hN' : (3 : ℤ) ∣ (normExponent r m : ℤ) := Int.natCast_dvd_natCast.mpr hN
  have hM' : (3 : ℤ) ∣ (M (r * m) : ℤ) := Int.natCast_dvd_natCast.mpr h₃
  exact hz ((dvd_add_right hN').mp ((ht.of_dvd hM').dvd_iff.mp hd'))

theorem even_over_odd_twists [CharP K 2] {r m d : ℕ} (s : ℕ)
    (hK : Fintype.card K = 2 ^ (r * m)) (hr : Even r) (hm : Odd m)
    (hd : d ≠ 0)
    (ht : ((d : ℤ) ≡ (normExponent r m : ℤ) + (2 : ℤ) ^ s [ZMOD M (r * m)]) ∨
          ((d : ℤ) ≡ (normExponent r m : ℤ) - (2 : ℤ) ^ s [ZMOD M (r * m)])) :
    ¬ APN K d := by
  have hz : ¬ (3 : ℤ) ∣ (2 : ℤ) ^ s := by
    have hn : ¬ 3 ∣ (2 : ℕ) ^ s :=
      fun h => (by decide : ¬ 3 ∣ (2 : ℕ)) (Nat.prime_three.dvd_of_dvd_pow h)
    exact_mod_cast hn
  rcases ht with ht | ht
  · exact even_over_odd hK hr hm hd hz ht
  · rw [sub_eq_add_neg] at ht
    exact even_over_odd hK hr hm hd (by simpa using hz) ht

end Orthogonal
