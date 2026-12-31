import Orthogonal.Local
import Mathlib.Algebra.Group.AddChar

/-! Integral multiplicative correlations of a power Walsh row. -/
namespace Orthogonal
open Finset
open scoped Classical
noncomputable section

variable {K : Type*} [Field K] [Fintype K] {d : ℕ}

def row (χ : AddChar K ℤ) (d : ℕ) (a : K) : ℤ := ∑ x : K, χ (a * x + x ^ d)

theorem row_def (χ : AddChar K ℤ) (d : ℕ) (a : K) :
    row χ d a = ∑ x : K, χ (a * x + x ^ d) := rfl

theorem power_bijective (hd : d ≠ 0) (hg : Nat.gcd d (Fintype.card K - 1) = 1) :
    Function.Bijective (fun x : K => x ^ d) := by
  apply Finite.injective_iff_bijective.mp
  intro x y h
  change x ^ d = y ^ d at h
  by_cases hy : y = 0
  · rw [hy, zero_pow hd] at h
    rw [hy]
    exact by_contra fun hx => pow_ne_zero d hx h
  have hle : (roots K d).card ≤ 1 := by rw [roots_card d hd, hg]
  have hxy : x / y ∈ roots K d := by
    rw [mem_roots, div_pow, div_eq_one_iff_eq (pow_ne_zero d hy)]
    exact h
  exact (div_eq_one_iff_eq hy).mp (card_le_one.mp hle _ hxy _ (by simp))

variable {χ : AddChar K ℤ}

/-- The zero additive character in Mathlib has constant value one. -/
theorem character_sum (hχ : χ ≠ 0) (t : K) :
    (∑ a : K, χ (a * t)) = if t = 0 then (Fintype.card K : ℤ) else 0 := by
  by_cases ht : t = 0
  · simp [ht]
  rw [ite_eq_right ht, ← AddChar.sum_eq_zero_iff_ne_zero.mpr hχ]
  exact Fintype.sum_equiv (Equiv.mulRight₀ t ht) _ _ (fun _ => rfl)

theorem power_sum (hχ : χ ≠ 0) (hp : Function.Bijective (fun x : K => x ^ d)) (t : K) :
    (∑ a : K, χ (t * a ^ d)) = if t = 0 then (Fintype.card K : ℤ) else 0 := by
  rw [← character_sum hχ t]
  exact Fintype.sum_bijective _ hp _ _ (fun x => congrArg χ (mul_comm t (x ^ d)))

theorem row_zero (hχ : χ ≠ 0) (hp : Function.Bijective (fun x : K => x ^ d)) :
    row χ d 0 = 0 := by
  simpa [row] using power_sum hχ hp 1

variable [CharP K 2]

theorem row_inverse (hχ : χ ≠ 0) (d : ℕ) (x b : K) :
    (∑ a : K, row χ d a * χ (a * x + b)) =
      (Fintype.card K : ℤ) * χ (x ^ d + b) := by
  unfold row
  simp_rw [sum_mul, ← AddChar.map_add_eq_mul]
  rw [sum_comm]
  have hh (y : K) :
      (∑ a : K, χ (a * y + y ^ d + (a * x + b))) =
        if y = x then (Fintype.card K : ℤ) * χ (y ^ d + b) else 0 := by
    have hid (a : K) : a * y + y ^ d + (a * x + b) = a * (y + x) + (y ^ d + b) := by ring
    simp_rw [hid, AddChar.map_add_eq_mul χ (_ * (y + x))]
    rw [← sum_mul, character_sum hχ, CharTwo.add_eq_zero, ite_mul, zero_mul]
  simp_rw [hh]
  exact Fintype.sum_ite_eq' x (fun y => (Fintype.card K : ℤ) * χ (y ^ d + b))

theorem row_autocorrelation (hχ : χ ≠ 0) (hp : Function.Bijective (fun x : K => x ^ d))
    (c : K) :
    (∑ a : K, row χ d a * row χ d (c * a)) =
      if c = 1 then (Fintype.card K : ℤ) ^ 2 else 0 := by
  have hcrit : c ^ d + 1 = 0 ↔ c = 1 := by
    rw [CharTwo.add_eq_zero]
    exact ⟨fun h => hp.injective (h.trans (one_pow d).symm), fun h => by simp [h]⟩
  calc
    _ = ∑ x : K, ∑ a : K, row χ d a * χ (a * (c * x) + x ^ d) := by
      rw [sum_comm]
      refine sum_congr rfl fun a _ => ?_
      rw [row_def χ d (c * a), mul_sum]
      refine sum_congr rfl fun x _ => ?_
      rw [mul_comm c a, mul_assoc a c x]
    _ = (Fintype.card K : ℤ) * ∑ x : K, χ ((c ^ d + 1) * x ^ d) := by
      rw [mul_sum]
      refine sum_congr rfl fun x _ => ?_
      rw [row_inverse hχ, mul_pow, add_mul, one_mul]
    _ = _ := by rw [power_sum hχ hp, hcrit, mul_ite, mul_zero, sq]

def tripleForm (d : ℕ) (c e x y : K) : K := (c * x + e * y) ^ d + (x ^ d + y ^ d)

theorem row_three_raw (hχ : χ ≠ 0) (d : ℕ) (c e : K) :
    (∑ a : K, row χ d a * row χ d (c * a) * row χ d (e * a)) =
      (Fintype.card K : ℤ) * ∑ x : K, ∑ y : K, χ (tripleForm d c e x y) := by
  calc
    _ = ∑ a : K, ∑ x : K, ∑ y : K, row χ d a *
        χ (a * (c * x + e * y) + (x ^ d + y ^ d)) := by
      refine sum_congr rfl fun a _ => ?_
      rw [mul_assoc, row_def χ d (c * a), row_def χ d (e * a), Fintype.sum_mul_sum, mul_sum]
      refine sum_congr rfl fun x _ => ?_
      rw [mul_sum]
      refine sum_congr rfl fun y _ => ?_
      rw [← AddChar.map_add_eq_mul]
      congr 2
      ring
    _ = _ := by
      rw [sum_comm, mul_sum]
      refine sum_congr rfl fun x _ => ?_
      rw [sum_comm, mul_sum]
      exact sum_congr rfl (fun y _ => row_inverse hχ d (c * x + e * y) (x ^ d + y ^ d))

omit [CharP K 2] in
/-- The affine slopes count the origin q times. The vertical axis restores
the desired single copy after removing those q contributions. -/
theorem slopes (f : K → K → ℤ) :
    (∑ x : K, ∑ y : K, f x y) =
      (∑ t : K, ∑ x : K, f x (t * x)) +
      ((∑ y : K, f 0 y) - Fintype.card K * f 0 0) := by
  have h (x : K) : (∑ y : K, f x y) =
      (∑ t : K, f x (t * x)) +
        (if x = 0 then (∑ y : K, f 0 y) - Fintype.card K * f 0 0 else 0) := by
    by_cases hx : x = 0
    · simp [hx]
    rw [ite_eq_right hx, add_zero]
    exact (Fintype.sum_equiv (Equiv.mulRight₀ x hx) _ _ (fun t => rfl)).symm
  calc
    _ = ∑ x : K, ((∑ t : K, f x (t * x)) +
        (if x = 0 then (∑ y : K, f 0 y) - Fintype.card K * f 0 0 else 0)) :=
      sum_congr rfl (fun x _ => h x)
    _ = _ := by rw [sum_add_distrib, sum_comm, Fintype.sum_ite_eq']

/-- Number of projective zeros, expressed in two disjoint charts. -/
def directions (d : ℕ) (c e : K) : ℕ :=
  (univ.filter fun t : K => tripleForm d c e 1 t = 0).card +
    if tripleForm d c e 0 1 = 0 then 1 else 0

omit [CharP K 2] [Fintype K] in
theorem tripleForm_scale (d : ℕ) (c e x y a : K) :
    tripleForm d c e (x * a) (y * a) = tripleForm d c e x y * a ^ d := by
  have hh : c * (x * a) + e * (y * a) = (c * x + e * y) * a := by ring
  rw [tripleForm, tripleForm, hh, mul_pow, mul_pow, mul_pow, add_mul, add_mul (x ^ d)]

omit [CharP K 2] in
theorem projective_sum (hχ : χ ≠ 0) (hd : d ≠ 0)
    (hp : Function.Bijective (fun x : K => x ^ d)) (c e : K) :
    (∑ x : K, ∑ y : K, χ (tripleForm d c e x y)) =
      (Fintype.card K : ℤ) * ((directions d c e : ℤ) - 1) := by
  have hz : tripleForm d c e 0 0 = 0 := by simp [tripleForm, zero_pow hd]
  have hline (x y : K) :
      (∑ a : K, χ (tripleForm d c e (x * a) (y * a))) =
        if tripleForm d c e x y = 0 then (Fintype.card K : ℤ) else 0 := by
    simp_rw [tripleForm_scale]
    exact power_sum hχ hp _
  have hf (t : K) :
      (∑ x : K, χ (tripleForm d c e x (t * x))) =
        if tripleForm d c e 1 t = 0 then (Fintype.card K : ℤ) else 0 := by
    simpa only [one_mul] using hline 1 t
  have hv : (∑ y : K, χ (tripleForm d c e 0 y)) =
        if tripleForm d c e 0 1 = 0 then (Fintype.card K : ℤ) else 0 := by
    simpa only [zero_mul, one_mul] using hline 0 1
  rw [slopes (fun x y => χ (tripleForm d c e x y))]
  simp_rw [hf]
  rw [hv, hz, AddChar.map_zero_eq_one, ← sum_filter, sum_const, nsmul_eq_mul,
    directions, Nat.cast_add]
  by_cases h : tripleForm d c e 0 1 = 0 <;> simp [h] <;> ring

/-- In particular every three-point correlation is a multiple of q², and
the corresponding quotient plus one is a nonnegative integer. -/
theorem row_three (hχ : χ ≠ 0) (hd : d ≠ 0)
    (hp : Function.Bijective (fun x : K => x ^ d)) (c e : K) :
    (∑ a : K, row χ d a * row χ d (c * a) * row χ d (e * a)) =
      (Fintype.card K : ℤ) ^ 2 * ((directions d c e : ℤ) - 1) := by
  rw [row_three_raw hχ, projective_sum hχ hd hp, sq, mul_assoc]

/-- Every odd-degree APN power satisfies the identity. -/
theorem apn_row_three {n : ℕ} (hK : Fintype.card K = 2 ^ n)
    (hn : Odd n) (hd : d ≠ 0) (h : APN K d) (hχ : χ ≠ 0) (c e : K) :
    (∑ a : K, row χ d a * row χ d (c * a) * row χ d (e * a)) =
      (Fintype.card K : ℤ) ^ 2 * ((directions d c e : ℤ) - 1) := by
  have hg : d.gcd (Fintype.card K - 1) = 1 := by
    rw [hK]
    exact apn_gcd_odd hK hn hd h
  exact row_three hχ hd (power_bijective hd hg) c e

end
end Orthogonal
