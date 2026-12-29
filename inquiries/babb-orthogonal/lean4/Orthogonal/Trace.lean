import Orthogonal.Correlations
import Orthogonal.Norm
import Mathlib.FieldTheory.Finite.Trace

/-! Actual trace characters and the relative field norm. -/
namespace Orthogonal
open scoped Classical
noncomputable section

section
attribute [local instance] ZMod.algebra

def traceSign (K : Type*) [Field K] [CharP K 2] : AddChar K ℤ where
  toFun x := if Algebra.trace (ZMod 2) K x = 0 then 1 else -1
  map_zero_eq_one' := by simp
  map_add_eq_mul' := by
    intro x y
    rw [map_add]
    have h : ∀ a b : ZMod 2, (if a + b = 0 then (1 : ℤ) else -1) =
        (if a = 0 then (1 : ℤ) else -1) * (if b = 0 then (1 : ℤ) else -1) := by decide
    exact h _ _

variable {K : Type*} [Field K] [CharP K 2] [Fintype K]

theorem traceSign_ne_zero : traceSign K ≠ 0 := by
  obtain ⟨x, hx⟩ := Algebra.trace_surjective (ZMod 2) K 1
  intro h
  have he := DFunLike.congr_fun h x
  change (if Algebra.trace (ZMod 2) K x = 0 then (1 : ℤ) else -1) = 1 at he
  rw [hx, ite_eq_right one_ne_zero] at he
  contradiction

theorem traceSign_formula {n : ℕ} (hK : Fintype.card K = 2 ^ n) (x : K) :
    traceSign K x = if (∑ i ∈ Finset.range n, x ^ (2 ^ i)) = 0 then 1 else -1 := by
  have hr : Module.finrank (ZMod 2) K = n := by
    have he := Module.card_eq_pow_finrank (K := ZMod 2) (V := K)
    rw [hK, ZMod.card] at he
    exact (Nat.pow_right_injective (by decide : 2 ≤ 2)) he.symm
  have ht := FiniteField.algebraMap_trace_eq_sum_pow (ZMod 2) K x
  rw [hr, Nat.card_eq_fintype_card, ZMod.card] at ht
  rw [← ht, map_eq_zero]
  by_cases h : Algebra.trace (ZMod 2) K x = 0 <;> simp [traceSign, h]

theorem trace_three {n d : ℕ} (hK : Fintype.card K = 2 ^ n)
    (hn : Odd n) (hd : d ≠ 0) (h : APN K d) (c e : K) :
    (∑ a : K, row (traceSign K) d a * row (traceSign K) d (c * a) *
      row (traceSign K) d (e * a)) =
      (Fintype.card K : ℤ) ^ 2 * ((directions d c e : ℤ) - 1) :=
  apn_row_three hK hn hd h traceSign_ne_zero c e

/-- One repeated factor forces a nonnegative projective count after the
vertical direction cancels the subtracted one. -/
theorem trace_repeated {d : ℕ} (hd : d ≠ 0)
    (hp : Function.Bijective (fun x : K => x ^ d)) (c : K) :
    (∑ a : K, (row (traceSign K) d a) ^ 2 * row (traceSign K) d (c * a)) =
      (Fintype.card K : ℤ) ^ 2 * (Finset.univ.filter fun t : K =>
        tripleForm d c 1 1 t = 0).card := by
  have hv : tripleForm d c 1 0 1 = 0 := by
    simp [tripleForm, zero_pow hd, CharTwo.add_self_eq_zero]
  have hh := row_three traceSign_ne_zero hd hp c 1
  simp only [directions, hv, ite_true, Nat.cast_add, Nat.cast_one, add_sub_cancel_right,
    one_mul] at hh
  rw [← hh]
  exact Finset.sum_congr rfl (fun a _ => by ring)

theorem directions_apn {d : ℕ} (hd : d ≠ 0) (h : APN K d) :
    (Finset.univ.filter fun t : K => tripleForm d 1 1 1 t = 0) = {0,1} := by
  ext t
  rw [Finset.mem_filter, and_iff_right (Finset.mem_univ _), Finset.mem_insert,
    Finset.mem_singleton]
  constructor
  · intro ht
    have he : deriv d 1 0 = deriv d 1 t := by
      have he' : (1 + t) ^ d = 1 + t ^ d := by
        simpa [tripleForm, CharTwo.add_eq_zero] using ht
      rw [deriv, deriv, zero_pow hd, zero_add, zero_add, one_pow, add_comm t 1, he',
        add_comm (1 : K), CharTwo.add_cancel_left]
    simpa using h 1 one_ne_zero 0 t he
  · rintro (rfl | rfl) <;> simp [tripleForm, zero_pow hd, CharTwo.add_self_eq_zero]

theorem trace_cubic {n d : ℕ} (hK : Fintype.card K = 2 ^ n)
    (hn : Odd n) (hd : d ≠ 0) (h : APN K d) :
    (∑ a : K, (row (traceSign K) d a) ^ 3) = (Fintype.card K : ℤ) ^ 2 * 2 := by
  have hg : d.gcd (Fintype.card K - 1) = 1 := by
    rw [hK]
    exact apn_gcd_odd hK hn hd h
  have hh := trace_repeated hd (power_bijective (K := K) hd hg) 1
  rw [directions_apn hd h, Finset.card_pair zero_ne_one, Nat.cast_ofNat] at hh
  simpa only [one_mul, pow_succ _ 2] using hh

end

section
variable {K L : Type*} [Field K] [Field L] [Fintype K] [Fintype L] [Algebra K L]

theorem norm_value {r m : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hm : 0 < m) (x : L) :
    algebraMap K L (Algebra.norm K x) = x ^ normExponent r m := by
  rw [FiniteField.algebraMap_norm_eq_pow_sum, Nat.card_eq_fintype_card, hK, hr,
    normExponent_eq r m hm]

theorem relative_size {r m : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) : Fintype.card L = 2 ^ (r * m) := by
  rw [Module.card_eq_pow_finrank (K := K), hK, hr, ← pow_mul, Nat.mul_comm]

theorem norm_minus_value {r m d : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hm : 0 < m) (s : ℕ) {x : L} (hx : x ≠ 0)
    (ht : d + 2 ^ s ≡ normExponent r m [MOD M (r * m)]) :
    x ^ d = algebraMap K L (Algebra.norm K x) / x ^ (2 ^ s) := by
  rw [eq_div_iff (pow_ne_zero _ hx), ← pow_add, norm_value hK hr hm]
  apply pow_eq_pow_of_modEq ht
  rw [M, ← relative_size hK hr]
  exact FiniteField.pow_card_sub_one_eq_one x hx

theorem norm_plus_value {r m d : ℕ} (hK : Fintype.card K = 2 ^ m)
    (hr : Module.finrank K L = r) (hm : 0 < m) (s : ℕ) {x : L} (hx : x ≠ 0)
    (ht : d ≡ normExponent r m + 2 ^ s [MOD M (r * m)]) :
    x ^ d = algebraMap K L (Algebra.norm K x) * x ^ (2 ^ s) := by
  rw [norm_value hK hr hm, ← pow_add]
  apply pow_eq_pow_of_modEq ht
  rw [M, ← relative_size hK hr]
  exact FiniteField.pow_card_sub_one_eq_one x hx

end
end
end Orthogonal
