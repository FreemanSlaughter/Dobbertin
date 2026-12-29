import Mathlib.Data.Nat.Digits.Defs
import Mathlib.Algebra.Ring.GeomSum
import Mathlib.Data.Int.ModEq

/-!
Binary layers and the restriction of norm exponents.  The product residue must
be nonzero for the complement formula to represent modular negation.
-/

namespace Orthogonal

def M (n : ℕ) : ℕ := 2 ^ n - 1

def wt (a : ℕ) : ℕ := (Nat.digits 2 a).sum

theorem wt_step (a : ℕ) : wt a = a % 2 + wt (a / 2) := by
  unfold wt
  by_cases ha : a = 0
  · simp [ha]
  rw [Nat.digits_eq_cons_digits_div (by decide) ha, List.sum_cons]

/-- Bitwise complement, including the two boundary values. -/
theorem wt_complement_add (n u : ℕ) (hu : u ≤ M n) :
    wt (M n - u) + wt u = n := by
  unfold M at *
  induction n generalizing u with
  | zero =>
    have h : u = 0 := by simpa using hu
    simp [h, wt]
  | succ n ih =>
    rw [pow_succ] at hu ⊢
    have hp : 0 < 2 ^ n := Nat.pow_pos (by decide)
    have hdiv : (2 ^ n * 2 - 1 - u) / 2 = 2 ^ n - 1 - u / 2 := by omega
    have hmod : (2 ^ n * 2 - 1 - u) % 2 + u % 2 = 1 := by omega
    have h := ih (u / 2) (by omega)
    rw [wt_step (2 ^ n * 2 - 1 - u), wt_step u, hdiv]
    omega

theorem wt_complement (n u : ℕ) (hu : u ≤ M n) : wt (M n - u) = n - wt u := by
  have := wt_complement_add n u hu
  omega

/-- Least nonnegative residue of the negative product. -/
def negProduct (n d j : ℕ) : ℕ := (M n - d * j % M n) % M n

def layer (n d j : ℕ) : ℕ := wt j + wt (negProduct n d j)

theorem negProduct_congr (n d j : ℕ) (hn : 0 < M n) :
    (↑(negProduct n d j) : ℤ) ≡ -((d : ℤ) * j) [ZMOD M n] := by
  have ht := Nat.mod_lt (d * j) hn
  unfold negProduct
  rw [Int.natCast_emod, Int.ofNat_sub ht.le, Int.natCast_emod, Int.natCast_mul]
  simp [Int.ModEq]
  exact (show (↑d * ↑j : ℤ) % M n ≡ (↑d * ↑j : ℤ) [ZMOD M n] by simp [Int.ModEq]).neg

/-- A unit multiplier rules out the missing all-ones word at residue zero. -/
theorem product_nonzero (n d j : ℕ) (hd : Nat.Coprime d (M n))
    (hj : 0 < j) (hj' : j < M n) : d * j % M n ≠ 0 := by
  intro h
  have hdvd : M n ∣ j := hd.symm.dvd_of_dvd_mul_left (Nat.dvd_of_mod_eq_zero h)
  exact (not_le_of_gt hj') (Nat.le_of_dvd hj hdvd)

theorem layer_balance (n d j : ℕ) (hn : 0 < M n) (h : d * j % M n ≠ 0) :
    layer n d j + wt (d * j % M n) = n + wt j := by
  have ht := Nat.mod_lt (d * j) hn
  unfold layer negProduct
  rw [Nat.mod_eq_of_lt (show M n - d * j % M n < M n by omega), Nat.add_assoc,
    wt_complement_add n _ ht.le, Nat.add_comm]

/-- Signed discrepancy equivalence in odd degree. -/
theorem layer_bound_iff (n d j : ℕ) (hn : Odd n) (hd : Nat.Coprime d (M n))
    (hj : 0 < j) (hj' : j < M n) :
    (n + 1) / 2 ≤ layer n d j ↔
    (wt (d * j % M n) : ℤ) - wt j ≤ (((n - 1) / 2 : ℕ) : ℤ) := by
  have := layer_balance n d j (by omega) (product_nonzero n d j hd hj hj')
  obtain ⟨k, hk⟩ := hn
  omega

def normExponent (r m : ℕ) : ℕ := (2 ^ (r * m) - 1) / M m

theorem normExponent_eq (r m : ℕ) (hm : 0 < m) :
    normExponent r m = ∑ i ∈ Finset.range r, (2 ^ m : ℕ) ^ i := by
  unfold normExponent M
  rw [Nat.mul_comm r m, pow_mul, Nat.geomSum_eq (Nat.one_lt_two_pow (by omega))]

theorem normExponent_mod (r m : ℕ) (hm : 0 < m) :
    normExponent r m ≡ r [MOD M m] := by
  have hbase : 2 ^ m ≡ 1 [MOD M m] := by
    change 2 ^ m % M m = 1 % M m
    have hid : 2 ^ m = M m + 1 := by
      have hp : 0 < 2 ^ m := Nat.pow_pos (by decide)
      unfold M
      omega
    rw [hid, Nat.add_mod_left]
  rw [normExponent_eq r m hm]
  induction r with
  | zero => simp [Nat.ModEq]
  | succ r ih =>
    rw [Finset.sum_range_succ]
    simpa using ih.add (hbase.pow r)

/-- Arbitrary signed offset, to keep negative representatives meaningful. -/
theorem norm_twist_mod (r m : ℕ) (hm : 0 < m) (z : ℤ) :
    ((normExponent r m : ℤ) + z) ≡ ((r : ℤ) + z) [ZMOD M m] :=
  (Int.natCast_modEq_iff.mpr (normExponent_mod r m hm)).add_right z

theorem dobbertin_mod (r m : ℕ) (hm : 0 < m) :
    ((normExponent r m : ℤ) - 2) ≡ ((r : ℤ) - 2) [ZMOD M m] :=
  by simpa only [sub_eq_add_neg] using norm_twist_mod r m hm (-2)

end Orthogonal
