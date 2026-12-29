import Orthogonal.Pairs
import Orthogonal.Digits
import Mathlib.GroupTheory.SpecificGroups.Cyclic
import Mathlib.FieldTheory.Finite.Basic
import Mathlib.Algebra.CharP.Two
import Mathlib.Tactic.Ring

/-!
Elementary local restrictions for power maps in characteristic two.
All exponents are positive, so the value at zero is the usual power.
-/
namespace Orthogonal
open Finset
open scoped Classical
noncomputable section

variable {K L : Type*} [Field K] [Field L]

def deriv (d : ℕ) (a x : K) : K := x ^ d + (x + a) ^ d

def APN (K : Type*) [Field K] (d : ℕ) : Prop :=
  ∀ a : K, a ≠ 0 → ∀ x y : K, deriv d a x = deriv d a y → y = x ∨ y = x + a

/-- Every embedding of fields preserves the power-map test on restriction. -/
theorem apn_restrict (ι : K →+* L) {d : ℕ} (h : APN L d) : APN K d := by
  intro a ha x y hxy
  have he : deriv d (ι a) (ι x) = deriv d (ι a) (ι y) := by
    simpa [deriv] using congrArg ι hxy
  rcases h (ι a) ((map_ne_zero ι).mpr ha) (ι x) (ι y) he with heq | heq
  · exact Or.inl (ι.injective heq)
  · rw [← map_add] at heq
    exact Or.inr (ι.injective heq)

variable [CharP K 2]

theorem deriv_translate (d : ℕ) (a x : K) : deriv d a (x + a) = deriv d a x := by
  rw [deriv, deriv, CharTwo.add_cancel_right, add_comm]

variable [Fintype K]

def fiber (d : ℕ) (a b : K) : Finset K := univ.filter fun x => deriv d a x = b

def directionPair (a : K) := pairOf (fun x => x + a)

def pairs (d : ℕ) (a b : K) : Finset (Finset K) :=
  (fiber d a b).image (directionPair a)

omit [CharP K 2] in
@[simp] theorem mem_fiber {d : ℕ} {a b x : K} :
    x ∈ fiber d a b ↔ deriv d a x = b := by
  simp [fiber]

omit [Fintype K] in
theorem directionPair_eq {a x y : K} :
    directionPair a y = directionPair a x ↔ y = x ∨ y = x + a :=
  pairOf_eq (ρ := fun z => z + a) (fun z => CharTwo.add_cancel_right z a)

/-- Counting unordered pairs really divides the number of inputs by two. -/
theorem fiber_pairs (d : ℕ) (a b : K) (ha : a ≠ 0) :
    (fiber d a b).card = (pairs d a b).card * 2 := by
  apply card_by_involution (fiber d a b) (fun x => x + a)
    (fun x => CharTwo.add_cancel_right x a) (fun x => by simpa using ha)
  intro x hx
  rw [mem_fiber, deriv_translate]
  exact mem_fiber.mp hx

/-- Equivalence with the quantified fiber-size definition. -/
theorem apn_iff_card (d : ℕ) :
    APN K d ↔ ∀ a : K, a ≠ 0 → ∀ b, (fiber d a b).card ≤ 2 := by
  constructor
  · intro hapn a ha b
    rw [fiber_pairs d a b ha]
    suffices h : (pairs d a b).card ≤ 1 by omega
    apply card_le_one.mpr
    intro u hu v hv
    obtain ⟨x, hx, rfl⟩ := mem_image.mp hu
    obtain ⟨y, hy, rfl⟩ := mem_image.mp hv
    exact directionPair_eq.mpr (hapn a ha y x ((mem_fiber.mp hy).trans (mem_fiber.mp hx).symm))
  · intro h a ha x y he
    have h' := h a ha (deriv d a x)
    rw [fiber_pairs d a _ ha] at h'
    have hu : (pairs d a (deriv d a x)).card ≤ 1 := by omega
    exact directionPair_eq.mp (card_le_one.mp hu _ (mem_image_of_mem _ (mem_fiber.mpr he.symm))
      _ (mem_image_of_mem _ (mem_fiber.mpr rfl)))

def roots (K : Type*) [Field K] [Fintype K] (d : ℕ) : Finset K :=
  univ.filter fun x => x ^ d = 1

omit [CharP K 2] in
@[simp] theorem mem_roots {d : ℕ} {x : K} : x ∈ roots K d ↔ x ^ d = 1 := by
  simp [roots]

omit [CharP K 2] in
/-- Nonzero roots are exactly the kernel of powering in the cyclic unit group. -/
theorem roots_card (d : ℕ) (hd : d ≠ 0) :
    (roots K d).card = Nat.gcd d (Fintype.card K - 1) := by
  let H := (powMonoidHom d : Kˣ →* Kˣ).ker
  have hcard : Nat.card H = Nat.gcd d (Fintype.card K - 1) := by
    rw [IsCyclic.card_powMonoidHom_ker, Nat.card_units, Nat.card_eq_fintype_card,
      Nat.gcd_comm]
  rw [← hcard, Nat.card_eq_fintype_card, ← card_univ]
  symm
  refine card_bij (fun u _ => (u.val : K)) ?_ ?_ ?_
  · intro u _
    have hu : u.val ^ d = 1 := u.property
    exact mem_roots.mpr (by simpa using congrArg Units.val hu)
  · intro a _ b _ he
    exact Subtype.ext (Units.ext he)
  · intro x hx
    have hx' := mem_roots.mp hx
    have h0 : x ≠ 0 := by
      intro hz
      rw [hz, zero_pow hd] at hx'
      exact zero_ne_one hx'
    let u := Units.mk0 x h0
    have hu : u ∈ H := by
      change u ^ d = 1
      apply Units.ext
      simpa [u] using hx'
    exact ⟨⟨u, hu⟩, mem_univ _, rfl⟩

def mobius (x : K) := x / (x + 1)

omit [Fintype K] in
theorem mobius_add_one {x : K} (hx : x ≠ 1) :
    mobius x + 1 = (x + 1)⁻¹ := by
  have h : x + 1 ≠ 0 := mt CharTwo.add_eq_zero.mp hx
  rw [mobius, div_add_one h, CharTwo.add_cancel_left, one_div]

omit [Fintype K] in
theorem mobius_ne_one {x : K} (hx : x ≠ 1) : mobius x ≠ 1 :=
  mt CharTwo.add_eq_zero.mpr (by
    rw [mobius_add_one hx]
    exact inv_ne_zero (mt CharTwo.add_eq_zero.mp hx))

omit [Fintype K] in
theorem mobius_involutive {x : K} (hx : x ≠ 1) : mobius (mobius x) = x := by
  have h : x + 1 ≠ 0 := mt CharTwo.add_eq_zero.mp hx
  change mobius x / (mobius x + 1) = x
  rw [mobius_add_one hx, div_inv_eq_mul, mobius, div_mul_cancel₀ _ h]

omit [Fintype K] in
theorem mobius_root_iff {d : ℕ} {x : K} (hx : x ≠ 1) :
    mobius x ^ d = 1 ↔ deriv d 1 x = 0 := by
  have h : x + 1 ≠ 0 := mt CharTwo.add_eq_zero.mp hx
  rw [mobius, div_pow, div_eq_one_iff_eq (pow_ne_zero d h), deriv, CharTwo.add_eq_zero]

theorem one_not_in_zero {d : ℕ} (hd : d ≠ 0) {x : K} (hx : x ∈ fiber d 1 0) :
    x ≠ 1 := by
  rintro rfl
  simp [deriv, CharTwo.add_self_eq_zero, zero_pow hd] at hx

/-- The fractional linear involution identifies the two sets exactly. -/
theorem zero_count (d : ℕ) (hd : d ≠ 0) :
    (fiber d (1 : K) 0).card = Nat.gcd d (Fintype.card K - 1) - 1 := by
  rw [← roots_card (K := K) d hd, ← card_erase_of_mem
    (show (1 : K) ∈ roots K d by simp)]
  refine card_bij' (fun x _ => mobius x) (fun y _ => mobius y) ?_ ?_ ?_ ?_
  · intro x hx
    have h := one_not_in_zero hd hx
    exact mem_erase.mpr ⟨mobius_ne_one h, mem_roots.mpr ((mobius_root_iff h).mpr
      (mem_fiber.mp hx))⟩
  · intro y hy
    obtain ⟨hne, he⟩ := mem_erase.mp hy
    rw [mem_fiber, ← mobius_root_iff (mobius_ne_one hne), mobius_involutive hne]
    exact mem_roots.mp he
  · exact fun _ hx => mobius_involutive (one_not_in_zero hd hx)
  · exact fun _ hy => mobius_involutive (mem_erase.mp hy).1

theorem zero_pairs {n : ℕ} (hK : Fintype.card K = 2 ^ n) (d : ℕ) (hd : d ≠ 0) :
    (pairs d (1 : K) 0).card = (Nat.gcd d (M n) - 1) / 2 := by
  have h := zero_count (K := K) d hd
  rw [fiber_pairs d 1 0 one_ne_zero, hK] at h
  unfold M
  omega

theorem apn_gcd_cases {n d : ℕ} (hK : Fintype.card K = 2 ^ n)
    (hd : d ≠ 0) (h : APN K d) :
    Nat.gcd d (M n) = 1 ∨ Nat.gcd d (M n) = 3 := by
  have hpos := Nat.gcd_pos_of_pos_left (M n) (Nat.pos_of_ne_zero hd)
  have hbound := (apn_iff_card d).mp h 1 one_ne_zero 0
  have hpairs := fiber_pairs d (1 : K) 0 one_ne_zero
  have hzero := zero_count (K := K) d hd
  rw [hK] at hzero
  unfold M at hpos ⊢
  omega

theorem three_dvd_M {n : ℕ} (hn : Even n) : 3 ∣ M n := by
  obtain ⟨k, rfl⟩ := hn
  have hpow := (show 1 ≡ 2 ^ 2 [MOD 3] by decide).pow k
  rw [one_pow, ← pow_mul, two_mul] at hpow
  exact (Nat.modEq_iff_dvd' (Nat.pow_pos (by decide))).mp hpow

theorem three_not_dvd_M {n : ℕ} (hn : Odd n) : ¬ 3 ∣ M n := by
  obtain ⟨k, rfl⟩ := hn
  have hpow := (show 2 ^ 2 ≡ 1 [MOD 3] by decide).pow k
  rw [one_pow, ← pow_mul] at hpow
  have hmod := hpow.mul_right 2
  rw [one_mul, ← pow_succ] at hmod
  intro h
  have hone : 1 ≡ 2 ^ (2 * k + 1) [MOD 3] :=
    (Nat.modEq_iff_dvd' (Nat.pow_pos (by decide))).mpr h
  exact (by decide : ¬(1 ≡ 2 [MOD 3])) (hone.trans hmod)

theorem apn_gcd_odd {n d : ℕ} (hK : Fintype.card K = 2 ^ n)
    (hn : Odd n) (hd : d ≠ 0) (h : APN K d) : Nat.gcd d (M n) = 1 := by
  rcases apn_gcd_cases hK hd h with hh | hh
  · exact hh
  · have hdvd := Nat.gcd_dvd_right d (M n)
    rw [hh] at hdvd
    exact (three_not_dvd_M hn hdvd).elim

omit [Fintype K] in
theorem cube_pair {u : K} (h : u ^ 3 = 1) (hu : u ≠ 1) : u ^ 2 + u = 1 := by
  have he : (u - 1) * (u ^ 2 + u + 1) = 0 := by
    calc
      _ = u ^ 3 - 1 := by ring
      _ = 0 := by rw [h, sub_self]
  exact CharTwo.add_eq_zero.mp ((mul_eq_zero.mp he).resolve_left (sub_ne_zero.mpr hu))

omit [Fintype K] in
/-- A nontrivial cube root and its square constitute the second pair in the
four-element subfield. APN forces this pair to have derivative zero. -/
theorem cube_root_killed {d : ℕ} (hd : d ≠ 0) (h : APN K d)
    {u : K} (hu : u ^ 3 = 1) (hne : u ≠ 1) : u ^ d = 1 := by
  by_contra hnot
  have hzero : u ≠ 0 := by
    intro h0
    rw [h0, zero_pow (by decide : 3 ≠ 0)] at hu
    exact zero_ne_one hu
  have hpair : u + 1 = u ^ 2 := by
    rw [add_comm]
    exact (CharTwo.add_eq_iff_eq_add.mp (cube_pair hu hne)).symm
  have hp : (u ^ d) ^ 3 = 1 := by
    rw [← pow_mul, Nat.mul_comm, pow_mul, hu, one_pow]
  have he : deriv d 1 0 = deriv d 1 u := by
    rw [deriv, deriv, zero_pow hd, zero_add, zero_add, one_pow, hpair,
      ← pow_mul, Nat.mul_comm, pow_mul, add_comm, cube_pair hp hnot]
  rcases h 1 one_ne_zero 0 u he with hh | hh
  · exact hzero hh
  · exact hne (by simpa using hh)

theorem apn_gcd_even {n d : ℕ} (hK : Fintype.card K = 2 ^ n)
    (hn : Even n) (hd : d ≠ 0) (h : APN K d) : Nat.gcd d (M n) = 3 := by
  rcases apn_gcd_cases hK hd h with hh | hh
  · have hroots : (roots K 3).card = 3 := by
      rw [roots_card 3 (by decide), hK]
      exact Nat.gcd_eq_left (three_dvd_M hn)
    have hpos : 0 < ((roots K 3).erase 1).card := by
      rw [card_erase_of_mem (by simp), hroots]
      decide
    obtain ⟨u, hu⟩ := card_pos.mp hpos
    obtain ⟨hne, he⟩ := mem_erase.mp hu
    have hua := cube_root_killed hd h (mem_roots.mp he) hne
    have hle : (roots K d).card ≤ 1 := by
      rw [roots_card d hd, hK]
      exact hh.le
    exact (hne (card_le_one.mp hle _ (mem_roots.mpr hua) _ (by simp))).elim
  · exact hh

end
end Orthogonal
