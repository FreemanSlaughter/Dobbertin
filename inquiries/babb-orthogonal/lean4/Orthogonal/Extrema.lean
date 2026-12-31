import Orthogonal.Digits
import Mathlib.Data.Finset.Lattice.Fold
import Mathlib.Order.Interval.Finset.Nat

/-! The exact finite minimum and maximum are taken over all nonzero residues. -/
namespace Orthogonal
open Finset

def masks (n : ℕ) := Ioo 0 (M n)

theorem masks_nonempty {n : ℕ} (hn : 2 ≤ n) : (masks n).Nonempty := by
  have ht : 2 ^ 1 < 2 ^ n := Nat.pow_lt_pow_right (by decide) (by omega)
  refine ⟨1, mem_Ioo.mpr ⟨by decide, ?_⟩⟩
  unfold M
  omega

def gain (n d j : ℕ) : ℤ := (wt (d * j % M n) : ℤ) - wt j

def minLayer (n d : ℕ) (hn : 2 ≤ n) : ℕ :=
  (masks n).inf' (masks_nonempty hn) (layer n d)

def maxGain (n d : ℕ) (hn : 2 ≤ n) : ℤ :=
  (masks n).sup' (masks_nonempty hn) (gain n d)

theorem mask_balance {n d j : ℕ} (hd : Nat.Coprime d (M n)) (hj : j ∈ masks n) :
    (layer n d j : ℤ) + gain n d j = n := by
  obtain ⟨hpos,hlt⟩ := mem_Ioo.mp hj
  have := layer_balance n d j (by omega) (product_nonzero n d j hd hpos hlt)
  unfold gain
  omega

theorem minLayer_add_maxGain {n d : ℕ} (hn : 2 ≤ n) (hd : Nat.Coprime d (M n)) :
    (minLayer n d hn : ℤ) + maxGain n d hn = n := by
  obtain ⟨i, hi, hi'⟩ := exists_mem_eq_inf' (masks_nonempty hn) (layer n d)
  obtain ⟨j, hj, hj'⟩ := exists_mem_eq_sup' (masks_nonempty hn) (gain n d)
  have h₁ := mask_balance hd hi
  have h₂ := mask_balance hd hj
  have h₃ := inf'_le (layer n d) hj
  have h₄ := le_sup' (gain n d) hi
  unfold minLayer maxGain
  omega

theorem minLayer_iff {n d : ℕ} (hn : 2 ≤ n) (ho : Odd n)
    (hd : Nat.Coprime d (M n)) :
    (n + 1) / 2 ≤ minLayer n d hn ↔
    ∀ j : ℕ, 0 < j → j < M n → gain n d j ≤ (((n - 1) / 2 : ℕ) : ℤ) := by
  rw [minLayer, le_inf'_iff]
  constructor
  · exact fun h j h₁ h₂ => (layer_bound_iff n d j ho hd h₁ h₂).mp (h j (mem_Ioo.mpr ⟨h₁,h₂⟩))
  · intro h j hj
    obtain ⟨h₁,h₂⟩ := mem_Ioo.mp hj
    exact (layer_bound_iff n d j ho hd h₁ h₂).mpr (h j h₁ h₂)

/-- The implication verified by a certificate containing one explicit mask. -/
theorem witness_bound {n d j B : ℕ} (hn : 2 ≤ n) (hj : 0 < j) (hj' : j < M n)
    (hw : layer n d j ≤ B) : minLayer n d hn ≤ B :=
  (inf'_le (layer n d) (show j ∈ masks n from mem_Ioo.mpr ⟨hj,hj'⟩)).trans hw

end Orthogonal
