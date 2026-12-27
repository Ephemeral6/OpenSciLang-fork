import Mathlib
import LJCrystal.Comp

/-!
# Integer boxes, the kernel box sum, and the tail bound

`box R` is the set of `n ∈ ℤ³` with `max(|n₁|,|n₂|,|n₃|) ≤ R`.  The tail lemma `tail_le`:
if `0 ≤ g n ≤ C / m⁶` whenever `m = supN n > K`, then `g` is summable and its sum outside
`box K` is at most `26 C / (3 K³)`, because the shell `supN n = m` has `24 m² + 2` points and
`26 / m⁴ ≤ (26/3) (1/(m-1)³ - 1/m³)`.
-/

open scoped BigOperators
open Finset

namespace LJX

/-- `max(|n₁|, |n₂|, |n₃|)`. -/
def supN (n : ℤ × ℤ × ℤ) : ℕ := max (max n.1.natAbs n.2.1.natAbs) n.2.2.natAbs

/-- The integer box `max(|n₁|, |n₂|, |n₃|) ≤ R`. -/
def box (R : ℕ) : Finset (ℤ × ℤ × ℤ) :=
  Icc (-(R : ℤ)) R ×ˢ Icc (-(R : ℤ)) R ×ˢ Icc (-(R : ℤ)) R

lemma mem_box {R : ℕ} {n : ℤ × ℤ × ℤ} : n ∈ box R ↔ supN n ≤ R := by
  obtain ⟨a, b, c⟩ := n
  simp only [box, supN, mem_product, mem_Icc, max_le_iff]
  omega

lemma box_mono {R S : ℕ} (h : R ≤ S) : box R ⊆ box S := fun n hn =>
  mem_box.2 ((mem_box.1 hn).trans h)

lemma card_box (R : ℕ) : (box R).card = (2 * R + 1) ^ 3 := by
  have : (Icc (-(R : ℤ)) R).card = 2 * R + 1 := by
    rw [Int.card_Icc]; omega
  simp only [box, card_product, this]; ring

lemma nsum_eq (f : ℕ → ℕ) (n : ℕ) : nsum f n = ∑ a ∈ range n, f a := by
  induction n with
  | zero => rfl
  | succ n ih => rw [nsum, ih, sum_range_succ]

lemma sum_Icc_eq (K : ℕ) (h : ℤ → ℕ) :
    ∑ x ∈ Icc (-(K : ℤ)) K, h x = ∑ a ∈ range (2 * K + 1), h ((a : ℤ) - K) := by
  symm
  apply sum_nbij' (fun a : ℕ => (a : ℤ) - K) (fun x : ℤ => (x + K).toNat)
  · intro a ha; rw [mem_range] at ha; rw [mem_Icc]; omega
  · intro x hx; rw [mem_Icc] at hx; rw [mem_range]; omega
  · intro a _; omega
  · intro x hx; rw [mem_Icc] at hx; omega
  · intro a _; rfl

lemma boxSum_eq (K : ℕ) (g : ℤ → ℤ → ℤ → ℕ) :
    boxSum K g = ∑ n ∈ box K, g n.1 n.2.1 n.2.2 := by
  simp only [boxSum, nsum_eq, box, sum_product, sum_Icc_eq]

lemma boxSum_cast (K : ℕ) (g : ℤ → ℤ → ℤ → ℕ) :
    (boxSum K g : ℝ) = ∑ n ∈ box K, (g n.1 n.2.1 n.2.2 : ℝ) := by
  rw [boxSum_eq]; push_cast; rfl

/-- One shell of the telescoping estimate. -/
lemma shell_step (R : ℕ) (hR : 1 ≤ R) (C : ℝ) (hC : 0 ≤ C) :
    (((2 * (R + 1) + 1) ^ 3 - (2 * R + 1) ^ 3 : ℕ) : ℝ) * (C / ((R : ℝ) + 1) ^ 6)
      ≤ 26 * C / 3 * (1 / (R : ℝ) ^ 3 - 1 / ((R : ℝ) + 1) ^ 3) := by
  have hsub : ((2 * (R + 1) + 1) ^ 3 - (2 * R + 1) ^ 3 : ℕ) = 24 * R ^ 2 + 48 * R + 26 := by
    have h1 : (2 * R + 1) ^ 3 ≤ (2 * (R + 1) + 1) ^ 3 := Nat.pow_le_pow_left (by omega) 3
    zify [h1]; ring
  rw [hsub]
  push_cast
  have hR' : (1 : ℝ) ≤ R := by exact_mod_cast hR
  have hpos : (0 : ℝ) < R := by linarith
  have e : 26 * C / 3 * (1 / (R : ℝ) ^ 3 - 1 / ((R : ℝ) + 1) ^ 3)
      - (24 * (R : ℝ) ^ 2 + 48 * R + 26) * (C / ((R : ℝ) + 1) ^ 6)
      = C * (6 * R ^ 5 + 168 * R ^ 4 + 416 * R ^ 3 + 390 * R ^ 2 + 156 * R + 26)
        / (3 * R ^ 3 * (R + 1) ^ 6) := by
    field_simp
    ring
  have : 0 ≤ C * (6 * (R : ℝ) ^ 5 + 168 * R ^ 4 + 416 * R ^ 3 + 390 * R ^ 2 + 156 * R + 26)
      / (3 * R ^ 3 * (R + 1) ^ 6) := by positivity
  linarith

/-- Partial sums over growing boxes. -/
lemma box_sum_le (g : ℤ × ℤ × ℤ → ℝ) (K : ℕ) (hK : 1 ≤ K) (C : ℝ) (hC : 0 ≤ C)
    (hg : ∀ n, K < supN n → g n ≤ C / (supN n : ℝ) ^ 6) :
    ∀ R, K ≤ R → ∑ n ∈ box R, g n ≤ ∑ n ∈ box K, g n
      + 26 * C / 3 * (1 / (K : ℝ) ^ 3 - 1 / (R : ℝ) ^ 3) := by
  intro R hR
  induction R, hR using Nat.le_induction with
  | base => simp
  | succ R hKR ih =>
    have hsub : box R ⊆ box (R + 1) := box_mono (Nat.le_succ R)
    rw [← sum_sdiff hsub]
    have hshell : ∀ n ∈ box (R + 1) \ box R, g n ≤ C / ((R : ℝ) + 1) ^ 6 := by
      intro n hn
      rw [mem_sdiff, mem_box, mem_box] at hn
      have hm : supN n = R + 1 := by omega
      have := hg n (by omega)
      rw [hm] at this; push_cast at this; exact this
    have h1 := sum_le_card_nsmul _ _ _ hshell
    rw [card_sdiff_of_subset hsub, card_box, card_box, nsmul_eq_mul] at h1
    have h2 := shell_step R (by omega) C hC
    push_cast at h1 h2 ⊢
    linarith

/-- **Tail bound.** -/
theorem tail_le (g : ℤ × ℤ × ℤ → ℝ) (hg0 : ∀ n, 0 ≤ g n) (K : ℕ) (hK : 1 ≤ K) (C : ℝ)
    (hC : 0 ≤ C) (hg : ∀ n, K < supN n → g n ≤ C / (supN n : ℝ) ^ 6) :
    Summable g ∧ ∑' n, g n ≤ ∑ n ∈ box K, g n + 26 * C / (3 * (K : ℝ) ^ 3) := by
  have hfin : ∀ u : Finset (ℤ × ℤ × ℤ), ∑ n ∈ u, g n
      ≤ ∑ n ∈ box K, g n + 26 * C / (3 * (K : ℝ) ^ 3) := by
    intro u
    set R := max K (u.sup supN) with hRdef
    have hu : u ⊆ box R := fun n hn => mem_box.2 ((le_sup hn).trans (le_max_right _ _))
    have h1 := sum_le_sum_of_subset_of_nonneg hu (fun n _ _ => hg0 n)
    have h2 := box_sum_le g K hK C hC hg R (le_max_left _ _)
    have h3 : 26 * C / 3 * (1 / (K : ℝ) ^ 3 - 1 / (R : ℝ) ^ 3) ≤ 26 * C / (3 * (K : ℝ) ^ 3) := by
      have hR0 : (0 : ℝ) ≤ 1 / (R : ℝ) ^ 3 := by positivity
      have : 26 * C / (3 * (K : ℝ) ^ 3) = 26 * C / 3 * (1 / (K : ℝ) ^ 3) := by
        field_simp
      rw [this]
      exact mul_le_mul_of_nonneg_left (by linarith) (by positivity)
    linarith
  have hs : Summable g := summable_of_sum_le hg0 hfin
  exact ⟨hs, hs.tsum_le_of_sum_le hfin⟩

end LJX
