import WeightedCW
import Centre

/-! Discharge the common-centre weights for a fixed unordered pair. -/
namespace WC

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace Classical

private def dischargeRel {N : ℕ} (x : Fin N → E3) (r : ℝ) (i n : Fin N) : Prop :=
  nearRel x i n ∨ (1.42 < r ∧ midRel x i n)

private lemma discharge_deg {N : ℕ} (x : Fin N → E3) (r : ℝ)
    (S : Finset (Fin N)) (i : Fin N) :
    2 * (1 + (deg (dischargeRel x r) S i : ℝ)) ≤ denom (nd x i) (nf x i) r := by
  unfold denom
  split
  · have h : deg (dischargeRel x r) S i ≤ nd x i + nf x i := by
      unfold nd nf deg
      refine le_trans (card_le_card ?_) (card_union_le _ _)
      intro n hn
      obtain ⟨_, hne, hnear | ⟨_, hmid⟩⟩ := mem_filter.mp hn
      · exact mem_union.mpr (.inl (mem_filter.mpr ⟨mem_univ _, hne, hnear⟩))
      · exact mem_union.mpr (.inr (mem_filter.mpr ⟨mem_univ _, hne, hmid⟩))
    have h' := (Nat.cast_le (α := ℝ)).mpr h
    rw [Nat.cast_add] at h'
    linarith only [h']
  · rename_i hshort
    have h : deg (dischargeRel x r) S i ≤ nd x i := by
      unfold nd deg
      apply card_le_card
      intro n hn
      obtain ⟨_, hne, hrel⟩ := mem_filter.mp hn
      exact mem_filter.mpr ⟨mem_univ _, hne, hrel.resolve_right (fun h => hshort h.1)⟩
    linarith only [(Nat.cast_le (α := ℝ)).mpr h]

/-- Weighted Caro–Wei converts the degree denominators into an independent
    set of centres, whose joint weight is bounded by the pair penalty. -/
theorem discharge {N : ℕ} {l : Layer} (hl : Good l) (x : Fin N → E3)
    (j k : Fin N) (hjk : j ≠ k) :
    (∑ i, charge l x i j k) ≤ l.pen (dist (x j) (x k) ^ 2) -
      (if dist (x j) (x k) ≤ 0.91 then 19/2 else 0) := by
  let r := dist (x j) (x k)
  let w (i : Fin N) := joint l (dist (x j) (x i)) (dist (x k) (x i)) (r ^ 2)
  let S := univ.filter (fun i => 0 < w i)
  have hp (i) (hi : i ∈ S) : 0 < w i := (mem_filter.mp hi).2
  have hsym (i n) (h : dischargeRel x r i n) : dischargeRel x r n i := by
    unfold dischargeRel nearRel midRel at h ⊢
    rw [dist_comm (x n) (x i)]
    exact h
  obtain ⟨I, hI, hind, hcw⟩ := weightedCW (dischargeRel x r) hsym S w hp
  have hs (i) (hi : i ∈ I) (n) (hn : n ∈ I) (hne : i ≠ n) :
      0.91 < dist (x i) (x n) :=
    lt_of_not_ge fun h => hind i hi n hn hne (.inl h)
  have hd (hr : 1.42 < r) (i) (hi : i ∈ I) (n) (hn : n ∈ I) (hne : i ≠ n) :
      dist (x i) (x n) < 1.07 ∨ 1.375 < dist (x i) (x n) := by
    by_contra! h
    exact hind i hi n hn hne (.inr ⟨hr, pow_le_pow_left₀ (by norm_num) h.1 2,
      pow_le_pow_left₀ dist_nonneg h.2 2⟩)
  have hb := centre_bound hl x j k I (fun i hi => hp i (hI hi)) hs hd
  have hsum : ∑ i ∈ S, charge l x i j k = ∑ i, charge l x i j k := by
    refine sum_subset (subset_univ S) ?_
    intro i hi hnot
    have hw : w i = 0 := le_antisymm
      (le_of_not_gt fun h => hnot (mem_filter.mpr ⟨hi, h⟩)) (joint_nn hl _ _ _)
    rw [charge, ite_eq_right hjk]
    change w i / _ = 0
    rw [hw, zero_div]
  rw [← hsum]
  apply le_of_mul_le_mul_left _ (by norm_num : (0 : ℝ) < 2)
  rw [mul_sum]
  refine le_trans (sum_le_sum ?_) (hcw.trans hb)
  intro i hi
  rw [charge, ite_eq_right hjk]
  change 2 * (w i / denom (nd x i) (nf x i) r) ≤ _
  refine le_trans (mul_le_mul_of_nonneg_left
    (div_le_div_of_nonneg_left (hp i hi).le (by positivity) (discharge_deg x r S i))
    (by norm_num : (0 : ℝ) ≤ 2)) ?_
  rw [← mul_div_assoc, mul_div_mul_left _ _ (by norm_num : (2:ℝ) ≠ 0)]

#print axioms discharge

end WC
