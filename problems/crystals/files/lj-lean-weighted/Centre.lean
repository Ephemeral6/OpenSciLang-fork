import Lens
import Edge
import Angular
import Color
import Joint
import Directions

/-! Independent sets of common centres for a fixed edge, §§4–5. -/

namespace WC

open LJ LJ.Shell Finset
open scoped RealInnerProductSpace

private lemma centre_disc {N n : ℕ} {P Q : E3} {ρ κ : ℝ}
    (x : Fin N → E3) (I : Finset (Fin N))
    (hρ : 0 < ρ) (hr : ρ ≤ dist P Q) (hκ : 0 ≤ κ)
    (hnum : κ * (1.017 ^ 2 - ρ ^ 2 / 4) + ((1.017 ^ 2 - 0.948 ^ 2) / ρ) ^ 2 < 0.91 ^ 2)
    (plane : ∀ (R : ℝ) (z : Fin (n + 1) → ℂ), (∀ i, ‖z i‖ ^ 2 ≤ R) →
      ∃ i j, i ≠ j ∧ ‖z i - z j‖ ^ 2 ≤ κ * R)
    (hx : ∀ i ∈ I, 0.948 ≤ dist (x i) P ∧ dist (x i) P ≤ 1.017)
    (hy : ∀ i ∈ I, 0.948 ≤ dist (x i) Q ∧ dist (x i) Q ≤ 1.017)
    (hs : ∀ i ∈ I, ∀ j ∈ I, i ≠ j → 0.91 < dist (x i) (x j)) :
    I.card ≤ n := by
  by_contra! h
  obtain ⟨f, hinj, hf⟩ := pick I h
  exact centres (a := 0.948) (b := 1.017) (by norm_num) hρ hr hκ hnum plane
    (fun i => x (f i)) (fun i => hx _ (hf i)) (fun i => hy _ (hf i))
    (fun i j hij => (hs _ (hf i) _ (hf j) (hinj.ne hij)).le)

private lemma centre_sum {N n : ℕ} {I : Finset (Fin N)} {w : Fin N → ℝ} {b : ℝ}
    (hc : I.card ≤ n) (hb : 0 ≤ b) (hw : ∀ i ∈ I, w i ≤ b) :
    ∑ i ∈ I, w i ≤ (n : ℝ) * b := by
  calc
    _ ≤ ∑ _i ∈ I, b := sum_le_sum hw
    _ = (I.card : ℝ) * b := by rw [sum_const, nsmul_eq_mul]
    _ ≤ _ := mul_le_mul_of_nonneg_right (by exact_mod_cast hc) hb

/- At most two centres may exceed the base weight. Charge the base to all
   four possible centres, and the excess only to the exceptional subset. -/
private lemma centre_split {N : ℕ} {I : Finset (Fin N)} (w : Fin N → ℝ) {b c : ℝ}
    (h4 : I.card ≤ 4) (hb : 0 ≤ b) (hc : 0 ≤ c)
    (h2 : (I.filter (fun i => b < w i)).card ≤ 2)
    (hw : ∀ i ∈ I, b < w i → w i ≤ b + c) :
    ∑ i ∈ I, w i ≤ 4 * b + 2 * c := by
  calc
    _ ≤ ∑ i ∈ I, (b + if b < w i then c else 0) := by
      refine sum_le_sum fun i hi => ?_
      split
      · exact hw i hi ‹_›
      · rw [add_zero]
        exact le_of_not_gt ‹_›
    _ = (I.card : ℝ) * b + ((I.filter (fun i => b < w i)).card : ℝ) * c := by
      rw [sum_add_distrib, ← sum_filter, sum_const, sum_const, nsmul_eq_mul, nsmul_eq_mul]
    _ ≤ _ := add_le_add (mul_le_mul_of_nonneg_right (by exact_mod_cast h4) hb)
      (mul_le_mul_of_nonneg_right (by exact_mod_cast h2) hc)

set_option maxHeartbeats 600000 in
/-- Total joint weight on an independent set of centres for the edge j,k. -/
theorem centre_bound {N : ℕ} {l : Layer} (hl : Good l) (x : Fin N → E3)
    (j k : Fin N) (I : Finset (Fin N))
    (hp : ∀ i ∈ I, 0 < joint l (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k) ^ 2))
    (hs : ∀ i ∈ I, ∀ n ∈ I, i ≠ n → 0.91 < dist (x i) (x n))
    (hd : 1.42 < dist (x j) (x k) → ∀ i ∈ I, ∀ n ∈ I, i ≠ n →
      dist (x i) (x n) < 1.07 ∨ 1.375 < dist (x i) (x n)) :
    (∑ i ∈ I, joint l (dist (x j) (x i)) (dist (x k) (x i)) (dist (x j) (x k) ^ 2)) ≤
      2 * (l.pen (dist (x j) (x k) ^ 2) - (if dist (x j) (x k) ≤ 0.91 then 19/2 else 0)) := by
  set r := dist (x j) (x k)
  have hr0 : 0 ≤ r := dist_nonneg
  let w (i : Fin N) := joint l (dist (x i) (x j)) (dist (x i) (x k)) (r ^ 2)
  have heq (i) : joint l (dist (x j) (x i)) (dist (x k) (x i)) (r ^ 2) = w i := by
    rw [dist_comm (x j) (x i), dist_comm (x k) (x i)]
  simp_rw [heq] at hp ⊢
  have hx (i) (hi : i ∈ I) := (joint_mem hl (hp i hi)).1
  have hy (i) (hi : i ∈ I) := (joint_mem hl (hp i hi)).2
  have hw (i) (_ : i ∈ I) : w i ≤ 1 := joint_le hl _ _ _
  rw [Layer.pen]
  -- Short pairs. The separate charge is already included in the penalty.
  by_cases h0 : r ≤ 0.91
  · rw [ite_eq_left (pow_le_pow_left₀ hr0 h0 2), ite_eq_left h0]
    have h18 := pack18 (x j) x I hx hs
    exact (centre_sum h18 (by norm_num : (0:ℝ) ≤ 1) hw).trans (by norm_num)
  have hD := (sq_lt_sq₀ (by norm_num) hr0).mpr (lt_of_not_ge h0)
  rw [ite_eq_right hD.not_ge, ite_eq_right h0, sub_zero]
  -- Below 1 use the improved mixed radius. From 1 onwards the entire disc works.
  by_cases h1 : r ^ 2 ≤ 1.35 ^ 2
  · rw [ite_eq_left h1]
    have h5 : I.card ≤ 5 := by
      by_cases hu : r < 1
      · have hu2 : r ^ 2 < 1 := by simpa using (sq_lt_sq₀ hr0 zero_le_one).mpr hu
        exact lens_mixed x I (lt_of_not_ge h0) hx hy
          (fun i hi => joint_mixed hl (hp i hi) hD hu2) hs
      · refine centre_disc (P := x j) (Q := x k) (ρ := 1) (κ := 1) x I
          (by norm_num) (le_of_not_gt hu) (by norm_num) (by norm_num) ?_ hx hy hs
        intro R z hz
        rw [one_mul]
        exact six z hz
    have hsum := centre_sum (w := w) h5 (short_sum_nn hl (r ^ 2))
      (fun i hi => joint_ordinary hl (hp i hi) hD)
    exact hsum.trans (le_of_eq (by push_cast; ring))
  rw [ite_eq_right h1]
  have h4 : I.card ≤ 4 := by
    have h35 := (sq_lt_sq₀ (by norm_num : (0:ℝ) ≤ 1.35) hr0).mp (lt_of_not_ge h1)
    exact centre_disc (P := x j) (Q := x k) (ρ := 1.35) (κ := 1.382) x I
      (by norm_num) h35.le (by norm_num) (by norm_num) (fun _ z hz => five z hz) hx hy hs
  by_cases h2 : r ^ 2 ≤ 1.42 ^ 2
  · rw [ite_eq_left h2]
    exact (centre_sum h4 (by norm_num : (0:ℝ) ≤ 1) hw).trans (by norm_num)
  rw [ite_eq_right h2]
  have hlong := lt_of_not_ge h2
  have hr42 := (sq_lt_sq₀ (by norm_num : (0:ℝ) ≤ 1.42) hr0).mp hlong
  -- Restrict the second count to any subset satisfying the diameter condition.
  have two (B : ℝ) (hB : 4 * B ^ 2 ≤ r ^ 2 + 1.375 ^ 2)
      (S : Finset (Fin N)) (hS : S ⊆ I)
      (hm : ∀ i ∈ S, dist (x i) (x j) ^ 2 + dist (x i) (x k) ^ 2 ≤ 2 * B ^ 2) :
      S.card ≤ 2 :=
    lens_two (P := x j) (Q := x k) (B := B) x S hr42 hB
      (fun i hi => hx i (hS hi)) (fun i hi => hy i (hS hi)) hm
      (fun i hi => joint_far hl (hp i (hS hi)) hlong)
      (fun i hi n hn hne => ⟨hs i (hS hi) n (hS hn) hne, hd hr42 i (hS hi) n (hS hn) hne⟩)
  by_cases h3 : r ^ 2 ≤ 1.44 ^ 2
  · rw [ite_eq_left h3]
    refine (centre_split w (b := 1/2) (c := 1/2) h4 (by norm_num) (by norm_num) ?_ ?_).trans
      (by norm_num)
    · refine two 0.987 (by linarith only [hlong]) _ (filter_subset _ _) ?_
      intro i hi
      obtain ⟨hi, hgt⟩ := mem_filter.mp hi
      exact le_of_not_ge fun h => hgt.not_ge (joint_half hl (hp i hi) h)
    · intro i hi _
      linarith only [hw i hi]
  rw [ite_eq_right h3]
  by_cases h4' : r ^ 2 ≤ 1.50 ^ 2
  · rw [ite_eq_left h4']
    refine (centre_split w (b := 1/6) (c := 5/6 * l.far (r ^ 2)) h4 (by norm_num)
      (mul_nonneg (by norm_num) (far_nn _ _)) ?_ ?_).trans (le_of_eq (by ring))
    · refine two 0.995 (by linarith only [lt_of_not_ge h3]) _ (filter_subset _ _) ?_
      intro i hi
      obtain ⟨hi, hgt⟩ := mem_filter.mp hi
      exact le_of_not_gt fun h => hgt.not_ge (joint_sixth hl (hp i hi) h)
    · intro i hi _
      rw [add_comm]
      exact joint_max hl (hp i hi) hlong
  rw [ite_eq_right h4']
  -- Beyond 1.50 the whole set meets the diameter condition and no weight exceeds 1/6.
  by_cases h5 : r ^ 2 ≤ 2.209058 * l.y ^ 2
  · rw [ite_eq_left h5]
    have hcard : I.card ≤ 2 := by
      refine two 1.017 (by linarith only [lt_of_not_ge h4']) I (Subset.refl _) ?_
      intro i hi
      linarith only [pow_le_pow_left₀ dist_nonneg (hx i hi).2 2,
        pow_le_pow_left₀ dist_nonneg (hy i hi).2 2]
    have hsmall (i) (hi : i ∈ I) : w i ≤ 1/6 := by
      apply joint_sixth hl (hp i hi)
      linarith only [joint_far hl (hp i hi) hlong, lt_of_not_ge h4']
    simpa using centre_sum hcard (by norm_num : (0:ℝ) ≤ 1/6) hsmall
  · rw [ite_eq_right h5, mul_zero]
    exact sum_nonpos fun _ _ => (joint_zero hl (lt_of_not_ge h5)).le

#print axioms centre_bound

end WC
