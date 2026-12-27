import Ramp.Defs

/-! Fold the P1 frequency check at the common period of the cosine terms. -/

namespace Ramp

open LJ LJ.Dual

private noncomputable def period : ℝ := 1024 * Real.pi

-- These bounds use only the trigonometry already imported by Ramp.Defs.
private lemma period_bounds : 3072 ≤ period ∧ period ≤ 16086 / 5 := by
  have lo := Real.sin_lt (x := Real.pi / 6) (by positivity)
  rw [Real.sin_pi_div_six] at lo
  have hs : Real.sin (Real.pi / 16) ≤ 195095 / 1000000 := by
    rw [Real.sin_pi_div_sixteen, div_le_iff₀ (by norm_num), Real.sqrt_le_iff]
    refine ⟨by norm_num, ?_⟩
    rw [sub_le_comm]
    apply Real.le_sqrt_of_sq_le
    rw [← sub_le_iff_le_add']
    apply Real.le_sqrt_of_sq_le
    norm_num
  have hi : Real.pi / 16 < 19636 / 100000 := by
    by_contra! h
    have h₁ := Real.sin_le_sin_of_le_of_le_pi_div_two
      (by linarith only [lo] : -(Real.pi / 2) ≤ 19636 / 100000)
      (by linarith only [lo] : Real.pi / 16 ≤ Real.pi / 2) h
    have h₂ := Real.sin_gt_sub_cube (x := 19636 / 100000) (by norm_num)
    linarith only [hs, h₁, h₂]
  unfold period
  constructor <;> linarith only [lo, hi]

private lemma fold_cos (t a : ℝ) (j : ℤ) (hj : 1024 * a = (j : ℝ) * 2) :
    Real.cos (|t - period| * a) = Real.cos (t * a) := by
  have e : (t - period) * a = t * a - (j : ℝ) * (2 * Real.pi) := by
    unfold period
    linear_combination -Real.pi * hj
  rw [← Real.cos_abs, abs_mul, abs_abs, ← abs_mul, Real.cos_abs, e,
    Real.cos_sub_int_mul_two_pi]

private lemma fold_cs {L : List Shell} (h : ∀ s ∈ L, 2 ^ 24 ∣ s.n) (t : ℝ) :
    cs L |t - period| = cs L t := by
  unfold cs
  congr 1
  refine List.map_congr_left fun s hs => ?_
  obtain ⟨j, hj⟩ := h s hs
  congr 1
  apply fold_cos _ _ j
  rw [hj]
  norm_num [Q]
  ring

private noncomputable def wave (S : List Shell) (t : ℝ) : ℝ :=
  (S.map fun s => (s.A / q : ℝ) * Real.sin (t * (s.n / Q : ℝ))).sum

private lemma wave_bound {S : List Shell} (hS : ∀ s ∈ S, 0 ≤ s.A) (t : ℝ) :
    |wave S t| ≤ ((S.map Shell.A).sum : ℝ) / q := by
  have hq : (0 : ℝ) < q := by norm_num [q]
  induction S with
  | nil => simp [wave]
  | cons s S ih =>
    have ha : (0 : ℝ) ≤ s.A := by exact_mod_cast hS s (by simp)
    simp only [wave, List.map_cons, List.sum_cons, Int.cast_add, add_div]
    refine (abs_add_le _ _).trans (add_le_add ?_ (ih fun a ha => hS a (by simp [ha])))
    rw [abs_mul, abs_of_nonneg (div_nonneg ha hq.le)]
    exact mul_le_of_le_one_right (by positivity) (Real.abs_sin_le_one _)

private noncomputable def ball (t : ℝ) : ℝ :=
  512 * ((3043742161980 : ℤ) / q : ℝ) * Real.sin (t * (3 / 4)) / t

-- At zero, Lean's division by zero makes ball 0 = 0. We only divide psi
-- at positive arguments and prove the sign at zero separately.
private noncomputable def scaled (S P Nn : List Shell) (t : ℝ) : ℝ :=
  t ^ 2 + 8 * t * wave S t - ball t
    + 384 * ((3043742161980 : ℤ) / q : ℝ) * Real.cos (t * (3 / 4))
    + 64 * ((cs P t - cs Nn t) / q)

private lemma psi_scaled (S P Nn : List Shell) {t : ℝ} (ht : 0 < t) :
    psi 3043742161980 S P Nn t = t * scaled S P Nn t := by
  have hr : ((6 * q : ℤ) / Q : ℝ) = 3 / 4 := by norm_num [q, Q]
  have hb : t * ball t = 512 * ((3043742161980 : ℤ) / q : ℝ) * Real.sin (t * (3 / 4)) := by
    unfold ball
    exact mul_div_cancel₀ _ ht.ne'
  rw [psi, Phi, hr, scaled, ← hb]
  unfold wave
  ring

private lemma scaled_zero {S P Nn : List Shell}
    (hw : (P.map Shell.A).sum = (Nn.map Shell.A).sum) : 0 ≤ scaled S P Nn 0 := by
  have hc : cs P 0 = cs Nn 0 := by
    have h := congrArg (fun z : ℤ => (z : ℝ)) hw
    simpa [cs, Int.cast_list_sum, List.map_map, Function.comp_def] using h
  rw [scaled, hc, sub_self]
  norm_num [ball, q]

private lemma ball_mul {t : ℝ} (ht : 0 < t) :
    |ball t| * t ≤ 1500000 * |Real.sin (t * (3 / 4))| := by
  rw [ball, abs_div, abs_of_pos ht, div_mul_cancel₀ _ ht.ne', abs_mul]
  exact mul_le_mul_of_nonneg_right (by norm_num [q]) (abs_nonneg _)

private lemma ball_large {t b : ℝ} (ht : 0 < t) (hb : 1500000 ≤ b * t) :
    |ball t| ≤ b := by
  apply le_of_mul_le_mul_right _ ht
  exact (ball_mul ht).trans ((mul_le_of_le_one_right (by norm_num)
    (Real.abs_sin_le_one _)).trans hb)

private lemma ball_uniform {t : ℝ} (ht : 0 ≤ t) : |ball t| ≤ 1125000 := by
  rcases ht.eq_or_lt with h | h
  · rw [← h]
    norm_num [ball]
  apply le_of_mul_le_mul_right _ h
  have hs := Real.abs_sin_le_abs (x := t * (3 / 4))
  rw [abs_of_nonneg (by positivity : 0 ≤ t * (3 / 4 : ℝ))] at hs
  linarith only [ball_mul h, hs]

-- The shell contribution costs at most 8 * 72 * (t + x). For small x
-- the larger quadratic gain allows the uniform bound on sin(3x/4)/x.
private lemma fold_margin {t x : ℝ} (ht : 1897 ≤ t) (hx : x = |t - period|) :
    576 * (t + x) + ball t - ball x ≤ t ^ 2 - x ^ 2 := by
  obtain ⟨lo, hi⟩ := period_bounds
  have hs : 3072 ≤ t + x := by linarith only [lo, hx, neg_le_abs (t - period)]
  have bt : ball t ≤ 900 := (le_abs_self _).trans
    (ball_large (by linarith only [ht]) (by linarith only [ht]))
  by_cases h : 1000 ≤ x
  · have bx : -ball x ≤ 1500 := (neg_le_abs _).trans
      (ball_large (by linarith only [h]) (by linarith only [h]))
    have hx' : x ≤ t - (576 + 4 / 5) := by
      rw [hx, abs_le]
      constructor <;> linarith only [lo, hi, ht]
    have hd : 4 / 5 ≤ t - x - 576 := by linarith only [hx']
    have gain := mul_le_mul hd hs (by norm_num) (by linarith only [hd])
    linarith only [gain, bt, bx]
  · have bx := (neg_le_abs _).trans (ball_uniform (show 0 ≤ x from hx ▸ abs_nonneg _))
    have hd : 496 ≤ t - x - 576 := by linarith only [hs, h]
    have gain := mul_le_mul hd hs (by norm_num) (by linarith only [hd])
    linarith only [gain, bt, bx]

private lemma fold_scaled {S P Nn : List Shell}
    (hS : ∀ s ∈ S, 0 ≤ s.A) (hA : (S.map Shell.A).sum ≤ 72 * q)
    (hP : ∀ s ∈ P, 2 ^ 24 ∣ s.n) (hN : ∀ s ∈ Nn, 2 ^ 24 ∣ s.n)
    {t : ℝ} (ht : 1897 ≤ t) : scaled S P Nn |t - period| ≤ scaled S P Nn t := by
  have hw (u : ℝ) : |wave S u| ≤ 72 := by
    refine (wave_bound hS u).trans ?_
    rw [div_le_iff₀ (by norm_num [q] : (0 : ℝ) < q)]
    exact_mod_cast hA
  rw [scaled, scaled, fold_cos t (3 / 4) 384 (by norm_num), fold_cs hP, fold_cs hN]
  have ht0 : 0 ≤ t := by linarith only [ht]
  have hm := fold_margin ht rfl
  linear_combination hm + 8 * |t - period| * (abs_le.mp (hw |t - period|)).2
    + 8 * t * (abs_le.mp (hw t)).1

/-- P1 needs only a certificate through 1897 (1898 for whole two-unit cells).
At most two applications of the same reflection cover frequencies through 5466. -/
theorem period_sound {S P Nn : List Shell}
    (hS : ∀ s ∈ S, 0 ≤ s.A) (hA : (S.map Shell.A).sum ≤ 72 * q)
    (hP : ∀ s ∈ P, 2 ^ 24 ∣ s.n) (hN : ∀ s ∈ Nn, 2 ^ 24 ∣ s.n)
    (hw : (P.map Shell.A).sum = (Nn.map Shell.A).sum)
    {K : ℝ} (hK : 1897 ≤ K)
    (low : ∀ x : ℝ, 0 < x → x ≤ K → 0 ≤ psi 3043742161980 S P Nn x)
    {κ : ℝ} (hκ0 : 0 < κ) (hκ : κ ≤ 5466) : 0 ≤ psi 3043742161980 S P Nn κ := by
  obtain ⟨lo, hi⟩ := period_bounds
  have base (x : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 1897) : 0 ≤ scaled S P Nn x := by
    rcases hx.eq_or_lt with h | h
    · rw [← h]
      exact scaled_zero hw
    have hp := low x h (hx'.trans hK)
    rw [psi_scaled S P Nn h] at hp
    exact nonneg_of_mul_nonneg_right hp h
  have mid (x : ℝ) (hx : 0 ≤ x) (hx' : x ≤ 2400) : 0 ≤ scaled S P Nn x := by
    rcases le_total x 1897 with h | h
    · exact base x hx h
    refine le_trans (base _ (abs_nonneg _) ?_) (fold_scaled hS hA hP hN h)
    rw [abs_le]
    constructor <;> linarith only [lo, hi, h, hx']
  rw [psi_scaled S P Nn hκ0]
  refine mul_nonneg hκ0.le ?_
  rcases le_total κ 1897 with h | h
  · exact base κ hκ0.le h
  refine le_trans (mid _ (abs_nonneg _) ?_) (fold_scaled hS hA hP hN h)
  rw [abs_le]
  constructor <;> linarith only [lo, hi, h, hκ]

end Ramp
