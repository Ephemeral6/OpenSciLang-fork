import Ramp.Defs

/-! Certificates for the first frequency interval and the infinite tail. -/

namespace Ramp

open LJ LJ.Dual

private lemma q_psi (D : ℤ) (S P Nn : List Shell) (κ : ℝ) :
    (q : ℝ) * psi D S P Nn κ =
      (q : ℝ) * κ ^ 3 +
        8 * κ ^ 2 * (S.map fun s => (s.A : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum
        - 512 * (D : ℝ) * Real.sin (κ * ((6 * q : ℤ) / Q : ℝ))
        + 384 * (D : ℝ) * κ * Real.cos (κ * ((6 * q : ℤ) / Q : ℝ))
        + 64 * κ * (cs P κ - cs Nn κ) := by
  have hq : (0 : ℝ) < q := by norm_num [q]
  have hs : (S.map fun s => (s.A / q : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum =
      (S.map fun s => (s.A : ℝ) * Real.sin (κ * (s.n / Q : ℝ))).sum / q := by
    rw [div_eq_mul_inv, ← List.sum_map_mul_right]
    congr 1
    refine List.map_congr_left fun s _ => ?_
    ring
  rw [psi, Phi, hs]
  field_simp

/-! ### Frequencies near zero -/

/-- The state (0,1) in sumS selects the cosine Taylor coefficients. -/
private def cosPoly0 (L : List Shell) : List ℤ :=
  sw (sumS N L (List.replicate L.length (0, 1))) 0

private lemma cosPoly0_spec {L : List Shell} (hL : ∀ s ∈ L, ShellOK s)
    {κ : ℝ} (hκ0 : 0 ≤ κ) (hκ : κ ≤ 2) :
    |ev (cosPoly0 L) κ - g N 0 * cs L κ| ≤
      g N 0 * (L.map fun s => (s.A : ℝ)).sum * (κ ^ 14 / 2 ^ 41) := by
  induction L with
  | nil => simp [cosPoly0, sumS, ev_sw_tl, cs]
  | cons s L ih =>
    obtain ⟨hA, h0, h6, -, -⟩ := hL s (by simp)
    have hs := cos0 (A := s.A) h0 h6 hκ0 hκ
    rw [abs_of_nonneg (by exact_mod_cast hA : (0 : ℝ) ≤ s.A)] at hs
    have ih := ih fun t ht => hL t (by simp [ht])
    simp only [cosPoly0, List.length_cons, List.replicate_succ, sumS, mul_one, mul_zero,
      cs, List.map_cons, List.sum_cons] at ih ⊢
    rw [ev_sw_add _ _ (by rw [tl_length, sumS_length])]
    rw [abs_le] at hs ih ⊢
    constructor <;> linarith only [hs.1, hs.2, ih.1, ih.2]

/-- Lower polynomial for g N 0 * q * psi on [0,2]. The two endpoint errors
add at degree 15 even though their cosine polynomials are subtracted.
Both checks in zero_sound are integer computations for `decide +kernel`. -/
def zeroPoly (D sA sP sN : ℤ) (S P Nn : List Shell) : List ℤ :=
  let err := (sP + sN) * (g N 0 / 2 ^ 41)
  add (LJ.Dual.zeroPoly D sA S)
    (mul [0, 64] (add (cosPoly0 P)
      (smul (-1) (add (cosPoly0 Nn) (smul err (LJ.pow [0, 1] 14))))))

private lemma error_scale (a κ : ℝ) :
    (g N 0 : ℝ) * a * (κ ^ 14 / 2 ^ 41) = ((g N 0 / 2 ^ 41 : ℤ) : ℝ) * a * κ ^ 14 := by
  have hG : (g N 0 : ℤ) = 2 ^ 41 * (g N 0 / 2 ^ 41) := by decide +kernel
  have hG' : (g N 0 : ℝ) = 2 ^ 41 * ((g N 0 / 2 ^ 41 : ℤ) : ℝ) := by exact_mod_cast hG
  rw [hG']
  ring

theorem zero_sound {D sA sP sN : ℤ} {S P Nn : List Shell} (hD : 0 ≤ D)
    (hA : (S.map fun s => (s.A : ℝ)).sum = sA)
    (hP : (P.map fun s => (s.A : ℝ)).sum = sP)
    (hN : (Nn.map fun s => (s.A : ℝ)).sum = sN)
    (hS : ∀ s ∈ S, ShellOK s) (hPo : ∀ s ∈ P, ShellOK s) (hNo : ∀ s ∈ Nn, ShellOK s)
    (h1 : (Ramp.zeroPoly D sA sP sN S P Nn).take 3 = [0, 0, 0])
    (h2 : testIv ((Ramp.zeroPoly D sA sP sN S P Nn).drop 3) 0 1 2 1 = true)
    {κ : ℝ} (hκ0 : 0 ≤ κ) (hκ : κ < 2) : 0 ≤ psi D S P Nn κ := by
  have hq : (0 : ℝ) < q := by norm_num [q]
  have hg : (0 : ℝ) < g N 0 := by exact_mod_cast g_pos N 0
  have hD' : (0 : ℝ) ≤ D := by exact_mod_cast hD
  have q0 : (0 : ℤ) ≤ 6 * q := by norm_num [q]
  have p : 0 ≤ ev (Ramp.zeroPoly D sA sP sN S P Nn) κ := by
    rw [ev_take3 h1]
    exact mul_nonneg (by positivity)
      (testIv_sound h2 (by norm_num) (by norm_num) (by simpa using hκ0) (by simpa using hκ))
  have a1 := (abs_le.mp (sum0_spec hS hκ0 hκ.le)).2
  have a2 := (abs_le.mp (sin0 (A := -512 * D) q0 le_rfl hκ0 hκ.le)).2
  have a3 := (abs_le.mp (cos0 (A := 384 * D) q0 le_rfl hκ0 hκ.le)).2
  have aP := (abs_le.mp (cosPoly0_spec hPo hκ0 hκ.le)).2
  have aN := (abs_le.mp (cosPoly0_spec hNo hκ0 hκ.le)).1
  rw [hA, error_scale] at a1
  rw [hP, error_scale] at aP
  rw [hN, error_scale] at aN
  have b2 : |((-512 * D : ℤ) : ℝ)| = 512 * D := by
    push_cast
    rw [neg_mul, abs_neg, abs_of_nonneg (by positivity)]
  have b3 : |((384 * D : ℤ) : ℝ)| = 384 * D := by
    push_cast
    rw [abs_of_nonneg (by positivity)]
  rw [b2, error_scale] at a2
  rw [b3, error_scale] at a3
  apply nonneg_of_mul_nonneg_right _ hq
  rw [q_psi]
  apply nonneg_of_mul_nonneg_right _ hg
  simp only [Ramp.zeroPoly, LJ.Dual.zeroPoly, ev_add, ev_smul, ev_mul, ev_pow, ev_cons, ev_nil,
    Int.cast_zero, Int.cast_one, zero_add, mul_zero, add_zero, mul_one] at p
  push_cast at p a1 a2 a3 aP aN ⊢
  linear_combination p + 8 * κ ^ 2 * a1 + a2 + κ * a3 + 64 * κ * (aP + aN)

/-! ### High frequencies -/

private lemma trig_bound {L : List Shell} (hL : ∀ s ∈ L, ShellOK s)
    (f : ℝ → ℝ) (hf : ∀ x, |f x| ≤ 1) (κ : ℝ) :
    |(L.map fun s => (s.A : ℝ) * f (κ * (s.n / Q : ℝ))).sum| ≤
      (L.map fun s => (s.A : ℝ)).sum := by
  induction L with
  | nil => simp
  | cons s L ih =>
    have hA : (0 : ℝ) ≤ s.A := by exact_mod_cast (hL s (by simp)).1
    simp only [List.map_cons, List.sum_cons]
    refine (abs_add_le _ _).trans (add_le_add ?_ (ih fun t ht => hL t (by simp [ht])))
    rw [abs_mul, abs_of_nonneg hA]
    exact mul_le_of_le_one_right hA (hf _)

/-- Multiply through by K² to compare the normalized bounds without division. -/
private lemma extend_cutoff {A B C K κ : ℝ} (hB : 0 ≤ B) (hC : 0 ≤ C)
    (hK : 0 < K) (hκ : K ≤ κ) (h : A * K ^ 2 + B * K + C ≤ (q : ℝ) * K ^ 3) :
    A * κ ^ 2 + B * κ + C ≤ (q : ℝ) * κ ^ 3 := by
  have hq : (0 : ℝ) < q := by norm_num [q]
  have hκ0 := hK.trans_le hκ
  apply le_of_mul_le_mul_right _ (by positivity : 0 < K ^ 2)
  calc
    _ ≤ (A * K ^ 2 + B * K + C) * κ ^ 2 := by
      have b := mul_le_mul_of_nonneg_left hκ (by positivity : 0 ≤ B * K * κ)
      have c : C * K ^ 2 ≤ C * κ ^ 2 := by gcongr
      linarith only [b, c]
    _ ≤ (q : ℝ) * K ^ 3 * κ ^ 2 := mul_le_mul_of_nonneg_right h (sq_nonneg κ)
    _ ≤ (q : ℝ) * κ ^ 3 * K ^ 2 := by
      linear_combination (q : ℝ) * K ^ 2 * κ ^ 2 * hκ

/-- It suffices to check the exact cubic majorant once at K, clearing q.
For integer K the cutoff hypothesis follows from an integer check by exact_mod_cast. -/
theorem tail_sound {D sA sP sN : ℤ} {S P Nn : List Shell} (hD : 0 ≤ D)
    (hA : (S.map fun s => (s.A : ℝ)).sum = sA)
    (hP : (P.map fun s => (s.A : ℝ)).sum = sP)
    (hN : (Nn.map fun s => (s.A : ℝ)).sum = sN)
    (hS : ∀ s ∈ S, ShellOK s) (hPo : ∀ s ∈ P, ShellOK s) (hNo : ∀ s ∈ Nn, ShellOK s)
    {K : ℝ} (hK : 2560 ≤ K)
    (h : 8 * (sA : ℝ) * K ^ 2 + (384 * (D : ℝ) + 64 * ((sP : ℝ) + sN)) * K
      + 512 * (D : ℝ) ≤ (q : ℝ) * K ^ 3)
    {κ : ℝ} (hκ : K ≤ κ) : 0 ≤ psi D S P Nn κ := by
  have hq : (0 : ℝ) < q := by norm_num [q]
  have hD' : (0 : ℝ) ≤ D := by exact_mod_cast hD
  have hK0 : 0 < K := by linarith only [hK]
  have hκ0 := hK0.trans_le hκ
  have hs := trig_bound hS Real.sin Real.abs_sin_le_one κ
  rw [hA] at hs
  have hp : |cs P κ| ≤ sP := by rw [← hP]; exact trig_bound hPo Real.cos Real.abs_cos_le_one κ
  have hn : |cs Nn κ| ≤ sN := by rw [← hN]; exact trig_bound hNo Real.cos Real.abs_cos_le_one κ
  have hp0 := (abs_nonneg _).trans hp
  have hn0 := (abs_nonneg _).trans hn
  have ht := extend_cutoff (h := h) (by positivity) (by positivity) hK0 hκ
  have hsin := Real.sin_le_one (κ * ((6 * q : ℤ) / Q : ℝ))
  have hcos := Real.neg_one_le_cos (κ * ((6 * q : ℤ) / Q : ℝ))
  apply nonneg_of_mul_nonneg_right _ hq
  rw [q_psi]
  linear_combination ht + 8 * κ ^ 2 * (abs_le.mp hs).1 + 512 * (D : ℝ) * hsin
    + 384 * (D : ℝ) * κ * hcos + 64 * κ * ((abs_le.mp hp).1 + (abs_le.mp hn).2)

end Ramp
