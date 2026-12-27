import TB.Main
import LJLean.TwoPoint

/-!
Transfer an upper bound for continuous two-point minorants to arbitrary
positive definite minorants. No measurability of the input is needed.
-/

open Filter Topology MeasureTheory
open scoped RealInnerProductSpace

namespace Ramp

local notation "E" => EuclideanSpace ℝ (Fin 3)

private lemma scale_pd {G : E → ℝ} (hG : LJ.IsPD G) (s : ℝ) {a : ℝ} (ha : 0 ≤ a) :
    LJ.IsPD (fun x => a * G (s • x)) := by
  intro n y c
  refine (mul_nonneg ha (hG n (fun i => s • y i) c)).trans_eq ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => ?_
  rw [Finset.mul_sum]
  refine Finset.sum_congr rfl fun j _ => ?_
  rw [← smul_sub]
  ring

/-- The two denominators in the interpolated envelope are multiplied
by u and u², respectively. Both resulting terms have a factor u⁻¹². -/
private lemma recover (H : E → ℝ) (hp : LJ.IsPD H)
    (hv : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6)
    {θ : ℝ} (hθ : 0 < θ) (hθ' : θ ≤ 1 / 2) :
    ∃ F : E → ℝ, LJ.IsPD F ∧ Continuous F ∧
      (∀ x, x ≠ 0 → F x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) ∧
      F 0 = ((1 + θ) / (1 - θ)) ^ 12 * H 0 := by
  obtain ⟨G, hg, hc, hg0, he⟩ := TB.interp_exists H hp hv hθ hθ'
  have hm : 0 < 1 - θ := by linarith
  have hp' : 0 < 1 + θ := by linarith
  let u := (1 + θ) / (1 - θ)
  let s := u / (1 - θ)
  have hu : 0 < u := div_pos hp' hm
  have hs : 0 < s := div_pos hu hm
  have h₁ : (1 - θ) * s = u := by unfold s; field_simp
  have h₂ : (1 + θ) * s = u ^ 2 := by unfold s u; field_simp
  refine ⟨fun x => u ^ 12 * G (s • x), scale_pd hg s (by positivity),
    continuous_const.mul (hc.comp (continuous_const_smul s)), ?_, ?_⟩
  · intro x hx
    have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
    refine (mul_le_mul_of_nonneg_left (he (s • x) (smul_ne_zero hs.ne' hx))
      (show 0 ≤ u ^ 12 by positivity)).trans_eq ?_
    rw [norm_smul, Real.norm_of_nonneg hs.le]
    have e₁ : ((1 - θ) ^ 12)⁻¹ / (s * ‖x‖) ^ 12 = 1 / (u * ‖x‖) ^ 12 := by
      rw [← h₁, mul_assoc, mul_pow (1 - θ)]
      field_simp
    have e₂ : 2 * ((1 + θ) ^ 6)⁻¹ / (s * ‖x‖) ^ 6 = 2 / (u ^ 2 * ‖x‖) ^ 6 := by
      rw [← h₂, mul_assoc, mul_pow (1 + θ)]
      field_simp
    rw [e₁, e₂, mul_pow u, mul_pow (u ^ 2), ← pow_mul]
    field_simp <;> ring
  · simp only [smul_zero, hg0, u]

/-- Any uniform bound on continuous minorants holds without continuity. -/
theorem transfer {B : ℝ}
    (h : ∀ H : EuclideanSpace ℝ (Fin 3) → ℝ, LJ.IsPD H → Continuous H →
      (∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) → -(H 0) / 2 ≤ B)
    (H : E → ℝ) (hp : LJ.IsPD H)
    (hv : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) :
    -(H 0) / 2 ≤ B := by
  let f : ℝ → ℝ := fun θ => -(((1 + θ) / (1 - θ)) ^ 12 * H 0) / 2
  have hf : ContinuousAt f 0 := by
    unfold f
    fun_prop (disch := norm_num)
  have ht : Tendsto (fun n : ℕ => 1 / ((n : ℝ) + 1) / 2) atTop (𝓝 0) := by
    simpa using (tendsto_one_div_add_atTop_nhds_zero_nat).div_const (2 : ℝ)
  have h0 : f 0 ≤ B := by
    refine le_of_tendsto (hf.tendsto.comp ht) (Eventually.of_forall fun n => ?_)
    have hn : 1 / ((n : ℝ) + 1) ≤ 1 := by
      rw [div_le_one (by positivity)]
      linarith [n.cast_nonneg (α := ℝ)]
    obtain ⟨F, hF, hc, hV, he⟩ := recover H hp hv
      (θ := 1 / ((n : ℝ) + 1) / 2) (by positivity) (by linarith)
    have hb := h F hF hc hV
    rw [he] at hb
    exact hb
  simpa [f] using h0

/-- The values obtained without regularity assumptions. -/
def twoPointValues : Set ℝ :=
  {v | ∃ H : E → ℝ, LJ.IsPD H ∧
    (∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) ∧ v = -(H 0) / 2}

/-- The corresponding values when the minorant is continuous. -/
def continuousValues : Set ℝ :=
  {v | ∃ H : E → ℝ, LJ.IsPD H ∧ Continuous H ∧
    (∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) ∧ v = -(H 0) / 2}

/-- The weighted form of the cosine-integral argument for the original
Pérez-Sánchez minorant. The library's H_posdef uses unit coefficients. -/
private lemma original_pd : LJ.IsPD LJ.H := by
  intro n y c
  let g := fun (i j : Fin n) (ξ : E) =>
    c i * c j * (LJ.W ‖ξ‖ * Real.cos ⟪y i - y j, ξ⟫)
  have hi : ∀ i j, Integrable (g i j) :=
    fun i j => (LJ.H_integrable (y i - y j)).const_mul (c i * c j)
  have he : ∀ i j, c i * c j * LJ.H (y i - y j) = ∫ ξ : E, g i j ξ := by
    intro i j
    unfold LJ.H g
    rw [integral_const_mul]
  have row : ∀ i, ∑ j, c i * c j * LJ.H (y i - y j) =
      ∫ ξ : E, ∑ j, g i j ξ := by
    intro i
    rw [integral_finsetSum _ (fun j _ => hi i j)]
    exact Finset.sum_congr rfl fun j _ => he i j
  simp_rw [row]
  rw [← integral_finsetSum _ (fun i _ => integrable_finsetSum _ fun j _ => hi i j)]
  apply integral_nonneg
  intro ξ
  have hsq : 0 ≤ LJ.W ‖ξ‖ *
      ((∑ i, c i * Real.cos ⟪y i, ξ⟫) ^ 2 + (∑ i, c i * Real.sin ⟪y i, ξ⟫) ^ 2) :=
    mul_nonneg (LJ.W_nonneg (norm_nonneg _)) (by positivity)
  refine hsq.trans_eq ?_
  simp only [sq, Finset.sum_mul_sum]
  simp only [← Finset.sum_add_distrib, Finset.mul_sum]
  refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
  simp only [g, inner_sub_left, Real.cos_sub]
  ring

theorem twoPointValues_nonempty : twoPointValues.Nonempty := by
  have hd : (0 : ℝ) < (LJ.den : ℝ) := by
    exact_mod_cast (by decide +kernel : (0 : ℤ) < LJ.den)
  let d : ℝ := 4 * Real.pi * LJ.den
  have hd' : 0 < d := by unfold d; positivity
  let F := fun x : E => d⁻¹ * LJ.H ((10 / 11 : ℝ) • x)
  refine ⟨-(F 0) / 2, F, scale_pd original_pd _ (inv_pos.mpr hd').le, ?_, rfl⟩
  intro x hx
  have hb := LJ.H_le (smul_ne_zero (show (10 / 11 : ℝ) ≠ 0 by norm_num) hx)
  have hn : 11 / 10 * ‖(10 / 11 : ℝ) • x‖ = ‖x‖ := by
    rw [norm_smul, Real.norm_of_nonneg (by norm_num)]
    ring
  rw [hn] at hb
  change d⁻¹ * LJ.H ((10 / 11 : ℝ) • x) ≤ LJ.V ‖x‖
  exact (inv_mul_le_iff₀ hd').2 hb

theorem continuousValues_nonempty : continuousValues.Nonempty := by
  obtain ⟨_, H, hp, hv, _⟩ := twoPointValues_nonempty
  obtain ⟨F, hf, hc, he, _⟩ := recover H hp hv (θ := 1 / 2) (by norm_num) le_rfl
  exact ⟨-(F 0) / 2, F, hf, hc, he, rfl⟩

theorem continuousValues_subset : continuousValues ⊆ twoPointValues := by
  rintro v ⟨H, hp, _, hv, he⟩
  exact ⟨H, hp, hv, he⟩

theorem twoPointValues_bddAbove : BddAbove twoPointValues := by
  refine ⟨0, ?_⟩
  rintro _ ⟨H, hp, _, rfl⟩
  exact div_nonpos_of_nonpos_of_nonneg (neg_nonpos.mpr hp.zero_nonneg) (by norm_num)

theorem continuousValues_bddAbove : BddAbove continuousValues :=
  twoPointValues_bddAbove.mono continuousValues_subset

theorem twoPoint_sSup_le {B : ℝ}
    (h : ∀ H : E → ℝ, LJ.IsPD H → Continuous H →
      (∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) → -(H 0) / 2 ≤ B) :
    sSup twoPointValues ≤ B := by
  refine csSup_le twoPointValues_nonempty ?_
  rintro _ ⟨H, hp, hv, rfl⟩
  exact transfer h H hp hv

/-- The two classes have the same least upper bound, even if it is unattained. -/
theorem twoPoint_sSup_eq : sSup twoPointValues = sSup continuousValues := by
  apply le_antisymm
  · refine twoPoint_sSup_le fun H hp hc hv => ?_
    exact le_csSup continuousValues_bddAbove ⟨H, hp, hc, hv, rfl⟩
  · exact csSup_le_csSup twoPointValues_bddAbove continuousValues_nonempty continuousValues_subset

end Ramp

#print axioms Ramp.transfer
#print axioms Ramp.twoPointValues_nonempty
#print axioms Ramp.twoPoint_sSup_eq
