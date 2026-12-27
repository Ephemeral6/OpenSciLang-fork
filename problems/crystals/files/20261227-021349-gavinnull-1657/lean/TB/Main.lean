import TB.Interp
import LJLean.DualMain

/-!
# The two-point limit for every positive definite function (Theorem B of 94e5)

`LJ.two_point_method_limit` (record 20261226-151820-uknownperson-5100) assumes `H` continuous.
Here `H` is only positive definite (real coefficients, points may coincide) with
`H(x) ≤ V(|x|)` for `x ≠ 0`; no continuity or measurability.

* `interp_exists`: symmetrise `H`, rescale the lattice to spacing `h`, interpolate trilinearly
  (`TB.G`). The result is continuous, positive definite, equal to `H 0` at the origin and below
  the envelope `(1-θ)⁻¹² r⁻¹² - 2 (1+θ)⁻⁶ r⁻⁶` for all `r = |y| > 0`.
* `two_point_limit_all`: apply `LJ.dual_limit` to this function for each `θ` and let `θ → 0`.
-/

open MeasureTheory Real Filter Topology LJ

namespace TB

local notation "E" => EuclideanSpace ℝ (Fin 3)

/-- A value of `Hs` at a point `p` within `2h` of `y ≠ 0` lies below the envelope. -/
lemma env {M θ h : ℝ} (hM : 0 ≤ M) (hθ : 0 < θ) (hθ2 : θ ≤ 1 / 2) (hh : 0 < h)
    (hh2 : 2 * h * (M + 3) ≤ θ) {Hs : E → ℝ} (hb : ∀ p, Hs p ≤ M)
    (hv : ∀ p, p ≠ 0 → Hs p ≤ 1 / ‖p‖ ^ 12 - 2 / ‖p‖ ^ 6) {y p : E} (hy : y ≠ 0)
    (hp : ‖p - y‖ ≤ 2 * h) :
    Hs p ≤ ((1 - θ) ^ 12)⁻¹ / ‖y‖ ^ 12 - 2 * ((1 + θ) ^ 6)⁻¹ / ‖y‖ ^ 6 := by
  set r := ‖y‖ with hr
  have hr0 : 0 < r := norm_pos_iff.2 hy
  have hθ1 : 0 < 1 - θ := by linarith
  have t1 : r - ‖p - y‖ ≤ ‖p‖ := by
    have := norm_sub_norm_le y p
    rw [norm_sub_rev] at this
    linarith
  have t2 : ‖p‖ ≤ r + ‖p - y‖ := by
    have := norm_sub_norm_le p y
    linarith
  by_cases hc : 2 * h ≤ θ * r
  · have hp1 : (1 - θ) * r ≤ ‖p‖ := by nlinarith
    have hp2 : ‖p‖ ≤ (1 + θ) * r := by nlinarith
    have hq : 0 < (1 - θ) * r := by positivity
    have hpn : p ≠ 0 := by
      intro h0
      rw [h0, norm_zero] at hp1
      linarith
    have hpp : 0 < ‖p‖ := norm_pos_iff.2 hpn
    have e1 : 1 / ‖p‖ ^ 12 ≤ 1 / ((1 - θ) * r) ^ 12 :=
      one_div_le_one_div_of_le (by positivity) (pow_le_pow_left₀ hq.le hp1 12)
    have e2 : 2 / ((1 + θ) * r) ^ 6 ≤ 2 / ‖p‖ ^ 6 :=
      div_le_div_of_nonneg_left (by norm_num) (by positivity) (pow_le_pow_left₀ hpp.le hp2 6)
    have e3 : ((1 - θ) ^ 12)⁻¹ / r ^ 12 = 1 / ((1 - θ) * r) ^ 12 := by
      rw [mul_pow]; field_simp
    have e4 : 2 * ((1 + θ) ^ 6)⁻¹ / r ^ 6 = 2 / ((1 + θ) * r) ^ 6 := by
      rw [mul_pow]; field_simp
    rw [e3, e4]
    linarith [hv p hpn]
  · rw [not_le] at hc
    have hrM : r * (M + 3) < 1 := by
      have : θ * r * (M + 3) < θ := by nlinarith
      nlinarith
    have hr1 : r < 1 := by nlinarith
    set t := r ^ 6 with ht
    have ht0 : 0 < t := by positivity
    have htr : t ≤ r := by
      have : r ^ 6 ≤ r ^ 1 := pow_le_pow_of_le_one hr0.le hr1.le (by norm_num)
      simpa using this
    set s := 1 / t with hs
    have hs3 : M + 3 < s := by
      rw [hs, lt_div_iff₀ ht0]
      nlinarith
    have hA : 1 ≤ ((1 - θ) ^ 12)⁻¹ :=
      (one_le_inv₀ (by positivity)).2 (pow_le_one₀ hθ1.le (by linarith))
    have hB : ((1 + θ) ^ 6)⁻¹ ≤ 1 := (inv_le_one₀ (by positivity)).2 (one_le_pow₀ (by linarith))
    have e12 : 1 / r ^ 12 = s ^ 2 := by
      rw [hs, ht]; field_simp
    have e6 : 1 / r ^ 6 = s := by rw [hs, ht]
    have f1 : 1 / r ^ 12 ≤ ((1 - θ) ^ 12)⁻¹ / r ^ 12 :=
      (div_le_div_iff_of_pos_right (by positivity)).2 hA
    have f2 : 2 * ((1 + θ) ^ 6)⁻¹ / r ^ 6 ≤ 2 * 1 / r ^ 6 :=
      (div_le_div_iff_of_pos_right (by positivity)).2 (by linarith)
    have f3 : 2 * 1 / r ^ 6 = 2 * s := by rw [← e6]; ring
    have hMs : M ≤ s ^ 2 - 2 * s := by nlinarith
    linarith [hb p]

/-- **Theorem B (interpolation).** From an arbitrary positive definite `H ≤ V` off the origin,
for each `θ ∈ (0, 1/2]` a continuous positive definite `G` with `G 0 = H 0` and
`G(y) ≤ (1-θ)⁻¹² |y|⁻¹² - 2 (1+θ)⁻⁶ |y|⁻⁶` for `y ≠ 0`. -/
theorem interp_exists (H : E → ℝ) (hpd : IsPD H)
    (hV : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) {θ : ℝ} (hθ : 0 < θ)
    (hθ2 : θ ≤ 1 / 2) :
    ∃ G : E → ℝ, IsPD G ∧ Continuous G ∧ G 0 = H 0 ∧
      ∀ y, y ≠ 0 → G y ≤ ((1 - θ) ^ 12)⁻¹ / ‖y‖ ^ 12 - 2 * ((1 + θ) ^ 6)⁻¹ / ‖y‖ ^ 6 := by
  set Hs := IsPD.ev H with hHs
  have hspd : IsPD Hs := hpd.ev_pd
  have hse : ∀ x, Hs (-x) = Hs x := IsPD.ev_neg
  have hs0 : Hs 0 = H 0 := IsPD.ev_zero
  set M := H 0 with hMdef
  have hM : 0 ≤ M := hpd.zero_nonneg
  have hb : ∀ p, Hs p ≤ M := fun p => by
    have := hspd.abs_le hse p
    rw [hs0] at this
    exact (abs_le.1 this).2
  have hv : ∀ p, p ≠ 0 → Hs p ≤ 1 / ‖p‖ ^ 12 - 2 / ‖p‖ ^ 6 := by
    intro p hp
    have h1 := hV p hp
    have h2 := hV (-p) (neg_ne_zero.2 hp)
    rw [norm_neg] at h2
    simp only [hHs, IsPD.ev]
    linarith
  set h : ℝ := θ / (2 * (M + 3)) with hhdef
  have hh : 0 < h := by positivity
  have hh2 : 2 * h * (M + 3) ≤ θ := le_of_eq (by rw [hhdef]; field_simp)
  set F : R3 → ℝ := fun z => Hs (WithLp.toLp 2 (h • z)) with hFdef
  have hF : PDR F := by
    intro n x c
    have := hspd n (fun i => WithLp.toLp 2 (h • x i)) c
    simpa [hFdef, smul_sub] using this
  refine ⟨fun y => G F (h⁻¹ • WithLp.ofLp y), ?_, ?_, ?_, ?_⟩
  · intro n y c
    have := G_pd hF n (fun i => h⁻¹ • WithLp.ofLp (y i)) c
    simpa [smul_sub] using this
  · exact (G_cont F).comp ((continuous_const_smul h⁻¹).comp (PiLp.continuous_ofLp 2 _))
  · simp [G_zero, hFdef, hs0]
  · intro y hy
    refine G_le fun z hz => ?_
    refine env hM hθ hθ2 hh hh2 hb hv hy ?_
    have hl : ∀ l, (h * z l - y l) ^ 2 ≤ h ^ 2 := by
      intro l
      have h1 := hz l
      simp only [Pi.smul_apply, smul_eq_mul] at h1
      have hd : (z l - h⁻¹ * y l) ^ 2 ≤ 1 := by
        rw [sq_le_one_iff_abs_le_one]; exact h1
      have e : h * z l - y l = h * (z l - h⁻¹ * y l) := by
        rw [mul_sub, ← mul_assoc, mul_inv_cancel₀ hh.ne', one_mul]
      rw [e, mul_pow]
      nlinarith [sq_nonneg h]
    have hsq : ‖WithLp.toLp 2 (h • z) - y‖ ^ 2 ≤ (2 * h) ^ 2 := by
      rw [EuclideanSpace.real_norm_sq_eq, Fin.sum_univ_three]
      simp only [PiLp.sub_apply, Pi.smul_apply, smul_eq_mul]
      nlinarith [hl 0, hl 1, hl 2]
    nlinarith [norm_nonneg (WithLp.toLp 2 (h • z) - y)]

/-- **Limit of the two-point method for every positive definite function.** -/
theorem two_point_limit_all {H : E → ℝ} (hpd : IsPD H)
    (hV : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) :
    -(H 0) / 2 ≤ -(8941643 / 1000000 : ℝ) := by
  have c0 : (0:ℝ) < Dual.c := by norm_num [Dual.c]
  set C12 : ℝ := ((Dual.c : ℝ) ^ 12)⁻¹ with hC12
  set C6 : ℝ := ((Dual.c : ℝ) ^ 6)⁻¹ with hC6
  set a : ℝ → ℝ := fun θ => ((1 - θ) ^ 12)⁻¹ * C12 with ha
  set b : ℝ → ℝ := fun θ => ((1 + θ) ^ 6)⁻¹ * C6 with hb
  set Φ : ℝ → ℝ := fun θ => (Dual.shells.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
        * (a θ / (s.n / Dual.q : ℝ) ^ 12 - 2 * b θ / (s.n / Dual.q : ℝ) ^ 6)).sum
      + (Dual.D / Dual.q) * (a θ / (9 * 6 ^ 9) - 2 * b θ / (3 * 6 ^ 3)) with hΦ
  have step : ∀ θ, 0 < θ → θ ≤ 1 / 2 → 0 ≤ H 0 + Φ θ := by
    intro θ hθ hθ2
    have hθ1 : (1 - θ) ≠ 0 := by linarith
    obtain ⟨G, hG, hGc, hG0, hGb⟩ := interp_exists H hpd hV hθ hθ2
    have h' : IsPD fun x => G ((Dual.c : ℝ) • x) := by
      intro n y w
      have := hG n (fun i => (Dual.c : ℝ) • y i) w
      simpa only [← smul_sub] using this
    have key := dual_limit Dual.D_nonneg Dual.shells_ok Dual.n_pos
      (fun κ hκ => Dual.Phi_nonneg hκ) (a := a θ) (b := b θ) h'
      (hGc.comp (continuous_const_smul _)) (fun x hx => by
        have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
        refine (hGb _ (smul_ne_zero c0.ne' hx)).trans (le_of_eq ?_)
        rw [norm_smul, Real.norm_of_nonneg c0.le]
        simp only [ha, hb, hC12, hC6]
        rw [mul_pow, mul_pow]
        field_simp)
    simp only [smul_zero, hG0] at key
    rw [add_assoc] at key
    exact key
  have hta : Tendsto a (𝓝 0) (𝓝 (a 0)) :=
    ((((continuousAt_const.sub continuousAt_id).pow 12).inv₀ (by norm_num)).mul
      continuousAt_const).tendsto
  have htb : Tendsto b (𝓝 0) (𝓝 (b 0)) :=
    ((((continuousAt_const.add continuousAt_id).pow 6).inv₀ (by norm_num)).mul
      continuousAt_const).tendsto
  have hlim : Tendsto Φ (𝓝 0) (𝓝 (Φ 0)) := by
    refine (tendsto_list_sum Dual.shells (F := fun θ s => (s.A * s.n / Dual.q ^ 2 : ℝ)
        * (a θ / (s.n / Dual.q : ℝ) ^ 12 - 2 * b θ / (s.n / Dual.q : ℝ) ^ 6))
        fun s _ => ?_).add ?_
    · exact ((hta.div_const _).sub ((htb.const_mul 2).div_const _)).const_mul _
    · exact ((hta.div_const _).sub ((htb.const_mul 2).div_const _)).const_mul _
  have hθs : Tendsto (fun n : ℕ => 1 / ((n : ℝ) + 1) / 2) atTop (𝓝 0) := by
    simpa using (tendsto_one_div_add_atTop_nhds_zero_nat).div_const (2 : ℝ)
  have h0 : 0 ≤ H 0 + Φ 0 := by
    refine ge_of_tendsto (tendsto_const_nhds.add (hlim.comp hθs))
      (Eventually.of_forall fun n => ?_)
    have hn : (1 : ℝ) ≤ (n : ℝ) + 1 := by linarith [n.cast_nonneg (α := ℝ)]
    refine step _ (by positivity) ?_
    have : 1 / ((n : ℝ) + 1) ≤ 1 := by
      rw [div_le_one (by positivity)]; exact hn
    linarith
  have hΦ0 : Φ 0 = (Dual.value : ℝ) := by
    simp only [hΦ, ha, hb, sub_zero, add_zero, one_pow, inv_one, one_mul, hC12, hC6]
    exact value_real
  have hv : (Dual.value : ℝ) ≤ -(2 * 8941643 / 1000000) := by
    have := (Rat.cast_le (K := ℝ)).2 Dual.value_le
    push_cast at this
    exact this
  linarith

/-- The same statement with Mathlib notions only: no continuity, measurability, integrability
or evenness of `H`. -/
theorem two_point_method_limit_all (H : EuclideanSpace ℝ (Fin 3) → ℝ)
    (hpd : ∀ (n : ℕ) (y : Fin n → EuclideanSpace ℝ (Fin 3)) (c : Fin n → ℝ),
      0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j))
    (hV : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) :
    -(H 0) / 2 ≤ -(8.941643 : ℝ) := by
  have := two_point_limit_all hpd hV
  norm_num at this ⊢
  linarith

end TB

#print axioms TB.interp_exists
#print axioms TB.two_point_limit_all
#print axioms TB.two_point_method_limit_all
