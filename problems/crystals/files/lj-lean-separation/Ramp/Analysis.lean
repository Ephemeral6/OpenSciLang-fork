import Ramp.Defs
import LJLean.TwoPoint

/-!
The two-point bound with finitely many radial densities (A/q) ρ dρ.
The shell transform, Gaussian approximation and outer bound adapt the proofs
in LJLean/TwoPoint.lean by UknownPerson, record 20261226-151820-uknownperson-5100
(CC BY 4.0). The original module is imported unchanged.
-/

namespace Ramp

open LJ LJ.Dual
open MeasureTheory Set Real
open scoped RealInnerProductSpace

/-- Evaluate at the left endpoint and subtract the value at the right endpoint. -/
noncomputable def primitive (a b : ℝ) (p : Shell) : ℝ :=
  (p.A / q : ℝ) * (a / (10 * (p.n / q : ℝ) ^ 10) - b / (2 * (p.n / q : ℝ) ^ 4))

private lemma q_pos_real : (0 : ℝ) < q := by norm_num [q]

/-- Using half-open intervals also covers pairs with coincident endpoints. -/
private noncomputable def density : List Shell → List Shell → ℝ → ℝ
  | p :: P, n :: Nn => fun ρ =>
      (Ioc (p.n / q : ℝ) (n.n / q : ℝ)).indicator (fun r => (p.A / q : ℝ) * r) ρ
        + density P Nn ρ
  | _, _ => fun _ => 0

private lemma density_nonneg {P Nn : List Shell} (hv : Valid P Nn) {ρ : ℝ} (hρ : 0 < ρ) :
    0 ≤ density P Nn ρ := by
  induction hv with
  | nil => simp [density]
  | @cons p n P Nn h _ ih =>
    have hA : (0 : ℝ) ≤ p.A := by exact_mod_cast h.2.1
    have hq := q_pos_real
    rw [density]
    refine add_nonneg ?_ ih
    by_cases hr : ρ ∈ Ioc (p.n / q : ℝ) (n.n / q : ℝ)
    · rw [indicator_of_mem hr]; positivity
    · simp [hr]

/-- Integrate each pair separately. Only continuity away from zero is needed,
so the same formula applies to both sinc and the singular potential. -/
private lemma density_integral {P Nn : List Shell} (hv : Valid P Nn) {F : ℝ → ℝ}
    (hc : ContinuousOn F (Ioi 0)) :
    IntegrableOn (fun ρ => density P Nn ρ * F ρ) (Ioi 0) ∧
    ∀ G : ℝ → ℝ, (∀ ρ, 0 < ρ → HasDerivAt G (-(ρ * F ρ)) ρ) →
      ∫ ρ in Ioi (0 : ℝ), density P Nn ρ * F ρ =
        (P.map fun p => (p.A / q : ℝ) * G (p.n / q)).sum -
        (Nn.map fun n => (n.A / q : ℝ) * G (n.n / q)).sum := by
  induction hv with
  | nil => simp [density]
  | @cons p n P Nn h _ ih =>
    obtain ⟨hA, _, hp, hpn⟩ := h
    let x := (p.n / q : ℝ)
    let y := (n.n / q : ℝ)
    let c := (p.A / q : ℝ)
    have hx : 0 < x := div_pos (by exact_mod_cast hp) q_pos_real
    have hxy : x ≤ y := div_le_div_of_nonneg_right (by exact_mod_cast hpn) q_pos_real.le
    have hs : Icc x y ⊆ Ioi 0 := fun _ hr => hx.trans_le hr.1
    have ht : Ioc x y ∩ Ioi 0 = Ioc x y :=
      inter_eq_left.mpr (Ioc_subset_Icc_self.trans hs)
    have hi : IntervalIntegrable (fun ρ => c * ρ * F ρ) volume x y := by
      apply ContinuousOn.intervalIntegrable_of_Icc hxy
      have hF := hc.mono hs
      fun_prop
    let d := (Ioc x y).indicator (fun ρ => c * ρ * F ρ)
    have hd : IntegrableOn d (Ioi 0) := by
      unfold d IntegrableOn
      rw [integrable_indicator_iff measurableSet_Ioc, IntegrableOn,
        Measure.restrict_restrict measurableSet_Ioc, ht]
      exact hi.1
    have e : (fun ρ => density (p :: P) (n :: Nn) ρ * F ρ) =
        fun ρ => d ρ + density P Nn ρ * F ρ := by
      funext ρ
      simp only [density, add_mul, d, indicator_mul_left, c, x, y]
    rw [e]
    refine ⟨hd.add ih.1, fun G hG => ?_⟩
    have hder : ∀ ρ ∈ uIcc x y, HasDerivAt (fun r => -c * G r) (c * ρ * F ρ) ρ := by
      rw [uIcc_of_le hxy]
      intro ρ hρ
      convert (hG ρ (hs hρ)).const_mul (-c) using 1
      ring
    have he : ∫ ρ in Ioi (0 : ℝ), d ρ = -c * G y - -c * G x := by
      unfold d
      rw [integral_indicator measurableSet_Ioc, Measure.restrict_restrict measurableSet_Ioc,
        ht, ← intervalIntegral.integral_of_le hxy,
        intervalIntegral.integral_eq_sub_of_hasDerivAt hder hi]
    rw [integral_add hd ih.1, he, ih.2 G hG]
    simp only [List.map_cons, List.sum_cons, x, y, c, hA]
    ring

private lemma density_int {P Nn : List Shell} (hv : Valid P Nn) :
    IntegrableOn (density P Nn) (Ioi 0) := by
  simpa using (density_integral hv (F := fun _ => 1) continuousOn_const).1

private lemma density_sinc {P Nn : List Shell} (hv : Valid P Nn) {k : ℝ} (hk : 0 < k) :
    ∫ ρ in Ioi (0 : ℝ), density P Nn ρ * sinc (ρ * k) =
      ((cs P (8 * k) - cs Nn (8 * k)) / q) / k ^ 2 := by
  have hc : Continuous (fun ρ => sinc (ρ * k)) := continuous_sinc.comp (by fun_prop)
  have hd : ∀ ρ : ℝ, 0 < ρ →
      HasDerivAt (fun r => cos (r * k) / k ^ 2) (-(ρ * sinc (ρ * k))) ρ := by
    intro ρ hρ
    have hm : HasDerivAt (fun r : ℝ => r * k) k ρ := by
      simpa using (hasDerivAt_id ρ).mul_const k
    rw [sinc_of_ne_zero (by positivity)]
    convert hm.cos.div_const (k ^ 2) using 1
    field_simp
  have hsum (L : List Shell) :
      (L.map fun p => (p.A / q : ℝ) * (cos (p.n / q * k) / k ^ 2)).sum =
        cs L (8 * k) / q / k ^ 2 := by
    have hq := q_pos_real
    have hQ : (Q : ℝ) = 8 * q := by norm_num [Q, q]
    induction L with
    | nil => simp [cs]
    | cons p L ih =>
      have e : 8 * k * (p.n / Q : ℝ) = p.n / q * k := by rw [hQ]; field_simp
      simp only [cs, List.map_cons, List.sum_cons, e, add_div] at ih ⊢
      rw [ih]
      ring
  rw [(density_integral hv hc.continuousOn).2 _ hd, hsum, hsum, sub_div, sub_div]

private lemma density_potential {P Nn : List Shell} (hv : Valid P Nn) {a b : ℝ}
    {f : E3 → ℝ} (hc : Continuous (avg f))
    (hav : ∀ ρ, 0 < ρ → avg f ρ ≤ a / ρ ^ 12 - 2 * b / ρ ^ 6) :
    T f (density P Nn) ≤
      (P.map fun p => primitive a b p).sum - (Nn.map fun n => primitive a b n).sum := by
  let v := fun ρ : ℝ => a / ρ ^ 12 - 2 * b / ρ ^ 6
  have hvc : ContinuousOn v (Ioi 0) := by
    intro ρ hρ
    have hp : 0 < ρ := hρ
    apply ContinuousAt.continuousWithinAt
    unfold v
    fun_prop (disch := positivity)
  have hd : ∀ ρ, 0 < ρ →
      HasDerivAt (fun r => a / (10 * r ^ 10) - b / (2 * r ^ 4)) (-(ρ * v ρ)) ρ := by
    intro ρ hρ
    have da := (hasDerivAt_const ρ a).fun_div
      ((hasDerivAt_pow 10 ρ).const_mul 10) (by positivity)
    have db := (hasDerivAt_const ρ b).fun_div
      ((hasDerivAt_pow 4 ρ).const_mul 2) (by positivity)
    convert da.fun_sub db using 1
    norm_num [v]
    field_simp
    ring
  obtain ⟨hi, he⟩ := density_integral hv hvc
  refine le_trans ?_ (he _ hd).le
  exact setIntegral_mono_on (density_integral hv hc.continuousOn).1 hi measurableSet_Ioi
    fun ρ hρ => mul_le_mul_of_nonneg_left (hav ρ hρ) (density_nonneg hv hρ)

/-! ### Transformation and passage to positive definite functions -/

/-- Both continuous radial weights give integrable contributions in frequency space. -/
private lemma integrable_sinc {g : E3 → ℝ} (hg : Integrable g) {m : ℝ → ℝ}
    (hm : IntegrableOn m (Ioi 0)) :
    Integrable fun w : E3 => g w * ∫ ρ in Ioi (0 : ℝ), m ρ * sinc (ρ * (2 * π * ‖w‖)) := by
  have hi : Integrable (fun p : E3 × ℝ =>
      g p.1 * m p.2 * sinc (p.2 * (2 * π * ‖p.1‖))) (volume.prod (volume.restrict (Ioi 0))) := by
    refine (Integrable.mul_prod hg hm).mul_bdd (c := 1) ?_
      (Filter.Eventually.of_forall fun p => abs_sinc_le_one _)
    exact (continuous_sinc.comp (by fun_prop : Continuous fun p : E3 × ℝ =>
      p.2 * (2 * π * ‖p.1‖))).aestronglyMeasurable
  simpa only [mul_assoc, integral_const_mul] using hi.integral_prod_left

private lemma shell_transform {g : E3 → ℝ} (hg : Integrable g) {L : List Shell}
    (hL : ∀ s ∈ L, ShellOK s) :
    Integrable (fun w => g w * (L.map fun s => (s.A * s.n / q ^ 2 : ℝ)
      * sinc (s.n / q * (2 * π * ‖w‖))).sum) ∧
    (L.map fun s => (s.A * s.n / q ^ 2 : ℝ) * avg (LJ.tr g) (s.n / q)).sum
    = ∫ w, g w * (L.map fun s => (s.A * s.n / q ^ 2 : ℝ)
      * sinc (s.n / q * (2 * π * ‖w‖))).sum := by
  have hq := q_pos_real
  have i1 : ∀ s : ℝ, Integrable fun w : E3 => g w * sinc (s * (2 * π * ‖w‖)) := fun s =>
    hg.mul_bdd (c := 1) (continuous_sinc.comp (by fun_prop :
      Continuous fun w : E3 => s * (2 * π * ‖w‖))).aestronglyMeasurable
      (Filter.Eventually.of_forall fun w => abs_sinc_le_one _)
  induction L with
  | nil => simp
  | cons s L ih =>
    obtain ⟨j1, j2⟩ := ih fun t ht => hL t (by simp [ht])
    have hn : (0:ℝ) ≤ s.n := by exact_mod_cast (hL s (by simp)).2.1
    have j3 := (i1 (s.n / q)).const_mul (s.A * s.n / q ^ 2 : ℝ)
    have e : (fun w => g w * ((s :: L).map fun s => (s.A * s.n / q ^ 2 : ℝ)
          * sinc (s.n / q * (2 * π * ‖w‖))).sum)
        = fun w => (s.A * s.n / q ^ 2 : ℝ) * (g w * sinc (s.n / q * (2 * π * ‖w‖)))
          + g w * (L.map fun s => (s.A * s.n / q ^ 2 : ℝ)
          * sinc (s.n / q * (2 * π * ‖w‖))).sum := by
      ext w; simp only [List.map_cons, List.sum_cons]; ring
    rw [e]
    refine ⟨j3.add j1, ?_⟩
    rw [integral_add j3 j1, ← j2, integral_const_mul, ← avg_tr hg (by positivity)]
    simp only [List.map_cons, List.sum_cons]

/-- The denominator for κ = 8 k is 512 k³, so the ramp contributes
    64 κ (cs P κ - cs Nn κ) / q to the numerator. -/
private lemma pair_tr {D : ℤ} {S : List Shell} (hS : ∀ s ∈ S, ShellOK s)
    {P Nn : List Shell} (hv : Valid P Nn)
    (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ psi D S P Nn κ)
    {g : E3 → ℝ} (hg : Integrable g) (h0 : ∀ w, 0 ≤ g w) :
    0 ≤ pair D S (tr g) + T (tr g) (density P Nn) := by
  obtain ⟨j1, j2⟩ := shell_transform hg hS
  have j4 := integrable_sinc hg m6_int
  have j5 : Integrable fun w => g w + g w * (S.map fun s => (s.A * s.n / q ^ 2 : ℝ)
      * sinc (s.n / q * (2 * π * ‖w‖))).sum := hg.add j1
  have j6 := j5.sub' (j4.const_mul (D / q : ℝ))
  have jr := integrable_sinc hg (density_int hv)
  unfold pair
  rw [tr_zero, j2, T_tr hg m6_int, T_tr hg (density_int hv), ← integral_const_mul,
    ← integral_add hg j1, ← integral_sub j5 (j4.const_mul _), ← integral_add j6 jr]
  refine integral_nonneg_of_ae ?_
  filter_upwards [ae_ne_zero] with w hw
  have hk : 0 < 2 * π * ‖w‖ := by have := norm_pos_iff.2 hw; positivity
  simp only [Pi.zero_apply]
  rw [m6_sinc hk, sum_nonneg_radius hS hk, density_sinc hv hk]
  set k := 2 * π * ‖w‖
  have hq := q_pos_real
  have e6 : 8 * k * ((6 * q : ℤ) / Q : ℝ) = 6 * k := by norm_num [Q, q]; ring
  refine le_of_le_of_eq (mul_nonneg (h0 w)
    (div_nonneg (hP (8 * k) (by positivity)) (by positivity : 0 ≤ 512 * k ^ 3))) ?_
  unfold psi Phi
  rw [e6]
  field_simp
  ring

private lemma pair_lim {D : ℤ} {S P Nn : List Shell} (hv : Valid P Nn)
    {F : ℝ → E3 → ℝ} {f : E3 → ℝ} {C : ℝ}
    (hF : ∀ᶠ c in Filter.atTop, Continuous (F c) ∧ ∀ x, |F c x| ≤ C)
    (h : ∀ x, Filter.Tendsto (fun c => F c x) Filter.atTop (nhds (f x)))
    (hp : ∀ᶠ c in Filter.atTop, 0 ≤ pair D S (F c) + T (F c) (density P Nn)) :
    0 ≤ pair D S f + T f (density P Nn) := by
  have ht : Filter.Tendsto (fun c => pair D S (F c)) Filter.atTop (nhds (pair D S f)) := by
    unfold pair
    exact ((h 0).add (LJ.tendsto_list_sum S fun s _ => (avg_tendsto hF h _).const_mul _)).sub
      ((T_tendsto hF h m6_int).const_mul _)
  exact ge_of_tendsto (ht.add (T_tendsto hF h (density_int hv))) hp

private lemma pair_pd {D : ℤ} {S : List Shell} (hS : ∀ s ∈ S, ShellOK s)
    {P Nn : List Shell} (hv : Valid P Nn)
    (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ psi D S P Nn κ) {H : E3 → ℝ} (h : IsPD H) (hc : Continuous H)
    (he : ∀ x, H (-x) = H x) : 0 ≤ pair D S H + T H (density P Nn) := by
  -- As in LJ.Adm.pd, first smooth the spectrum, then remove the spatial Gaussian.
  have step : ∀ ε : ℝ, 0 < ε →
      let f := fun x => H x * exp (-ε * ‖x‖ ^ 2)
      0 ≤ pair D S f + T f (density P Nn) := by
    intro ε hε f
    have hfc : Continuous f := by fun_prop
    have hfi : Integrable f := (gauss_int hε).bdd_mul (c := H 0) hc.aestronglyMeasurable
      (Filter.Eventually.of_forall fun x => h.abs_le he x)
    have hfe : ∀ x, f (-x) = f x := fun x => by simp [f, he]
    let G : E3 → ℝ := fun w => ∫ x, f x * cos (2 * π * ⟪x, w⟫)
    have hG0 : ∀ w, 0 ≤ G w := by
      intro w
      have := h.fourier_nonneg hc he hε ((2 * π) • w)
      simp_rw [inner_smul_right] at this
      exact this
    have hGc : Continuous G := by
      have : G = LJ.tr f := by
        ext w; simp only [G, LJ.tr]; congr 1; ext x; rw [real_inner_comm]
      rw [this]; exact tr_continuous hfi
    have hGb : ∀ w, ‖G w‖ ≤ ∫ x, ‖f x‖ := by
      intro w
      refine norm_integral_le_of_norm_le (f := fun x => f x * cos (2 * π * ⟪x, w⟫)) hfi.norm
        (Filter.Eventually.of_forall fun x => ?_)
      rw [norm_mul]
      exact mul_le_of_le_one_right (norm_nonneg _) (by simpa using abs_cos_le_one _)
    have hlim := approx hfi hfc hfe
    have hgi : ∀ c : ℝ, 0 < c → Integrable fun w => exp (-c⁻¹ * ‖w‖ ^ 2) * G w := fun c hc' =>
      (gauss_int (inv_pos.2 hc')).mul_bdd hGc.aestronglyMeasurable (Filter.Eventually.of_forall hGb)
    have hg0 : ∀ c w, 0 ≤ exp (-c⁻¹ * ‖w‖ ^ 2) * G w := fun c w =>
      mul_nonneg (exp_pos _).le (hG0 w)
    refine pair_lim hv (F := fun c => LJ.tr fun w => exp (-c⁻¹ * ‖w‖ ^ 2) * G w) (C := f 0 + 1) ?_ hlim ?_
    · filter_upwards [Filter.Ioi_mem_atTop 0, (hlim 0).eventually (gt_mem_nhds (lt_add_one (f 0)))]
        with c hc1 hc2
      exact ⟨tr_continuous (hgi c hc1), fun x => (tr_abs (hgi c hc1) (hg0 c) x).trans hc2.le⟩
    · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc1
      exact pair_tr hS hv hP (hgi c hc1) (hg0 c)
  refine pair_lim hv (F := fun c x => H x * exp (-c⁻¹ * ‖x‖ ^ 2)) (C := H 0) ?_ ?_ ?_
  · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc1
    refine ⟨by fun_prop, fun x => ?_⟩
    rw [abs_mul, abs_exp]
    have hc1 : 0 < c := hc1
    have h1 : exp (-c⁻¹ * ‖x‖ ^ 2) ≤ 1 := by
      rw [exp_le_one_iff, neg_mul]; exact neg_nonpos.2 (by positivity)
    calc |H x| * exp (-c⁻¹ * ‖x‖ ^ 2) ≤ H 0 * 1 :=
          mul_le_mul (h.abs_le he x) h1 (exp_pos _).le h.zero_nonneg
      _ = _ := mul_one _
  · intro x
    have h1 : Filter.Tendsto (fun c : ℝ => H x * exp (-c⁻¹ * ‖x‖ ^ 2)) Filter.atTop
        (nhds (H x * exp (-0 * ‖x‖ ^ 2))) :=
      ((continuous_exp.tendsto _).comp ((tendsto_inv_atTop_zero.neg).mul_const _)).const_mul _
    simpa using h1
  · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc1
    exact step _ (inv_pos.2 hc1)

/-! ### The cut at radius 6 and the final bound -/

private lemma undamp {s : Set ℝ} (hs : MeasurableSet s) (hs0 : s ⊆ Ioi 0)
    {F : ℝ → ℝ} (hi : IntegrableOn F s) :
    Filter.Tendsto (fun c : ℝ => ∫ ρ in s, exp (-(c⁻¹ * ρ)) * F ρ)
      Filter.atTop (nhds (∫ ρ in s, F ρ)) := by
  refine tendsto_integral_filter_of_dominated_convergence (fun ρ => ‖F ρ‖) ?_ ?_ hi.norm ?_
  · exact Filter.Eventually.of_forall fun c =>
      (by fun_prop : Continuous fun ρ : ℝ => exp (-(c⁻¹ * ρ))).aestronglyMeasurable.mul
        hi.aestronglyMeasurable
  · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc
    filter_upwards [ae_restrict_mem hs] with ρ hρ
    have h0 : 0 < ρ := hs0 hρ
    have hc0 : 0 < c := hc
    rw [norm_mul, Real.norm_eq_abs, abs_exp]
    exact mul_le_of_le_one_left (norm_nonneg _) (exp_le_one_iff.mpr (neg_nonpos.mpr (by positivity)))
  · refine Filter.Eventually.of_forall fun ρ => ?_
    have ht : Filter.Tendsto (fun c : ℝ => exp (-(c⁻¹ * ρ))) Filter.atTop
        (nhds (exp (-(0 * ρ)))) :=
      (continuous_exp.tendsto _).comp ((tendsto_inv_atTop_zero.mul_const _).neg)
    simpa using ht.mul_const (F ρ)

/-- The exponential test is independent of the chosen certificate. Apply the
    original admissibility theorem with no shells and D = 0. -/
private lemma outer_bound {f : E3 → ℝ} (h : IsPD f) (fc : Continuous f)
    (fe : ∀ x, f (-x) = f x) {v : ℝ → ℝ}
    (hav : ∀ ρ, 0 < ρ → avg f ρ ≤ v ρ)
    (t1 : IntegrableOn (fun ρ => ρ ^ 2 * v ρ) (Ioi 6)) :
    0 ≤ T f m6 + ∫ ρ in Ioi (6 : ℝ), ρ ^ 2 * v ρ := by
  have p2 := (LJ.Adm.pd (D := 0) (S := []) (by simp)
    (fun κ hκ => by simpa [Phi] using pow_nonneg hκ 3) h fc fe).2
  have avc := avg_continuous fc (h.abs_le fe)
  have avb := avg_abs (h.abs_le fe)
  have hi : IntegrableOn (fun ρ => ρ ^ 2 * avg f ρ) (Ioc 0 6) :=
    ((by fun_prop : Continuous fun ρ => ρ ^ 2 * avg f ρ).integrableOn_Icc).mono_set
      Ioc_subset_Icc_self
  have h06 : (0 : ℝ) ≤ 6 := by norm_num
  rw [T, m6_eq, intervalIntegral.integral_of_le h06]
  refine ge_of_tendsto ((undamp measurableSet_Ioc Ioc_subset_Ioi_self hi).add
    (undamp measurableSet_Ioi (Ioi_subset_Ioi h06) t1)) ?_
  filter_upwards [Filter.Ioi_mem_atTop 0] with c hc
  have hc0 : 0 < c := hc
  have hδ := inv_pos.2 hc0
  have r1 := p2 _ hδ
  have i0 : IntegrableOn (fun ρ => mE c⁻¹ ρ * avg f ρ) (Ioi 0) :=
    Integrable.mul_bdd (mE_int hδ) avc.aestronglyMeasurable (Filter.Eventually.of_forall avb)
  unfold T at r1
  rw [← Ioc_union_Ioi_eq_Ioi (by norm_num : (0:ℝ) ≤ 6),
    setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi
      (i0.mono_set Ioc_subset_Ioi_self) (i0.mono_set (Ioi_subset_Ioi (by norm_num)))] at r1
  refine r1.trans (add_le_add (le_of_eq ?_) ?_)
  · congr 1; ext ρ; simp only [mE]; ring
  · refine setIntegral_mono_on (i0.mono_set (Ioi_subset_Ioi (by norm_num))) ?_
      measurableSet_Ioi fun ρ hρ => ?_
    · refine Integrable.bdd_mul (c := 1) t1
        (by fun_prop : Continuous fun ρ : ℝ => exp (-(c⁻¹ * ρ))).aestronglyMeasurable ?_
      filter_upwards [ae_restrict_mem measurableSet_Ioi] with ρ hρ
      have h0 : (0:ℝ) < ρ := lt_trans (by norm_num) hρ
      rw [Real.norm_eq_abs, abs_exp, exp_le_one_iff]
      exact neg_nonpos.2 (by positivity)
    · have h0 : (0:ℝ) < ρ := lt_trans (by norm_num) hρ
      have := hav ρ h0
      simp only [mE]
      calc ρ ^ 2 * exp (-(c⁻¹ * ρ)) * avg f ρ ≤ ρ ^ 2 * exp (-(c⁻¹ * ρ)) * v ρ := by gcongr
        _ = _ := by ring

/-- Upper limit from a dual certificate with shells and paired radial ramps. -/
theorem dual_limit {D : ℤ} (hD : 0 ≤ D) {S : List Shell} (hS : ∀ s ∈ S, ShellOK s)
    (hn : ∀ s ∈ S, 0 < s.n) {P Nn : List Shell} (hv : Valid P Nn)
    (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ psi D S P Nn κ) {a b : ℝ} {H : E3 → ℝ}
    (h : IsPD H) (hc : Continuous H)
    (hV : ∀ x, x ≠ 0 → H x ≤ a / ‖x‖ ^ 12 - 2 * b / ‖x‖ ^ 6) :
    0 ≤ H 0 + (S.map fun s => (s.A * s.n / q ^ 2 : ℝ)
        * (a / (s.n / q : ℝ) ^ 12 - 2 * b / (s.n / q : ℝ) ^ 6)).sum
      + (D / q) * (a / (9 * 6 ^ 9) - 2 * b / (3 * 6 ^ 3))
      + (P.map fun p => primitive a b p).sum - (Nn.map fun n => primitive a b n).sum := by
  have hq := q_pos_real
  have hD' : (0:ℝ) ≤ D := by exact_mod_cast hD
  set v : ℝ → ℝ := fun ρ => a / ρ ^ 12 - 2 * b / ρ ^ 6 with hvdef
  let f := IsPD.ev H
  have fpd : IsPD f := h.ev_pd
  have fc : Continuous f := by unfold f IsPD.ev; fun_prop
  have fe : ∀ x, f (-x) = f x := IsPD.ev_neg
  have p1 := pair_pd hS hv hP fpd fc fe
  have hav : ∀ ρ, 0 < ρ → avg f ρ ≤ v ρ := by
    intro ρ hρ
    refine avg_mono fc fun ω => ?_
    have hnorm : ‖ρ • (ω : E3)‖ = ρ := by
      rw [norm_smul, norm_eq_of_mem_sphere ω, mul_one, Real.norm_of_nonneg hρ.le]
    have h0 : ρ • (ω : E3) ≠ 0 := by rw [← norm_pos_iff, hnorm]; exact hρ
    have h1 := hV _ h0
    have h2 := hV _ (neg_ne_zero.2 h0)
    rw [norm_neg] at h2
    rw [hnorm] at h1 h2
    simp only [f, IsPD.ev, hvdef]; linarith
  have hr := density_potential hv (avg_continuous fc (fpd.abs_le fe)) (a := a) (b := b) hav
  obtain ⟨t1, t2⟩ := tail_integral a b
  have hB := outer_bound fpd fc fe (v := v) hav t1
  rw [t2] at hB
  have hsum : (S.map fun s => (s.A * s.n / q ^ 2 : ℝ) * avg f (s.n / q)).sum
      ≤ (S.map fun s => (s.A * s.n / q ^ 2 : ℝ) * v (s.n / q)).sum := by
    refine List.sum_le_sum fun s hs => ?_
    have h1 : (0:ℝ) ≤ s.A := by exact_mod_cast (hS s hs).1
    have h2 : (0:ℝ) < s.n := by exact_mod_cast hn s hs
    exact mul_le_mul_of_nonneg_left (hav _ (by positivity)) (by positivity)
  unfold pair at p1
  have hf0 : f 0 = H 0 := IsPD.ev_zero
  rw [hf0] at p1
  have h9 : 0 ≤ (D / q : ℝ) * (T f m6 + (a / (9 * 6 ^ 9) - 2 * b / (3 * 6 ^ 3))) :=
    mul_nonneg (by positivity) hB
  simp only [hvdef] at hsum
  linear_combination p1 + hsum + hr + h9

end Ramp
