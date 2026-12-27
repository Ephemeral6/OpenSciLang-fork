import LJLean.CellsSound
import Mathlib.MeasureTheory.Constructions.HaarToSphere
import Mathlib.MeasureTheory.Measure.Lebesgue.VolumeOfBalls
import Mathlib.MeasureTheory.Measure.Haar.InnerProductSpace
import Mathlib.MeasureTheory.Function.JacobianOneDim
import Mathlib.MeasureTheory.Integral.IntegralEqImproper
import Mathlib.MeasureTheory.Integral.Prod
import Mathlib.Analysis.SpecialFunctions.Integrals.Basic
import Mathlib.Analysis.InnerProductSpace.Projection.Reflection
import Mathlib.Tactic
import Mathlib.Analysis.SpecialFunctions.Gamma.Basic
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Sinc
import Mathlib.Probability.Independence.Basic
import Mathlib.Analysis.Fourier.Inversion

section
/- Source module LJStability.Radial -/










open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

abbrev E3 := EuclideanSpace ℝ (Fin 3)
abbrev E2 := EuclideanSpace ℝ (Fin 2)

/-- Integral in the plane orthogonal to the axis, in polar coordinates. -/
lemma plane_integral (W : ℝ → ℝ) (hW : Continuous W)
    (hi : IntegrableOn (fun k => k * W k) (Ioi 0)) {z : ℝ} (hz : z ≠ 0) :
    ∫ w : E2, W (√(z ^ 2 + ‖w‖ ^ 2)) = 2 * π * ∫ k in Ioi |z|, k * W k := by
  have h1 := integral_fun_norm_addHaar (volume : Measure E2) (fun ρ => W (√(z ^ 2 + ρ ^ 2)))
  rw [h1]
  have hball : (volume : Measure E2).real (Metric.ball 0 1) = π := by
    simp [Measure.real, EuclideanSpace.volume_ball_fin_two, Real.pi_pos.le]
  have hpos : ∀ ρ : ℝ, 0 < z ^ 2 + ρ ^ 2 := fun ρ => by positivity
  have hsub : ∫ ρ in Ioi (0:ℝ), ρ * W (√(z ^ 2 + ρ ^ 2)) = ∫ k in Ioi |z|, k * W k := by
    have hD : ∀ ρ : ℝ, HasDerivAt (fun ρ => √(z ^ 2 + ρ ^ 2)) (ρ / √(z ^ 2 + ρ ^ 2)) ρ := by
      intro ρ
      have h : HasDerivAt (fun ρ : ℝ => z ^ 2 + ρ ^ 2) (2 * ρ) ρ := by
        simpa using (hasDerivAt_pow 2 ρ).const_add (z ^ 2)
      have := h.sqrt (hpos ρ).ne'
      convert this using 1
      field_simp
    have hd : ∀ ρ ∈ Ioi (0:ℝ), HasDerivWithinAt (fun ρ => √(z ^ 2 + ρ ^ 2))
        (ρ / √(z ^ 2 + ρ ^ 2)) (Ioi ρ) ρ := fun ρ _ => (hD ρ).hasDerivWithinAt
    have hcont : Continuous (fun ρ : ℝ => √(z ^ 2 + ρ ^ 2)) := by fun_prop
    have htend : Filter.Tendsto (fun ρ : ℝ => √(z ^ 2 + ρ ^ 2)) Filter.atTop Filter.atTop := by
      refine Filter.tendsto_atTop_mono (f := fun ρ => ρ) (fun ρ => ?_) Filter.tendsto_id
      exact Real.le_sqrt_of_sq_le (by nlinarith [sq_nonneg z])
    have hmem : (fun ρ : ℝ => √(z ^ 2 + ρ ^ 2)) '' Ici 0 ⊆ Ici |z| := by
      rintro _ ⟨ρ, _, rfl⟩
      exact Real.le_sqrt_of_sq_le (by rw [sq_abs]; nlinarith [sq_nonneg ρ])
    have hz0 : √(z ^ 2 + (0:ℝ) ^ 2) = |z| := by simp [Real.sqrt_sq_eq_abs]
    have key := integral_comp_mul_deriv_Ioi (a := 0) (g := fun k => k * W k)
      (f := fun ρ : ℝ => √(z ^ 2 + ρ ^ 2)) (f' := fun ρ => ρ / √(z ^ 2 + ρ ^ 2))
      hcont.continuousOn htend hd (by fun_prop) ?_ ?_
    · rw [hz0] at key
      rw [← key]
      refine setIntegral_congr_fun measurableSet_Ioi fun ρ _ => ?_
      have : √(z ^ 2 + ρ ^ 2) ≠ 0 := (Real.sqrt_pos.2 (hpos ρ)).ne'
      simp only [Function.comp]
      field_simp
    · refine IntegrableOn.mono_set ?_ hmem
      rw [integrableOn_Ici_iff_integrableOn_Ioi]
      exact hi.mono_set (Ioi_subset_Ioi (abs_nonneg z))
    · rw [integrableOn_Ici_iff_integrableOn_Ioi]
      have hinj : InjOn (fun ρ : ℝ => √(z ^ 2 + ρ ^ 2)) (Ioi 0) := by
        intro a ha b hb hab
        have h2 := (Real.sqrt_inj (hpos a).le (hpos b).le).1 hab
        exact (pow_left_inj₀ (le_of_lt ha) (le_of_lt hb) two_ne_zero).1 (by linarith)
      have hd' : ∀ ρ ∈ Ioi (0:ℝ), HasDerivWithinAt (fun ρ => √(z ^ 2 + ρ ^ 2))
          (ρ / √(z ^ 2 + ρ ^ 2)) (Ioi 0) ρ := fun ρ _ =>
        (hD ρ).hasDerivWithinAt
      have himg : (fun ρ : ℝ => √(z ^ 2 + ρ ^ 2)) '' Ioi 0 ⊆ Ioi 0 := by
        rintro _ ⟨ρ, _, rfl⟩; exact Real.sqrt_pos.2 (hpos ρ)
      have := (integrableOn_image_iff_integrableOn_abs_deriv_smul measurableSet_Ioi hd' hinj
        (fun k => k * W k)).1 (hi.mono_set himg)
      refine this.congr_fun (fun ρ hρ => ?_) measurableSet_Ioi
      have h0 : 0 ≤ ρ / √(z ^ 2 + ρ ^ 2) := div_nonneg (le_of_lt hρ) (Real.sqrt_nonneg _)
      simp only [abs_of_nonneg h0, smul_eq_mul, Function.comp]
      ring
  simp only [finrank_euclideanSpace, Fintype.card_fin, hball, smul_eq_mul, nsmul_eq_mul]
  norm_num
  rw [hsub]; ring

/-- Split of `E3` into the first axis and the orthogonal plane. -/
noncomputable def split : E3 ≃ᵐ ℝ × E2 :=
  (MeasurableEquiv.toLp 2 (Fin 3 → ℝ)).symm.trans
    ((MeasurableEquiv.piFinSuccAbove (fun _ => ℝ) 0).trans
      ((MeasurableEquiv.refl ℝ).prodCongr (MeasurableEquiv.toLp 2 (Fin 2 → ℝ))))

lemma split_preserving : MeasurePreserving split (volume : Measure E3) volume := by
  have h1 := EuclideanSpace.volume_preserving_symm_measurableEquiv_toLp (Fin 3)
  have h2 := volume_preserving_piFinSuccAbove (fun _ : Fin 3 => ℝ) 0
  have h3 := (EuclideanSpace.volume_preserving_symm_measurableEquiv_toLp (Fin 2)).symm
  exact (((MeasurePreserving.id volume).prod h3).comp h2).comp h1

lemma split_fst (ξ : E3) : (split ξ).1 = ξ 0 := rfl

lemma split_norm (ξ : E3) : √((split ξ).1 ^ 2 + ‖(split ξ).2‖ ^ 2) = ‖ξ‖ := by
  have h : ‖(split ξ).2‖ ^ 2 = ξ 1 ^ 2 + ξ 2 ^ 2 := by
    rw [EuclideanSpace.norm_sq_eq]
    simp only [Fin.sum_univ_two, Real.norm_eq_abs, sq_abs]
    rfl
  rw [split_fst, h, EuclideanSpace.norm_eq]
  simp only [Fin.sum_univ_three, Real.norm_eq_abs, sq_abs]
  congr 1; ring

/-- Rotation to the first axis. -/
lemma rotate (W : ℝ → ℝ) (x : E3) :
    ∫ ξ : E3, W ‖ξ‖ * cos ⟪x, ξ⟫ = ∫ ξ : E3, W ‖ξ‖ * cos (‖x‖ * ξ 0) := by
  set e : E3 := ‖x‖ • EuclideanSpace.single 0 1 with he
  have hn : ‖e‖ = ‖x‖ := by simp [he, norm_smul]
  set T := Submodule.reflection (ℝ ∙ (e - x))ᗮ with hT
  have hTe : T e = x := Submodule.reflection_sub hn
  rw [← T.measurePreserving.integral_comp' (f := T.toHomeomorph.toMeasurableEquiv)
    (g := fun ξ : E3 => W ‖ξ‖ * cos ⟪x, ξ⟫)]
  refine integral_congr_ae (Filter.Eventually.of_forall fun ξ => ?_)
  have h1 : ⟪x, T ξ⟫ = ‖x‖ * ξ 0 := by
    conv_lhs => rw [← hTe]
    rw [T.inner_map_map, he, inner_smul_left, EuclideanSpace.inner_single_left]
    simp
  have h2 : (T.toHomeomorph.toMeasurableEquiv) ξ = T ξ := rfl
  simp only [h2, T.norm_map, h1]

lemma slab_cos {r : ℝ} (hr : r ≠ 0) {k : ℝ} (hk : 0 < k) :
    ∫ z, (Ioo (-k) k).indicator (fun z => cos (r * z)) z = 2 * sin (r * k) / r := by
  rw [integral_indicator measurableSet_Ioo, ← integral_Ioc_eq_integral_Ioo,
    ← intervalIntegral.integral_of_le (by linarith),
    intervalIntegral.integral_comp_mul_left (fun z => cos z) hr, integral_cos]
  simp only [mul_neg, sin_neg, smul_eq_mul]
  field_simp; ring

theorem radial_fourier (W : ℝ → ℝ) (hW : Continuous W)
    (h1 : IntegrableOn (fun k => k * W k) (Ioi 0))
    (h2 : IntegrableOn (fun k => k ^ 2 * W k) (Ioi 0)) {x : E3} (hx : x ≠ 0) :
    ∫ ξ : E3, W ‖ξ‖ * cos ⟪x, ξ⟫
      = 4 * π / ‖x‖ * ∫ k in Ioi 0, k * sin (‖x‖ * k) * W k := by
  have hr : ‖x‖ ≠ 0 := norm_ne_zero_iff.2 hx
  rw [rotate]
  set r := ‖x‖
  -- pass to the product
  let F : ℝ × E2 → ℝ := fun p => W (√(p.1 ^ 2 + ‖p.2‖ ^ 2)) * cos (r * p.1)
  have hF : ∀ ξ : E3, F (split ξ) = W ‖ξ‖ * cos (r * ξ 0) := fun ξ => by
    simp only [F, split_norm]; rfl
  have hWint : Integrable (fun ξ : E3 => W ‖ξ‖) := by
    rw [integrable_fun_norm_addHaar (volume : Measure E3)]
    simpa using h2
  have hI3 : Integrable (fun ξ : E3 => W ‖ξ‖ * cos (r * ξ 0)) := by
    refine hWint.mul_bdd (c := 1) ?_ ?_
    · exact (by fun_prop : Continuous fun ξ : E3 => cos (r * ξ 0)).aestronglyMeasurable
    · exact Filter.Eventually.of_forall fun ξ => by simpa using abs_cos_le_one _
  have hFi : Integrable F (volume.prod volume) := by
    have := (split_preserving.integrable_comp_emb split.measurableEmbedding (g := F)).1
      (by simpa only [Function.comp_def, hF] using hI3)
    exact this
  have e1 : ∫ ξ : E3, W ‖ξ‖ * cos (r * ξ 0) = ∫ p, F p ∂(volume.prod volume) := by
    rw [← integral_congr_ae (Filter.Eventually.of_forall hF)]
    exact split_preserving.integral_comp' F
  rw [e1, integral_prod F hFi]
  -- inner plane integral
  let G : ℝ → ℝ → ℝ := fun z k => (Ioo (-k) k).indicator (fun z => cos (r * z)) z * (k * W k)
  have e2 : ∀ᵐ z : ℝ, ∫ w : E2, F (z, w) = 2 * π * ∫ k in Ioi 0, G z k := by
    have : ∀ᵐ z : ℝ, z ≠ 0 := by simp [ae_iff, measure_singleton]
    filter_upwards [this] with z hz
    simp only [F]
    rw [integral_mul_const, plane_integral W hW h1 hz]
    have : ∫ k in Ioi 0, G z k = ∫ k in Ioi |z|, cos (r * z) * (k * W k) := by
      rw [← integral_indicator measurableSet_Ioi, ← integral_indicator measurableSet_Ioi]
      congr 1; ext k
      by_cases hk : |z| < k
      · have h0 : 0 < k := (abs_nonneg z).trans_lt hk
        have hm : z ∈ Ioo (-k) k := abs_lt.1 hk
        simp [G, hk, h0, hm]
      · have hm : z ∉ Ioo (-k) k := fun h => hk (abs_lt.2 h)
        have h0 : G z k = 0 := by simp only [G, indicator_of_notMem hm, zero_mul]
        simp [h0, hk, indicator]
    rw [this, integral_const_mul]; ring
  rw [integral_congr_ae e2, integral_const_mul]
  have hGi : Integrable (Function.uncurry G) (volume.prod (volume.restrict (Ioi 0))) := by
    have hmeas : AEStronglyMeasurable (Function.uncurry G)
        (volume.prod (volume.restrict (Ioi 0))) := by
      have hs : MeasurableSet {p : ℝ × ℝ | -p.2 < p.1 ∧ p.1 < p.2} :=
        (measurableSet_lt (measurable_snd.neg) measurable_fst).inter
          (measurableSet_lt measurable_fst measurable_snd)
      have : Function.uncurry G = {p : ℝ × ℝ | -p.2 < p.1 ∧ p.1 < p.2}.indicator
          (fun p => cos (r * p.1) * (p.2 * W p.2)) := by
        ext ⟨z, k⟩
        by_cases h : -k < z ∧ z < k <;> simp [G, indicator, h]
      rw [this]
      exact ((by fun_prop : Continuous fun p : ℝ × ℝ =>
        cos (r * p.1) * (p.2 * W p.2)).measurable.indicator hs).aestronglyMeasurable
    rw [integrable_prod_iff' hmeas]
    have hb : ∀ k : ℝ, Integrable (fun z => (Ioo (-k) k).indicator (fun z => cos (r * z)) z) := by
      intro k
      rw [integrable_indicator_iff measurableSet_Ioo]
      exact ((by fun_prop : Continuous fun z => cos (r * z)).integrableOn_Icc).mono_set
        Ioo_subset_Icc_self
    refine ⟨Filter.Eventually.of_forall fun k => (hb k).mul_const (k * W k), ?_⟩
    refine Integrable.mono' (g := fun k => 2 * ‖k ^ 2 * W k‖) (h2.norm.const_mul 2)
      hmeas.norm.prod_swap.integral_prod_right' ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with k hk
    have hk : 0 < k := hk
    have hle : ∫ z, ‖(Ioo (-k) k).indicator (fun z => cos (r * z)) z‖ ≤ 2 * k := by
      calc _ ≤ ∫ z, (Ioo (-k) k).indicator (fun _ => (1:ℝ)) z := by
            refine integral_mono (hb k).norm ?_ fun z => ?_
            · exact (integrable_indicator_iff measurableSet_Ioo).2 (by simp)
            · by_cases h : z ∈ Ioo (-k) k <;> simp [indicator, h, abs_cos_le_one]
        _ = 2 * k := by
            rw [integral_indicator measurableSet_Ioo]; simp [hk.le]; ring
    have hn : (0:ℝ) ≤ ∫ z, ‖(Ioo (-k) k).indicator (fun z => cos (r * z)) z‖ :=
      integral_nonneg fun _ => norm_nonneg _
    simp only [Function.uncurry, G, norm_mul, integral_mul_const]
    have hkn : ‖k‖ = k := Real.norm_of_nonneg hk.le
    simp only [norm_norm, norm_pow, hkn, Real.norm_of_nonneg hn]
    nlinarith [mul_le_mul_of_nonneg_right hle (mul_nonneg hk.le (norm_nonneg (W k)))]
  rw [integral_integral_swap hGi, ← integral_const_mul, ← integral_const_mul]
  refine setIntegral_congr_fun measurableSet_Ioi fun k hk => ?_
  simp only [G]
  rw [integral_mul_const, slab_cos hr hk]
  field_simp; ring

end LJ

end

section
/- Source module LJStability.Data -/


/-! Data of the certificate (generated by `certificate/to_lean.py`). -/

namespace LJ

/-- Common denominator. -/
def den : ℤ := 10 ^ 31

/-- `p`, where the weight is `κ² p(κ) e^{-κ}`. -/
def pc : List ℤ := [1253371652113744613576539064865, 728692167645114106420822581866, 363339471537705936707143852233, -288382889239565910687085622518, 406266078134794326468879649746, -358965950418926811502321450867, 225315164782707862211658493786, -104005946049155880192910879259, 35960866118480584145807773595, -9464809620195864117953979224, 1917190077839288785678371536, -301032708195255246180995496, 36790175998618343794311081, -3503620896905849136455407, 259569471580564109321100, -14892026889272682059089, 656221546153793605809, -21915153130036043919, 543022730769622367, -9646952953368680, 115902057588780, -841842249371, 2787014737]

def cutsP : List (ℤ × ℤ) := [(37, 4), (19, 2), (15, 1), (31, 2), (20, 1), (22, 1), (24, 1), (25, 1), (63, 2), (32, 1), (41, 1), (165, 4), (64, 1)]

def cutsQ : List (ℤ × ℤ) := [(25, 32), (101, 128), (35, 16), (9, 4), (4, 1), (17, 4), (8, 1), (17, 2), (20, 1), (32, 1), (88, 1), (128, 1)]

end LJ

end

section
/- Source module LJStability.Cert -/


/-! The algebraic half of the proof: two polynomial inequalities checked by the kernel. -/

namespace LJ

/-- Full list for the radial weight: `κ² p(κ)`. -/
def qc : List ℤ := 0 :: 0 :: pc

/-- `(S_m, C_m)` as polynomials in `Y = r²`, where `(1 + i r)^m = C_m + i r S_m`. -/
def SC : ℕ → List ℤ × List ℤ
  | 0 => ([], [1])
  | m + 1 => let t := SC m; (add t.1 t.2, add t.2 (0 :: smul (-1) t.1))

def fact : ℕ → ℤ
  | 0 => 1
  | n + 1 => (n + 1) * fact n

def sumG : List ℤ → ℕ → List ℤ
  | [], _ => []
  | a :: l, n => add (smul (a * fact (n + 1)) (mul (SC (n + 2)).1 (pow [1, 1] l.length)))
      (sumG l (n + 1))

def orig : List ℤ → ℕ → ℤ
  | [], _ => 0
  | a :: l, n => a * fact (n + 2) + orig l (n + 1)

/-- Numerator of `V(s r) - g(r)`, with `s = 11/10`, `Y = r²`. -/
def bigQ : List ℤ :=
  add (smul den (mul [10 ^ 12, 0, 0, -2 * 10 ^ 6 * 11 ^ 6] (pow [1, 1] (qc.length + 1))))
    (smul (-11 ^ 12) (mul [0, 0, 0, 0, 0, 0, 1] (sumG qc 0)))

theorem check_p : check pc 0 1 cutsP = true := by decide +kernel
theorem check_Q : check bigQ 0 1 cutsQ = true := by decide +kernel
theorem orig_le : 10000 * orig qc 0 ≤ 2 * 91773 * den := by decide +kernel

/-- Control: the same test must reject a slightly smaller constant. -/
theorem orig_control : ¬ 10000 * orig qc 0 ≤ 2 * 91772 * den := by decide +kernel

theorem p_nonneg {x : ℝ} (hx : 0 ≤ x) : 0 ≤ ev pc x := check_sound check_p (by simpa using hx)
theorem Q_nonneg {x : ℝ} (hx : 0 ≤ x) : 0 ≤ ev bigQ x := check_sound check_Q (by simpa using hx)

#print axioms Q_nonneg
end LJ

end

section
/- Source module LJStability.Moments -/




/-! Radial integrals `∫ κ^n e^{-κ} sin(rκ)` and the closed form of the transform. -/

open MeasureTheory Set Real

namespace LJ

/-- `∫₀^∞ κ^n e^{-κ}·(cos, sin)(rκ)`. -/
noncomputable def Jc (r : ℝ) (n : ℕ) : ℝ := ∫ k in Ioi 0, k ^ n * exp (-k) * cos (r * k)
noncomputable def Js (r : ℝ) (n : ℕ) : ℝ := ∫ k in Ioi 0, k ^ n * exp (-k) * sin (r * k)

lemma int_pow_exp (n : ℕ) : IntegrableOn (fun k : ℝ => k ^ n * exp (-k)) (Ioi 0) := by
  have h := Real.GammaIntegral_convergent (s := n + 1) (by positivity)
  refine h.congr_fun (fun k _ => ?_) measurableSet_Ioi
  simp [mul_comm]

lemma int_pow_exp_bdd (n : ℕ) {f : ℝ → ℝ} (hf : Continuous f) (hb : ∀ x, |f x| ≤ 1) :
    IntegrableOn (fun k : ℝ => k ^ n * exp (-k) * f k) (Ioi 0) :=
  (int_pow_exp n).mul_bdd (c := 1) hf.aestronglyMeasurable
    (Filter.Eventually.of_forall fun x => by simpa using hb x)

lemma ic (r : ℝ) (n : ℕ) : IntegrableOn (fun k : ℝ => k ^ n * exp (-k) * cos (r * k)) (Ioi 0) :=
  int_pow_exp_bdd n (by fun_prop) fun _ => abs_cos_le_one _
lemma is (r : ℝ) (n : ℕ) : IntegrableOn (fun k : ℝ => k ^ n * exp (-k) * sin (r * k)) (Ioi 0) :=
  int_pow_exp_bdd n (by fun_prop) fun _ => abs_sin_le_one _

lemma tend0 (n : ℕ) {f : ℝ → ℝ} (hb : ∀ x, |f x| ≤ 1) :
    Filter.Tendsto (fun k : ℝ => k ^ n * exp (-k) * f k) Filter.atTop (nhds 0) := by
  have h := Real.tendsto_pow_mul_exp_neg_atTop_nhds_zero n
  refine squeeze_zero_norm' ?_ h
  filter_upwards [Filter.eventually_ge_atTop 0] with k hk
  rw [norm_mul, Real.norm_of_nonneg (by positivity)]
  exact mul_le_of_le_one_right (by positivity) (hb k)

/-- Integration by parts, cosine: `J_c(n+1) = (n+1) J_c(n) - r J_s(n+1)`; same for the sine. -/
lemma stepc (r : ℝ) (n : ℕ) : Jc r (n + 1) = (n + 1) * Jc r n - r * Js r (n + 1) := by
  have hd : ∀ k ∈ Ici (0:ℝ), HasDerivAt (fun k : ℝ => k ^ (n + 1) * exp (-k) * cos (r * k))
      ((n + 1) * (k ^ n * exp (-k) * cos (r * k)) - k ^ (n + 1) * exp (-k) * cos (r * k)
        - r * (k ^ (n + 1) * exp (-k) * sin (r * k))) k := by
    intro k _
    have h1 := hasDerivAt_pow (n + 1) k
    have h2 : HasDerivAt (fun k : ℝ => exp (-k)) (-exp (-k)) k := by
      simpa using (hasDerivAt_neg k).exp
    have h3 : HasDerivAt (fun k : ℝ => cos (r * k)) (-sin (r * k) * r) k := by
      simpa using ((hasDerivAt_id k).const_mul r).cos
    convert (h1.mul h2).mul h3 using 1
    simp only [Pi.mul_apply, Nat.add_sub_cancel]
    push_cast; ring
  have hi := (((ic r n).const_mul (n + 1 : ℝ)).sub (ic r (n + 1))).sub ((is r (n + 1)).const_mul r)
  have h := integral_Ioi_of_hasDerivAt_of_tendsto' hd hi (tend0 (n + 1) fun _ => abs_cos_le_one _)
  rw [integral_sub, integral_sub, integral_const_mul, integral_const_mul] at h
  · simp only [Jc, Js]; simp at h; linarith
  · exact (ic r n).const_mul _
  · exact ic r (n + 1)
  · exact ((ic r n).const_mul _).sub (ic r (n + 1))
  · exact (is r (n + 1)).const_mul _

lemma steps (r : ℝ) (n : ℕ) : Js r (n + 1) = (n + 1) * Js r n + r * Jc r (n + 1) := by
  have hd : ∀ k ∈ Ici (0:ℝ), HasDerivAt (fun k : ℝ => k ^ (n + 1) * exp (-k) * sin (r * k))
      ((n + 1) * (k ^ n * exp (-k) * sin (r * k)) - k ^ (n + 1) * exp (-k) * sin (r * k)
        + r * (k ^ (n + 1) * exp (-k) * cos (r * k))) k := by
    intro k _
    have h1 := hasDerivAt_pow (n + 1) k
    have h2 : HasDerivAt (fun k : ℝ => exp (-k)) (-exp (-k)) k := by
      simpa using (hasDerivAt_neg k).exp
    have h3 : HasDerivAt (fun k : ℝ => sin (r * k)) (cos (r * k) * r) k := by
      simpa using ((hasDerivAt_id k).const_mul r).sin
    convert (h1.mul h2).mul h3 using 1
    simp only [Pi.mul_apply, Nat.add_sub_cancel]
    push_cast; ring
  have hi := (((is r n).const_mul (n + 1 : ℝ)).sub (is r (n + 1))).add ((ic r (n + 1)).const_mul r)
  have h := integral_Ioi_of_hasDerivAt_of_tendsto' hd hi (tend0 (n + 1) fun _ => abs_sin_le_one _)
  rw [integral_add, integral_sub, integral_const_mul, integral_const_mul] at h
  · simp only [Jc, Js]; simp at h; linarith
  · exact (is r n).const_mul _
  · exact is r (n + 1)
  · exact ((is r n).const_mul _).sub (is r (n + 1))
  · exact (ic r (n + 1)).const_mul _

lemma base (r : ℝ) : Jc r 0 = 1 / (1 + r ^ 2) ∧ Js r 0 = r / (1 + r ^ 2) := by
  have hd1 : ∀ k ∈ Ici (0:ℝ), HasDerivAt (fun k : ℝ => k ^ 0 * exp (-k) * cos (r * k))
      (-(k ^ 0 * exp (-k) * cos (r * k)) - r * (k ^ 0 * exp (-k) * sin (r * k))) k := by
    intro k _
    have h2 : HasDerivAt (fun k : ℝ => exp (-k)) (-exp (-k)) k := by
      simpa using (hasDerivAt_neg k).exp
    have h3 : HasDerivAt (fun k : ℝ => cos (r * k)) (-sin (r * k) * r) k := by
      simpa using ((hasDerivAt_id k).const_mul r).cos
    simp only [pow_zero, one_mul]
    convert h2.mul h3 using 1; ring
  have hd2 : ∀ k ∈ Ici (0:ℝ), HasDerivAt (fun k : ℝ => k ^ 0 * exp (-k) * sin (r * k))
      (-(k ^ 0 * exp (-k) * sin (r * k)) + r * (k ^ 0 * exp (-k) * cos (r * k))) k := by
    intro k _
    have h2 : HasDerivAt (fun k : ℝ => exp (-k)) (-exp (-k)) k := by
      simpa using (hasDerivAt_neg k).exp
    have h3 : HasDerivAt (fun k : ℝ => sin (r * k)) (cos (r * k) * r) k := by
      simpa using ((hasDerivAt_id k).const_mul r).sin
    simp only [pow_zero, one_mul]
    convert h2.mul h3 using 1; ring
  have e1 := integral_Ioi_of_hasDerivAt_of_tendsto' hd1 ((ic r 0).neg.sub ((is r 0).const_mul r))
    (tend0 0 fun _ => abs_cos_le_one _)
  have e2 := integral_Ioi_of_hasDerivAt_of_tendsto' hd2 ((is r 0).neg.add ((ic r 0).const_mul r))
    (tend0 0 fun _ => abs_sin_le_one _)
  have n1 : IntegrableOn (fun k : ℝ => -(k ^ 0 * exp (-k) * cos (r * k))) (Ioi 0) := (ic r 0).neg
  have n2 : IntegrableOn (fun k : ℝ => -(k ^ 0 * exp (-k) * sin (r * k))) (Ioi 0) := (is r 0).neg
  rw [integral_sub n1 ((is r 0).const_mul r), integral_neg, integral_const_mul] at e1
  rw [integral_add n2 ((ic r 0).const_mul r), integral_neg, integral_const_mul] at e2
  change -Jc r 0 - r * Js r 0 = _ at e1
  change -Js r 0 + r * Jc r 0 = _ at e2
  simp at e1 e2
  have hp : (1 + r ^ 2) ≠ 0 := by positivity
  constructor
  · rw [eq_div_iff hp]; linear_combination (-1 : ℝ) * e1 + r * e2
  · rw [eq_div_iff hp]; linear_combination (-r) * e1 - e2

/-- Closed form of the moments through the polynomials `SC`. -/
lemma closed (r : ℝ) (n : ℕ) :
    Jc r n * (1 + r ^ 2) ^ (n + 1) = fact n * ev (SC (n + 1)).2 (r ^ 2) ∧
    Js r n * (1 + r ^ 2) ^ (n + 1) = fact n * (r * ev (SC (n + 1)).1 (r ^ 2)) := by
  have hp : (1 + r ^ 2) ≠ 0 := by positivity
  induction n with
  | zero =>
    obtain ⟨h1, h2⟩ := base r
    rw [h1, h2]
    constructor <;> simp [SC, fact, add, smul] <;> field_simp
  | succ n ih =>
    obtain ⟨h1, h2⟩ := ih
    have sc := stepc r n
    have ss := steps r n
    have a1 : Jc r (n + 1) * (1 + r ^ 2) = (n + 1) * (Jc r n - r * Js r n) := by
      linear_combination sc - r * ss
    have a2 : Js r (n + 1) * (1 + r ^ 2) = (n + 1) * (Js r n + r * Jc r n) := by
      linear_combination ss + r * sc
    have e1 : ev (SC (n + 2)).2 (r ^ 2) = ev (SC (n + 1)).2 (r ^ 2)
        - r ^ 2 * ev (SC (n + 1)).1 (r ^ 2) := by
      rw [SC]; simp only [ev_add, ev_cons, ev_smul]; push_cast; ring
    have e2 : ev (SC (n + 2)).1 (r ^ 2) = ev (SC (n + 1)).1 (r ^ 2)
        + ev (SC (n + 1)).2 (r ^ 2) := by
      rw [SC]; simp only [ev_add]
    have f : (fact (n + 1) : ℝ) = (n + 1) * fact n := by simp [fact]
    constructor
    · rw [e1, f]
      linear_combination (1 + r ^ 2) ^ (n + 1) * a1 + (n + 1) * h1 - (n + 1) * r * h2
    · rw [e2, f]
      linear_combination (1 + r ^ 2) ^ (n + 1) * a2 + (n + 1) * h2 + (n + 1) * r * h1

lemma moment0 (n : ℕ) : ∫ k in Ioi (0:ℝ), k ^ n * exp (-k) = fact n := by
  have h := (closed 0 n).1
  have hs : ∀ m, ev (SC m).2 0 = 1 := by
    intro m
    induction m with
    | zero => simp [SC]
    | succ m ih => rw [SC]; simp [ih]
  simpa [Jc, hs] using h

end LJ

end

section
/- Source module LJLean.Sphere -/




/-! The mean of `cos ⟪x, ξ⟫` over a sphere in `ℝ³` is `sinc`. -/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

abbrev S2 := Metric.sphere (0 : E3) 1

/-- Surface measure on the unit sphere (total mass `4 π`). -/
noncomputable abbrev σ : Measure S2 := (volume : Measure E3).toSphere

lemma σ_univ : σ.real univ = 4 * π := by
  rw [Measure.toSphere_real_apply_univ]
  have hb : (volume : Measure E3).real (Metric.ball 0 1) = π * 4 / 3 := by
    simp [Measure.real, EuclideanSpace.volume_ball_fin_three]
    positivity
  rw [hb]; simp; ring

/-- Polar coordinates. -/
lemma polar (f : E3 → ℝ) (hf : Integrable f) :
    ∫ x, f x = ∫ ρ in Ioi (0:ℝ), ρ ^ 2 * ∫ ω : S2, f (ρ • (ω : E3)) ∂σ := by
  have hmp := (volume : Measure E3).measurePreserving_homeomorphUnitSphereProd
  have he := (homeomorphUnitSphereProd E3).measurableEmbedding
  let F : S2 × Ioi (0:ℝ) → ℝ := fun p => f ((p.2 : ℝ) • (p.1 : E3))
  have hF : ∀ x : ({(0)}ᶜ : Set E3), F (homeomorphUnitSphereProd E3 x) = f x := by
    intro x
    have hx : ‖(x : E3)‖ ≠ 0 := norm_ne_zero_iff.2 x.2
    simp only [F, homeomorphUnitSphereProd_apply_snd_coe, homeomorphUnitSphereProd_apply_fst_coe]
    rw [smul_smul, mul_inv_cancel₀ hx, one_smul]
  have hFi : Integrable F (σ.prod (Measure.volumeIoiPow 2)) := by
    have h1 : Integrable (F ∘ homeomorphUnitSphereProd E3) ((volume : Measure E3).comap (↑)) := by
      have : F ∘ homeomorphUnitSphereProd E3 = f ∘ ((↑) : ({(0)}ᶜ : Set E3) → E3) := funext hF
      rw [this, ← integrableOn_iff_comap_subtypeVal (measurableSet_singleton _).compl]
      exact hf.integrableOn
    have := (hmp.integrable_comp_emb he (g := F)).1 h1
    simpa using this
  calc ∫ x, f x = ∫ x : ({(0)}ᶜ : Set E3), f x ∂((volume : Measure E3).comap (↑)) := by
        rw [integral_subtype_comap (measurableSet_singleton _).compl f, restrict_compl_singleton]
    _ = ∫ p, F p ∂(σ.prod (Measure.volumeIoiPow 2)) := by
        simp_rw [← hF]
        have := hmp.integral_comp he F
        simpa using this
    _ = ∫ ρ : Ioi (0:ℝ), (∫ ω : S2, f ((ρ:ℝ) • (ω : E3)) ∂σ) ∂(Measure.volumeIoiPow 2) := by
        rw [integral_prod_symm _ hFi]
    _ = _ := by
        simp only [Measure.volumeIoiPow, ENNReal.ofReal]
        rw [integral_withDensity_eq_integral_smul
          ((measurable_subtype_coe.pow_const _).real_toNNReal),
          integral_subtype_comap measurableSet_Ioi fun a : ℝ =>
            Real.toNNReal (a ^ 2) • ∫ ω : S2, f (a • (ω : E3)) ∂σ]
        refine setIntegral_congr_fun measurableSet_Ioi fun x hx => ?_
        simp only [NNReal.smul_def, Real.coe_toNNReal _ (pow_nonneg (le_of_lt hx) _), smul_eq_mul]

/-- `∫_{S²} cos ⟪ρ ω, ξ⟫ dσ(ω)`. -/
noncomputable def sph (ξ : E3) (ρ : ℝ) : ℝ := ∫ ω : S2, cos ⟪ρ • (ω : E3), ξ⟫ ∂σ

lemma sph_continuous (ξ : E3) : Continuous (sph ξ) := by
  unfold sph
  refine continuous_of_dominated (bound := fun _ => 1) (fun ρ => ?_) (fun ρ => ?_)
    (integrable_const _) ?_
  · exact (by fun_prop : Continuous fun ω : S2 => cos ⟪ρ • (ω : E3), ξ⟫).aestronglyMeasurable
  · exact Filter.Eventually.of_forall fun ω => by simpa using abs_cos_le_one _
  · exact Filter.Eventually.of_forall fun ω => by fun_prop

lemma sph_le (ξ : E3) (ρ : ℝ) : |sph ξ ρ| ≤ 4 * π := by
  have := norm_integral_le_of_norm_le_const (μ := σ) (C := 1)
    (f := fun ω : S2 => cos ⟪ρ • (ω : E3), ξ⟫)
    (Filter.Eventually.of_forall fun ω => by simpa using abs_cos_le_one _)
  rw [one_mul, σ_univ] at this
  exact this

lemma exp_abs_int (n : ℕ) : IntegrableOn (fun k : ℝ => k ^ n * exp (-|k|)) (Ioi 0) := by
  refine (int_pow_exp n).congr_fun (fun k hk => ?_) measurableSet_Ioi
  simp only [abs_of_pos (show (0:ℝ) < k from hk)]

theorem sph_eq {ξ : E3} (hξ : ξ ≠ 0) {ρ : ℝ} (hρ : 0 < ρ) :
    sph ξ ρ = 4 * π * sinc (ρ * ‖ξ‖) := by
  have hn : 0 < ‖ξ‖ := norm_pos_iff.2 hξ
  -- difference of the two sides, times `ρ²`
  let φ : ℝ → ℝ := fun ρ => ρ ^ 2 * sph ξ ρ - 4 * π / ‖ξ‖ * (ρ * sin (‖ξ‖ * ρ))
  have hφ : Continuous φ := by
    have := sph_continuous ξ
    fun_prop
  let C : ℝ := 4 * π + 4 * π / ‖ξ‖
  have hC : 0 ≤ C := by positivity
  have hφb : ∀ ρ, 0 < ρ → |φ ρ| ≤ C * (ρ ^ 2 + ρ) := by
    intro ρ hρ
    have h1 := sph_le ξ ρ
    have h2 := abs_sin_le_one (‖ξ‖ * ρ)
    calc |φ ρ| ≤ |ρ ^ 2 * sph ξ ρ| + |4 * π / ‖ξ‖ * (ρ * sin (‖ξ‖ * ρ))| := abs_sub _ _
      _ = ρ ^ 2 * |sph ξ ρ| + 4 * π / ‖ξ‖ * (ρ * |sin (‖ξ‖ * ρ)|) := by
          rw [abs_mul, abs_mul, abs_mul, abs_of_pos hρ, abs_of_nonneg (sq_nonneg ρ),
            abs_of_pos (by positivity : 0 < 4 * π / ‖ξ‖)]
      _ ≤ ρ ^ 2 * (4 * π) + 4 * π / ‖ξ‖ * (ρ * 1) := by gcongr
      _ ≤ _ := by
          have : 0 ≤ 4 * π / ‖ξ‖ := by positivity
          simp only [C]; nlinarith [mul_nonneg this (sq_nonneg ρ), mul_pos pi_pos hρ]
  let W : ℝ → ℝ := fun ρ => φ ρ * exp (-|ρ|)
  have hW : Continuous W := by fun_prop
  have hWi : ∀ n : ℕ, IntegrableOn (fun k => k ^ n * W k) (Ioi 0) := by
    intro n
    have h1 : IntegrableOn (fun k : ℝ => C * (k ^ (n + 2) * exp (-|k|) + k ^ (n + 1) * exp (-|k|)))
        (Ioi 0) := ((exp_abs_int (n + 2)).add (exp_abs_int (n + 1))).const_mul C
    refine Integrable.mono' h1 (by fun_prop : Continuous fun k => k ^ n * W k).aestronglyMeasurable ?_
    filter_upwards [ae_restrict_mem measurableSet_Ioi] with k hk
    have hk : 0 < k := hk
    simp only [W, norm_mul, norm_pow, Real.norm_eq_abs, abs_exp]
    rw [abs_of_pos hk]
    calc k ^ n * (|φ k| * exp (-k)) ≤ k ^ n * (C * (k ^ 2 + k) * exp (-k)) := by
          gcongr; exact hφb k hk
      _ = _ := by ring
  have h1 := radial_fourier W hW (by simpa using hWi 1) (hWi 2) hξ
  have hWE : Integrable (fun x : E3 => W ‖x‖) := by
    rw [integrable_fun_norm_addHaar (volume : Measure E3)]
    simpa using hWi 2
  have h2 := polar (fun x : E3 => W ‖x‖ * cos ⟪ξ, x⟫)
    (hWE.mul_bdd (c := 1) (by fun_prop : Continuous fun x : E3 => cos ⟪ξ, x⟫).aestronglyMeasurable
      (Filter.Eventually.of_forall fun _ => by simpa using abs_cos_le_one _))
  have h3 : ∀ ρ ∈ Ioi (0:ℝ), ρ ^ 2 * ∫ ω : S2, W ‖ρ • (ω : E3)‖ * cos ⟪ξ, ρ • (ω : E3)⟫ ∂σ
      = ρ ^ 2 * (W ρ * sph ξ ρ) := by
    intro ρ hρ
    have hρ : 0 < ρ := hρ
    have : ∀ ω : S2, ‖ρ • (ω : E3)‖ = ρ := fun ω => by
      rw [norm_smul, norm_eq_of_mem_sphere ω, mul_one, Real.norm_of_nonneg hρ.le]
    simp_rw [this, integral_const_mul, sph, real_inner_comm ξ]
  rw [setIntegral_congr_fun measurableSet_Ioi h3, h1] at h2
  have i1 : IntegrableOn (fun ρ => ρ ^ 2 * (W ρ * sph ξ ρ)) (Ioi 0) := by
    have h : IntegrableOn (fun ρ => ρ ^ 2 * W ρ * sph ξ ρ) (Ioi 0) :=
      (hWi 2).mul_bdd (c := 4 * π) (sph_continuous ξ).aestronglyMeasurable
        (Filter.Eventually.of_forall fun ρ => sph_le ξ ρ)
    exact h.congr_fun (fun ρ _ => by ring) measurableSet_Ioi
  have i2 : IntegrableOn (fun k => k * sin (‖ξ‖ * k) * W k) (Ioi 0) := by
    have h : IntegrableOn (fun k => k ^ 1 * W k * sin (‖ξ‖ * k)) (Ioi 0) :=
      (hWi 1).mul_bdd (c := 1)
        (by fun_prop : Continuous fun k => sin (‖ξ‖ * k)).aestronglyMeasurable
        (Filter.Eventually.of_forall fun ρ => by simpa using abs_sin_le_one _)
    exact h.congr_fun (fun ρ _ => by ring) measurableSet_Ioi
  have h4 : ∫ ρ in Ioi (0:ℝ), φ ρ ^ 2 * exp (-|ρ|) = 0 := by
    have : ∀ ρ, φ ρ ^ 2 * exp (-|ρ|)
        = ρ ^ 2 * (W ρ * sph ξ ρ) - 4 * π / ‖ξ‖ * (ρ * sin (‖ξ‖ * ρ) * W ρ) := by
      intro ρ; simp only [W, φ]; ring
    simp_rw [this]
    rw [integral_sub i1 (i2.const_mul _), integral_const_mul, ← h2, sub_self]
  have i3 : IntegrableOn (fun ρ => φ ρ ^ 2 * exp (-|ρ|)) (Ioi 0) := by
    refine (i1.sub (i2.const_mul (4 * π / ‖ξ‖))).congr_fun (fun ρ _ => ?_) measurableSet_Ioi
    simp only [W, φ, Pi.sub_apply]; ring
  have h5 := (integral_eq_zero_iff_of_nonneg (fun ρ => by positivity) i3).1 h4
  have h6 : EqOn (fun ρ => φ ρ ^ 2 * exp (-|ρ|)) (fun _ => 0) (Ioi 0) :=
    Measure.eqOn_open_of_ae_eq h5 isOpen_Ioi (by fun_prop) (by fun_prop)
  have h7 : φ ρ = 0 := by
    have := h6 (show ρ ∈ Ioi (0:ℝ) from hρ)
    simp only [mul_eq_zero, (exp_pos _).ne', or_false] at this
    exact pow_eq_zero_iff (two_ne_zero) |>.1 this
  rw [sinc_of_ne_zero (by positivity)]
  simp only [φ] at h7
  have h8 : ρ ^ 2 * sph ξ ρ = ρ ^ 2 * (4 * π * (sin (ρ * ‖ξ‖) / (ρ * ‖ξ‖))) := by
    rw [mul_comm ρ ‖ξ‖]
    have : ρ ^ 2 * (4 * π * (sin (‖ξ‖ * ρ) / (‖ξ‖ * ρ))) = 4 * π / ‖ξ‖ * (ρ * sin (‖ξ‖ * ρ)) := by
      field_simp
    rw [this]; linarith
  exact mul_left_cancel₀ (by positivity) h8

end LJ

end

section
/- Source module LJLean.PosDef -/




/-! Positive definite functions on `ℝ³`: integral form and Fourier transform. -/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

/-- Positive definite function: all matrices `(H (yᵢ - yⱼ))` have nonnegative quadratic form. -/
def IsPD (H : E3 → ℝ) : Prop :=
  ∀ (n : ℕ) (y : Fin n → E3) (c : Fin n → ℝ), 0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j)

/-- A bounded measurable kernel that is nonnegative on all finite samples has nonnegative
double integral: take the expectation over `n` independent samples and let `n → ∞`. -/
lemma double_integral_nonneg {X : Type*} [MeasurableSpace X] (P : Measure X)
    [IsProbabilityMeasure P] (K : X → X → ℝ) (hK : Measurable (Function.uncurry K)) {C : ℝ}
    (hC : ∀ x y, |K x y| ≤ C) (h : ∀ (n : ℕ) (x : Fin n → X), 0 ≤ ∑ i, ∑ j, K (x i) (x j)) :
    0 ≤ ∫ x, ∫ y, K x y ∂P ∂P := by
  set J := ∫ x, ∫ y, K x y ∂P ∂P with hJ
  set d := ∫ x, K x x ∂P with hd
  have key : ∀ n : ℕ, 0 ≤ (n:ℝ) * d + (n * n - n) * J := by
    intro n
    let Pn : Measure (Fin n → X) := Measure.pi fun _ => P
    have hint : ∀ i j : Fin n, Integrable (fun x : Fin n → X => K (x i) (x j)) Pn := by
      intro i j
      have hm : Measurable fun x : Fin n → X => K (x i) (x j) :=
        hK.comp (f := fun x : Fin n → X => (x i, x j))
          ((measurable_pi_apply i).prodMk (measurable_pi_apply j))
      exact Integrable.of_bound (C := C) hm.aestronglyMeasurable
        (Filter.Eventually.of_forall fun x => hC _ _)
    have h1 : 0 ≤ ∫ x, ∑ i, ∑ j, K (x i) (x j) ∂Pn := integral_nonneg fun x => h n x
    rw [integral_finsetSum _ fun i _ => integrable_finsetSum _ fun j _ => hint i j] at h1
    simp_rw [integral_finsetSum _ fun j _ => hint _ j] at h1
    have hii : ∀ i : Fin n, ∫ x, K (x i) (x i) ∂Pn = d := by
      intro i
      have hm := measurePreserving_eval (fun _ : Fin n => P) i
      have hKm : AEStronglyMeasurable (fun x => K x x) (Measure.map (Function.eval i) Pn) :=
        (hK.comp (measurable_id.prodMk measurable_id)).aestronglyMeasurable
      have := integral_map (μ := Pn) (f := fun x => K x x) (φ := Function.eval i)
        (measurable_pi_apply i).aemeasurable hKm
      rw [hm.map_eq] at this
      exact this.symm
    have hij : ∀ i j : Fin n, i ≠ j → ∫ x, K (x i) (x j) ∂Pn = J := by
      intro i j hne
      have hind := (ProbabilityTheory.iIndepFun_pi (μ := fun _ : Fin n => P)
        (X := fun _ x => x) (fun _ => aemeasurable_id)).indepFun hne
      have hmap := (ProbabilityTheory.indepFun_iff_map_prod_eq_prod_map_map
        (measurable_pi_apply i).aemeasurable (measurable_pi_apply j).aemeasurable).1 hind
      have e1 := (measurePreserving_eval (fun _ : Fin n => P) i).map_eq
      have e2 := (measurePreserving_eval (fun _ : Fin n => P) j).map_eq
      have hKi : Integrable (Function.uncurry K) (P.prod P) :=
        Integrable.of_bound (C := C) hK.aestronglyMeasurable
          (Filter.Eventually.of_forall fun x => hC _ _)
      have h3 := integral_map ((measurable_pi_apply i).prodMk (measurable_pi_apply j)).aemeasurable
        (μ := Pn) (f := Function.uncurry K) hK.aestronglyMeasurable
      have h4 : Measure.map (fun x : Fin n → X => (x i, x j)) Pn = P.prod P := by
        refine hmap.trans ?_
        congr 1
      rw [h4, integral_prod _ hKi] at h3
      exact h3.symm
    have h2 : ∑ i : Fin n, ∑ j : Fin n, ∫ x, K (x i) (x j) ∂Pn
        = (n:ℝ) * d + (n * n - n) * J := by
      have : ∀ i : Fin n, ∑ j : Fin n, ∫ x, K (x i) (x j) ∂Pn = d + (n - 1) * J := by
        intro i
        rw [← Finset.add_sum_erase _ _ (Finset.mem_univ i), hii,
          Finset.sum_congr rfl fun j hj => hij i j (Finset.ne_of_mem_erase hj).symm]
        have hn : 1 ≤ n := by have := i.2; omega
        simp [Finset.card_erase_of_mem, Nat.cast_sub hn]
      simp_rw [this]; simp; ring
    linarith
  by_contra hneg
  push Not at hneg
  obtain ⟨n, hn⟩ := exists_nat_gt (d / -J + 1)
  have h0 : 0 < -J := by linarith
  have h1 := key (n + 1)
  push_cast at h1
  have h2 : 0 ≤ d + n * J := by
    have : 0 ≤ ((n:ℝ) + 1) * (d + n * J) := by nlinarith
    exact nonneg_of_mul_nonneg_right this (by positivity)
  have h3 : d / -J < n := by linarith
  rw [div_lt_iff₀ h0] at h3
  linarith

namespace IsPD

variable {H : E3 → ℝ}

/-- Even part. -/
noncomputable def ev (H : E3 → ℝ) (x : E3) : ℝ := (H x + H (-x)) / 2

lemma ev_pd (h : IsPD H) : IsPD (ev H) := by
  intro n y c
  have h1 := h n y c
  have h2 := h n (fun i => -y i) c
  have : ∑ i, ∑ j, c i * c j * ev H (y i - y j)
      = (∑ i, ∑ j, c i * c j * H (y i - y j) + ∑ i, ∑ j, c i * c j * H (-y i - -y j)) / 2 := by
    rw [← Finset.sum_add_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun i _ => ?_
    rw [← Finset.sum_add_distrib, Finset.sum_div]
    refine Finset.sum_congr rfl fun j _ => ?_
    have e : -(y i - y j) = -y i - -y j := by abel
    rw [ev, e]; ring
  rw [this]; linarith

lemma ev_neg (x : E3) : ev H (-x) = ev H x := by simp [ev]; ring

lemma ev_zero : ev H 0 = H 0 := by simp [ev]

lemma zero_nonneg (h : IsPD H) : 0 ≤ H 0 := by
  simpa using h 1 (fun _ => 0) (fun _ => 1)

lemma abs_le (h : IsPD H) (he : ∀ x, H (-x) = H x) (x : E3) : |H x| ≤ H 0 := by
  have h1 := h 2 ![x, 0] ![1, 1]
  have h2 := h 2 ![x, 0] ![1, -1]
  simp [Fin.sum_univ_two, he] at h1 h2
  exact _root_.abs_le.2 ⟨by linarith, by linarith⟩

end IsPD

/-! ### Fourier transform with a Gaussian factor -/

lemma gauss_int {a : ℝ} (ha : 0 < a) : Integrable fun x : E3 => exp (-a * ‖x‖ ^ 2) := by
  have := (GaussianFourier.integrable_cexp_neg_mul_sq_norm_add (V := E3) (b := (a : ℂ))
    (by simpa using ha) 0 0).re
  refine this.congr (Filter.Eventually.of_forall fun x => ?_)
  simp only [zero_mul, add_zero]
  change (Complex.exp (-(a:ℂ) * (‖x‖:ℂ) ^ 2)).re = _
  rw [show -(a:ℂ) * (‖x‖:ℂ) ^ 2 = ((-a * ‖x‖ ^ 2 : ℝ) : ℂ) by push_cast; ring, Complex.exp_ofReal_re]

lemma gauss_pos {a : ℝ} (ha : 0 < a) : 0 < ∫ x : E3, exp (-a * ‖x‖ ^ 2) := by
  rw [GaussianFourier.integral_rexp_neg_mul_sq_norm ha]; positivity

/-- Weighted form of `double_integral_nonneg` for a Gaussian weight. -/
lemma gauss_double {K : E3 → E3 → ℝ} (hK : Measurable (Function.uncurry K)) {C : ℝ}
    (hC : ∀ x y, |K x y| ≤ C) (h : ∀ (n : ℕ) (x : Fin n → E3), 0 ≤ ∑ i, ∑ j, K (x i) (x j))
    {a : ℝ} (ha : 0 < a) :
    0 ≤ ∫ x, ∫ y, K x y * (exp (-a * ‖x‖ ^ 2) * exp (-a * ‖y‖ ^ 2)) := by
  set z := ∫ x : E3, exp (-a * ‖x‖ ^ 2) with hz
  have hz0 : 0 < z := gauss_pos ha
  have hm : Measurable fun x : E3 => Real.toNNReal (exp (-a * ‖x‖ ^ 2) / z) :=
    (by fun_prop : Continuous fun x : E3 => exp (-a * ‖x‖ ^ 2) / z).measurable.real_toNNReal
  let P : Measure E3 := volume.withDensity fun x => (Real.toNNReal (exp (-a * ‖x‖ ^ 2) / z) : ENNReal)
  have hP : IsProbabilityMeasure P := by
    refine ⟨?_⟩
    rw [withDensity_apply _ MeasurableSet.univ, Measure.restrict_univ]
    have := ofReal_integral_eq_lintegral_ofReal ((gauss_int ha).div_const z)
      (Filter.Eventually.of_forall fun x => by positivity)
    rw [integral_div, ← hz, div_self hz0.ne', ENNReal.ofReal_one] at this
    exact this.symm
  have h1 := double_integral_nonneg P K hK hC h
  have e : ∀ F : E3 → ℝ, ∫ x, F x ∂P = z⁻¹ * ∫ x, F x * exp (-a * ‖x‖ ^ 2) := by
    intro F
    rw [integral_withDensity_eq_integral_smul hm, ← integral_const_mul]
    refine integral_congr_ae (Filter.Eventually.of_forall fun x => ?_)
    simp only [NNReal.smul_def, Real.coe_toNNReal _ (by positivity : 0 ≤ exp (-a * ‖x‖ ^ 2) / z),
      smul_eq_mul]
    ring
  simp_rw [e] at h1
  have h2 : ∀ x, (z⁻¹ * ∫ y, K x y * exp (-a * ‖y‖ ^ 2)) * exp (-a * ‖x‖ ^ 2)
      = z⁻¹ * ∫ y, K x y * (exp (-a * ‖x‖ ^ 2) * exp (-a * ‖y‖ ^ 2)) := by
    intro x
    rw [mul_assoc, ← integral_mul_const]
    congr 2; ext y; ring
  simp_rw [h2] at h1
  rw [integral_const_mul, ← mul_assoc] at h1
  exact nonneg_of_mul_nonneg_right h1 (by positivity)

/-- The Fourier transform of `H(x) e^{-ε|x|²}` is nonnegative. -/
theorem IsPD.fourier_nonneg {H : E3 → ℝ} (h : IsPD H) (hc : Continuous H)
    (he : ∀ x, H (-x) = H x) {ε : ℝ} (hε : 0 < ε) (w : E3) :
    0 ≤ ∫ x, H x * exp (-ε * ‖x‖ ^ 2) * cos ⟪x, w⟫ := by
  let G : E3 → ℝ := fun x => H x * cos ⟪x, w⟫
  have hG : Continuous G := by fun_prop
  have hGb : ∀ x, |G x| ≤ H 0 := fun x => by
    rw [abs_mul]
    calc |H x| * |cos ⟪x, w⟫| ≤ H 0 * 1 :=
          mul_le_mul (h.abs_le he x) (abs_cos_le_one _) (abs_nonneg _) h.zero_nonneg
      _ = _ := mul_one _
  have h1 := gauss_double (K := fun x y => G (x - y))
    (by fun_prop : Continuous (Function.uncurry fun x y => G (x - y))).measurable
    (fun x y => hGb _) (fun n x => by
      have h1 := h n x fun i => cos ⟪x i, w⟫
      have h2 := h n x fun i => sin ⟪x i, w⟫
      have : ∑ i, ∑ j, G (x i - x j) = ∑ i, ∑ j, cos ⟪x i, w⟫ * cos ⟪x j, w⟫ * H (x i - x j)
          + ∑ i, ∑ j, sin ⟪x i, w⟫ * sin ⟪x j, w⟫ * H (x i - x j) := by
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun i _ => ?_
        rw [← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun j _ => ?_
        simp only [G, inner_sub_left, cos_sub]; ring
      rw [this]; linarith) (a := 2 * ε) (by positivity)
  have ha : 0 < 2 * ε := by positivity
  have hint : Integrable (Function.uncurry fun x y : E3 =>
      G (x - y) * (exp (-(2 * ε) * ‖x‖ ^ 2) * exp (-(2 * ε) * ‖y‖ ^ 2))) (volume.prod volume) :=
    ((gauss_int ha).mul_prod (gauss_int ha)).bdd_mul (c := H 0)
      (by fun_prop : Continuous fun p : E3 × E3 => G (p.1 - p.2)).aestronglyMeasurable
      (Filter.Eventually.of_forall fun p => hGb _)
  rw [integral_integral_swap hint] at h1
  have e1 : ∀ y : E3, ∫ x, G (x - y) * (exp (-(2 * ε) * ‖x‖ ^ 2) * exp (-(2 * ε) * ‖y‖ ^ 2))
      = ∫ u, G u * (exp (-(2 * ε) * ‖u + y‖ ^ 2) * exp (-(2 * ε) * ‖y‖ ^ 2)) := by
    intro y
    rw [← integral_add_right_eq_self _ y]
    simp
  simp_rw [e1] at h1
  have hq : ∀ u y : E3, exp (-(2 * ε) * ‖u + y‖ ^ 2) * exp (-(2 * ε) * ‖y‖ ^ 2)
      = exp (-ε * ‖u‖ ^ 2) * exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2) := by
    intro u y
    rw [← exp_add, ← exp_add]; congr 1
    rw [norm_add_sq_real, norm_add_sq_real, norm_smul, inner_smul_right, real_inner_comm u y]
    norm_num; ring
  simp_rw [hq] at h1
  have hint2 : Integrable (Function.uncurry fun y u : E3 =>
      G u * (exp (-ε * ‖u‖ ^ 2) * exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2)))
      (volume.prod volume) := by
    have hm : Continuous (Function.uncurry fun y u : E3 =>
      G u * (exp (-ε * ‖u‖ ^ 2) * exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2))) := by fun_prop
    rw [integrable_prod_iff' hm.aestronglyMeasurable]
    have h4 : 0 < 4 * ε := by positivity
    refine ⟨Filter.Eventually.of_forall fun u => ?_, ?_⟩
    · exact (((gauss_int h4).comp_add_right ((1 / 2 : ℝ) • u)).const_mul
        (exp (-ε * ‖u‖ ^ 2))).const_mul (G u)
    · have : ∀ u : E3, ∫ y : E3, ‖G u * (exp (-ε * ‖u‖ ^ 2) *
          exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2))‖
          = |G u| * exp (-ε * ‖u‖ ^ 2) * ∫ y : E3, exp (-(4 * ε) * ‖y‖ ^ 2) := by
        intro u
        rw [← integral_add_right_eq_self (fun y : E3 => exp (-(4 * ε) * ‖y‖ ^ 2)) ((1 / 2 : ℝ) • u),
          ← integral_const_mul]
        congr 1; ext y
        rw [Real.norm_eq_abs, abs_mul, abs_of_pos (by positivity :
          0 < exp (-ε * ‖u‖ ^ 2) * exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2))]; ring
      simp only [Function.uncurry]
      simp_rw [this]
      refine Integrable.mul_const ?_ _
      exact (gauss_int hε).bdd_mul (c := H 0) hG.abs.aestronglyMeasurable
        (Filter.Eventually.of_forall fun u => by simpa using hGb u)
  rw [integral_integral_swap hint2] at h1
  have e2 : ∀ u : E3, ∫ y : E3, G u * (exp (-ε * ‖u‖ ^ 2) *
      exp (-(4 * ε) * ‖y + (1 / 2 : ℝ) • u‖ ^ 2))
      = H u * exp (-ε * ‖u‖ ^ 2) * cos ⟪u, w⟫ * ∫ y : E3, exp (-(4 * ε) * ‖y‖ ^ 2) := by
    intro u
    rw [← integral_add_right_eq_self (fun y : E3 => exp (-(4 * ε) * ‖y‖ ^ 2)) ((1 / 2 : ℝ) • u),
      ← integral_const_mul]
    congr 1; ext y; simp only [G]; ring
  simp_rw [e2] at h1
  rw [integral_mul_const] at h1
  exact nonneg_of_mul_nonneg_left h1 (gauss_pos (by positivity))

open scoped FourierTransform in
/-- An even continuous integrable real function is a limit of transforms of the measures
`e^{-|w|²/c} f̂(w) dw`. -/
theorem approx {f : E3 → ℝ} (hf : Integrable f) (hc : Continuous f) (he : ∀ x, f (-x) = f x)
    (v : E3) :
    Filter.Tendsto (fun c : ℝ => ∫ w, exp (-c⁻¹ * ‖w‖ ^ 2) * (∫ x, f x * cos (2 * π * ⟪x, w⟫))
      * cos (2 * π * ⟪v, w⟫)) Filter.atTop (nhds (f v)) := by
  have hf' : Integrable fun x => (f x : ℂ) := hf.ofReal
  have h1 := Real.tendsto_integral_gaussian_smul' hf' (v := v)
    (Complex.continuous_ofReal.comp hc).continuousAt
  have h2 := (Complex.continuous_re.tendsto _).comp h1
  simp only [Complex.ofReal_re] at h2
  refine h2.congr' ?_
  filter_upwards [Filter.Ioi_mem_atTop 0] with c (hc0 : 0 < c)
  have hF : ∀ w : E3, 𝓕 (fun x => (f x : ℂ)) w = ((∫ x, f x * cos (2 * π * ⟪x, w⟫) : ℝ) : ℂ) := by
    intro w
    rw [Real.fourier_eq']
    have i1 : Integrable fun x : E3 => f x * cos (2 * π * ⟪x, w⟫) :=
      hf.mul_bdd (c := 1) (by fun_prop : Continuous fun x : E3 => cos (2 * π * ⟪x, w⟫)).aestronglyMeasurable
        (Filter.Eventually.of_forall fun x => by simpa using abs_cos_le_one _)
    have i2 : Integrable fun x : E3 => f x * sin (2 * π * ⟪x, w⟫) :=
      hf.mul_bdd (c := 1) (by fun_prop : Continuous fun x : E3 => sin (2 * π * ⟪x, w⟫)).aestronglyMeasurable
        (Filter.Eventually.of_forall fun x => by simpa using abs_sin_le_one _)
    have hodd : ∫ x : E3, f x * sin (2 * π * ⟪x, w⟫) = 0 := by
      have := integral_neg_eq_self (fun x : E3 => f x * sin (2 * π * ⟪x, w⟫)) volume
      simp only [he, inner_neg_left, mul_neg, sin_neg, integral_neg] at this
      linarith
    have e : ∀ x : E3, Complex.exp (((-2 * π * ⟪x, w⟫ : ℝ) : ℂ) * Complex.I) • (f x : ℂ)
        = ((f x * cos (2 * π * ⟪x, w⟫) : ℝ) : ℂ) - ((f x * sin (2 * π * ⟪x, w⟫) : ℝ) : ℂ) * Complex.I := by
      intro x
      rw [Complex.exp_mul_I, ← Complex.ofReal_cos, ← Complex.ofReal_sin,
        show -2 * π * ⟪x, w⟫ = -(2 * π * ⟪x, w⟫) by ring, cos_neg, sin_neg, smul_eq_mul]
      push_cast; ring
    simp_rw [e]
    rw [integral_sub i1.ofReal (i2.ofReal.mul_const _), integral_mul_const, integral_complex_ofReal,
      integral_complex_ofReal, hodd]
    simp
  have J : Integrable (fun w : E3 => Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)) :=
    GaussianFourier.integrable_cexp_neg_mul_sq_norm_add (by simpa) _ _
  have hflip : ∫ w : E3, Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)
        • 𝓕 (fun x => (f x : ℂ)) w
      = ∫ w : E3, 𝓕 (fun w : E3 => Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)) w
        • (f w : ℂ) := by
    simpa using! (VectorFourier.integral_fourierIntegral_smul_eq_flip (L := innerₗ E3)
      Real.continuous_fourierChar continuous_inner J hf').symm
  have hg : ∫ w : E3, ((π * c : ℂ) ^ (Module.finrank ℝ E3 / 2 : ℂ)
        * Complex.exp (-π ^ 2 * c * ‖v - w‖ ^ 2)) • (f w : ℂ)
      = ∫ w : E3, Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)
        • 𝓕 (fun x => (f x : ℂ)) w := by
    rw [hflip]
    congr 1; ext w
    rw [fourier_gaussian_innerProductSpace' (by simpa)]
    rw [div_inv_eq_mul, div_inv_eq_mul]
    congr 3; ring
  simp only [Function.comp]
  rw [hg]
  have e3 : ∀ w : E3, Complex.exp (-(c:ℂ)⁻¹ * ‖w‖ ^ 2 + 2 * π * Complex.I * ⟪v, w⟫)
      • 𝓕 (fun x => (f x : ℂ)) w
      = ((exp (-c⁻¹ * ‖w‖ ^ 2) * (∫ x, f x * cos (2 * π * ⟪x, w⟫)) : ℝ) : ℂ)
        * Complex.exp ((2 * π * ⟪v, w⟫ : ℝ) * Complex.I) := by
    intro w
    rw [hF, Complex.exp_add, smul_eq_mul]
    push_cast
    rw [show 2 * (π:ℂ) * Complex.I * (⟪v, w⟫ : ℝ) = 2 * π * (⟪v, w⟫ : ℝ) * Complex.I by ring]
    ring
  simp_rw [e3]
  have i4 : Integrable fun w : E3 =>
      ((exp (-c⁻¹ * ‖w‖ ^ 2) * (∫ x, f x * cos (2 * π * ⟪x, w⟫)) : ℝ) : ℂ)
        * Complex.exp ((2 * π * ⟪v, w⟫ : ℝ) * Complex.I) := by
    simp_rw [← e3]
    refine J.mul_bdd (c := ∫ x, ‖(f x : ℂ)‖) ?_ (Filter.Eventually.of_forall fun w => ?_)
    · exact (VectorFourier.fourierIntegral_continuous Real.continuous_fourierChar
        (L := innerₗ E3) continuous_inner hf').aestronglyMeasurable
    · exact VectorFourier.norm_fourierIntegral_le_integral_norm _ _ _ _ _
  have h5 := (Complex.reCLM.integral_comp_comm i4)
  simp only [Complex.reCLM_apply] at h5
  rw [← h5]
  congr 1; ext w
  rw [Complex.re_ofReal_mul, Complex.exp_ofReal_mul_I_re]

end LJ

end

section
/- Source module LJLean.Radialize -/


/-! Radial averages, and the two families of inequalities satisfied by positive definite
functions. -/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

/-- Mean over the sphere of radius `ρ`. -/
noncomputable def avg (f : E3 → ℝ) (ρ : ℝ) : ℝ := (4 * π)⁻¹ * ∫ ω : S2, f (ρ • (ω : E3)) ∂σ

lemma avg_zero (f : E3 → ℝ) : avg f 0 = f 0 := by
  have h : ∫ _ : S2, f 0 ∂σ = 4 * π * f 0 := by rw [integral_const, σ_univ, smul_eq_mul]
  simp only [avg, zero_smul, h]
  field_simp

lemma avg_int {f : E3 → ℝ} (hf : Continuous f) (ρ : ℝ) :
    Integrable (fun ω : S2 => f (ρ • (ω : E3))) σ :=
  (by fun_prop : Continuous fun ω : S2 => f (ρ • (ω : E3))).integrable_of_hasCompactSupport
    (HasCompactSupport.of_compactSpace _)

lemma avg_mono {f : E3 → ℝ} (hf : Continuous f) {ρ C : ℝ}
    (h : ∀ ω : S2, f (ρ • (ω : E3)) ≤ C) : avg f ρ ≤ C := by
  have h1 : ∫ ω : S2, f (ρ • (ω : E3)) ∂σ ≤ ∫ _ : S2, C ∂σ :=
    integral_mono (avg_int hf ρ) (integrable_const _) h
  rw [integral_const, σ_univ, smul_eq_mul] at h1
  calc avg f ρ ≤ (4 * π)⁻¹ * (4 * π * C) := by unfold avg; gcongr
    _ = C := by field_simp

lemma avg_abs {f : E3 → ℝ} {C : ℝ} (h : ∀ x, |f x| ≤ C) (ρ : ℝ) :
    |avg f ρ| ≤ C := by
  have h1 := norm_integral_le_of_norm_le_const (μ := σ) (C := C) (f := fun ω : S2 => f (ρ • (ω : E3)))
    (Filter.Eventually.of_forall fun ω => h _)
  rw [σ_univ, Real.norm_eq_abs] at h1
  rw [avg, abs_mul, abs_of_pos (by positivity : 0 < (4 * π)⁻¹)]
  calc _ ≤ (4 * π)⁻¹ * (C * (4 * π)) := by gcongr
    _ = C := by field_simp

lemma avg_continuous {f : E3 → ℝ} (hf : Continuous f) {C : ℝ} (h : ∀ x, |f x| ≤ C) :
    Continuous (avg f) := by
  unfold avg
  refine continuous_const.mul ?_
  exact continuous_of_dominated (bound := fun _ => C)
    (fun ρ => (by fun_prop : Continuous fun ω : S2 => f (ρ • (ω : E3))).aestronglyMeasurable)
    (fun ρ => Filter.Eventually.of_forall fun ω => h _) (integrable_const _)
    (Filter.Eventually.of_forall fun ω => by fun_prop)

/-- Pairing of the radial average with a weight. -/
noncomputable def T (f : E3 → ℝ) (m : ℝ → ℝ) : ℝ := ∫ ρ in Ioi (0:ℝ), m ρ * avg f ρ

lemma avg_tendsto {F : ℝ → E3 → ℝ} {f : E3 → ℝ} {C : ℝ}
    (hF : ∀ᶠ c in Filter.atTop, Continuous (F c) ∧ ∀ x, |F c x| ≤ C)
    (h : ∀ x, Filter.Tendsto (fun c => F c x) Filter.atTop (nhds (f x))) (ρ : ℝ) :
    Filter.Tendsto (fun c => avg (F c) ρ) Filter.atTop (nhds (avg f ρ)) := by
  unfold avg
  refine Filter.Tendsto.const_mul _ ?_
  refine tendsto_integral_filter_of_dominated_convergence (fun _ => C) ?_ ?_ (integrable_const _) ?_
  · filter_upwards [hF] with c hc
    have := hc.1
    exact (by fun_prop : Continuous fun ω : S2 => F c (ρ • (ω : E3))).aestronglyMeasurable
  · filter_upwards [hF] with c hc
    exact Filter.Eventually.of_forall fun ω => hc.2 _
  · exact Filter.Eventually.of_forall fun ω => h _

lemma T_tendsto {F : ℝ → E3 → ℝ} {f : E3 → ℝ} {C : ℝ}
    (hF : ∀ᶠ c in Filter.atTop, Continuous (F c) ∧ ∀ x, |F c x| ≤ C)
    (h : ∀ x, Filter.Tendsto (fun c => F c x) Filter.atTop (nhds (f x))) {m : ℝ → ℝ}
    (hm : IntegrableOn m (Ioi 0)) :
    Filter.Tendsto (fun c => T (F c) m) Filter.atTop (nhds (T f m)) := by
  unfold T
  refine tendsto_integral_filter_of_dominated_convergence (fun ρ => ‖m ρ‖ * C) ?_ ?_
    (hm.norm.mul_const C) ?_
  · filter_upwards [hF] with c hc
    exact hm.aestronglyMeasurable.mul (avg_continuous hc.1 hc.2).aestronglyMeasurable
  · filter_upwards [hF] with c hc
    refine Filter.Eventually.of_forall fun ρ => ?_
    rw [norm_mul]; gcongr; exact avg_abs hc.2 ρ
  · exact Filter.Eventually.of_forall fun ρ => (avg_tendsto hF h ρ).const_mul _

/-! ### Transforms of nonnegative densities -/

lemma ae_ne_zero : ∀ᵐ w : E3, w ≠ 0 := by simp [ae_iff, measure_singleton]

/-- `∫ g(w) cos(2π⟪v, w⟫) dw`. -/
noncomputable def tr (g : E3 → ℝ) (v : E3) : ℝ := ∫ w, g w * cos (2 * π * ⟪v, w⟫)

lemma tr_continuous {g : E3 → ℝ} (hg : Integrable g) : Continuous (tr g) := by
  unfold tr
  refine continuous_of_dominated (bound := fun w => ‖g w‖) (fun v => ?_) (fun v => ?_) hg.norm ?_
  · exact hg.aestronglyMeasurable.mul
      (by fun_prop : Continuous fun w : E3 => cos (2 * π * ⟪v, w⟫)).aestronglyMeasurable
  · refine Filter.Eventually.of_forall fun w => ?_
    rw [norm_mul]
    exact mul_le_of_le_one_right (norm_nonneg _) (by simpa using abs_cos_le_one _)
  · exact Filter.Eventually.of_forall fun w => by fun_prop

lemma tr_zero (g : E3 → ℝ) : tr g 0 = ∫ w, g w := by simp [tr]

lemma tr_abs {g : E3 → ℝ} (hg : Integrable g) (h0 : ∀ w, 0 ≤ g w) (v : E3) :
    |tr g v| ≤ tr g 0 := by
  rw [tr_zero]
  refine norm_integral_le_of_norm_le (f := fun w => g w * cos (2 * π * ⟪v, w⟫)) hg (Filter.Eventually.of_forall fun w => ?_)
  rw [norm_mul, Real.norm_of_nonneg (h0 w)]
  exact mul_le_of_le_one_right (h0 w) (by simpa using abs_cos_le_one _)

lemma avg_tr {g : E3 → ℝ} (hg : Integrable g) {ρ : ℝ} (hρ : 0 ≤ ρ) :
    avg (tr g) ρ = ∫ w, g w * sinc (ρ * (2 * π * ‖w‖)) := by
  rcases hρ.eq_or_lt with rfl | hρ
  · rw [avg_zero, tr_zero]; simp
  have hint : Integrable (Function.uncurry fun (ω : S2) (w : E3) =>
      g w * cos (2 * π * ⟪ρ • (ω : E3), w⟫)) (σ.prod volume) := by
    have h1 : Integrable (fun p : S2 × E3 => g p.2) (σ.prod volume) := hg.comp_snd σ
    refine h1.mul_bdd (c := 1) ?_ (Filter.Eventually.of_forall fun p => by
      simpa using abs_cos_le_one _)
    exact (by fun_prop : Continuous fun p : S2 × E3 =>
      cos (2 * π * ⟪ρ • (p.1 : E3), p.2⟫)).aestronglyMeasurable
  unfold avg tr
  rw [integral_integral_swap hint, ← integral_const_mul]
  refine integral_congr_ae ?_
  filter_upwards [ae_ne_zero] with w hw
  rw [integral_const_mul]
  have h2 : ∫ ω : S2, cos (2 * π * ⟪ρ • (ω : E3), w⟫) ∂σ = sph ((2 * π) • w) ρ := by
    unfold sph; congr 1; ext ω; rw [inner_smul_right (𝕜 := ℝ)]
  rw [h2, sph_eq (smul_ne_zero (by positivity) hw) hρ, norm_smul, Real.norm_of_nonneg (by positivity)]
  field_simp

lemma T_tr {g : E3 → ℝ} (hg : Integrable g) {m : ℝ → ℝ} (hm : IntegrableOn m (Ioi 0)) :
    T (tr g) m = ∫ w, g w * ∫ ρ in Ioi (0:ℝ), m ρ * sinc (ρ * (2 * π * ‖w‖)) := by
  have h1 : T (tr g) m = ∫ ρ in Ioi (0:ℝ), ∫ w, m ρ * (g w * sinc (ρ * (2 * π * ‖w‖))) := by
    unfold T
    refine setIntegral_congr_fun measurableSet_Ioi fun ρ hρ => ?_
    rw [avg_tr hg (le_of_lt hρ), integral_const_mul]
  have hint : Integrable (Function.uncurry fun (ρ : ℝ) (w : E3) =>
      m ρ * (g w * sinc (ρ * (2 * π * ‖w‖)))) ((volume.restrict (Ioi 0)).prod volume) := by
    have h1 : Integrable (fun p : ℝ × E3 => m p.1 * g p.2 * sinc (p.1 * (2 * π * ‖p.2‖)))
        ((volume.restrict (Ioi 0)).prod volume) := by
      refine (Integrable.mul_prod hm hg).mul_bdd (c := 1) ?_
        (Filter.Eventually.of_forall fun p => abs_sinc_le_one _)
      exact (continuous_sinc.comp (by fun_prop : Continuous fun p : ℝ × E3 =>
        p.1 * (2 * π * ‖p.2‖))).aestronglyMeasurable
    refine h1.congr (Filter.Eventually.of_forall fun p => ?_)
    simp only [Function.uncurry]; ring
  rw [h1, integral_integral_swap hint]
  congr 1; ext w
  rw [← integral_const_mul]
  congr 1; ext ρ; ring

/-! ### The two weights -/

/-- `ρ² e^{-δρ}`. -/
noncomputable def mE (δ ρ : ℝ) : ℝ := ρ ^ 2 * exp (-(δ * ρ))

lemma mE_int {δ : ℝ} (hδ : 0 < δ) : IntegrableOn (mE δ) (Ioi 0) := by
  have h := (integrableOn_Ioi_comp_mul_left_iff (fun k : ℝ => k ^ 2 * exp (-k)) 0 hδ).2
    (by simpa using int_pow_exp 2)
  have h2 : IntegrableOn (fun ρ => (δ ^ 2)⁻¹ * ((δ * ρ) ^ 2 * exp (-(δ * ρ)))) (Ioi 0) :=
    Integrable.const_mul h _
  refine h2.congr_fun (fun ρ _ => ?_) measurableSet_Ioi
  simp only [mE]; field_simp

lemma mE_sinc {δ k : ℝ} (hδ : 0 < δ) (hk : 0 < k) :
    0 ≤ ∫ ρ in Ioi (0:ℝ), mE δ ρ * sinc (ρ * k) := by
  have h1 : ∫ ρ in Ioi (0:ℝ), mE δ ρ * sinc (ρ * k)
      = ∫ ρ in Ioi (0:ℝ), (k * δ)⁻¹ * ((δ * ρ) ^ 1 * exp (-(δ * ρ)) * sin (k / δ * (δ * ρ))) := by
    refine setIntegral_congr_fun measurableSet_Ioi fun ρ hρ => ?_
    have hρ : 0 < ρ := hρ
    simp only [mE]
    rw [sinc_of_ne_zero (by positivity), show k / δ * (δ * ρ) = ρ * k by field_simp]
    field_simp
  rw [h1, integral_const_mul,
    integral_comp_mul_left_Ioi (fun s => s ^ 1 * exp (-s) * sin (k / δ * s)) 0 hδ, mul_zero]
  have h2 : 0 ≤ Js (k / δ) 1 := by
    have h := (closed (k / δ) 1).2
    simp [SC, fact, add, smul] at h
    have hp : (0:ℝ) < (1 + (k / δ) ^ 2) ^ (1 + 1) := by positivity
    have : 0 ≤ Js (k / δ) 1 * (1 + (k / δ) ^ 2) ^ (1 + 1) := by
      rw [h]; positivity
    exact nonneg_of_mul_nonneg_left this hp
  unfold Js at h2
  exact mul_nonneg (by positivity) (smul_nonneg (by positivity) h2)

/-- `ρ²` on `(0, 6]`. -/
noncomputable def m6 (ρ : ℝ) : ℝ := (Iic (6:ℝ)).indicator (fun ρ => ρ ^ 2) ρ

lemma m6_eq (f : ℝ → ℝ) : ∫ ρ in Ioi (0:ℝ), m6 ρ * f ρ = ∫ ρ in (0:ℝ)..6, ρ ^ 2 * f ρ := by
  rw [intervalIntegral.integral_of_le (by norm_num), ← Ioi_inter_Iic, inter_comm,
    ← Measure.restrict_restrict measurableSet_Iic, ← integral_indicator measurableSet_Iic]
  congr 1; ext ρ
  by_cases h : ρ ∈ Iic (6:ℝ) <;> simp only [m6, indicator, h, ite_true, ite_false, zero_mul]

lemma m6_int : IntegrableOn m6 (Ioi 0) := by
  unfold m6 IntegrableOn
  rw [integrable_indicator_iff measurableSet_Iic, IntegrableOn, Measure.restrict_restrict
    measurableSet_Iic, inter_comm, Ioi_inter_Iic]
  exact ((by fun_prop : Continuous fun ρ : ℝ => ρ ^ 2).integrableOn_Icc).mono_set Ioc_subset_Icc_self

lemma m6_sinc {k : ℝ} (hk : 0 < k) :
    ∫ ρ in Ioi (0:ℝ), m6 ρ * sinc (ρ * k) = (sin (6 * k) - 6 * k * cos (6 * k)) / k ^ 3 := by
  rw [m6_eq]
  have h1 : ∫ ρ in (0:ℝ)..6, ρ ^ 2 * sinc (ρ * k) = ∫ ρ in (0:ℝ)..6, ρ * sin (ρ * k) / k := by
    refine intervalIntegral.integral_congr fun ρ _ => ?_
    by_cases h : ρ = 0
    · simp [h]
    · rw [sinc_of_ne_zero (by positivity)]; field_simp
  rw [h1]
  have hd : ∀ ρ ∈ uIcc (0:ℝ) 6, HasDerivAt
      (fun ρ => (sin (ρ * k) - ρ * k * cos (ρ * k)) / k ^ 3) (ρ * sin (ρ * k) / k) ρ := by
    intro ρ _
    have e : HasDerivAt (fun ρ : ℝ => ρ * k) k ρ := by simpa using (hasDerivAt_id ρ).mul_const k
    convert (e.sin.sub (e.mul e.cos)).div_const (k ^ 3) using 1
    field_simp; ring
  rw [intervalIntegral.integral_eq_sub_of_hasDerivAt hd
    ((by fun_prop : Continuous fun ρ : ℝ => ρ * sin (ρ * k) / k).intervalIntegrable _ _)]
  simp

end LJ

end

section
/- Source module LJLean.TwoPoint -/



/-! From a nonnegative transform to an upper limit for the two-point method. -/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

open LJ.Dual (Shell Phi)

/-- Pairing of `f` with the dual measure
`δ₀ + ∑ (A n / q²) σ_{n/q} - (D / 4πq) 1_{|x| < 6} dx`. -/
noncomputable def pair (D : ℤ) (S : List Shell) (f : E3 → ℝ) : ℝ :=
  f 0 + (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * avg f (s.n / Dual.q)).sum
    - (D / Dual.q) * T f m6

/-- The inequalities used on a positive definite function. -/
def Adm (D : ℤ) (S : List Shell) (f : E3 → ℝ) : Prop :=
  0 ≤ pair D S f ∧ ∀ δ, 0 < δ → 0 ≤ T f (mE δ)

lemma tendsto_list_sum {ι : Type*} (S : List ι) {l : Filter ℝ} {F : ℝ → ι → ℝ} {G : ι → ℝ}
    (h : ∀ s ∈ S, Filter.Tendsto (fun c => F c s) l (nhds (G s))) :
    Filter.Tendsto (fun c => (S.map (F c)).sum) l (nhds (S.map G).sum) := by
  induction S with
  | nil => simpa using tendsto_const_nhds
  | cons s S ih =>
    simp only [List.map_cons, List.sum_cons]
    exact (h s (by simp)).add (ih fun t ht => h t (by simp [ht]))

lemma Adm.lim {D : ℤ} {S : List Shell} {F : ℝ → E3 → ℝ} {f : E3 → ℝ} {C : ℝ}
    (hF : ∀ᶠ c in Filter.atTop, Continuous (F c) ∧ ∀ x, |F c x| ≤ C)
    (h : ∀ x, Filter.Tendsto (fun c => F c x) Filter.atTop (nhds (f x)))
    (hA : ∀ᶠ c in Filter.atTop, Adm D S (F c)) : Adm D S f := by
  constructor
  · have h1 : Filter.Tendsto (fun c => pair D S (F c)) Filter.atTop (nhds (pair D S f)) := by
      unfold pair
      exact ((h 0).add (tendsto_list_sum S fun s _ => (avg_tendsto hF h _).const_mul _)).sub
        ((T_tendsto hF h m6_int).const_mul _)
    exact ge_of_tendsto h1 (hA.mono fun c hc => hc.1)
  · intro δ hδ
    exact ge_of_tendsto (T_tendsto hF h (mE_int hδ)) (hA.mono fun c hc => hc.2 δ hδ)

lemma sum_nonneg_radius {S : List Shell} (hS : ∀ s ∈ S, Dual.ShellOK s) {k : ℝ} (hk : 0 < k) :
    (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * sinc (s.n / Dual.q * k)).sum
      = (S.map fun s => (s.A / Dual.q : ℝ) * sin (8 * k * (s.n / Dual.Q : ℝ))).sum / k := by
  have hq : (0:ℝ) < Dual.q := by norm_num [Dual.q]
  have hQ : (Dual.Q:ℝ) = 8 * Dual.q := by norm_num [Dual.Q, Dual.q]
  rw [div_eq_mul_inv, ← List.sum_map_mul_right]
  congr 1
  refine List.map_congr_left fun s hs => ?_
  have hn : (0:ℝ) ≤ s.n := by exact_mod_cast (hS s hs).2.1
  have e : 8 * k * (s.n / Dual.Q : ℝ) = s.n / Dual.q * k := by rw [hQ]; field_simp
  rw [e]
  rcases hn.eq_or_lt with h0 | h0
  · rw [← h0]; simp
  · rw [sinc_of_ne_zero (by positivity)]; field_simp

/-- Transforms of nonnegative integrable densities satisfy the inequalities. -/
lemma Adm.tr {D : ℤ} {S : List Shell} (hS : ∀ s ∈ S, Dual.ShellOK s)
    (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ Phi D S κ) {g : E3 → ℝ} (hg : Integrable g) (h0 : ∀ w, 0 ≤ g w) :
    Adm D S (tr g) := by
  have hq : (0:ℝ) < Dual.q := by norm_num [Dual.q]
  constructor
  · have i1 : ∀ s : ℝ, Integrable fun w : E3 => g w * sinc (s * (2 * π * ‖w‖)) := fun s =>
      hg.mul_bdd (c := 1) (continuous_sinc.comp (by fun_prop :
        Continuous fun w : E3 => s * (2 * π * ‖w‖))).aestronglyMeasurable
        (Filter.Eventually.of_forall fun w => abs_sinc_le_one _)
    have hsum : ∀ L : List Shell, (∀ s ∈ L, Dual.ShellOK s) →
        Integrable (fun w => g w * (L.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
          * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum) ∧
        (L.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * avg (LJ.tr g) (s.n / Dual.q)).sum
        = ∫ w, g w * (L.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
          * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum := by
      intro L hL
      induction L with
      | nil => simp
      | cons s L ih =>
        obtain ⟨j1, j2⟩ := ih fun t ht => hL t (by simp [ht])
        have hn : (0:ℝ) ≤ s.n := by exact_mod_cast (hL s (by simp)).2.1
        have j3 := (i1 (s.n / Dual.q)).const_mul (s.A * s.n / Dual.q ^ 2 : ℝ)
        have e : (fun w => g w * ((s :: L).map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
              * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum)
            = fun w => (s.A * s.n / Dual.q ^ 2 : ℝ) * (g w * sinc (s.n / Dual.q * (2 * π * ‖w‖)))
              + g w * (L.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
              * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum := by
          ext w; simp only [List.map_cons, List.sum_cons]; ring
        rw [e]
        refine ⟨j3.add j1, ?_⟩
        rw [integral_add j3 j1, ← j2, integral_const_mul, ← avg_tr hg (by positivity)]
        simp only [List.map_cons, List.sum_cons]
    obtain ⟨j1, j2⟩ := hsum S hS
    have j4 : Integrable fun w : E3 => g w * ∫ ρ in Ioi (0:ℝ), m6 ρ * sinc (ρ * (2 * π * ‖w‖)) := by
      refine hg.mul_bdd (c := ∫ ρ in Ioi (0:ℝ), ‖m6 ρ‖) ?_ (Filter.Eventually.of_forall fun w => ?_)
      · refine Continuous.aestronglyMeasurable ?_
        refine continuous_of_dominated (bound := fun ρ => ‖m6 ρ‖) (fun w => ?_) (fun w => ?_)
          m6_int.norm ?_
        · exact m6_int.aestronglyMeasurable.mul (continuous_sinc.comp (by fun_prop :
            Continuous fun ρ : ℝ => ρ * (2 * π * ‖w‖))).aestronglyMeasurable
        · refine Filter.Eventually.of_forall fun ρ => ?_
          rw [norm_mul]
          exact mul_le_of_le_one_right (norm_nonneg _) (abs_sinc_le_one _)
        · exact Filter.Eventually.of_forall fun ρ => continuous_const.mul
            (continuous_sinc.comp (by fun_prop))
      · refine norm_integral_le_of_norm_le (f := fun ρ => m6 ρ * sinc (ρ * (2 * π * ‖w‖)))
          m6_int.norm (Filter.Eventually.of_forall fun ρ => ?_)
        rw [norm_mul]
        exact mul_le_of_le_one_right (norm_nonneg _) (abs_sinc_le_one _)
    have j5 : Integrable fun w => g w + g w * (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
        * sinc (s.n / Dual.q * (2 * π * ‖w‖))).sum := hg.add j1
    unfold pair
    rw [tr_zero, j2, T_tr hg m6_int, ← integral_const_mul, ← integral_add hg j1,
      ← integral_sub j5 (j4.const_mul _)]
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with w hw
    have hk : 0 < 2 * π * ‖w‖ := by have := norm_pos_iff.2 hw; positivity
    simp only [Pi.zero_apply]
    rw [m6_sinc hk, sum_nonneg_radius hS hk]
    set k := 2 * π * ‖w‖
    have hp := hP (8 * k) (by positivity)
    unfold Phi at hp
    set s1 := (S.map fun s => (s.A / Dual.q : ℝ) * sin (8 * k * (s.n / Dual.Q : ℝ))).sum
    have e6 : 8 * k * ((6 * Dual.q : ℤ) / Dual.Q : ℝ) = 6 * k := by
      norm_num [Dual.Q, Dual.q]; ring
    rw [e6] at hp
    have : g w + g w * (s1 / k) - D / Dual.q * (g w * ((sin (6 * k) - 6 * k * cos (6 * k)) / k ^ 3))
        = g w * (((8 * k) ^ 3 + 8 * (8 * k) ^ 2 * s1 - 512 * (D / Dual.q) * sin (6 * k)
          + 384 * (D / Dual.q) * (8 * k) * cos (6 * k)) / (512 * k ^ 3)) := by
      field_simp; ring
    rw [this]
    exact mul_nonneg (h0 w) (div_nonneg hp (by positivity))
  · intro δ hδ
    rw [T_tr hg (mE_int hδ)]
    refine integral_nonneg_of_ae ?_
    filter_upwards [ae_ne_zero] with w hw
    have hk : 0 < 2 * π * ‖w‖ := by have := norm_pos_iff.2 hw; positivity
    exact mul_nonneg (h0 w) (mE_sinc hδ hk)

/-- Continuous even positive definite functions satisfy the inequalities. -/
lemma Adm.pd {D : ℤ} {S : List Shell} (hS : ∀ s ∈ S, Dual.ShellOK s)
    (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ Phi D S κ) {H : E3 → ℝ} (h : IsPD H) (hc : Continuous H)
    (he : ∀ x, H (-x) = H x) : Adm D S H := by
  -- the function with a Gaussian factor
  have step : ∀ ε : ℝ, 0 < ε → Adm D S fun x => H x * exp (-ε * ‖x‖ ^ 2) := by
    intro ε hε
    set f : E3 → ℝ := fun x => H x * exp (-ε * ‖x‖ ^ 2) with hf
    have hfc : Continuous f := by fun_prop
    have hfi : Integrable f := (gauss_int hε).bdd_mul (c := H 0) hc.aestronglyMeasurable
      (Filter.Eventually.of_forall fun x => h.abs_le he x)
    have hfe : ∀ x, f (-x) = f x := fun x => by simp [hf, he]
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
    refine Adm.lim (F := fun c => LJ.tr fun w => exp (-c⁻¹ * ‖w‖ ^ 2) * G w) (C := f 0 + 1) ?_ hlim ?_
    · filter_upwards [Filter.Ioi_mem_atTop 0, (hlim 0).eventually (gt_mem_nhds (lt_add_one (f 0)))]
        with c hc1 hc2
      exact ⟨tr_continuous (hgi c hc1), fun x => (tr_abs (hgi c hc1) (hg0 c) x).trans hc2.le⟩
    · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc1
      exact Adm.tr hS hP (hgi c hc1) (hg0 c)
  refine Adm.lim (F := fun c x => H x * exp (-c⁻¹ * ‖x‖ ^ 2)) (C := H 0) ?_ ?_ ?_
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

/-- `∫_6^∞ ρ² (a ρ⁻¹² - 2 b ρ⁻⁶) dρ`, with integrability. -/
lemma tail_integral (a b : ℝ) :
    IntegrableOn (fun ρ : ℝ => ρ ^ 2 * (a / ρ ^ 12 - 2 * b / ρ ^ 6)) (Ioi 6) ∧
    ∫ ρ in Ioi (6:ℝ), ρ ^ 2 * (a / ρ ^ 12 - 2 * b / ρ ^ 6) = a / (9 * 6 ^ 9) - 2 * b / (3 * 6 ^ 3) := by
  have h1 : IntegrableOn (fun ρ : ℝ => ρ ^ (-10 : ℝ)) (Ioi 6) :=
    integrableOn_Ioi_rpow_of_lt (by norm_num) (by norm_num)
  have h2 : IntegrableOn (fun ρ : ℝ => ρ ^ (-4 : ℝ)) (Ioi 6) :=
    integrableOn_Ioi_rpow_of_lt (by norm_num) (by norm_num)
  have e : EqOn (fun ρ : ℝ => a * ρ ^ (-10 : ℝ) - 2 * b * ρ ^ (-4 : ℝ))
      (fun ρ : ℝ => ρ ^ 2 * (a / ρ ^ 12 - 2 * b / ρ ^ 6)) (Ioi 6) := by
    intro ρ hρ
    have h0 : (0:ℝ) < ρ := lt_trans (by norm_num) hρ
    simp only
    rw [rpow_neg h0.le, rpow_neg h0.le,
      show (10:ℝ) = ((10:ℕ):ℝ) by norm_num, show (4:ℝ) = ((4:ℕ):ℝ) by norm_num, rpow_natCast,
      rpow_natCast]
    field_simp
  have h3 := (h1.const_mul a).sub (h2.const_mul (2 * b))
  refine ⟨IntegrableOn.congr_fun h3 e measurableSet_Ioi, ?_⟩
  rw [← setIntegral_congr_fun measurableSet_Ioi e,
    integral_sub (h1.const_mul a) (h2.const_mul (2 * b)), integral_const_mul, integral_const_mul,
    integral_Ioi_rpow_of_lt (by norm_num) (by norm_num),
    integral_Ioi_rpow_of_lt (by norm_num) (by norm_num)]
  norm_num
  ring

/-- **Upper limit from a dual certificate.** `a = c⁻¹²`, `b = c⁻⁶` in the application. -/
theorem dual_limit {D : ℤ} (hD : 0 ≤ D) {S : List Shell} (hS : ∀ s ∈ S, Dual.ShellOK s)
    (hn : ∀ s ∈ S, 0 < s.n) (hP : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ Phi D S κ) {a b : ℝ} {H : E3 → ℝ}
    (h : IsPD H) (hc : Continuous H)
    (hV : ∀ x, x ≠ 0 → H x ≤ a / ‖x‖ ^ 12 - 2 * b / ‖x‖ ^ 6) :
    0 ≤ H 0 + (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
        * (a / (s.n / Dual.q : ℝ) ^ 12 - 2 * b / (s.n / Dual.q : ℝ) ^ 6)).sum
      + (D / Dual.q) * (a / (9 * 6 ^ 9) - 2 * b / (3 * 6 ^ 3)) := by
  have hq : (0:ℝ) < Dual.q := by norm_num [Dual.q]
  have hD' : (0:ℝ) ≤ D := by exact_mod_cast hD
  set v : ℝ → ℝ := fun ρ => a / ρ ^ 12 - 2 * b / ρ ^ 6 with hv
  set f := IsPD.ev H with hf
  have fpd := h.ev_pd
  have fc : Continuous f := by unfold f IsPD.ev; fun_prop
  have fe : ∀ x, f (-x) = f x := IsPD.ev_neg
  have fb := fpd.abs_le fe
  obtain ⟨p1, p2⟩ := Adm.pd hS hP fpd fc fe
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
    simp only [f, IsPD.ev, hv]; linarith
  have avc := avg_continuous fc fb
  have avb := avg_abs fb
  obtain ⟨t1, t2⟩ := tail_integral a b
  -- split the exponential weight at `6`
  have hB : 0 ≤ T f m6 + ∫ ρ in Ioi (6:ℝ), ρ ^ 2 * v ρ := by
    have q1 : ∀ c : ℝ, 0 < c → 0 ≤ (∫ ρ in Ioi (0:ℝ), m6 ρ * (exp (-(c⁻¹ * ρ)) * avg f ρ))
        + ∫ ρ in Ioi (6:ℝ), exp (-(c⁻¹ * ρ)) * (ρ ^ 2 * v ρ) := by
      intro c hc0
      have hδ := inv_pos.2 hc0
      have r1 := p2 _ hδ
      have i0 : IntegrableOn (fun ρ => mE c⁻¹ ρ * avg f ρ) (Ioi 0) :=
        Integrable.mul_bdd (mE_int hδ) avc.aestronglyMeasurable (Filter.Eventually.of_forall avb)
      unfold T at r1
      rw [← Ioc_union_Ioi_eq_Ioi (by norm_num : (0:ℝ) ≤ 6),
        setIntegral_union (Ioc_disjoint_Ioi le_rfl) measurableSet_Ioi
          (i0.mono_set Ioc_subset_Ioi_self) (i0.mono_set (Ioi_subset_Ioi (by norm_num)))] at r1
      rw [m6_eq (fun ρ => exp (-(c⁻¹ * ρ)) * avg f ρ), intervalIntegral.integral_of_le (by norm_num)]
      have r2 : ∫ ρ in Ioc (0:ℝ) 6, mE c⁻¹ ρ * avg f ρ
          = ∫ ρ in Ioc (0:ℝ) 6, ρ ^ 2 * (exp (-(c⁻¹ * ρ)) * avg f ρ) := by
        congr 1; ext ρ; simp only [mE]; ring
      have r3 : ∫ ρ in Ioi (6:ℝ), mE c⁻¹ ρ * avg f ρ
          ≤ ∫ ρ in Ioi (6:ℝ), exp (-(c⁻¹ * ρ)) * (ρ ^ 2 * v ρ) := by
        refine setIntegral_mono_on (i0.mono_set (Ioi_subset_Ioi (by norm_num))) ?_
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
      linarith
    have l0 : ∀ ρ : ℝ, Filter.Tendsto (fun c : ℝ => exp (-(c⁻¹ * ρ))) Filter.atTop (nhds 1) := by
      intro ρ
      have : Filter.Tendsto (fun c : ℝ => exp (-(c⁻¹ * ρ))) Filter.atTop
          (nhds (exp (-(0 * ρ)))) :=
        (continuous_exp.tendsto _).comp ((tendsto_inv_atTop_zero.mul_const _).neg)
      simpa using this
    have hexp : ∀ c ρ : ℝ, 0 < c → 0 < ρ → ‖exp (-(c⁻¹ * ρ))‖ ≤ 1 := by
      intro c ρ hc0 hρ
      rw [Real.norm_eq_abs, abs_exp, exp_le_one_iff]
      exact neg_nonpos.2 (by positivity)
    have l1 : Filter.Tendsto (fun c : ℝ => ∫ ρ in Ioi (0:ℝ), m6 ρ * (exp (-(c⁻¹ * ρ)) * avg f ρ))
        Filter.atTop (nhds (∫ ρ in Ioi (0:ℝ), m6 ρ * avg f ρ)) := by
      refine tendsto_integral_filter_of_dominated_convergence (fun ρ => ‖m6 ρ‖ * f 0) ?_ ?_
        (m6_int.norm.mul_const _) ?_
      · exact Filter.Eventually.of_forall fun c => m6_int.aestronglyMeasurable.mul
          (by fun_prop : Continuous fun ρ : ℝ => exp (-(c⁻¹ * ρ)) * avg f ρ).aestronglyMeasurable
      · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc0
        filter_upwards [ae_restrict_mem measurableSet_Ioi] with ρ hρ
        rw [norm_mul, norm_mul]
        gcongr
        calc _ ≤ 1 * f 0 := mul_le_mul (hexp c ρ hc0 hρ) (avb ρ) (abs_nonneg _) zero_le_one
          _ = _ := one_mul _
      · refine Filter.Eventually.of_forall fun ρ => ?_
        simpa using ((l0 ρ).mul_const (avg f ρ)).const_mul (m6 ρ)
    have l2 : Filter.Tendsto (fun c : ℝ => ∫ ρ in Ioi (6:ℝ), exp (-(c⁻¹ * ρ)) * (ρ ^ 2 * v ρ))
        Filter.atTop (nhds (∫ ρ in Ioi (6:ℝ), ρ ^ 2 * v ρ)) := by
      refine tendsto_integral_filter_of_dominated_convergence (fun ρ => ‖ρ ^ 2 * v ρ‖) ?_ ?_
        (Integrable.norm t1) ?_
      · exact Filter.Eventually.of_forall fun c =>
          (by fun_prop : Continuous fun ρ : ℝ => exp (-(c⁻¹ * ρ))).aestronglyMeasurable.mul
            t1.aestronglyMeasurable
      · filter_upwards [Filter.Ioi_mem_atTop 0] with c hc0
        filter_upwards [ae_restrict_mem measurableSet_Ioi] with ρ hρ
        rw [norm_mul]
        exact mul_le_of_le_one_left (norm_nonneg _) (hexp c ρ hc0 (lt_trans (by norm_num) hρ))
      · refine Filter.Eventually.of_forall fun ρ => ?_
        simpa using (l0 ρ).mul_const (ρ ^ 2 * v ρ)
    refine ge_of_tendsto (l1.add l2) ?_
    filter_upwards [Filter.Ioi_mem_atTop 0] with c hc0 using q1 c hc0
  rw [t2] at hB
  have hsum : (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * avg f (s.n / Dual.q)).sum
      ≤ (S.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ) * v (s.n / Dual.q)).sum := by
    refine List.sum_le_sum fun s hs => ?_
    have h1 : (0:ℝ) ≤ s.A := by exact_mod_cast (hS s hs).1
    have h2 : (0:ℝ) < s.n := by exact_mod_cast hn s hs
    exact mul_le_mul_of_nonneg_left (hav _ (by positivity)) (by positivity)
  have p3 : 0 ≤ pair D S f := p1
  unfold pair at p3
  have hf0 : f 0 = H 0 := IsPD.ev_zero
  rw [hf0] at p3
  have h9 : 0 ≤ (D / Dual.q : ℝ) * (T f m6 + (a / (9 * 6 ^ 9) - 2 * b / (3 * 6 ^ 3))) :=
    mul_nonneg (by positivity) hB
  simp only [hv] at hsum
  nlinarith

end LJ

end

section
/- Source module LJStability.Stability -/



/-!
# A lower bound for the three-dimensional Lennard-Jones energy per particle

For `V(r) = r⁻¹² - 2 r⁻⁶` and any `N` distinct points of `ℝ³`,
`∑_{i<j} V(|xᵢ - xⱼ|) ≥ -9.1773 N`.

Method: linear-programming (Cohn–Elkies, Cohn–Kumar) bound with a positive-definite minorant.
-/

open MeasureTheory Set Real
open scoped RealInnerProductSpace

namespace LJ

/-- Lennard-Jones potential, minimum `-1` at `r = 1`. -/
noncomputable def V (r : ℝ) : ℝ := 1 / r ^ 12 - 2 / r ^ 6

/-- Radial weight on the Fourier side. -/
noncomputable def W (k : ℝ) : ℝ := ev qc k * exp (-k)

lemma ev_continuous (l : List ℤ) : Continuous (ev l) := by
  induction l with
  | nil => exact continuous_const
  | cons a l ih => exact continuous_const.add (continuous_id.mul ih)

lemma W_continuous : Continuous W := by
  unfold W; exact (ev_continuous _).mul (by fun_prop)

lemma W_nonneg {k : ℝ} (hk : 0 ≤ k) : 0 ≤ W k := by
  have h : ev qc k = k ^ 2 * ev pc k := by simp [qc]; ring
  unfold W; rw [h]
  have := p_nonneg hk
  positivity

/-- `G(l, n, r) = ∑ a_j (n+j+1)! S_{n+j+2}(r²)/(1+r²)^{n+j+2}`, in integral form. -/
lemma int_list (l : List ℤ) (n : ℕ) {f : ℝ → ℝ} (hf : Continuous f) (hb : ∀ x, |f x| ≤ 1) :
    IntegrableOn (fun k : ℝ => k ^ n * ev l k * exp (-k) * f k) (Ioi 0) := by
  induction l generalizing n with
  | nil => simp
  | cons a l ih =>
    have h1 := (int_pow_exp_bdd n hf hb).const_mul (a : ℝ)
    have h2 : IntegrableOn (fun k : ℝ => (a : ℝ) * (k ^ n * exp (-k) * f k)
        + k ^ (n + 1) * ev l k * exp (-k) * f k) (Ioi 0) := Integrable.add h1 (ih (n + 1))
    refine h2.congr_fun (fun k _ => ?_) measurableSet_Ioi
    simp only [ev_cons]; ring

lemma sin_list (r : ℝ) (l : List ℤ) (n : ℕ) :
    (∫ k in Ioi 0, k ^ (n + 1) * ev l k * exp (-k) * sin (r * k)) * (1 + r ^ 2) ^ (n + l.length + 1)
      = r * ev (sumG l n) (r ^ 2) := by
  induction l generalizing n with
  | nil => simp [sumG]
  | cons a l ih =>
    have hs : ∀ m, Integrable (fun k => k ^ m * ev l k * exp (-k) * sin (r * k))
        (volume.restrict (Ioi 0)) := fun m => int_list l m (by fun_prop) fun _ => abs_sin_le_one _
    have e : ∫ k in Ioi 0, k ^ (n + 1) * ev (a :: l) k * exp (-k) * sin (r * k)
        = a * Js r (n + 1) + ∫ k in Ioi 0, k ^ (n + 1 + 1) * ev l k * exp (-k) * sin (r * k) := by
      rw [Js, ← integral_const_mul, ← integral_add ((is r (n + 1)).const_mul _) (hs _)]
      refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
      simp only [ev_cons]; ring
    have h1 := (closed r (n + 1)).2
    have h2 := ih (n + 1)
    have hp : ev [1, 1] (r ^ 2) = 1 + r ^ 2 := by simp
    rw [e, sumG]
    simp only [ev_add, ev_smul, ev_mul, ev_pow, hp, List.length_cons]
    push_cast
    have x1 : (1 + r ^ 2) ^ (n + (l.length + 1) + 1)
        = (1 + r ^ 2) ^ (n + 1 + 1) * (1 + r ^ 2) ^ l.length := by ring
    have x2 : (1 + r ^ 2) ^ (n + (l.length + 1) + 1)
        = (1 + r ^ 2) ^ (n + 1 + l.length + 1) := by ring
    rw [add_mul]
    nth_rewrite 1 [x1]
    rw [x2, h2]
    linear_combination (a : ℝ) * (1 + r ^ 2) ^ l.length * h1

lemma orig_list (l : List ℤ) (n : ℕ) :
    ∫ k in Ioi (0:ℝ), k ^ (n + 2) * ev l k * exp (-k) = orig l n := by
  induction l generalizing n with
  | nil => simp [orig]
  | cons a l ih =>
    have hs : Integrable (fun k => k ^ (n + 1 + 2) * ev l k * exp (-k))
        (volume.restrict (Ioi 0)) := by
      have h : IntegrableOn (fun k => k ^ (n + 1 + 2) * ev l k * exp (-k)) (Ioi 0) := by
        simpa using int_list l (n + 1 + 2) (f := fun _ => 1) continuous_const (by simp)
      exact h
    rw [orig]; push_cast
    rw [← ih (n + 1), ← moment0, ← integral_const_mul,
      ← integral_add ((int_pow_exp (n + 2)).const_mul _) hs]
    refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
    simp only [ev_cons]; ring

lemma W_int (m : ℕ) : IntegrableOn (fun k => k ^ m * W k) (Ioi 0) := by
  refine (int_list qc m (f := fun _ => 1) continuous_const (by simp)).congr_fun
    (fun k _ => ?_) measurableSet_Ioi
  simp only [W]; ring

/-- The positive-definite function. -/
noncomputable def H (x : E3) : ℝ := ∫ ξ : E3, W ‖ξ‖ * cos ⟪x, ξ⟫

lemma W_integrable : Integrable (fun ξ : E3 => W ‖ξ‖) := by
  rw [integrable_fun_norm_addHaar (volume : Measure E3)]
  simpa using W_int 2

lemma H_zero : H 0 = 4 * π * orig qc 0 := by
  have h := integral_fun_norm_addHaar (volume : Measure E3) W
  have hb : (volume : Measure E3).real (Metric.ball 0 1) = π * 4 / 3 := by
    simp [Measure.real, EuclideanSpace.volume_ball_fin_three]
    positivity
  have hm := orig_list qc 0
  simp only [H, inner_zero_left, cos_zero, mul_one]
  rw [h, hb]
  simp only [finrank_euclideanSpace, Fintype.card_fin, smul_eq_mul, nsmul_eq_mul]
  have : ∫ y in Ioi (0:ℝ), y ^ (3 - 1) * W y = orig qc 0 := by
    rw [← hm]
    refine integral_congr_ae (Filter.Eventually.of_forall fun k => ?_)
    simp only [W]; ring
  rw [this]; push_cast; ring

/-- The minorant inequality `g ≤ V`, with `s = 11/10`. -/
lemma H_le {x : E3} (hx : x ≠ 0) : H x ≤ 4 * π * den * V (11 / 10 * ‖x‖) := by
  have hr : 0 < ‖x‖ := norm_pos_iff.2 hx
  have h := radial_fourier W W_continuous (by simpa using W_int 1) (W_int 2) hx
  rw [H, h]
  set r := ‖x‖
  have hI : ∫ k in Ioi 0, k * sin (r * k) * W k
      = ∫ k in Ioi 0, k ^ (0 + 1) * ev qc k * exp (-k) * sin (r * k) :=
    integral_congr_ae (Filter.Eventually.of_forall fun k => by simp only [W]; ring)
  have hs := sin_list r qc 0
  rw [← hI] at hs
  set I := ∫ k in Ioi 0, k * sin (r * k) * W k
  have hQ := Q_nonneg (sq_nonneg r)
  have hp : ev [1, 1] (r ^ 2) = 1 + r ^ 2 := by simp
  simp only [bigQ, ev_add, ev_smul, ev_mul, ev_pow, hp] at hQ
  set T := ev (sumG qc 0) (r ^ 2)
  set m := qc.length + 1 with hm
  have hm' : 0 + qc.length + 1 = m := by omega
  rw [hm'] at hs
  have hP : 0 < (1 + r ^ 2) ^ m := by positivity
  have hIr : I / r * (1 + r ^ 2) ^ m = T := by
    rw [div_mul_eq_mul_div, hs]; field_simp
  have key : I / r ≤ den * V (11 / 10 * r) := by
    have e : (den * V (11 / 10 * r) - I / r) * ((1 + r ^ 2) ^ m * (11 ^ 12 * r ^ 12))
        = den * (10 ^ 12 - 2 * 10 ^ 6 * 11 ^ 6 * r ^ 6) * (1 + r ^ 2) ^ m
          - 11 ^ 12 * r ^ 12 * T := by
      rw [← hIr]
      have : (den * V (11 / 10 * r)) * (11 ^ 12 * r ^ 12)
          = den * (10 ^ 12 - 2 * 10 ^ 6 * 11 ^ 6 * r ^ 6) := by
        unfold V; field_simp
      linear_combination (1 + r ^ 2) ^ m * this
    have hq : 0 ≤ (den * V (11 / 10 * r) - I / r) * ((1 + r ^ 2) ^ m * (11 ^ 12 * r ^ 12)) := by
      rw [e]
      simp only [ev_cons, ev_nil] at hQ
      push_cast at hQ
      refine hQ.trans_eq ?_
      ring
    have := nonneg_of_mul_nonneg_left hq (by positivity)
    linarith
  calc 4 * π / r * I = 4 * π * (I / r) := by ring
    _ ≤ 4 * π * (den * V (11 / 10 * r)) := by gcongr
    _ = _ := by ring

lemma H_integrable (x : E3) : Integrable (fun ξ : E3 => W ‖ξ‖ * cos ⟪x, ξ⟫) :=
  W_integrable.mul_bdd (c := 1)
    (by fun_prop : Continuous fun ξ : E3 => cos ⟪x, ξ⟫).aestronglyMeasurable
    (Filter.Eventually.of_forall fun _ => by simpa using abs_cos_le_one _)

/-- `H` is positive definite. -/
lemma H_posdef {N : ℕ} (y : Fin N → E3) : 0 ≤ ∑ i, ∑ j, H (y i - y j) := by
  have e : ∑ i, ∑ j, H (y i - y j)
      = ∫ ξ : E3, W ‖ξ‖ * ((∑ i, cos ⟪y i, ξ⟫) ^ 2 + (∑ i, sin ⟪y i, ξ⟫) ^ 2) := by
    simp only [H]
    have h1 : ∀ i, ∑ j, ∫ ξ : E3, W ‖ξ‖ * cos ⟪y i - y j, ξ⟫
        = ∫ ξ : E3, ∑ j, W ‖ξ‖ * cos ⟪y i - y j, ξ⟫ := fun i =>
      (integral_finsetSum _ fun j _ => H_integrable (y i - y j)).symm
    simp_rw [h1]
    rw [← integral_finsetSum _ fun i _ =>
      integrable_finsetSum _ fun j _ => H_integrable (y i - y j)]
    refine integral_congr_ae (Filter.Eventually.of_forall fun ξ => ?_)
    simp only [inner_sub_left, cos_sub, ← Finset.mul_sum, Finset.sum_add_distrib, sq,
      Finset.sum_mul_sum]
  rw [e]
  exact integral_nonneg fun ξ => mul_nonneg (W_nonneg (norm_nonneg _)) (by positivity)

/-- **Main theorem.** The Lennard-Jones energy of `N` distinct points of `ℝ³` is at least
`-9.1773 N`; each pair is counted once. -/
theorem lennardJones_energy_ge {N : ℕ} (x : Fin N → E3) (hx : Function.Injective x) :
    -(91773 / 10000 : ℝ) * N ≤ ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j)) := by
  set y : Fin N → E3 := fun i => (10 / 11 : ℝ) • x i with hy
  have hden : (0:ℝ) < den := by exact_mod_cast (by decide +kernel : (0:ℤ) < den)
  have hpair : ∀ i j, i ≠ j → H (y i - y j) ≤ 4 * π * den * V (dist (x i) (x j)) := by
    intro i j hij
    have hne : y i - y j ≠ 0 := by
      rw [hy, ← smul_sub]
      exact smul_ne_zero (by norm_num) (sub_ne_zero.2 (hx.ne hij))
    have h := H_le hne
    have hn : 11 / 10 * ‖y i - y j‖ = dist (x i) (x j) := by
      rw [hy, ← smul_sub, norm_smul, dist_eq_norm, Real.norm_of_nonneg (by norm_num)]
      ring
    rwa [hn] at h
  have hdiag : ∑ i, ∑ j, H (y i - y j)
      = N * H 0 + ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H (y j - y i) := by
    rw [Finset.sum_comm]
    have : ∀ i, ∑ j, H (y j - y i) = H 0 + ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H (y j - y i) := by
      intro i
      rw [← Finset.sum_add_sum_compl ({i} : Finset (Fin N))]; simp
    simp_rw [this, Finset.sum_add_distrib]; simp
  have hoff : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H (y j - y i)
      ≤ ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), 4 * π * den * V (dist (x j) (x i)) :=
    Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j hj =>
      hpair j i (by simpa using hj)
  have hsym : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), 4 * π * den * V (dist (x j) (x i))
      = 4 * π * den * (2 * ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j))) := by
    rw [← Finset.sum_sum_Ioi_add_eq_sum_sum_off_diag
      (fun j i => 4 * π * den * V (dist (x j) (x i)))]
    simp only [Finset.mul_sum]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [dist_comm (x j) (x i)]; ring
  have hpos := H_posdef y
  rw [hdiag, H_zero] at hpos
  set E := ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j))
  have h1 : 0 ≤ 4 * π * (N * orig qc 0 + 2 * den * E) := by
    have := hoff.trans_eq hsym
    linarith
  have h2 : 0 ≤ (N:ℝ) * orig qc 0 + 2 * den * E :=
    nonneg_of_mul_nonneg_right h1 (by positivity)
  have h3 : (10000:ℝ) * orig qc 0 ≤ 2 * 91773 * den := by exact_mod_cast orig_le
  have h4 : 0 ≤ (den:ℝ) * (91773 / 10000 * N + E) := by
    nlinarith [mul_le_mul_of_nonneg_left h3 (Nat.cast_nonneg (α := ℝ) N)]
  have := nonneg_of_mul_nonneg_right h4 hden
  linarith

#print axioms lennardJones_energy_ge

end LJ

end
