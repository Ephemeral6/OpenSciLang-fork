import Mathlib

/-!
# Lattice interpolation of an arbitrary positive definite function

Work on `R3 = Fin 3 → ℝ`. `I k F` interpolates `F` linearly in coordinate `k` between the
integers `⌊x k⌋` and `⌊x k⌋ + 1`; `G F = I 0 (I 1 (I 2 F))` is the trilinear interpolation of the
values of `F` on `ℤ³`.

* `I_pd`: `I k` preserves positive definiteness (real coefficients, points may coincide).
  Proof by the random shift: for `s` uniform on `[0, 1]`,
  `∫ φ(⌊a + s⌋ - ⌊b + s⌋) ds = (1 - fract(a - b)) φ⌊a - b⌋ + fract(a - b) φ(⌊a - b⌋ + 1)`.
* `G_cont`: `G F` is continuous for every `F`, with no regularity of `F`.
* `G_zero`, `G_le`: `G F 0 = F 0`, and `G F x ≤ B` whenever `F ≤ B` on the cube
  `{z | ∀ l, |z l - x l| ≤ 1}`.
-/

open MeasureTheory Set Real Filter Topology

namespace TB

abbrev R3 := Fin 3 → ℝ

/-- Positive definiteness on `R3` with real coefficients. -/
def PDR (F : R3 → ℝ) : Prop :=
  ∀ (n : ℕ) (x : Fin n → R3) (c : Fin n → ℝ), 0 ≤ ∑ i, ∑ j, c i * c j * F (x i - x j)

/-- Linear interpolation in coordinate `k` between `⌊x k⌋` and `⌊x k⌋ + 1`. -/
noncomputable def I (k : Fin 3) (F : R3 → ℝ) (x : R3) : ℝ :=
  (1 - Int.fract (x k)) * F (Function.update x k (⌊x k⌋ : ℝ))
    + Int.fract (x k) * F (Function.update x k ((⌊x k⌋ : ℝ) + 1))

/-- Trilinear interpolation of the values of `F` on `ℤ³`. -/
noncomputable def G (F : R3 → ℝ) : R3 → ℝ := I 0 (I 1 (I 2 F))

/-! ### The random shift in one dimension -/

lemma floor_diff (t u : ℝ) : ⌊t + u⌋ - ⌊t⌋ = ⌊u⌋ ∨ ⌊t + u⌋ - ⌊t⌋ = ⌊u⌋ + 1 := by
  have h1 := Int.floor_le (t + u)
  have h2 := Int.lt_floor_add_one (t + u)
  have h3 := Int.floor_le t
  have h4 := Int.lt_floor_add_one t
  have h5 := Int.floor_le u
  have h6 := Int.lt_floor_add_one u
  have a : ⌊u⌋ - 1 < ⌊t + u⌋ - ⌊t⌋ := by
    have : ((⌊u⌋ - 1 : ℤ) : ℝ) < ((⌊t + u⌋ - ⌊t⌋ : ℤ) : ℝ) := by push_cast; linarith
    exact_mod_cast this
  have b : ⌊t + u⌋ - ⌊t⌋ < ⌊u⌋ + 2 := by
    have : ((⌊t + u⌋ - ⌊t⌋ : ℤ) : ℝ) < ((⌊u⌋ + 2 : ℤ) : ℝ) := by push_cast; linarith
    exact_mod_cast this
  omega

lemma shift_integral (φ : ℤ → ℝ) (a b : ℝ) :
    IntervalIntegrable (fun s => φ (⌊a + s⌋ - ⌊b + s⌋)) volume 0 1 ∧
    ∫ s in (0:ℝ)..1, φ (⌊a + s⌋ - ⌊b + s⌋)
      = (1 - Int.fract (a - b)) * φ ⌊a - b⌋ + Int.fract (a - b) * φ (⌊a - b⌋ + 1) := by
  set u := a - b with hu
  set g : ℝ → ℝ := fun t => φ (⌊t + u⌋ - ⌊t⌋) with hg
  have hgm : Measurable g := by
    have : Measurable fun t : ℝ => (⌊t + u⌋, ⌊t⌋) :=
      (Int.measurable_floor.comp (measurable_add_const u)).prodMk Int.measurable_floor
    exact (measurable_of_countable (fun p : ℤ × ℤ => φ (p.1 - p.2))).comp this
  set C := |φ ⌊u⌋| + |φ (⌊u⌋ + 1)| with hC
  have hgb : ∀ t, ‖g t‖ ≤ ‖C‖ := by
    intro t
    have hC0 : 0 ≤ C := by positivity
    rw [Real.norm_eq_abs, Real.norm_eq_abs, abs_of_nonneg hC0]
    rcases floor_diff t u with h | h <;> simp only [hg, h, hC] <;>
      linarith [abs_nonneg (φ ⌊u⌋), abs_nonneg (φ (⌊u⌋ + 1))]
  have hgi : ∀ c d : ℝ, IntervalIntegrable g volume c d := fun c d =>
    (intervalIntegrable_const (c := C)).mono_fun hgm.aestronglyMeasurable
      (Eventually.of_forall hgb)
  have hshift : (fun s => φ (⌊a + s⌋ - ⌊b + s⌋)) = fun s => g (b + s) := by
    funext s
    simp only [hg, hu]
    congr 3
    ring
  have hper : Function.Periodic g 1 := by
    intro t
    simp only [hg]
    rw [show t + 1 + u = (t + u) + 1 by ring, Int.floor_add_one, Int.floor_add_one]
    congr 1
    ring
  have hα0 := Int.fract_nonneg u
  have hα1 := Int.fract_lt_one u
  have hnu := Int.floor_add_fract u
  set α := Int.fract u
  set n := ⌊u⌋
  have hfl0 : ∀ t : ℝ, 0 ≤ t → t < 1 → ⌊t⌋ = 0 := fun t h1 h2 => by
    rw [Int.floor_eq_iff]; push_cast; constructor <;> linarith
  have left : ∫ t in (0:ℝ)..(1 - α), g t = (1 - α) * φ n := by
    have : ∫ t in (0:ℝ)..(1 - α), g t = ∫ t in (0:ℝ)..(1 - α), φ n := by
      refine intervalIntegral.integral_congr_ae ?_
      filter_upwards [Measure.ae_ne volume (1 - α)] with t hne ht
      rw [Set.uIoc_of_le (by linarith)] at ht
      obtain ⟨ht1, ht2⟩ := ht
      have ht2' : t < 1 - α := lt_of_le_of_ne ht2 hne
      simp only [hg]
      rw [hfl0 t ht1.le (by linarith)]
      have : ⌊t + u⌋ = n := by
        rw [Int.floor_eq_iff]; constructor <;> linarith
      rw [this, sub_zero]
    rw [this, intervalIntegral.integral_const, smul_eq_mul, sub_zero]
  have right : ∫ t in (1 - α)..1, g t = α * φ (n + 1) := by
    have : ∫ t in (1 - α)..1, g t = ∫ t in (1 - α)..1, φ (n + 1) := by
      refine intervalIntegral.integral_congr_ae ?_
      filter_upwards [Measure.ae_ne volume 1] with t hne ht
      rw [Set.uIoc_of_le (by linarith)] at ht
      obtain ⟨ht1, ht2⟩ := ht
      have ht2' : t < 1 := lt_of_le_of_ne ht2 hne
      simp only [hg]
      rw [hfl0 t (by linarith) ht2']
      have : ⌊t + u⌋ = n + 1 := by
        rw [Int.floor_eq_iff]; push_cast; constructor <;> linarith
      rw [this, sub_zero]
    rw [this, intervalIntegral.integral_const, smul_eq_mul]
    ring
  refine ⟨by
    rw [hshift]
    exact (intervalIntegrable_const (c := C)).mono_fun
      (hgm.comp (measurable_const_add b)).aestronglyMeasurable
      (Eventually.of_forall fun s => hgb (b + s)), ?_⟩
  rw [hshift, intervalIntegral.integral_comp_add_left g b, add_zero, hper.intervalIntegral_add_eq b 0,
    zero_add, ← intervalIntegral.integral_add_adjacent_intervals (hgi 0 (1 - α)) (hgi (1 - α) 1),
    left, right]

/-! ### Positive definiteness -/

lemma update_sub' (x y : R3) (k : Fin 3) (a b : ℝ) :
    Function.update x k a - Function.update y k b = Function.update (x - y) k (a - b) := by
  ext l
  by_cases hl : l = k
  · subst hl; simp
  · simp [Function.update_of_ne hl]

theorem I_pd {k : Fin 3} {F : R3 → ℝ} (hF : PDR F) : PDR (I k F) := by
  intro n x c
  set f : Fin n → Fin n → ℝ → ℝ := fun i j s => c i * c j *
    F (Function.update (x i) k (⌊x i k + s⌋ : ℝ) - Function.update (x j) k (⌊x j k + s⌋ : ℝ))
    with hf
  have key : ∀ i j, IntervalIntegrable (f i j) volume 0 1 ∧
      ∫ s in (0:ℝ)..1, f i j s = c i * c j * I k F (x i - x j) := by
    intro i j
    set φ : ℤ → ℝ := fun m => F (Function.update (x i - x j) k (m : ℝ)) with hφ
    obtain ⟨h1, h2⟩ := shift_integral φ (x i k) (x j k)
    have e : f i j = fun s => c i * c j * φ (⌊x i k + s⌋ - ⌊x j k + s⌋) := by
      funext s
      simp only [hf, hφ, update_sub']
      push_cast
      rfl
    rw [e]
    refine ⟨h1.const_mul _, ?_⟩
    rw [intervalIntegral.integral_const_mul, h2]
    simp only [I, hφ, Pi.sub_apply]
    push_cast
    ring
  have hint : ∀ i, IntervalIntegrable (fun s => ∑ j, f i j s) volume 0 1 := by
    intro i
    have := IntervalIntegrable.sum Finset.univ fun j (_ : j ∈ Finset.univ) => (key i j).1
    convert this using 1
    funext s
    simp [Finset.sum_apply]
  have hsum : ∑ i, ∑ j, c i * c j * I k F (x i - x j) = ∫ s in (0:ℝ)..1, ∑ i, ∑ j, f i j s := by
    have h1 : ∫ s in (0:ℝ)..1, ∑ i, ∑ j, f i j s = ∑ i, ∫ s in (0:ℝ)..1, ∑ j, f i j s :=
      intervalIntegral.integral_finsetSum fun i _ => hint i
    rw [h1]
    refine Finset.sum_congr rfl fun i _ => ?_
    have h2 : ∫ s in (0:ℝ)..1, ∑ j, f i j s = ∑ j, ∫ s in (0:ℝ)..1, f i j s :=
      intervalIntegral.integral_finsetSum fun j _ => (key i j).1
    rw [h2]
    exact Finset.sum_congr rfl fun j _ => (key i j).2.symm
  rw [hsum]
  refine intervalIntegral.integral_nonneg zero_le_one fun s _ => ?_
  exact hF n (fun i => Function.update (x i) k (⌊x i k + s⌋ : ℝ)) c

theorem G_pd {F : R3 → ℝ} (hF : PDR F) : PDR (G F) := I_pd (I_pd (I_pd hF))

/-! ### Continuity -/

theorem I_cont {k : Fin 3} {F : R3 → ℝ}
    (hF : ∀ m : ℤ, Continuous fun x => F (Function.update x k (m : ℝ))) : Continuous (I k F) := by
  set P : ℤ → R3 → ℝ := fun n x => (1 - (x k - n)) * F (Function.update x k (n : ℝ))
    + (x k - n) * F (Function.update x k ((n : ℝ) + 1)) with hPdef
  have hk : Continuous fun x : R3 => x k := continuous_apply k
  have hP : ∀ n, Continuous (P n) := by
    intro n
    have h1 := hF n
    have h2 := hF (n + 1)
    push_cast at h2
    simp only [hPdef]
    exact ((continuous_const.sub (hk.sub continuous_const)).mul h1).add
      ((hk.sub continuous_const).mul h2)
  have hIP : ∀ (n : ℤ) (x : R3), (n : ℝ) ≤ x k → x k ≤ n + 1 → I k F x = P n x := by
    intro n x h1 h2
    rcases h2.lt_or_eq with h2 | h2
    · have hfl : ⌊x k⌋ = n := Int.floor_eq_iff.2 ⟨h1, h2⟩
      have hfr : Int.fract (x k) = x k - n := by rw [← Int.self_sub_floor, hfl]
      simp only [I, hPdef, hfl, hfr]
    · have hfl : ⌊x k⌋ = n + 1 := by
        rw [h2]; exact_mod_cast Int.floor_intCast (R := ℝ) (n + 1)
      have hfr : Int.fract (x k) = 0 := by
        rw [h2]; exact_mod_cast Int.fract_intCast (R := ℝ) (n + 1)
      simp only [I, hPdef]
      rw [hfl, hfr, h2]
      push_cast
      ring
  rw [continuous_iff_continuousAt]
  intro x0
  set n := ⌊x0 k⌋ with hn
  have hn1 : (n : ℝ) ≤ x0 k := Int.floor_le _
  have hn2 : x0 k < n + 1 := Int.lt_floor_add_one _
  have hR : ContinuousWithinAt (I k F) {x | x0 k ≤ x k} x0 := by
    have hev : I k F =ᶠ[𝓝[{x | x0 k ≤ x k}] x0] P n := by
      have : ∀ᶠ x in 𝓝 x0, x k < (n : ℝ) + 1 := (hk.tendsto x0).eventually (gt_mem_nhds hn2)
      filter_upwards [eventually_nhdsWithin_of_eventually_nhds this, self_mem_nhdsWithin]
        with x hx1 hx2
      exact hIP n x (hn1.trans hx2) hx1.le
    exact ((hP n).continuousAt.continuousWithinAt).congr_of_eventuallyEq hev
      (hIP n x0 hn1 hn2.le)
  have hL : ContinuousWithinAt (I k F) {x | x k ≤ x0 k} x0 := by
    rcases hn1.lt_or_eq with hlt | heq
    · have hev : I k F =ᶠ[𝓝[{x | x k ≤ x0 k}] x0] P n := by
        have : ∀ᶠ x in 𝓝 x0, (n : ℝ) < x k := (hk.tendsto x0).eventually (lt_mem_nhds hlt)
        filter_upwards [eventually_nhdsWithin_of_eventually_nhds this, self_mem_nhdsWithin]
          with x hx1 hx2
        exact hIP n x hx1.le (le_trans hx2 hn2.le)
      exact ((hP n).continuousAt.continuousWithinAt).congr_of_eventuallyEq hev
        (hIP n x0 hn1 hn2.le)
    · have hlt : ((n - 1 : ℤ) : ℝ) < x0 k := by push_cast; linarith
      have hev : I k F =ᶠ[𝓝[{x | x k ≤ x0 k}] x0] P (n - 1) := by
        have : ∀ᶠ x in 𝓝 x0, ((n - 1 : ℤ) : ℝ) < x k :=
          (hk.tendsto x0).eventually (lt_mem_nhds hlt)
        filter_upwards [eventually_nhdsWithin_of_eventually_nhds this, self_mem_nhdsWithin]
          with x hx1 hx2
        have hx2' : x k ≤ x0 k := hx2
        exact hIP (n - 1) x hx1.le (by push_cast; linarith)
      exact ((hP (n - 1)).continuousAt.continuousWithinAt).congr_of_eventuallyEq hev
        (hIP (n - 1) x0 hlt.le (by push_cast; linarith))
  have h := hL.union hR
  have hu : {x : R3 | x k ≤ x0 k} ∪ {x | x0 k ≤ x k} = univ := by
    ext x; simp [le_total]
  rw [hu, continuousWithinAt_univ] at h
  exact h

lemma I_upd {k j : Fin 3} (h : j ≠ k) (F : R3 → ℝ) (x : R3) (m : ℝ) :
    I k F (Function.update x j m) = I k (fun y => F (Function.update y j m)) x := by
  simp only [I, Function.update_of_ne h.symm, Function.update_comm h]

theorem G_cont (F : R3 → ℝ) : Continuous (G F) := by
  apply I_cont
  intro m0
  have e0 : (fun x => I 1 (I 2 F) (Function.update x 0 (m0 : ℝ)))
      = I 1 (fun y => I 2 F (Function.update y 0 (m0 : ℝ))) :=
    funext fun x => I_upd (by decide) _ _ _
  rw [e0]
  apply I_cont
  intro m1
  have e1 : (fun x => I 2 F (Function.update (Function.update x 1 (m1 : ℝ)) 0 (m0 : ℝ)))
      = I 2 (fun y => F (Function.update (Function.update y 1 (m1 : ℝ)) 0 (m0 : ℝ))) := by
    funext x
    rw [I_upd (by decide), I_upd (by decide)]
  rw [e1]
  apply I_cont
  intro m2
  have e2 : (fun x => F (Function.update (Function.update (Function.update x 2 (m2 : ℝ)) 1
      (m1 : ℝ)) 0 (m0 : ℝ))) = fun _ => F ![(m0 : ℝ), m1, m2] := by
    funext x
    congr 1
    ext l
    fin_cases l <;> simp
  rw [e2]
  exact continuous_const

/-! ### Value at the origin and upper bound -/

lemma I_of_zero (k : Fin 3) (F : R3 → ℝ) (x : R3) (hx : x k = 0) : I k F x = F x := by
  have e : Function.update x k 0 = x := by
    rw [← hx]; exact Function.update_eq_self k x
  simp [I, hx, e]

theorem G_zero (F : R3 → ℝ) : G F 0 = F 0 := by
  unfold G
  rw [I_of_zero 0 _ 0 rfl, I_of_zero 1 _ 0 rfl, I_of_zero 2 _ 0 rfl]

lemma I_le {k : Fin 3} {F : R3 → ℝ} {x : R3} {B : ℝ}
    (h : ∀ t : ℝ, |t - x k| ≤ 1 → F (Function.update x k t) ≤ B) : I k F x ≤ B := by
  have h0 := Int.fract_nonneg (x k)
  have h1 := Int.fract_lt_one (x k)
  have e := Int.floor_add_fract (x k)
  have ha := h (⌊x k⌋ : ℝ) (by rw [abs_le]; constructor <;> linarith)
  have hb := h ((⌊x k⌋ : ℝ) + 1) (by rw [abs_le]; constructor <;> linarith)
  unfold I
  have := mul_le_mul_of_nonneg_left ha (by linarith : (0:ℝ) ≤ 1 - Int.fract (x k))
  have := mul_le_mul_of_nonneg_left hb h0
  nlinarith

theorem G_le {F : R3 → ℝ} {x : R3} {B : ℝ}
    (h : ∀ z : R3, (∀ l, |z l - x l| ≤ 1) → F z ≤ B) : G F x ≤ B := by
  unfold G
  refine I_le fun t0 h0 => I_le fun t1 h1 => I_le fun t2 h2 => h _ fun l => ?_
  simp only [Function.update_apply] at h1 h2
  fin_cases l <;> simp_all

end TB
