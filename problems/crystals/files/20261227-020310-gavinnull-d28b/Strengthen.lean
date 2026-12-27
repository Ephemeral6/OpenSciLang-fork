import LJLean.DualMain

/-!
Added by the verifier (not part of record 5100's project). With 5100's scale
`Dual.c = 1000469/1000000` the rounded certificate has value `2 · (−8.941643688035914…)`.
The distance scale is chosen independently of the frequency certificate, so here the same
rounded shells and `D` are used with the scale `c' = 6400/6397`, giving value
`2 · (−8.941643688036178…)` and hence the ceiling `−8.941643688036` of record 7813.
`two_point_limit12` repeats `LJ.two_point_limit` (DualMain.lean) with only the scale, the
constant and the value inequality changed.
-/

open scoped RealInnerProductSpace

namespace LJ

/-- Alternative scale factor of the distances. -/
def c' : ℚ := 6400 / 6397

def term' (s : Dual.Shell) : ℚ :=
  (s.A * s.n / Dual.q ^ 2) * ((c' ^ 12)⁻¹ / (s.n / Dual.q) ^ 12 - 2 * (c' ^ 6)⁻¹ / (s.n / Dual.q) ^ 6)

def value' : ℚ :=
  (Dual.shells.map term').sum
    + (Dual.D / Dual.q) * ((c' ^ 12)⁻¹ / (9 * 6 ^ 9) - 2 * (c' ^ 6)⁻¹ / (3 * 6 ^ 3))

set_option maxRecDepth 100000 in
theorem value_le12 : value' ≤ -(2 * 8941643688036 / 10 ^ 12) := by decide +kernel

set_option maxRecDepth 100000 in
/-- Control: one unit further in the last decimal is not reached with this scale. -/
theorem value_ctl12 : ¬ value' ≤ -(2 * 8941643688037 / 10 ^ 12) := by decide +kernel

set_option maxRecDepth 100000 in
/-- Control: with 5100's own scale the twelve-decimal value is not reached. -/
theorem value_ctl_c : ¬ Dual.value ≤ -(2 * 8941643688036 / 10 ^ 12) := by decide +kernel

lemma value_real' :
    (Dual.shells.map fun s => (s.A * s.n / Dual.q ^ 2 : ℝ)
        * (((c' : ℝ) ^ 12)⁻¹ / (s.n / Dual.q : ℝ) ^ 12
          - 2 * ((c' : ℝ) ^ 6)⁻¹ / (s.n / Dual.q : ℝ) ^ 6)).sum
      + (Dual.D / Dual.q) * (((c' : ℝ) ^ 12)⁻¹ / (9 * 6 ^ 9)
        - 2 * ((c' : ℝ) ^ 6)⁻¹ / (3 * 6 ^ 3)) = (value' : ℝ) := by
  unfold value'
  rw [Rat.cast_add, Rat.cast_list_sum, List.map_map]
  congr 1
  · congr 1
    refine List.map_congr_left fun s _ => ?_
    simp only [Function.comp, term']
    push_cast; ring
  · push_cast; ring

theorem two_point_limit12 {H : E3 → ℝ} (h : IsPD H) (hc : Continuous H)
    (hV : ∀ x, x ≠ 0 → H x ≤ V ‖x‖) : -(H 0) / 2 ≤ -(8941643688036 / 10 ^ 12 : ℝ) := by
  have c0 : (0:ℝ) < c' := by norm_num [c']
  have h' : IsPD fun x => H ((c' : ℝ) • x) := by
    intro n y w
    have := h n (fun i => (c' : ℝ) • y i) w
    simpa only [← smul_sub] using this
  have key := dual_limit Dual.D_nonneg Dual.shells_ok Dual.n_pos (fun κ hκ => Dual.Phi_nonneg hκ)
    (a := ((c' : ℝ) ^ 12)⁻¹) (b := ((c' : ℝ) ^ 6)⁻¹) h' (by fun_prop) (fun x hx => by
      have hn : 0 < ‖x‖ := norm_pos_iff.2 hx
      refine (hV _ (smul_ne_zero c0.ne' hx)).trans (le_of_eq ?_)
      rw [norm_smul, Real.norm_of_nonneg c0.le, V]
      field_simp)
  rw [add_assoc, value_real', smul_zero] at key
  have hv : (value' : ℝ) ≤ -(2 * 8941643688036 / 10 ^ 12) := by
    have := (Rat.cast_le (K := ℝ)).2 value_le12
    push_cast at this; exact this
  linarith

/-- Same hypotheses as `LJ.two_point_method_limit`, twelve decimals. -/
theorem two_point_method_limit12 (H : EuclideanSpace ℝ (Fin 3) → ℝ) (hc : Continuous H)
    (hpd : ∀ (n : ℕ) (y : Fin n → EuclideanSpace ℝ (Fin 3)) (c : Fin n → ℝ),
      0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j))
    (hV : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) :
    -(H 0) / 2 ≤ -(8.941643688036 : ℝ) := by
  have := two_point_limit12 hpd hc hV
  norm_num at this ⊢
  linarith

end LJ

#print axioms LJ.two_point_method_limit12
