import Ramp.Analysis
import Ramp.Cost
import Ramp.Transfer

/-! Relate the rational cost to the exact potential and quantifiers in dimension three. -/
namespace Ramp.Cert
open LJ LJ.Dual

lemma primal (L : List Shell) :
    (L.map fun p => primitive ((scale : ℝ)^12)⁻¹ ((scale : ℝ)^6)⁻¹ p).sum =
      ((L.map prim).sum : ℚ) := by
  rw [Rat.cast_list_sum, List.map_map]
  congr 1
  refine List.map_congr_left fun s _ => ?_
  simp only [Function.comp, primitive, prim]
  push_cast
  <;> ring

lemma cost_real :
    (S.map fun s => (s.A * s.n / q ^ 2 : ℝ)
        * (((scale : ℝ) ^ 12)⁻¹ / (s.n / q : ℝ) ^ 12
          - 2 * ((scale : ℝ) ^ 6)⁻¹ / (s.n / q : ℝ) ^ 6)).sum
      + (dBall / q) * (((scale : ℝ) ^ 12)⁻¹ / (9 * 6 ^ 9)
        - 2 * ((scale : ℝ) ^ 6)⁻¹ / (3 * 6 ^ 3))
      + (P.map fun p => primitive ((scale : ℝ)^12)⁻¹ ((scale : ℝ)^6)⁻¹ p).sum
      - (Nn.map fun p => primitive ((scale : ℝ)^12)⁻¹ ((scale : ℝ)^6)⁻¹ p).sum =
      (cost : ℝ) := by
  unfold cost
  rw [primal, primal, Rat.cast_sub, Rat.cast_add, Rat.cast_add]
  congr 3
  · rw [Rat.cast_list_sum, List.map_map]
    congr 1
    refine List.map_congr_left fun s _ => ?_
    simp only [Function.comp, term]
    push_cast
    <;> ring
  · push_cast
    <;> ring

lemma from_certificate
    (hD : 0 ≤ dBall) (hS : ∀ s ∈ S, ShellOK s) (hn : ∀ s ∈ S, 0 < s.n)
    (hv : Valid P Nn) (hp : ∀ κ : ℝ, 0 ≤ κ → 0 ≤ psi dBall S P Nn κ)
    (H : E3 → ℝ) (h : IsPD H) (hc : Continuous H)
    (hV : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6) :
    -(H 0) / 2 ≤ -(9.115897377 : ℝ) := by
  have c0 : (0:ℝ) < scale := by norm_num [scale]
  have h' : IsPD fun x => H ((scale : ℝ) • x) := by
    intro n y w
    have := h n (fun i => (scale : ℝ) • y i) w
    simpa only [← smul_sub] using this
  have key := Ramp.dual_limit hD hS hn hv hp
    (a := ((scale : ℝ) ^ 12)⁻¹) (b := ((scale : ℝ) ^ 6)⁻¹) h' (by fun_prop) (fun x hx => by
      have hx' : 0 < ‖x‖ := norm_pos_iff.2 hx
      refine (hV _ (smul_ne_zero c0.ne' hx)).trans (le_of_eq ?_)
      rw [norm_smul, Real.norm_of_nonneg c0.le]
      field_simp)
  rw [smul_zero] at key
  have hcost : (cost : ℝ) ≤ -(2 * 9115897377 / 1000000000) := by
    have t := (Rat.cast_le (K := ℝ)).2 bracket.2
    push_cast at t
    exact t
  linarith only [hcost, key, cost_real]

end Ramp.Cert

