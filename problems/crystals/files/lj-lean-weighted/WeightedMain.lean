import GroundState
import LayerSum
import Assemble
import Costs

/-!
An unconditional bound on the stability constant from the degree-96 weighted
common-centre certificate. This uses the same two-point supremum and the
same infimum over all nonempty finite configurations as GroundState.
-/
open LJ LJ.Shell Finset
namespace WC

theorem pair96 (r : ℝ) (hr : 0 < r) :
    ev (sumG (0 :: 0 :: poly96) 0) ((r / 2) ^ 2)
      ≤ den96 * (V r + Gsum rows96 (r^2) / 2^50) * (1 + (r / 2) ^ 2) ^ (poly96.length + 3) := by
  apply polyform96 hr
  have h := spatial96 ((r/2)^2) (sq_nonneg _)
  rwa [show 4 * (r/2)^2 = r^2 by ring] at h

/-- Every unordered pair is counted once. No separation assumption is made. -/
theorem energy_ge {N : ℕ} (x : Fin N → EuclideanSpace ℝ (Fin 3)) (hx : Function.Injective x) :
    -(9.109469743212 : ℝ) * N ≤
      ∑ i, ∑ j ∈ Finset.Ioi i, (1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6) := by
  have hc := layers_sum LJ.Dirs.ten_directions x rows96 rows96_good
  have hg : (∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), Gsum rows96 (dist (x i) (x j)^2) / 2^50)
      ≤ (10 * (rows96.map (fun r => (r.w:ℝ))).sum / 2^50) * N := by
    simp only [← sum_div]
    rw [div_mul_eq_mul_div]
    exact div_le_div_of_nonneg_right hc (by positivity)
  exact le_trans (mul_le_mul_of_nonneg_right (neg_le_neg cost96) (by positivity : (0:ℝ) ≤ N))
    (LJ.Lower.energy_bound spectrum96 (by exact_mod_cast den96_pos : (0:ℝ) < den96)
      (G := fun r => Gsum rows96 (r^2) / 2^50) x hx pair96 hg)

open GroundState Ramp

theorem energy_floor : -(9.109469743212 : ℝ) ≤ e₀ := by
  apply energy_glb.2
  rintro _ ⟨n, hn, x, hx, rfl⟩
  exact (le_div_iff₀ (by exact_mod_cast hn : (0 : ℝ) < n)).2 (energy_ge x hx)

theorem stability : B ≤ (9.109469743212 : ℝ) := by
  linarith only [energy_eq_neg_B,energy_floor]

/-- The infimum and the supremum need not be attained. -/
theorem separation :
    sSup twoPointValues ≤ -(9.115897377 : ℝ) ∧
    -(9.115897377 : ℝ) < -(9.109469743212 : ℝ) ∧
    -(9.109469743212 : ℝ) ≤ -B ∧
    (0.006427633788 : ℝ) ≤ e₀ - sSup twoPointValues ∧ sSup twoPointValues < e₀ := by
  have t := two_point_sup_limit
  refine ⟨t, by norm_num, ?_, ?_, ?_⟩
  · rw [← energy_eq_neg_B]; exact energy_floor
  · linarith only [energy_floor,t]
  · linarith only [energy_floor,t]

/-- The full real-coefficient quadratic-form convention, without regularity. -/
theorem separation_per_atom (H : EuclideanSpace ℝ (Fin 3) → ℝ)
    (hpd : ∀ (n : ℕ) (y : Fin n → EuclideanSpace ℝ (Fin 3)) (c : Fin n → ℝ),
      0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j))
    (hV : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6)
    {N : ℕ} (hN : 0 < N) (x : Fin N → EuclideanSpace ℝ (Fin 3)) (hx : Function.Injective x) :
    -(H 0) / 2 + (0.006427633788 : ℝ) ≤ -(9.109469743212 : ℝ) ∧
    -(9.109469743212 : ℝ) ≤
      (∑ i, ∑ j ∈ Finset.Ioi i, (1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6)) / N := by
  constructor
  · linarith only [two_point_limit_all H hpd hV]
  · exact (le_div_iff₀ (by exact_mod_cast hN : (0 : ℝ) < N)).2 (energy_ge x hx)

#print axioms WC.pair96
#print axioms WC.energy_ge
#print axioms WC.energy_floor
#print axioms WC.stability
#print axioms WC.separation
#print axioms WC.separation_per_atom
end WC
