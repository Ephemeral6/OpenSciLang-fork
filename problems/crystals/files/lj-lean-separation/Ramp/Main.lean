import LJLean
import Ramp.Limit
import Ramp.Control
import Ramp.Method

/-! Separation of the common-neighbor bound and the positive definite two-point method. -/
namespace Ramp

/-- A uniform separation from the supremum, with no condition that it is attained.
    Each unordered pair is counted once. -/
theorem separation {N : ℕ} (x : Fin N → EuclideanSpace ℝ (Fin 3)) (hx : Function.Injective x) :
    sSup twoPointValues ≤ -(9.115897377 : ℝ) ∧
    sSup twoPointValues < -(9.115582910 : ℝ) ∧
    -(9.115582910 : ℝ) * N ≤
      ∑ i, ∑ j ∈ Finset.Ioi i, (1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6) :=
  ⟨two_point_sup_limit, strict_ceiling, LJ.energy_ge x hx⟩

/-- A statement with only Mathlib definitions. H need not be measurable.
    For the per-particle version we require a positive number of particles. -/
theorem separation_per_atom (H : EuclideanSpace ℝ (Fin 3) → ℝ)
    (hpd : ∀ (n : ℕ) (y : Fin n → EuclideanSpace ℝ (Fin 3)) (c : Fin n → ℝ),
      0 ≤ ∑ i, ∑ j, c i * c j * H (y i - y j))
    (hV : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6)
    {N : ℕ} (hN : 0 < N) (x : Fin N → EuclideanSpace ℝ (Fin 3)) (hx : Function.Injective x) :
    -(H 0) / 2 + (0.000314467 : ℝ) ≤ -(9.115582910 : ℝ) ∧
    -(9.115582910 : ℝ) ≤
      (∑ i, ∑ j ∈ Finset.Ioi i, (1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6)) / N := by
  constructor
  · linarith only [two_point_limit_all H hpd hV]
  · exact (le_div_iff₀ (by exact_mod_cast hN : (0 : ℝ) < N)).2 (LJ.energy_ge x hx)

end Ramp

#print axioms LJ.Dirs.ten_directions
#print axioms LJ.energy_ge
#print axioms Ramp.separation
#print axioms Ramp.separation_per_atom
