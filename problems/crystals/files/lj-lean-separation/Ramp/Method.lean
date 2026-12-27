import Ramp.Transfer

/-! Normalization of the two-point objective. The quadratic form need
not be given by a symmetric function. Only V is used for the symmetry step.
The sum decomposition follows LJLean.Energy in record 5100. -/
namespace Ramp
open LJ

theorem two_point_energy (H : E3 → ℝ) (hp : IsPD H)
    (hv : ∀ x, x ≠ 0 → H x ≤ 1 / ‖x‖ ^ 12 - 2 / ‖x‖ ^ 6)
    {N : ℕ} (x : Fin N → E3) (hx : Function.Injective x) :
    -(H 0) / 2 * N ≤ ∑ i, ∑ j ∈ Finset.Ioi i,
      (1 / dist (x i) (x j) ^ 12 - 2 / dist (x i) (x j) ^ 6) := by
  have hpos := hp N x (fun _ => 1)
  simp only [one_mul] at hpos
  have diag : ∑ i, ∑ j, H (x i - x j)
      = N * H 0 + ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H (x i - x j) := by
    have row : ∀ i, ∑ j, H (x i - x j)
        = H 0 + ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H (x i - x j) := by
      intro i
      rw [← Finset.sum_add_sum_compl ({i} : Finset (Fin N))]; simp
    simp_rw [row, Finset.sum_add_distrib]; simp
  have off : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), H (x i - x j)
      ≤ ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), V (dist (x i) (x j)) := by
    refine Finset.sum_le_sum fun i _ => Finset.sum_le_sum fun j hj => ?_
    rw [dist_eq_norm]
    exact hv _ (sub_ne_zero.2 (hx.ne (by simpa [eq_comm] using hj)))
  have sym : ∑ i, ∑ j ∈ ({i}ᶜ : Finset (Fin N)), V (dist (x i) (x j))
      = 2 * ∑ i, ∑ j ∈ Finset.Ioi i, V (dist (x i) (x j)) := by
    have h := (Finset.sum_sum_Ioi_add_eq_sum_sum_off_diag
      (fun i j => V (dist (x j) (x i)))).symm
    simp only [Finset.mul_sum]
    rw [h]
    refine Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => ?_
    rw [dist_comm (x j) (x i)]
    ring
  rw [diag] at hpos
  rw [sym] at off
  unfold V at off
  linarith only [hpos, off]

theorem two_point_lub : IsLUB twoPointValues (sSup twoPointValues) :=
  isLUB_csSup twoPointValues_nonempty twoPointValues_bddAbove

end Ramp

#print axioms Ramp.two_point_energy
#print axioms Ramp.two_point_lub
