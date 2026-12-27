import LJLean.DualStates
import LJLean.DualNumber

/-!
Negative controls added by the verifier (not part of record 5100's project).

The tightest frequency of the R6 certificate is k ≈ 59.00913, i.e. κ = 8k ≈ 472.07, which lies
in the cell `[472, 474]` with centre `M = 473`. Its state is reached from the chunk start
`(a11, b11)` (centre 443) by 15 rotations. With the true `D` the cell passes. Raising `D` by
`10⁶ / 2³⁰` lowers F at k ≈ 59.009 by about 9.4·10⁻⁷, slightly more than the numerical margin
9.34·10⁻⁷ (F turns negative at ΔD ≈ 9.90·10⁵), so a sound check must reject the cell.
-/

namespace LJ.Dual

set_option maxRecDepth 100000

def st473 : (ℤ × ℤ) × List (ℤ × ℤ) := adv w6 shells 15 a11 b11

theorem ctl_cell_pass : run D sA w6 shells 1 473 st473.1 st473.2 = true := by decide +kernel

theorem ctl_cell_rejectD : run (D + 1000000) sA w6 shells 1 473 st473.1 st473.2 = false := by
  decide +kernel

/-- The rational value of the certificate is not below `-2 · 8.9416437`. -/
theorem ctl_value : ¬ value ≤ -(2 * 89416437 / 10000000) := by decide +kernel

/-! Sensitivity (compiled evaluation, not kernel-checked): for which raises of `D` does the
same cell still pass? -/
#eval [100000, 300000, 600000, 800000, 900000, 950000, 980000].map fun d =>
  (d, run (D + d) sA w6 shells 1 473 st473.1 st473.2)

end LJ.Dual

#print axioms LJ.Dual.ctl_cell_pass
#print axioms LJ.Dual.ctl_cell_rejectD
#print axioms LJ.Dual.ctl_value
