import LJCrystal.Certified

/-!
# Negative controls

* The FCC sums used in `fcc_ge` do not certify `−8.6125` (the certified value is
  `−8.61250829…`), so the arithmetic check is not vacuous.
* The kernel rejects a box sum that is one unit too small (small box `K = 4`, `c = 409/250`;
  the exact value is `15788317314627`).
-/

namespace LJX

theorem fcc_control : ¬ (((1986507215624 : ℝ) / Q + 26 * 1 / (3 * (32 : ℝ) ^ 3)) ^ 2
    ≤ 2 * (86125 / 10000) * ((208424113116 : ℝ) / Q)) := by
  norm_num [Q]

theorem kernel_control : ¬ (hS3 4 409 250 ≤ 15788317314626) := by decide +kernel

theorem kernel_control_pos : hS3 4 409 250 ≤ 15788317314627 := by decide +kernel

end LJX
