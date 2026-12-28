import Assemble
import Spectral

/- Distort the actual data or interval coverage. All rejection tests run in the kernel. -/
namespace WC.Controls
open LJ
set_option maxRecDepth 100000

theorem missing_layer :
    quarticCheck rows96.tail q0 0 1 8281 10000 = false := by decide +kernel

theorem changed_coefficient :
    quarticCheck rows96 {q0 with n0 := q0.n0 + 1} 0 1 8281 10000 = false := by decide +kernel

theorem crossed_jump : quarticCheck rows96 q0 0 1 8282 10000 = false := by decide +kernel

theorem wrong_endpoint : quarticPoint rows96 q39 1014049 1000000 = false := by decide +kernel

theorem short_cover : spaceCheck q0 0 1 8281 10000 1395 [(0,1),(1,5)] = false := by decide +kernel

theorem missing_correction : spacePoint ⟨0,0,0,0,0,1⟩ 1521 1600 = false := by decide +kernel

theorem bad_spectrum : Fast.checkF 1232 (-1 :: poly96.tail) 0 1 specCuts96 = false := by
  decide +kernel

#print axioms missing_layer
#print axioms changed_coefficient
#print axioms crossed_jump
#print axioms wrong_endpoint
#print axioms short_cover
#print axioms missing_correction
#print axioms bad_spectrum
end WC.Controls
