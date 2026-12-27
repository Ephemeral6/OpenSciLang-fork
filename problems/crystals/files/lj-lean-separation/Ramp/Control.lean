import Ramp.Bench

namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

/-- The good parameters pass the first nonzero-frequency cell. -/
theorem good_cell : Ramp.check dBall sShell sP sP wBall S P Nn 1 3 a0 b0 c0 d0 = true := by
  decide +kernel

/-- Increasing the subtracted ball density by a factor of two causes rejection. -/
theorem bad_cell : Ramp.check (2 * dBall) sShell sP sP wBall S P Nn 1 3 a0 b0 c0 d0 = false := by
  decide +kernel

end Ramp.Cert

#print axioms Ramp.Cert.good_cell
#print axioms Ramp.Cert.bad_cell
