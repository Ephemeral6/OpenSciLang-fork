import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run1 : Ramp.check dBall sShell sP sP wBall S P Nn 10 23 a1 b1 c1 d1 = true := by decide +kernel
theorem link1 : adv wBall S 10 a1 b1 = (a2, b2) ∧
    adv wBall P 10 a1 c1 = (a2, c2) ∧
    adv wBall Nn 10 a1 d1 = (a2, d2) := by decide +kernel

end Ramp.Cert
