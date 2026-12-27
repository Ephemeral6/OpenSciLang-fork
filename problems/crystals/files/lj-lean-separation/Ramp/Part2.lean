import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run2 : Ramp.check dBall sShell sP sP wBall S P Nn 10 43 a2 b2 c2 d2 = true := by decide +kernel
theorem link2 : adv wBall S 10 a2 b2 = (a3, b3) ∧
    adv wBall P 10 a2 c2 = (a3, c3) ∧
    adv wBall Nn 10 a2 d2 = (a3, d3) := by decide +kernel

end Ramp.Cert
