import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run76 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1523 a76 b76 c76 d76 = true := by decide +kernel
theorem link76 : adv wBall S 10 a76 b76 = (a77, b77) ∧
    adv wBall P 10 a76 c76 = (a77, c77) ∧
    adv wBall Nn 10 a76 d76 = (a77, d77) := by decide +kernel

end Ramp.Cert
