import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run83 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1663 a83 b83 c83 d83 = true := by decide +kernel
theorem link83 : adv wBall S 10 a83 b83 = (a84, b84) ∧
    adv wBall P 10 a83 c83 = (a84, c84) ∧
    adv wBall Nn 10 a83 d83 = (a84, d84) := by decide +kernel

end Ramp.Cert
