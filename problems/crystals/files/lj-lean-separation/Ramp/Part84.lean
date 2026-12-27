import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run84 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1683 a84 b84 c84 d84 = true := by decide +kernel
theorem link84 : adv wBall S 10 a84 b84 = (a85, b85) ∧
    adv wBall P 10 a84 c84 = (a85, c85) ∧
    adv wBall Nn 10 a84 d84 = (a85, d85) := by decide +kernel

end Ramp.Cert
