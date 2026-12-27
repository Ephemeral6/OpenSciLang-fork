import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run87 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1743 a87 b87 c87 d87 = true := by decide +kernel
theorem link87 : adv wBall S 10 a87 b87 = (a88, b88) ∧
    adv wBall P 10 a87 c87 = (a88, c88) ∧
    adv wBall Nn 10 a87 d87 = (a88, d88) := by decide +kernel

end Ramp.Cert
