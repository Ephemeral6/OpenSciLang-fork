import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run86 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1723 a86 b86 c86 d86 = true := by decide +kernel
theorem link86 : adv wBall S 10 a86 b86 = (a87, b87) ∧
    adv wBall P 10 a86 c86 = (a87, c87) ∧
    adv wBall Nn 10 a86 d86 = (a87, d87) := by decide +kernel

end Ramp.Cert
