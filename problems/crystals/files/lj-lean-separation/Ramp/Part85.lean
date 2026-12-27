import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run85 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1703 a85 b85 c85 d85 = true := by decide +kernel
theorem link85 : adv wBall S 10 a85 b85 = (a86, b86) ∧
    adv wBall P 10 a85 c85 = (a86, c86) ∧
    adv wBall Nn 10 a85 d85 = (a86, d86) := by decide +kernel

end Ramp.Cert
