import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run70 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1403 a70 b70 c70 d70 = true := by decide +kernel
theorem link70 : adv wBall S 10 a70 b70 = (a71, b71) ∧
    adv wBall P 10 a70 c70 = (a71, c71) ∧
    adv wBall Nn 10 a70 d70 = (a71, d71) := by decide +kernel

end Ramp.Cert
