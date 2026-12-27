import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run67 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1343 a67 b67 c67 d67 = true := by decide +kernel
theorem link67 : adv wBall S 10 a67 b67 = (a68, b68) ∧
    adv wBall P 10 a67 c67 = (a68, c68) ∧
    adv wBall Nn 10 a67 d67 = (a68, d68) := by decide +kernel

end Ramp.Cert
