import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run75 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1503 a75 b75 c75 d75 = true := by decide +kernel
theorem link75 : adv wBall S 10 a75 b75 = (a76, b76) ∧
    adv wBall P 10 a75 c75 = (a76, c76) ∧
    adv wBall Nn 10 a75 d75 = (a76, d76) := by decide +kernel

end Ramp.Cert
