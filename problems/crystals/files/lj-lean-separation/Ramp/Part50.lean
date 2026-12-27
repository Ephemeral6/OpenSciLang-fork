import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run50 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1003 a50 b50 c50 d50 = true := by decide +kernel
theorem link50 : adv wBall S 10 a50 b50 = (a51, b51) ∧
    adv wBall P 10 a50 c50 = (a51, c51) ∧
    adv wBall Nn 10 a50 d50 = (a51, d51) := by decide +kernel

end Ramp.Cert
