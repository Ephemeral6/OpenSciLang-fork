import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run51 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1023 a51 b51 c51 d51 = true := by decide +kernel
theorem link51 : adv wBall S 10 a51 b51 = (a52, b52) ∧
    adv wBall P 10 a51 c51 = (a52, c52) ∧
    adv wBall Nn 10 a51 d51 = (a52, d52) := by decide +kernel

end Ramp.Cert
