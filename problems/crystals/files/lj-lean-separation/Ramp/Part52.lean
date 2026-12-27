import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run52 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1043 a52 b52 c52 d52 = true := by decide +kernel
theorem link52 : adv wBall S 10 a52 b52 = (a53, b53) ∧
    adv wBall P 10 a52 c52 = (a53, c53) ∧
    adv wBall Nn 10 a52 d52 = (a53, d53) := by decide +kernel

end Ramp.Cert
