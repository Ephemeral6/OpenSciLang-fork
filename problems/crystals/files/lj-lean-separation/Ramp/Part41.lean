import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run41 : Ramp.check dBall sShell sP sP wBall S P Nn 10 823 a41 b41 c41 d41 = true := by decide +kernel
theorem link41 : adv wBall S 10 a41 b41 = (a42, b42) ∧
    adv wBall P 10 a41 c41 = (a42, c42) ∧
    adv wBall Nn 10 a41 d41 = (a42, d42) := by decide +kernel

end Ramp.Cert
