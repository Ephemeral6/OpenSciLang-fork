import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run40 : Ramp.check dBall sShell sP sP wBall S P Nn 10 803 a40 b40 c40 d40 = true := by decide +kernel
theorem link40 : adv wBall S 10 a40 b40 = (a41, b41) ∧
    adv wBall P 10 a40 c40 = (a41, c41) ∧
    adv wBall Nn 10 a40 d40 = (a41, d41) := by decide +kernel

end Ramp.Cert
