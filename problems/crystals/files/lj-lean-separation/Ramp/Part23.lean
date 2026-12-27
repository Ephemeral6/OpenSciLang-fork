import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run23 : Ramp.check dBall sShell sP sP wBall S P Nn 10 463 a23 b23 c23 d23 = true := by decide +kernel
theorem link23 : adv wBall S 10 a23 b23 = (a24, b24) ∧
    adv wBall P 10 a23 c23 = (a24, c24) ∧
    adv wBall Nn 10 a23 d23 = (a24, d24) := by decide +kernel

end Ramp.Cert
