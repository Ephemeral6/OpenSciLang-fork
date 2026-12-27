import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run30 : Ramp.check dBall sShell sP sP wBall S P Nn 10 603 a30 b30 c30 d30 = true := by decide +kernel
theorem link30 : adv wBall S 10 a30 b30 = (a31, b31) ∧
    adv wBall P 10 a30 c30 = (a31, c31) ∧
    adv wBall Nn 10 a30 d30 = (a31, d31) := by decide +kernel

end Ramp.Cert
