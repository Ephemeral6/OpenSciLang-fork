import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run31 : Ramp.check dBall sShell sP sP wBall S P Nn 10 623 a31 b31 c31 d31 = true := by decide +kernel
theorem link31 : adv wBall S 10 a31 b31 = (a32, b32) ∧
    adv wBall P 10 a31 c31 = (a32, c32) ∧
    adv wBall Nn 10 a31 d31 = (a32, d32) := by decide +kernel

end Ramp.Cert
