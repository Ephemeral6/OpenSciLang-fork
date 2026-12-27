import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run44 : Ramp.check dBall sShell sP sP wBall S P Nn 10 883 a44 b44 c44 d44 = true := by decide +kernel
theorem link44 : adv wBall S 10 a44 b44 = (a45, b45) ∧
    adv wBall P 10 a44 c44 = (a45, c45) ∧
    adv wBall Nn 10 a44 d44 = (a45, d45) := by decide +kernel

end Ramp.Cert
