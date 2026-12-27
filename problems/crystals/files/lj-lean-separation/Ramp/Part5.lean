import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run5 : Ramp.check dBall sShell sP sP wBall S P Nn 10 103 a5 b5 c5 d5 = true := by decide +kernel
theorem link5 : adv wBall S 10 a5 b5 = (a6, b6) ∧
    adv wBall P 10 a5 c5 = (a6, c6) ∧
    adv wBall Nn 10 a5 d5 = (a6, d6) := by decide +kernel

end Ramp.Cert
