import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run7 : Ramp.check dBall sShell sP sP wBall S P Nn 10 143 a7 b7 c7 d7 = true := by decide +kernel
theorem link7 : adv wBall S 10 a7 b7 = (a8, b8) ∧
    adv wBall P 10 a7 c7 = (a8, c8) ∧
    adv wBall Nn 10 a7 d7 = (a8, d8) := by decide +kernel

end Ramp.Cert
