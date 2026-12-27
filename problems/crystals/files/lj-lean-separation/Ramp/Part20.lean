import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run20 : Ramp.check dBall sShell sP sP wBall S P Nn 10 403 a20 b20 c20 d20 = true := by decide +kernel
theorem link20 : adv wBall S 10 a20 b20 = (a21, b21) ∧
    adv wBall P 10 a20 c20 = (a21, c21) ∧
    adv wBall Nn 10 a20 d20 = (a21, d21) := by decide +kernel

end Ramp.Cert
