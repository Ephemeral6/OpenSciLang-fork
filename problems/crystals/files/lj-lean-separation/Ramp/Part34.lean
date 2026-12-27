import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run34 : Ramp.check dBall sShell sP sP wBall S P Nn 10 683 a34 b34 c34 d34 = true := by decide +kernel
theorem link34 : adv wBall S 10 a34 b34 = (a35, b35) ∧
    adv wBall P 10 a34 c34 = (a35, c35) ∧
    adv wBall Nn 10 a34 d34 = (a35, d35) := by decide +kernel

end Ramp.Cert
