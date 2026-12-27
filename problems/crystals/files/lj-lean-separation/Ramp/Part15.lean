import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run15 : Ramp.check dBall sShell sP sP wBall S P Nn 10 303 a15 b15 c15 d15 = true := by decide +kernel
theorem link15 : adv wBall S 10 a15 b15 = (a16, b16) ∧
    adv wBall P 10 a15 c15 = (a16, c16) ∧
    adv wBall Nn 10 a15 d15 = (a16, d16) := by decide +kernel

end Ramp.Cert
