import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run14 : Ramp.check dBall sShell sP sP wBall S P Nn 10 283 a14 b14 c14 d14 = true := by decide +kernel
theorem link14 : adv wBall S 10 a14 b14 = (a15, b15) ∧
    adv wBall P 10 a14 c14 = (a15, c15) ∧
    adv wBall Nn 10 a14 d14 = (a15, d15) := by decide +kernel

end Ramp.Cert
