import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run13 : Ramp.check dBall sShell sP sP wBall S P Nn 10 263 a13 b13 c13 d13 = true := by decide +kernel
theorem link13 : adv wBall S 10 a13 b13 = (a14, b14) ∧
    adv wBall P 10 a13 c13 = (a14, c14) ∧
    adv wBall Nn 10 a13 d13 = (a14, d14) := by decide +kernel

end Ramp.Cert
