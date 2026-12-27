import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run12 : Ramp.check dBall sShell sP sP wBall S P Nn 10 243 a12 b12 c12 d12 = true := by decide +kernel
theorem link12 : adv wBall S 10 a12 b12 = (a13, b13) ∧
    adv wBall P 10 a12 c12 = (a13, c13) ∧
    adv wBall Nn 10 a12 d12 = (a13, d13) := by decide +kernel

end Ramp.Cert
