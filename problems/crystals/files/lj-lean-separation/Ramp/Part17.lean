import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run17 : Ramp.check dBall sShell sP sP wBall S P Nn 10 343 a17 b17 c17 d17 = true := by decide +kernel
theorem link17 : adv wBall S 10 a17 b17 = (a18, b18) ∧
    adv wBall P 10 a17 c17 = (a18, c18) ∧
    adv wBall Nn 10 a17 d17 = (a18, d18) := by decide +kernel

end Ramp.Cert
