import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run22 : Ramp.check dBall sShell sP sP wBall S P Nn 10 443 a22 b22 c22 d22 = true := by decide +kernel
theorem link22 : adv wBall S 10 a22 b22 = (a23, b23) ∧
    adv wBall P 10 a22 c22 = (a23, c23) ∧
    adv wBall Nn 10 a22 d22 = (a23, d23) := by decide +kernel

end Ramp.Cert
