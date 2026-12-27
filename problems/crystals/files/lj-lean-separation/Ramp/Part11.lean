import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run11 : Ramp.check dBall sShell sP sP wBall S P Nn 10 223 a11 b11 c11 d11 = true := by decide +kernel
theorem link11 : adv wBall S 10 a11 b11 = (a12, b12) ∧
    adv wBall P 10 a11 c11 = (a12, c12) ∧
    adv wBall Nn 10 a11 d11 = (a12, d12) := by decide +kernel

end Ramp.Cert
