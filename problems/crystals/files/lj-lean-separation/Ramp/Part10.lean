import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run10 : Ramp.check dBall sShell sP sP wBall S P Nn 10 203 a10 b10 c10 d10 = true := by decide +kernel
theorem link10 : adv wBall S 10 a10 b10 = (a11, b11) ∧
    adv wBall P 10 a10 c10 = (a11, c11) ∧
    adv wBall Nn 10 a10 d10 = (a11, d11) := by decide +kernel

end Ramp.Cert
