import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run24 : Ramp.check dBall sShell sP sP wBall S P Nn 10 483 a24 b24 c24 d24 = true := by decide +kernel
theorem link24 : adv wBall S 10 a24 b24 = (a25, b25) ∧
    adv wBall P 10 a24 c24 = (a25, c25) ∧
    adv wBall Nn 10 a24 d24 = (a25, d25) := by decide +kernel

end Ramp.Cert
