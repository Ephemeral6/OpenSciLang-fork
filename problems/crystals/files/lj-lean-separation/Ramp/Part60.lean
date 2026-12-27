import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run60 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1203 a60 b60 c60 d60 = true := by decide +kernel
theorem link60 : adv wBall S 10 a60 b60 = (a61, b61) ∧
    adv wBall P 10 a60 c60 = (a61, c61) ∧
    adv wBall Nn 10 a60 d60 = (a61, d61) := by decide +kernel

end Ramp.Cert
