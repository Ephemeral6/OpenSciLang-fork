import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run71 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1423 a71 b71 c71 d71 = true := by decide +kernel
theorem link71 : adv wBall S 10 a71 b71 = (a72, b72) ∧
    adv wBall P 10 a71 c71 = (a72, c72) ∧
    adv wBall Nn 10 a71 d71 = (a72, d72) := by decide +kernel

end Ramp.Cert
