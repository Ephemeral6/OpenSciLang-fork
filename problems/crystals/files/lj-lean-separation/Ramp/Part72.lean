import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run72 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1443 a72 b72 c72 d72 = true := by decide +kernel
theorem link72 : adv wBall S 10 a72 b72 = (a73, b73) ∧
    adv wBall P 10 a72 c72 = (a73, c73) ∧
    adv wBall Nn 10 a72 d72 = (a73, d73) := by decide +kernel

end Ramp.Cert
