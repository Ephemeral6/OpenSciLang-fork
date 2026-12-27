import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run74 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1483 a74 b74 c74 d74 = true := by decide +kernel
theorem link74 : adv wBall S 10 a74 b74 = (a75, b75) ∧
    adv wBall P 10 a74 c74 = (a75, c75) ∧
    adv wBall Nn 10 a74 d74 = (a75, d75) := by decide +kernel

end Ramp.Cert
