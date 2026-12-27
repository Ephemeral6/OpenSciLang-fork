import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run73 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1463 a73 b73 c73 d73 = true := by decide +kernel
theorem link73 : adv wBall S 10 a73 b73 = (a74, b74) ∧
    adv wBall P 10 a73 c73 = (a74, c74) ∧
    adv wBall Nn 10 a73 d73 = (a74, d74) := by decide +kernel

end Ramp.Cert
