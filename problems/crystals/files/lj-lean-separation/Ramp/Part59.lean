import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run59 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1183 a59 b59 c59 d59 = true := by decide +kernel
theorem link59 : adv wBall S 10 a59 b59 = (a60, b60) ∧
    adv wBall P 10 a59 c59 = (a60, c60) ∧
    adv wBall Nn 10 a59 d59 = (a60, d60) := by decide +kernel


end Ramp.Cert
