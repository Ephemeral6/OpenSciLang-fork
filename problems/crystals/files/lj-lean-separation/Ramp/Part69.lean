import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run69 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1383 a69 b69 c69 d69 = true := by decide +kernel
theorem link69 : adv wBall S 10 a69 b69 = (a70, b70) ∧
    adv wBall P 10 a69 c69 = (a70, c70) ∧
    adv wBall Nn 10 a69 d69 = (a70, d70) := by decide +kernel


end Ramp.Cert
