import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run49 : Ramp.check dBall sShell sP sP wBall S P Nn 10 983 a49 b49 c49 d49 = true := by decide +kernel
theorem link49 : adv wBall S 10 a49 b49 = (a50, b50) ∧
    adv wBall P 10 a49 c49 = (a50, c50) ∧
    adv wBall Nn 10 a49 d49 = (a50, d50) := by decide +kernel


end Ramp.Cert
