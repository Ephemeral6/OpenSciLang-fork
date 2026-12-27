import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run89 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1783 a89 b89 c89 d89 = true := by decide +kernel
theorem link89 : adv wBall S 10 a89 b89 = (a90, b90) ∧
    adv wBall P 10 a89 c89 = (a90, c90) ∧
    adv wBall Nn 10 a89 d89 = (a90, d90) := by decide +kernel


end Ramp.Cert
