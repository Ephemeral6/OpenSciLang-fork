import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run29 : Ramp.check dBall sShell sP sP wBall S P Nn 10 583 a29 b29 c29 d29 = true := by decide +kernel
theorem link29 : adv wBall S 10 a29 b29 = (a30, b30) ∧
    adv wBall P 10 a29 c29 = (a30, c30) ∧
    adv wBall Nn 10 a29 d29 = (a30, d30) := by decide +kernel


end Ramp.Cert
