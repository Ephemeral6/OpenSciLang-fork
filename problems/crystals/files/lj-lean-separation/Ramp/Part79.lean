import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run79 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1583 a79 b79 c79 d79 = true := by decide +kernel
theorem link79 : adv wBall S 10 a79 b79 = (a80, b80) ∧
    adv wBall P 10 a79 c79 = (a80, c80) ∧
    adv wBall Nn 10 a79 d79 = (a80, d80) := by decide +kernel


end Ramp.Cert
