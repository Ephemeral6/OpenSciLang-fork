import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run19 : Ramp.check dBall sShell sP sP wBall S P Nn 10 383 a19 b19 c19 d19 = true := by decide +kernel
theorem link19 : adv wBall S 10 a19 b19 = (a20, b20) ∧
    adv wBall P 10 a19 c19 = (a20, c20) ∧
    adv wBall Nn 10 a19 d19 = (a20, d20) := by decide +kernel


end Ramp.Cert
