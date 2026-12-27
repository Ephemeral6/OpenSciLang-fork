import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run4 : Ramp.check dBall sShell sP sP wBall S P Nn 10 83 a4 b4 c4 d4 = true := by decide +kernel
theorem link4 : adv wBall S 10 a4 b4 = (a5, b5) ∧
    adv wBall P 10 a4 c4 = (a5, c5) ∧
    adv wBall Nn 10 a4 d4 = (a5, d5) := by decide +kernel

end Ramp.Cert
