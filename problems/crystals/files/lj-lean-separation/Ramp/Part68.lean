import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run68 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1363 a68 b68 c68 d68 = true := by decide +kernel
theorem link68 : adv wBall S 10 a68 b68 = (a69, b69) ∧
    adv wBall P 10 a68 c68 = (a69, c69) ∧
    adv wBall Nn 10 a68 d68 = (a69, d69) := by decide +kernel

end Ramp.Cert
