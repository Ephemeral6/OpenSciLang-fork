import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run61 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1223 a61 b61 c61 d61 = true := by decide +kernel
theorem link61 : adv wBall S 10 a61 b61 = (a62, b62) ∧
    adv wBall P 10 a61 c61 = (a62, c62) ∧
    adv wBall Nn 10 a61 d61 = (a62, d62) := by decide +kernel

end Ramp.Cert
