import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run56 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1123 a56 b56 c56 d56 = true := by decide +kernel
theorem link56 : adv wBall S 10 a56 b56 = (a57, b57) ∧
    adv wBall P 10 a56 c56 = (a57, c57) ∧
    adv wBall Nn 10 a56 d56 = (a57, d57) := by decide +kernel

end Ramp.Cert
