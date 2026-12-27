import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run57 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1143 a57 b57 c57 d57 = true := by decide +kernel
theorem link57 : adv wBall S 10 a57 b57 = (a58, b58) ∧
    adv wBall P 10 a57 c57 = (a58, c58) ∧
    adv wBall Nn 10 a57 d57 = (a58, d58) := by decide +kernel

end Ramp.Cert
