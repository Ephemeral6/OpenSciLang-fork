import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run63 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1263 a63 b63 c63 d63 = true := by decide +kernel
theorem link63 : adv wBall S 10 a63 b63 = (a64, b64) ∧
    adv wBall P 10 a63 c63 = (a64, c64) ∧
    adv wBall Nn 10 a63 d63 = (a64, d64) := by decide +kernel

end Ramp.Cert
