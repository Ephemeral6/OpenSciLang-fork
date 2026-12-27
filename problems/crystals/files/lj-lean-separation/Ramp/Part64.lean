import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run64 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1283 a64 b64 c64 d64 = true := by decide +kernel
theorem link64 : adv wBall S 10 a64 b64 = (a65, b65) ∧
    adv wBall P 10 a64 c64 = (a65, c65) ∧
    adv wBall Nn 10 a64 d64 = (a65, d65) := by decide +kernel

end Ramp.Cert
