import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run65 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1303 a65 b65 c65 d65 = true := by decide +kernel
theorem link65 : adv wBall S 10 a65 b65 = (a66, b66) ∧
    adv wBall P 10 a65 c65 = (a66, c66) ∧
    adv wBall Nn 10 a65 d65 = (a66, d66) := by decide +kernel

end Ramp.Cert
