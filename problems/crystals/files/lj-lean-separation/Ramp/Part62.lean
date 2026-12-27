import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run62 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1243 a62 b62 c62 d62 = true := by decide +kernel
theorem link62 : adv wBall S 10 a62 b62 = (a63, b63) ∧
    adv wBall P 10 a62 c62 = (a63, c63) ∧
    adv wBall Nn 10 a62 d62 = (a63, d63) := by decide +kernel

end Ramp.Cert
