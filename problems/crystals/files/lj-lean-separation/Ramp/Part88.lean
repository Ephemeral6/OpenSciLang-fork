import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run88 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1763 a88 b88 c88 d88 = true := by decide +kernel
theorem link88 : adv wBall S 10 a88 b88 = (a89, b89) ∧
    adv wBall P 10 a88 c88 = (a89, c89) ∧
    adv wBall Nn 10 a88 d88 = (a89, d89) := by decide +kernel

end Ramp.Cert
