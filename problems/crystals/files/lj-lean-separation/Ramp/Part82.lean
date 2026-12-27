import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run82 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1643 a82 b82 c82 d82 = true := by decide +kernel
theorem link82 : adv wBall S 10 a82 b82 = (a83, b83) ∧
    adv wBall P 10 a82 c82 = (a83, c83) ∧
    adv wBall Nn 10 a82 d82 = (a83, d83) := by decide +kernel

end Ramp.Cert
