import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run81 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1623 a81 b81 c81 d81 = true := by decide +kernel
theorem link81 : adv wBall S 10 a81 b81 = (a82, b82) ∧
    adv wBall P 10 a81 c81 = (a82, c82) ∧
    adv wBall Nn 10 a81 d81 = (a82, d82) := by decide +kernel

end Ramp.Cert
