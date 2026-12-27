import Ramp.Core
import Ramp.State7
import Ramp.State8

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run80 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1603 a80 b80 c80 d80 = true := by decide +kernel
theorem link80 : adv wBall S 10 a80 b80 = (a81, b81) ∧
    adv wBall P 10 a80 c80 = (a81, c81) ∧
    adv wBall Nn 10 a80 d80 = (a81, d81) := by decide +kernel

end Ramp.Cert
