import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run33 : Ramp.check dBall sShell sP sP wBall S P Nn 10 663 a33 b33 c33 d33 = true := by decide +kernel
theorem link33 : adv wBall S 10 a33 b33 = (a34, b34) ∧
    adv wBall P 10 a33 c33 = (a34, c34) ∧
    adv wBall Nn 10 a33 d33 = (a34, d34) := by decide +kernel

end Ramp.Cert
