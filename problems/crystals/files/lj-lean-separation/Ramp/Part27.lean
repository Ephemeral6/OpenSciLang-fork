import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run27 : Ramp.check dBall sShell sP sP wBall S P Nn 10 543 a27 b27 c27 d27 = true := by decide +kernel
theorem link27 : adv wBall S 10 a27 b27 = (a28, b28) ∧
    adv wBall P 10 a27 c27 = (a28, c28) ∧
    adv wBall Nn 10 a27 d27 = (a28, d28) := by decide +kernel

end Ramp.Cert
