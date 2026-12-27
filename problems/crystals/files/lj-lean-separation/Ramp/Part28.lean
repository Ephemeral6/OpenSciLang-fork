import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run28 : Ramp.check dBall sShell sP sP wBall S P Nn 10 563 a28 b28 c28 d28 = true := by decide +kernel
theorem link28 : adv wBall S 10 a28 b28 = (a29, b29) ∧
    adv wBall P 10 a28 c28 = (a29, c29) ∧
    adv wBall Nn 10 a28 d28 = (a29, d29) := by decide +kernel

end Ramp.Cert
