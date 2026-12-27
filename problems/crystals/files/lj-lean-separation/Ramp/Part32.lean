import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run32 : Ramp.check dBall sShell sP sP wBall S P Nn 10 643 a32 b32 c32 d32 = true := by decide +kernel
theorem link32 : adv wBall S 10 a32 b32 = (a33, b33) ∧
    adv wBall P 10 a32 c32 = (a33, c33) ∧
    adv wBall Nn 10 a32 d32 = (a33, d33) := by decide +kernel

end Ramp.Cert
