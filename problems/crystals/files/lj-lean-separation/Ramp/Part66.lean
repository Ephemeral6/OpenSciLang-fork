import Ramp.Core
import Ramp.State5
import Ramp.State6

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run66 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1323 a66 b66 c66 d66 = true := by decide +kernel
theorem link66 : adv wBall S 10 a66 b66 = (a67, b67) ∧
    adv wBall P 10 a66 c66 = (a67, c67) ∧
    adv wBall Nn 10 a66 d66 = (a67, d67) := by decide +kernel

end Ramp.Cert
