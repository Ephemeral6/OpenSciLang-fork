import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run25 : Ramp.check dBall sShell sP sP wBall S P Nn 10 503 a25 b25 c25 d25 = true := by decide +kernel
theorem link25 : adv wBall S 10 a25 b25 = (a26, b26) ∧
    adv wBall P 10 a25 c25 = (a26, c26) ∧
    adv wBall Nn 10 a25 d25 = (a26, d26) := by decide +kernel

end Ramp.Cert
