import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run48 : Ramp.check dBall sShell sP sP wBall S P Nn 10 963 a48 b48 c48 d48 = true := by decide +kernel
theorem link48 : adv wBall S 10 a48 b48 = (a49, b49) ∧
    adv wBall P 10 a48 c48 = (a49, c49) ∧
    adv wBall Nn 10 a48 d48 = (a49, d49) := by decide +kernel

end Ramp.Cert
