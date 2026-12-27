import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run47 : Ramp.check dBall sShell sP sP wBall S P Nn 10 943 a47 b47 c47 d47 = true := by decide +kernel
theorem link47 : adv wBall S 10 a47 b47 = (a48, b48) ∧
    adv wBall P 10 a47 c47 = (a48, c48) ∧
    adv wBall Nn 10 a47 d47 = (a48, d48) := by decide +kernel

end Ramp.Cert
