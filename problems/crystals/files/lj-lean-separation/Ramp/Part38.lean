import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run38 : Ramp.check dBall sShell sP sP wBall S P Nn 10 763 a38 b38 c38 d38 = true := by decide +kernel
theorem link38 : adv wBall S 10 a38 b38 = (a39, b39) ∧
    adv wBall P 10 a38 c38 = (a39, c39) ∧
    adv wBall Nn 10 a38 d38 = (a39, d39) := by decide +kernel

end Ramp.Cert
