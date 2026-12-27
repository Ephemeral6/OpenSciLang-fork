import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run36 : Ramp.check dBall sShell sP sP wBall S P Nn 10 723 a36 b36 c36 d36 = true := by decide +kernel
theorem link36 : adv wBall S 10 a36 b36 = (a37, b37) ∧
    adv wBall P 10 a36 c36 = (a37, c37) ∧
    adv wBall Nn 10 a36 d36 = (a37, d37) := by decide +kernel

end Ramp.Cert
