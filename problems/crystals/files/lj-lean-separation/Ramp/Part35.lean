import Ramp.Core
import Ramp.State2
import Ramp.State3

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run35 : Ramp.check dBall sShell sP sP wBall S P Nn 10 703 a35 b35 c35 d35 = true := by decide +kernel
theorem link35 : adv wBall S 10 a35 b35 = (a36, b36) ∧
    adv wBall P 10 a35 c35 = (a36, c36) ∧
    adv wBall Nn 10 a35 d35 = (a36, d36) := by decide +kernel

end Ramp.Cert
