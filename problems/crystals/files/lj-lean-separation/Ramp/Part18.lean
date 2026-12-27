import Ramp.Core
import Ramp.State0
import Ramp.State1

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run18 : Ramp.check dBall sShell sP sP wBall S P Nn 10 363 a18 b18 c18 d18 = true := by decide +kernel
theorem link18 : adv wBall S 10 a18 b18 = (a19, b19) ∧
    adv wBall P 10 a18 c18 = (a19, c19) ∧
    adv wBall Nn 10 a18 d18 = (a19, d19) := by decide +kernel

end Ramp.Cert
