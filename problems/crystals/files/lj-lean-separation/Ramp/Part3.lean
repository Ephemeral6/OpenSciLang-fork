import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run3 : Ramp.check dBall sShell sP sP wBall S P Nn 10 63 a3 b3 c3 d3 = true := by decide +kernel
theorem link3 : adv wBall S 10 a3 b3 = (a4, b4) ∧
    adv wBall P 10 a3 c3 = (a4, c4) ∧
    adv wBall Nn 10 a3 d3 = (a4, d4) := by decide +kernel

end Ramp.Cert
