import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run6 : Ramp.check dBall sShell sP sP wBall S P Nn 10 123 a6 b6 c6 d6 = true := by decide +kernel
theorem link6 : adv wBall S 10 a6 b6 = (a7, b7) ∧
    adv wBall P 10 a6 c6 = (a7, c7) ∧
    adv wBall Nn 10 a6 d6 = (a7, d7) := by decide +kernel

end Ramp.Cert
