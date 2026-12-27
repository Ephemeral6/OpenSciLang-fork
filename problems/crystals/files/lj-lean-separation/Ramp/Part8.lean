import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run8 : Ramp.check dBall sShell sP sP wBall S P Nn 10 163 a8 b8 c8 d8 = true := by decide +kernel
theorem link8 : adv wBall S 10 a8 b8 = (a9, b9) ∧
    adv wBall P 10 a8 c8 = (a9, c9) ∧
    adv wBall Nn 10 a8 d8 = (a9, d9) := by decide +kernel

end Ramp.Cert
