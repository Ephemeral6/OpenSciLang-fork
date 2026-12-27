import Ramp.Core
import Ramp.Start
import Ramp.State0

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run9 : Ramp.check dBall sShell sP sP wBall S P Nn 10 183 a9 b9 c9 d9 = true := by decide +kernel
theorem link9 : adv wBall S 10 a9 b9 = (a10, b10) ∧
    adv wBall P 10 a9 c9 = (a10, c10) ∧
    adv wBall Nn 10 a9 d9 = (a10, d10) := by decide +kernel


end Ramp.Cert
