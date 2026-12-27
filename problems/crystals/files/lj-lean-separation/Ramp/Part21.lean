import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run21 : Ramp.check dBall sShell sP sP wBall S P Nn 10 423 a21 b21 c21 d21 = true := by decide +kernel
theorem link21 : adv wBall S 10 a21 b21 = (a22, b22) ∧
    adv wBall P 10 a21 c21 = (a22, c22) ∧
    adv wBall Nn 10 a21 d21 = (a22, d22) := by decide +kernel

end Ramp.Cert
