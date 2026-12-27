import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run45 : Ramp.check dBall sShell sP sP wBall S P Nn 10 903 a45 b45 c45 d45 = true := by decide +kernel
theorem link45 : adv wBall S 10 a45 b45 = (a46, b46) ∧
    adv wBall P 10 a45 c45 = (a46, c46) ∧
    adv wBall Nn 10 a45 d45 = (a46, d46) := by decide +kernel

end Ramp.Cert
