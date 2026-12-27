import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run46 : Ramp.check dBall sShell sP sP wBall S P Nn 10 923 a46 b46 c46 d46 = true := by decide +kernel
theorem link46 : adv wBall S 10 a46 b46 = (a47, b47) ∧
    adv wBall P 10 a46 c46 = (a47, c47) ∧
    adv wBall Nn 10 a46 d46 = (a47, d47) := by decide +kernel

end Ramp.Cert
