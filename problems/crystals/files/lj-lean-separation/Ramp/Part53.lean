import Ramp.Core
import Ramp.State4
import Ramp.State5

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run53 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1063 a53 b53 c53 d53 = true := by decide +kernel
theorem link53 : adv wBall S 10 a53 b53 = (a54, b54) ∧
    adv wBall P 10 a53 c53 = (a54, c54) ∧
    adv wBall Nn 10 a53 d53 = (a54, d54) := by decide +kernel

end Ramp.Cert
