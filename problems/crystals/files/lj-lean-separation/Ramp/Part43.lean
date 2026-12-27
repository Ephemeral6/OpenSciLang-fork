import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run43 : Ramp.check dBall sShell sP sP wBall S P Nn 10 863 a43 b43 c43 d43 = true := by decide +kernel
theorem link43 : adv wBall S 10 a43 b43 = (a44, b44) ∧
    adv wBall P 10 a43 c43 = (a44, c44) ∧
    adv wBall Nn 10 a43 d43 = (a44, d44) := by decide +kernel

end Ramp.Cert
