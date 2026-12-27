import Ramp.Core
import Ramp.State3
import Ramp.State4

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run42 : Ramp.check dBall sShell sP sP wBall S P Nn 10 843 a42 b42 c42 d42 = true := by decide +kernel
theorem link42 : adv wBall S 10 a42 b42 = (a43, b43) ∧
    adv wBall P 10 a42 c42 = (a43, c43) ∧
    adv wBall Nn 10 a42 d42 = (a43, d43) := by decide +kernel

end Ramp.Cert
