import Ramp.Core
import Ramp.State1
import Ramp.State2

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run26 : Ramp.check dBall sShell sP sP wBall S P Nn 10 523 a26 b26 c26 d26 = true := by decide +kernel
theorem link26 : adv wBall S 10 a26 b26 = (a27, b27) ∧
    adv wBall P 10 a26 c26 = (a27, c27) ∧
    adv wBall Nn 10 a26 d26 = (a27, d27) := by decide +kernel

end Ramp.Cert
