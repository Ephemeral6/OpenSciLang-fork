import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run78 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1563 a78 b78 c78 d78 = true := by decide +kernel
theorem link78 : adv wBall S 10 a78 b78 = (a79, b79) ∧
    adv wBall P 10 a78 c78 = (a79, c79) ∧
    adv wBall Nn 10 a78 d78 = (a79, d79) := by decide +kernel

end Ramp.Cert
