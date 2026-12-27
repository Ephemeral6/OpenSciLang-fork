import Ramp.Core
import Ramp.State6
import Ramp.State7

/- Generated with generate.py from p1.json. -/
namespace Ramp.Cert
open LJ LJ.Dual
set_option maxRecDepth 100000

theorem run77 : Ramp.check dBall sShell sP sP wBall S P Nn 10 1543 a77 b77 c77 d77 = true := by decide +kernel
theorem link77 : adv wBall S 10 a77 b77 = (a78, b78) ∧
    adv wBall P 10 a77 c77 = (a78, c78) ∧
    adv wBall Nn 10 a77 d77 = (a78, d78) := by decide +kernel

end Ramp.Cert
